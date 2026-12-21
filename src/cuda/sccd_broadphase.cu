#include "sccd_broadphase.cuh"

#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#include "sccd_gpu_cub.cuh"

#include "sccd_base.hpp"
#include "sccd_cuda_base.cuh"

#include "sccd_device_workspace.cuh"
#include "sccd_device_output_pool.cuh"
#include "sccd_reduce.cuh"

#if defined(__HIP_PLATFORM_SPIRV__)
#include <sys/syscall.h>
#include <unistd.h>

#include <mutex>
#include <thread>
#if defined(SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN)
#include "smesh_context.hpp"
#endif
#endif

#define SCCD_BP_N_WARPS_PER_BLOCK 8

namespace sccd {
    namespace device {

        template <typename T>
        __device__ __forceinline__ const T* lower_bound(const T* const SCCD_RESTRICT begin,
                                                        const T* const SCCD_RESTRICT end,
                                                        const T val) {
            ptrdiff_t count = end - begin;
            const T* it = begin;

            while (count > 0) {
                const ptrdiff_t step = count >> 1;
                const T* const mid = it + step;

                if (*mid < val) {
                    it = mid + 1;
                    count -= step + 1;
                } else {
                    count = step;
                }
            }

            return it;
        }

        template <typename T>
        __global__ void choose_axis_mean_kernel(                                                const ptrdiff_t n,
                                                const T* const SCCD_RESTRICT* const SCCD_RESTRICT aabbs,
                                                T* const SCCD_RESTRICT mean) {
            const ptrdiff_t i = blockIdx.x * blockDim.x + threadIdx.x;

            // Out-of-range threads stay in the block and contribute zero, rather
            // than returning here.
            //
            // block_reduce_to_gmem has lane 0 of each warp write that warp's
            // partial sum to a shared slot, then has warp 0 read every slot back.
            // A warp lying wholly past the end that returns early never reaches
            // the write, while warp 0 reads its slot regardless -- and __shared__
            // is not zero-initialised, so the block's sum picks up whatever that
            // multiprocessor's shared memory last held. The last block is partial
            // for almost every mesh, so the axis was chosen from a contaminated
            // variance on essentially every call; whether that changed the answer
            // depended on the residue, which is what made it look intermittent.
            // Keeping every thread in the block leaves the sum identical and
            // writes every slot.
            T local_mean[3] = {0};

            if (i < n) {
                for (int d = 0; d < SCCD_DIM; d++) {
                    const T p0 = aabbs[d][i];
                    const T p1 = aabbs[SCCD_DIM + d][i];
                    const T p = (p0 + p1) / 2;
                    local_mean[d] += p;
                }
            }

            __shared__ T block_accumulator[SCCD_BP_N_WARPS_PER_BLOCK];
            for (int d = 0; d < SCCD_DIM; d++) {
                block_reduce_to_gmem<T>(local_mean[d], block_accumulator, &mean[d]);
            }
        }

        template <typename T>
        __global__ void choose_axis_var_kernel(                                               const ptrdiff_t n,
                                               const T* const SCCD_RESTRICT* const SCCD_RESTRICT aabbs,
                                               T* const SCCD_RESTRICT mean,
                                               T* const SCCD_RESTRICT var) {
            const ptrdiff_t i = blockIdx.x * blockDim.x + threadIdx.x;

            // Zero from an out-of-range thread, so that every warp writes its
            // slot, for the reason given above.
            T local_var[3] = {0};

            if (i < n) {
                for (int d = 0; d < SCCD_DIM; d++) {
                    const T m = mean[d] / n;
                    const T p = (aabbs[d][i] + aabbs[SCCD_DIM + d][i]) / 2;
                    local_var[d] += (p - m) * (p - m);
                }
            }

            __shared__ T block_accumulator[SCCD_BP_N_WARPS_PER_BLOCK];
            for (int d = 0; d < SCCD_DIM; d++) {
                block_reduce_to_gmem<T>(local_var[d], block_accumulator, &var[d]);
            }
        }

        template <typename T>
        int choose_axis(const ptrdiff_t n, const T* const SCCD_RESTRICT* const SCCD_RESTRICT aabbs) {
            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((n + block.x - 1) / block.x);

            // One cached allocation holding [mean | var], rather than a
            // cudaMalloc/cudaFree pair per array on every call.
            T* const mean = workspace(WorkspaceSlot::TempStorage).get_as<T>(2 * SCCD_DIM);
            T* const var = mean + SCCD_DIM;

            cudaMemset(mean, 0, 2 * SCCD_DIM * sizeof(T));

            choose_axis_mean_kernel<T><<<grid, block>>>(n, aabbs, mean);
            choose_axis_var_kernel<T><<<grid, block>>>(n, aabbs, mean, var);

            // This copy is the first synchronisation of the broad phase, so it is
            // where a fault from either kernel above -- or from the AABB pass
            // before them -- actually surfaces. Check it: discarding the status
            // leaves the error sticky, to be reported at whatever unrelated call
            // comes next, and leaves hvar uninitialised on top of that.
            T hvar[SCCD_DIM];
            SCCD_CHECK_CUDA(cudaMemcpy(hvar, var, SCCD_DIM * sizeof(T), cudaMemcpyDeviceToHost));

            int fargmax = 0;
            T fmax = hvar[0];

            for (int d = 1; d < SCCD_DIM; d++) {
                if (fmax < hvar[d]) {
                    fmax = hvar[d];
                    fargmax = d;
                }
            }

            return fargmax;
        }

        template <typename T>
        __global__ void enumerate_kernel(const ptrdiff_t begin, const ptrdiff_t end, T* const SCCD_RESTRICT idx) {
            ptrdiff_t i = blockIdx.x * blockDim.x + threadIdx.x;
            if (i >= end - begin) return;
            idx[i] = begin + i;
        }

        template <typename T>
        void enumerate(const ptrdiff_t begin, const ptrdiff_t end, T* const SCCD_RESTRICT idx) {
            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((end - begin + block.x - 1) / block.x);
            enumerate_kernel<T><<<grid, block>>>(begin, end, idx);
        }

        template <typename T, typename I>
        __global__ void permute_kernel(const ptrdiff_t n,
                                       const I* const SCCD_RESTRICT idx,
                                       const T* const SCCD_RESTRICT src,
                                       T* const SCCD_RESTRICT dst) {
            const ptrdiff_t i = blockIdx.x * blockDim.x + threadIdx.x;
            if (i >= n) return;
            dst[i] = src[idx[i]];
        }

        bool is_ptr_device(const void* ptr) {
            cudaPointerAttributes attributes = {};
            const cudaError_t err = cudaPointerGetAttributes(&attributes, ptr);

            if (err == cudaErrorInvalidValue) {
                // Memory the runtime does not know, which older ROCm answers for unregistered host
                // memory (and chipStar for anything it did not allocate, though soa_rows_to_host does
                // not ask there): not device memory. The failed query is also the runtime's last error,
                // which the next SCCD_CUDA_LAST_ERROR would report as a kernel's: cleared here.
                (void)cudaGetLastError();
                return false;
            }
            // Any other failure is a real error -- CUDA answers a plain host pointer with success --
            // such as a sticky one from an earlier kernel: reported, not taken as host memory.
            SCCD_CHECK_CUDA(err);

#if defined(SCCD_ENABLE_HIP) || CUDART_VERSION >= 10000
            // CUDA 10.0 and newer, and HIP
            return attributes.type == cudaMemoryTypeDevice;
#else
            return attributes.memoryType == cudaMemoryTypeDevice;
#endif
        }

        // The 2 * SCCD_DIM row pointers of an SoA table, which lives in host or device memory, into rows.
        template <typename T>
        void soa_rows_to_host(T** const SCCD_RESTRICT arrays, T** const SCCD_RESTRICT rows) {
#if defined(__HIP_PLATFORM_SPIRV__)
            // chipStar knows only the memory it allocated: hipPointerGetAttributes fails alike for host
            // memory and for device memory of another runtime (Level Zero, SYCL or OpenCL USM, through
            // interop), so such a table cannot be read on the host. The runtime's copy reads either:
            // with hipMemcpyDefault chipStar hands a pointer it does not know to the backend's copy
            // (Level Zero's takes host and USM memory) where the other kinds refuse it as device memory.
            // The copy is blocking (chipStar's hipMemcpy finishes the queue). The cell2d broad phase
            // reads a table once per host function under HIP, or not at all once its owner registered
            // it (SoaRows, SCCD_DEVICE_SOA_ROWS_ONCE in sccd_cell2d_broadphase.cu).
            SCCD_CHECK_CUDA(hipMemcpy(rows, arrays, 2 * SCCD_DIM * sizeof(T*), hipMemcpyDefault));
#else
            if (is_ptr_device(arrays)) {
                SCCD_CHECK_CUDA(cudaMemcpy(rows, arrays, 2 * SCCD_DIM * sizeof(T*), cudaMemcpyDeviceToHost));
            } else {
                for (int d = 0; d < 2 * SCCD_DIM; d++) {
                    rows[d] = arrays[d];
                }
            }
#endif
        }

        template <typename T>
        T* soa_device_row(T** const SCCD_RESTRICT arrays, const int row) {
            T* host_rows[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
            soa_rows_to_host(arrays, host_rows);
            return host_rows[row];
        }

        template <typename T, typename I>
        void sort_along_axis(const ptrdiff_t n,
                             const int sort_axis,
                             T** const SCCD_RESTRICT arrays,
                             I* const SCCD_RESTRICT idx,
                             T* const SCCD_RESTRICT scratch) {
            if (n <= 0) return;

            SCCD_CUDA_LAST_ERROR();

            if (n == 1) {
                enumerate<I>(0, n, idx);
                SCCD_CUDA_LAST_ERROR();
                return;
            }

            T* host_arrays[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
            soa_rows_to_host(arrays, host_arrays);

            const T* const SCCD_RESTRICT x = host_arrays[sort_axis];

            I* const tmp_idx = workspace(WorkspaceSlot::SortIndex).get_as<I>(n);
            enumerate<I>(0, n, tmp_idx);
            SCCD_CUDA_LAST_ERROR();

            size_t tmp_storage_bytes = 0;
            SCCD_CHECK_CUDA(cub::DeviceRadixSort::SortPairs(nullptr, tmp_storage_bytes, x, scratch, tmp_idx, idx, n));
            void* const tmp_storage = workspace(WorkspaceSlot::TempStorage).get(tmp_storage_bytes);
            SCCD_CHECK_CUDA(
                cub::DeviceRadixSort::SortPairs(tmp_storage, tmp_storage_bytes, x, scratch, tmp_idx, idx, n));

            SCCD_CHECK_CUDA(cudaMemcpy(host_arrays[sort_axis], scratch, n * sizeof(T), cudaMemcpyDeviceToDevice));

            // NOTE: the permuted rows have to end up in the caller's own
            // buffers, so the copy back out of `scratch` cannot be avoided by
            // swapping pointers here -- `host_arrays` is only a local copy of
            // them. Removing these copies would require the permutation to be
            // done against caller-owned double buffers.
            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((n + block.x - 1) / block.x);
            for (int d = 0; d < 2 * SCCD_DIM; d++) {
                if (d == sort_axis) continue;
                permute_kernel<T, I><<<grid, block>>>(n, idx, host_arrays[d], scratch);
                SCCD_CUDA_LAST_ERROR();
                SCCD_CHECK_CUDA(cudaMemcpy(host_arrays[d], scratch, n * sizeof(T), cudaMemcpyDeviceToDevice));
            }

            SCCD_CUDA_LAST_ERROR();
        }

        template <typename T>
        static inline __device__ void compute_candidate_window_progressive(const T fimin,
                                                                           const T fimax,
                                                                           const T* const SCCD_RESTRICT second_xmax,
                                                                           const T* const SCCD_RESTRICT second_xmin,
                                                                           const ptrdiff_t second_count,
                                                                           ptrdiff_t& begin,
                                                                           ptrdiff_t& end) {
            for (; begin < second_count; ++begin) {
                // Inclusive: the overlap predicate counts touching boxes as
                // overlapping (it rejects only on a strict `amin > bmax`), so the
                // window that feeds it has to keep a box whose xmax equals fimin.
                // With a strict `<` here the two disagreed, and the sweep dropped
                // real pairs -- a false negative, which the conservativeness
                // invariant does not allow. Boxes are sorted by xmin, so this can
                // only bite when xmin == xmax == fimin, i.e. a zero-extent box
                // sitting exactly at another box's lower bound on the sort axis.
                // That is what an axis-aligned face produces, and it cost 20 of
                // 2220 edge-edge pairs on a refined cube.
                if (fimin <= second_xmax[begin]) {
                    break;
                }
            }
            end = begin;
            for (; end < second_count; ++end) {
                if (fimax < second_xmin[end]) {
                    break;
                }
            }
        }

        template <int nxe, typename I>
        static inline __device__ void load_ev(I** const SCCD_RESTRICT elements,
                                              const I elem_idx,
                                              const ptrdiff_t element_stride,
                                              I (&out)[nxe]) {
            for (int v = 0; v < nxe; ++v) {
                out[v] = elements[v][elem_idx * element_stride];
            }
        }

        template <int n1, int n2, typename I>
        static inline __device__ bool shares_vertex(const I (&a)[n1], const I (&b)[n2]) {
            for (int i = 0; i < n1; ++i) {
                for (int j = 0; j < n2; ++j) {
                    if (a[i] == b[j]) {
                        return true;
                    }
                }
            }
            return false;
        }

        template <typename T>
        static __device__ __forceinline__ uint32_t disjoint(const T aminx,
                                                            const T aminy,
                                                            const T aminz,
                                                            const T amaxx,
                                                            const T amaxy,
                                                            const T amaxz,
                                                            const T bminx,
                                                            const T bminy,
                                                            const T bminz,
                                                            const T bmaxx,
                                                            const T bmaxy,
                                                            const T bmaxz) {
            return aminx > bmaxx | aminy > bmaxy | aminz > bmaxz | bminx > amaxx | bminy > amaxy | bminz > amaxz;
        }

        template <int nxe, typename T, typename I>
        __global__ void count_self_overlaps_kernel(const int sort_axis,
                                                   const ptrdiff_t element_count,
                                                   T** const SCCD_RESTRICT aabbs,
                                                   I* const SCCD_RESTRICT idx,
                                                   const ptrdiff_t element_stride,
                                                   I** const SCCD_RESTRICT elements,
                                                   ptrdiff_t* const SCCD_RESTRICT ccdptr) {
            ptrdiff_t fi = blockIdx.x * blockDim.x + threadIdx.x;
            if (fi >= element_count) return;
            if (fi == 0) {
                ccdptr[0] = 0;
            }

            const T* const SCCD_RESTRICT xmin = aabbs[sort_axis];
            const T* const SCCD_RESTRICT xmax = aabbs[3 + sort_axis];

            const T fimin = xmin[fi];
            const T fimax = xmax[fi];
            const I idxi = idx[fi];

            assert(idxi >= 0);
            assert(idxi < element_count);

            I ev[nxe];
            for (int v = 0; v < nxe; v++) {
                ev[v] = elements[v][idxi * element_stride];
            }

            ptrdiff_t begin = fi + 1;
            ptrdiff_t end = begin;
            compute_candidate_window_progressive(fimin, fimax, xmax, xmin, element_count, begin, end);

            if (begin >= end) {
                ccdptr[fi + 1] = 0;
                return;
            }

            ptrdiff_t count = 0;
            const T aminx = aabbs[0][fi];
            const T aminy = aabbs[1][fi];
            const T aminz = aabbs[2][fi];
            const T amaxx = aabbs[3][fi];
            const T amaxy = aabbs[4][fi];
            const T amaxz = aabbs[5][fi];

            for (ptrdiff_t j = begin; j < end; ++j) {
                if (disjoint(aminx,
                             aminy,
                             aminz,
                             amaxx,
                             amaxy,
                             amaxz,
                             aabbs[0][j],
                             aabbs[1][j],
                             aabbs[2][j],
                             aabbs[3][j],
                             aabbs[4][j],
                             aabbs[5][j])) {
                    continue;
                }
                const I jidx = idx[j];
                I sev[nxe];
                load_ev<nxe>(elements, jidx, element_stride, sev);
                const bool share = shares_vertex<nxe, nxe>(ev, sev);
                count += share ? 0 : 1;
            }

            ccdptr[fi + 1] = count;
        }

        template <int nxe, typename T, typename I>
        void count_self_overlaps(const int sort_axis,
                                 const ptrdiff_t element_count,
                                 T** const SCCD_RESTRICT aabbs,
                                 I* const SCCD_RESTRICT idx,
                                 const ptrdiff_t element_stride,
                                 I** const SCCD_RESTRICT elements,
                                 ptrdiff_t* const SCCD_RESTRICT ccdptr) {
            SCCD_CUDA_LAST_ERROR();

            if (element_count <= 0) {
                SCCD_CHECK_CUDA(cudaMemset(ccdptr, 0, sizeof(*ccdptr)));
                return;
            }

            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((element_count + block.x - 1) / block.x);
            count_self_overlaps_kernel<nxe, T, I>
                <<<grid, block>>>(sort_axis, element_count, aabbs, idx, element_stride, elements, ccdptr);
            SCCD_CUDA_LAST_ERROR();

            size_t tmp_storage_bytes = 0;
            SCCD_CHECK_CUDA(
                cub::DeviceScan::InclusiveSum(nullptr, tmp_storage_bytes, ccdptr, ccdptr, element_count + 1));
            void* const tmp_storage = workspace(WorkspaceSlot::TempStorage).get(tmp_storage_bytes);
            SCCD_CHECK_CUDA(
                cub::DeviceScan::InclusiveSum(tmp_storage, tmp_storage_bytes, ccdptr, ccdptr, element_count + 1));

            SCCD_CUDA_LAST_ERROR();
        }

        /**
         * \brief Pairs a collect kernel could not write inside its own slice.
         *
         * Each thread owns [ccdptr[fi], ccdptr[fi+1]) and writes the pairs the
         * counting pass said it would. If the two passes ever disagree, the
         * thread would run past its slice and corrupt whatever follows, which
         * surfaces as an illegal access at the next synchronisation with no
         * indication of where it came from. The kernels below refuse the write
         * and count it here instead, so the host can report the disagreement
         * and name its size.
         *
         * The excess is never dropped quietly. A pair the broad phase fails to
         * emit is a false negative, which Definition 2.1 forbids, so a non-zero
         * count is an error and not a warning.
         */
        __device__ unsigned long long g_collect_overflow;

        static void reset_collect_overflow() {
            const unsigned long long zero = 0;
            SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_collect_overflow, &zero, sizeof(zero)));
        }

        static unsigned long long read_collect_overflow() {
            unsigned long long v = 0;
            SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&v, g_collect_overflow, sizeof(v)));
            return v;
        }

        /**
         * \brief Turn a slice overflow into a named failure.
         *
         * Reading the counter synchronises, which is what makes the error
         * attributable: the alternative is an illegal access surfacing at some
         * later launch with nothing to say about its origin.
         */
        static void report_collect_overflow(const char* where, const ptrdiff_t n) {
            const unsigned long long over = read_collect_overflow();
            if (!over) return;
            fprintf(stderr,
                    "SCCD: %s over %ld elements wanted to emit %llu pair(s) beyond the "
                    "slice the counting pass reserved. The two passes disagree, so the "
                    "candidate set is short by that many pairs -- a false negative, which "
                    "the conservativeness invariant forbids. Refusing to continue.\n",
                    where, (long)n, over);
            abort();
        }


        template <int nxe, typename T, typename I>
        __global__ void collect_self_overlaps_kernel(const int sort_axis,
                                                     const ptrdiff_t element_count,
                                                     T** const SCCD_RESTRICT aabbs,
                                                     I* const SCCD_RESTRICT idx,
                                                     const ptrdiff_t element_stride,
                                                     I** const elements,
                                                     const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                                                     I* SCCD_RESTRICT first_out,
                                                     I* SCCD_RESTRICT second_out) {
            ptrdiff_t fi = blockIdx.x * blockDim.x + threadIdx.x;
            if (fi >= element_count) return;

            const ptrdiff_t expected_count = ccdptr[fi + 1] - ccdptr[fi];
            if (!expected_count) return;

            const T fimin = aabbs[sort_axis][fi];
            const T fimax = aabbs[3 + sort_axis][fi];
            const I idxi = idx[fi];

            I ev[nxe];
            for (int v = 0; v < nxe; v++) {
                ev[v] = elements[v][idxi * element_stride];
            }

            ptrdiff_t begin = fi + 1;
            ptrdiff_t end = begin;
            compute_candidate_window_progressive(
                fimin, fimax, aabbs[3 + sort_axis], aabbs[sort_axis], element_count, begin, end);

            if (begin >= end) {
                return;
            }

            I* SCCD_RESTRICT const first_local_elements = &first_out[ccdptr[fi]];
            I* SCCD_RESTRICT const second_local_elements = &second_out[ccdptr[fi]];

            ptrdiff_t count = 0;
            const T aminx = aabbs[0][fi];
            const T aminy = aabbs[1][fi];
            const T aminz = aabbs[2][fi];
            const T amaxx = aabbs[3][fi];
            const T amaxy = aabbs[4][fi];
            const T amaxz = aabbs[5][fi];

            for (ptrdiff_t j = begin; j < end; ++j) {
                if (disjoint(aminx,
                             aminy,
                             aminz,
                             amaxx,
                             amaxy,
                             amaxz,
                             aabbs[0][j],
                             aabbs[1][j],
                             aabbs[2][j],
                             aabbs[3][j],
                             aabbs[4][j],
                             aabbs[5][j])) {
                    continue;
                }
                const I jidx = idx[j];
                I sev[nxe];
                load_ev<nxe>(elements, jidx, element_stride, sev);
                if (shares_vertex<nxe, nxe>(ev, sev)) {
                    continue;
                }

                if (count < expected_count) {
                    first_local_elements[count] = SCCD_MIN(idxi, jidx);
                    second_local_elements[count] = SCCD_MAX(idxi, jidx);
                } else {
                    atomicAdd(&g_collect_overflow, 1ULL);
                }

                count++;
            }

            assert(expected_count == count);
        }

        template <int nxe, typename T, typename I>
        void collect_self_overlaps(const int sort_axis,
                                   const ptrdiff_t element_count,
                                   T** const SCCD_RESTRICT aabbs,
                                   I* const SCCD_RESTRICT idx,
                                   const ptrdiff_t element_stride,
                                   I** const elements,
                                   const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                                   I* SCCD_RESTRICT first_out,
                                   I* SCCD_RESTRICT second_out) {
            SCCD_CUDA_LAST_ERROR();

            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((element_count + block.x - 1) / block.x);
            reset_collect_overflow();
            collect_self_overlaps_kernel<nxe, T, I>
                <<<grid, block>>>(sort_axis, element_count, aabbs, idx, element_stride, elements, ccdptr, first_out, second_out);
            report_collect_overflow("collect_self_overlaps", element_count);

            SCCD_CUDA_LAST_ERROR();
        }

        template <typename T>
        void cummax(const ptrdiff_t n, const T* const SCCD_RESTRICT in, T* const SCCD_RESTRICT out) {
            if (n <= 0) return;
            SCCD_CUDA_LAST_ERROR();

            size_t tmp_storage_bytes = 0;

            SCCD_CHECK_CUDA(cub::DeviceScan::InclusiveScan(nullptr, tmp_storage_bytes, in, out, device_max_op<T>(), n));
            void* const tmp_storage = workspace(WorkspaceSlot::TempStorage).get(tmp_storage_bytes);
            SCCD_CHECK_CUDA(
                cub::DeviceScan::InclusiveScan(tmp_storage, tmp_storage_bytes, in, out, device_max_op<T>(), n));

            SCCD_CUDA_LAST_ERROR();
        }

        template <int first_nxe, int second_nxe, typename T, typename I>
        static inline __device__ ptrdiff_t count_overlaps_kernel_aux(const ptrdiff_t fi,
                                                                     ptrdiff_t begin,
                                                                     const int sort_axis,
                                                                     const ptrdiff_t first_count,
                                                                     T** const SCCD_RESTRICT first_aabbs,
                                                                     I* const SCCD_RESTRICT first_idx,
                                                                     const ptrdiff_t first_element_stride,
                                                                     I** const SCCD_RESTRICT first_elements,
                                                                     const ptrdiff_t second_count,
                                                                     T** const SCCD_RESTRICT second_aabbs,
                                                                     I* const SCCD_RESTRICT second_idx,
                                                                     const ptrdiff_t second_element_stride,
                                                                     I** const SCCD_RESTRICT second_elements)

        {
            const T* const SCCD_RESTRICT first_xmin = first_aabbs[sort_axis];
            const T* const SCCD_RESTRICT first_xmax = first_aabbs[3 + sort_axis];
            const T* const SCCD_RESTRICT second_xmin = second_aabbs[sort_axis];
            const T* const SCCD_RESTRICT second_xmax = second_aabbs[3 + sort_axis];

            const T fimin = first_aabbs[sort_axis][fi];
            const T fimax = first_aabbs[3 + sort_axis][fi];
            const I first_idxi = first_idx[fi];

            assert(first_idxi >= 0);
            assert(first_idxi < first_count);

            I ev[first_nxe];
            for (int v = 0; v < first_nxe; v++) {
                ev[v] = first_elements[v][first_idxi * first_element_stride];
            }

            ptrdiff_t end = begin;
            compute_candidate_window_progressive(fimin, fimax, second_xmax, second_xmin, second_count, begin, end);

            if (begin >= end) {
                return 0;
            }

            ptrdiff_t count = 0;
            const T aminx = first_aabbs[0][fi];
            const T aminy = first_aabbs[1][fi];
            const T aminz = first_aabbs[2][fi];
            const T amaxx = first_aabbs[3][fi];
            const T amaxy = first_aabbs[4][fi];
            const T amaxz = first_aabbs[5][fi];
            for (ptrdiff_t j = begin; j < end; ++j) {
                if (disjoint(aminx,
                             aminy,
                             aminz,
                             amaxx,
                             amaxy,
                             amaxz,
                             second_aabbs[0][j],
                             second_aabbs[1][j],
                             second_aabbs[2][j],
                             second_aabbs[3][j],
                             second_aabbs[4][j],
                             second_aabbs[5][j])) {
                    continue;
                }
                bool share = false;
                const I jidx = second_idx[j];
                assert(jidx >= 0);
                assert(jidx < second_count);
                if constexpr (second_nxe > 1) {
                    I sev[second_nxe];
                    for (int v = 0; v < second_nxe; ++v) {
                        sev[v] = second_elements[v][jidx * second_element_stride];
                    }
                    share = shares_vertex<first_nxe, second_nxe>(ev, sev);
                } else {
                    for (int a = 0; a < first_nxe; ++a) {
                        if (ev[a] == jidx) {
                            share = true;
                            break;
                        }
                    }
                }
                count += share ? 0 : 1;
            }

            return count;
        }

        template <int first_nxe, int second_nxe, typename T, typename I>
        __global__ void count_overlaps_kernel(const int sort_axis,
                                              const ptrdiff_t first_count,
                                              T** const SCCD_RESTRICT first_aabbs,
                                              I* const SCCD_RESTRICT first_idx,
                                              const ptrdiff_t first_element_stride,
                                              I** const SCCD_RESTRICT first_elements,
                                              const ptrdiff_t second_count,
                                              T** const SCCD_RESTRICT second_aabbs,
                                              I* const SCCD_RESTRICT second_idx,
                                              const ptrdiff_t second_element_stride,
                                              I** const SCCD_RESTRICT second_elements,
                                              const T* const SCCD_RESTRICT second_xmax_running,
                                              ptrdiff_t* const SCCD_RESTRICT ccdptr) {
            ptrdiff_t fi = blockIdx.x * blockDim.x + threadIdx.x;
            if (fi >= first_count) return;
            if (fi == 0) {
                ccdptr[0] = 0;
            }

            const T fimin = first_aabbs[sort_axis][fi];
            ptrdiff_t begin = lower_bound(second_xmax_running, second_xmax_running + second_count, fimin) - second_xmax_running;
            ccdptr[fi + 1] = count_overlaps_kernel_aux<first_nxe, second_nxe, T, I>(fi,
                                                                                    begin,
                                                                                    sort_axis,
                                                                                    first_count,
                                                                                    first_aabbs,
                                                                                    first_idx,
                                                                                    first_element_stride,
                                                                                    first_elements,
                                                                                    second_count,
                                                                                    second_aabbs,
                                                                                    second_idx,
                                                                                    second_element_stride,
                                                                                    second_elements);
        }

        template <int first_nxe, int second_nxe, typename T, typename I>
        void count_overlaps(const int sort_axis,
                            const ptrdiff_t first_count,
                            T** const SCCD_RESTRICT first_aabbs,
                            I* const SCCD_RESTRICT first_idx,
                            const ptrdiff_t first_element_stride,
                            I** const SCCD_RESTRICT first_elements,
                            const ptrdiff_t second_count,
                            T** const SCCD_RESTRICT second_aabbs,
                            I* const SCCD_RESTRICT second_idx,
                            const ptrdiff_t second_element_stride,
                            I** const SCCD_RESTRICT second_elements,
                            ptrdiff_t* const SCCD_RESTRICT ccdptr,
                            const T* const SCCD_RESTRICT second_xmax_running) {
            SCCD_CUDA_LAST_ERROR();

            if (first_count <= 0) {
                SCCD_CHECK_CUDA(cudaMemset(ccdptr, 0, sizeof(*ccdptr)));
                return;
            }

            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((first_count + block.x - 1) / block.x);
            count_overlaps_kernel<first_nxe, second_nxe, T, I><<<grid, block>>>(sort_axis,
                                                                                first_count,
                                                                                first_aabbs,
                                                                                first_idx,
                                                                                first_element_stride,
                                                                                first_elements,
                                                                                second_count,
                                                                                second_aabbs,
                                                                                second_idx,
                                                                                second_element_stride,
                                                                                second_elements,
                                                                                second_xmax_running,
                                                                                ccdptr);

            SCCD_CUDA_LAST_ERROR();

            size_t tmp_storage_bytes = 0;
            SCCD_CHECK_CUDA(cub::DeviceScan::InclusiveSum(nullptr, tmp_storage_bytes, ccdptr, ccdptr, first_count + 1));
            void* const tmp_storage = workspace(WorkspaceSlot::TempStorage).get(tmp_storage_bytes);
            SCCD_CHECK_CUDA(
                cub::DeviceScan::InclusiveSum(tmp_storage, tmp_storage_bytes, ccdptr, ccdptr, first_count + 1));

            SCCD_CUDA_LAST_ERROR();
        }

        template <int first_nxe, int second_nxe, typename T, typename I>
        static inline __device__ void collect_overlaps_kernel_aux(const ptrdiff_t fi,
                                                                  ptrdiff_t begin,
                                                                  const int sort_axis,
                                                                  const ptrdiff_t first_count,
                                                                  T** const SCCD_RESTRICT first_aabbs,
                                                                  I* const SCCD_RESTRICT first_idx,
                                                                  const ptrdiff_t first_element_stride,
                                                                  I** SCCD_RESTRICT const first_elements,
                                                                  const ptrdiff_t second_count,
                                                                  T** const SCCD_RESTRICT second_aabbs,
                                                                  I* const SCCD_RESTRICT second_idx,
                                                                  const ptrdiff_t second_element_stride,
                                                                  I** SCCD_RESTRICT const second_elements,
                                                                  const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                                                                  I* SCCD_RESTRICT first_out,
                                                                  I* SCCD_RESTRICT second_out) {
            const T* const SCCD_RESTRICT first_xmin = first_aabbs[sort_axis];
            const T* const SCCD_RESTRICT first_xmax = first_aabbs[3 + sort_axis];
            const T* const SCCD_RESTRICT second_xmin = second_aabbs[sort_axis];
            const T* const SCCD_RESTRICT second_xmax = second_aabbs[3 + sort_axis];

            // Needed in every build, not only a debug one: it is the bound the
            // writes below are checked against. Keeping it behind NDEBUG left
            // the release build with no bound at all, which is the shape the
            // illegal accesses took.
            const ptrdiff_t expected_count = ccdptr[fi + 1] - ccdptr[fi];

            const T fimin = first_aabbs[sort_axis][fi];
            const T fimax = first_aabbs[3 + sort_axis][fi];
            const I first_idxi = first_idx[fi];

            assert(first_idxi >= 0);
            assert(first_idxi < first_count);

            I ev[first_nxe];
            for (int v = 0; v < first_nxe; v++) {
                ev[v] = first_elements[v][first_idxi * first_element_stride];
            }

            ptrdiff_t end = begin;
            compute_candidate_window_progressive(fimin, fimax, second_xmax, second_xmin, second_count, begin, end);

            if (begin >= end) {
                return;
            }

            I* SCCD_RESTRICT const first_local_elements = &first_out[ccdptr[fi]];
            I* SCCD_RESTRICT const second_local_elements = &second_out[ccdptr[fi]];

            ptrdiff_t count = 0;
            const T aminx = first_aabbs[0][fi];
            const T aminy = first_aabbs[1][fi];
            const T aminz = first_aabbs[2][fi];
            const T amaxx = first_aabbs[3][fi];
            const T amaxy = first_aabbs[4][fi];
            const T amaxz = first_aabbs[5][fi];
            for (ptrdiff_t j = begin; j < end; ++j) {
                if (disjoint(aminx,
                             aminy,
                             aminz,
                             amaxx,
                             amaxy,
                             amaxz,
                             second_aabbs[0][j],
                             second_aabbs[1][j],
                             second_aabbs[2][j],
                             second_aabbs[3][j],
                             second_aabbs[4][j],
                             second_aabbs[5][j])) {
                    continue;
                }
                bool share = false;
                const I jidx = second_idx[j];

                assert(jidx >= 0);
                assert(jidx < second_count);

                if constexpr (second_nxe > 1) {
                    I sev[second_nxe];
                    for (int v = 0; v < second_nxe; ++v) {
                        sev[v] = second_elements[v][jidx * second_element_stride];
                    }
                    share = shares_vertex<first_nxe, second_nxe>(ev, sev);
                } else {
                    for (int a = 0; a < first_nxe; ++a) {
                        if (ev[a] == jidx) {
                            share = true;
                            break;
                        }
                    }
                }

                if (share) continue;
                if (count < expected_count) {
                    first_local_elements[count] = first_idxi;
                    second_local_elements[count] = jidx;
                } else {
                    atomicAdd(&g_collect_overflow, 1ULL);
                }
                count += 1;
            }

            assert(expected_count == count);
        }

        template <int first_nxe, int second_nxe, typename T, typename I>
        __global__ void collect_overlaps_kernel(const int sort_axis,
                                                const ptrdiff_t first_count,
                                                T** const SCCD_RESTRICT first_aabbs,
                                                I* const SCCD_RESTRICT first_idx,
                                                const ptrdiff_t first_element_stride,
                                                I** SCCD_RESTRICT const first_elements,
                                                const ptrdiff_t second_count,
                                                T** const SCCD_RESTRICT second_aabbs,
                                                I* const SCCD_RESTRICT second_idx,
                                                const ptrdiff_t second_element_stride,
                                                I** SCCD_RESTRICT const second_elements,
                                                const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                                                const T* const SCCD_RESTRICT second_xmax_running,
                                                I* SCCD_RESTRICT first_out,
                                                I* SCCD_RESTRICT second_out) {
            ptrdiff_t fi = blockIdx.x * blockDim.x + threadIdx.x;
            if (fi >= first_count) return;
            const ptrdiff_t expected_count = ccdptr[fi + 1] - ccdptr[fi];
            if (!expected_count) return;

            const T fimin = first_aabbs[sort_axis][fi];

            ptrdiff_t begin = lower_bound(second_xmax_running, second_xmax_running + second_count, fimin) - second_xmax_running;

            collect_overlaps_kernel_aux<first_nxe, second_nxe, T, I>(fi,
                                                                     begin,
                                                                     sort_axis,
                                                                     first_count,
                                                                     first_aabbs,
                                                                     first_idx,
                                                                     first_element_stride,
                                                                     first_elements,
                                                                     second_count,
                                                                     second_aabbs,
                                                                     second_idx,
                                                                     second_element_stride,
                                                                     second_elements,
                                                                     ccdptr,
                                                                     first_out,
                                                                     second_out);
        }

        template <int first_nxe, int second_nxe, typename T, typename I>
        void collect_overlaps(const int sort_axis,
                              const ptrdiff_t first_count,
                              T** const SCCD_RESTRICT first_aabbs,
                              I* const SCCD_RESTRICT first_idx,
                              const ptrdiff_t first_element_stride,
                              I** SCCD_RESTRICT const first_elements,
                              const ptrdiff_t second_count,
                              T** const SCCD_RESTRICT second_aabbs,
                              I* const SCCD_RESTRICT second_idx,
                              const ptrdiff_t second_element_stride,
                              I** SCCD_RESTRICT const second_elements,
                              const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                              const T* const SCCD_RESTRICT second_xmax_running,
                              I* SCCD_RESTRICT first_out,
                              I* SCCD_RESTRICT second_out) {
            SCCD_CUDA_LAST_ERROR();

            dim3 block(SCCD_BP_N_WARPS_PER_BLOCK * SCCD_WARP_SIZE);
            dim3 grid((first_count + block.x - 1) / block.x);
            reset_collect_overflow();
            collect_overlaps_kernel<first_nxe, second_nxe, T, I><<<grid, block>>>(sort_axis,
                                                                                  first_count,
                                                                                  first_aabbs,
                                                                                  first_idx,
                                                                                  first_element_stride,
                                                                                  first_elements,
                                                                                  second_count,
                                                                                  second_aabbs,
                                                                                  second_idx,
                                                                                  second_element_stride,
                                                                                  second_elements,
                                                                                  ccdptr,
                                                                                  second_xmax_running,
                                                                                  first_out,
                                                                                  second_out);
            report_collect_overflow("collect_overlaps", first_count);

            SCCD_CUDA_LAST_ERROR();
        }

        void release_dfs_stacks();  // sccd_narrowphase.cu
        void release_vq_box_queue();  // sccd_narrowphase_vq.cu
        void release_ff_box_queue();  // sccd_narrowphase_ff.cu

#if defined(__HIP_PLATFORM_SPIRV__)
        void dfs_stack_bytes(size_t (&bytes)[2]);  // sccd_narrowphase.cu

        // Under chipStar every device free synchronises the device, and with the per-thread
        // default stream in use that reads the calling thread's default queue, a thread_local of
        // chipStar's (hipFree, hipDeviceSynchronizeInternal in its CHIPBindings.cc). Once that
        // thread_local is destroyed, as a thread ends or the exiting thread runs its thread_local
        // destructors, a free on that thread faults. Exit handlers and static destructors run
        // after the exiting thread's thread_local destructors, so they free on a new thread,
        // whose runtime state is whole; chipStar's own teardown (a library destructor) runs after
        // them.

        // dlclose of libsccd is not supported under chipStar: the exit handler and the
        // thread_local guards below are functions of the library, called as the program ends.

        // How this thread may free: kWhole, directly; kGone, its runtime state is gone (its
        // ThreadExitGuard has run). Trivially destructible, so it is readable while the thread's
        // thread_locals are destroyed.
        enum ThreadRuntime : unsigned char { kWhole = 0, kGone };
        static thread_local ThreadRuntime thread_runtime = kWhole;

        // Set by the exit handler: from then on a thread that is not the release thread frees on
        // a new thread, as it may be the exiting one.
        static std::atomic<bool> exit_started{false};

        // Set once the main thread's thread_locals are destroyed (MainThreadTls, or its
        // ThreadExitGuard), whether or not that thread ever allocated.
        static std::atomic<bool> main_thread_tls_gone{false};

        static pid_t this_thread_id() { return (pid_t)syscall(SYS_gettid); }
        static bool on_main_thread() { return this_thread_id() == getpid(); }

        // The new thread a free runs on (run_where_runtime_is_whole) while it runs, else 0. Known
        // by its id rather than by a thread_local of its own, so nothing of the thread's own
        // storage decides it. One at a time (release_thread_mutex).
        static std::atomic<pid_t> release_thread{0};
        static std::mutex release_thread_mutex;

        static bool free_here() {
            const pid_t self = this_thread_id();
            if (release_thread.load() == self) return true;
            if (thread_runtime == kGone || exit_started.load()) return false;
            return !(main_thread_tls_gone.load() && self == getpid());
        }

        // Runs fn here, or on a new thread when this thread may not free (free_here). If no
        // thread can be started, fn runs here after all, where a free may fault, and says so.
        template <typename F>
        static void run_where_runtime_is_whole(F&& fn, const char* what) noexcept {
            if (free_here()) {
                fn();
                return;
            }
            std::unique_lock<std::mutex> lock(release_thread_mutex, std::defer_lock);
            std::thread runner;
            try {
                lock.lock();
                runner = std::thread([&fn] {
                    release_thread.store(this_thread_id());
                    fn();
                    release_thread.store(0);
                });
            } catch (...) {
                fprintf(stderr,
                        "sccd: no thread could be started to %s where chipStar's runtime state is whole; "
                        "it runs on this thread, where it may fault\n",
                        what);
                fn();
                return;
            }
            runner.join();
        }

        // Marks the main thread's thread_locals gone (main_thread_tls_gone) as main returns or
        // std::exit runs on it, whether or not that thread allocated: armed as the library is
        // loaded, on the main thread, with no runtime call (a static's initialisation). Being
        // constructed before chipStar's thread_locals on that thread, it is destroyed after them,
        // and before every exit handler and static destructor. Loaded on another thread (dlopen
        // on a worker), only the main thread's ThreadExitGuard, armed by its first allocation,
        // sets the flag.
        struct MainThreadTls {
            ~MainThreadTls() { main_thread_tls_gone.store(true); }
        };
        [[maybe_unused]] static const bool main_thread_tls_armed = [] {
            if (!on_main_thread()) return false;
            thread_local MainThreadTls tls;
            (void)tls;
            return true;
        }();

        cudaError_t free_device(void* ptr) {
            if (!ptr) return cudaSuccess;
            cudaError_t err = cudaSuccess;
            run_where_runtime_is_whole([&] { err = cudaFree(ptr); }, "free device memory");
            return err;
        }

        cudaError_t free_pinned_host(void* ptr) {
            if (!ptr) return cudaSuccess;
            cudaError_t err = cudaSuccess;
            run_where_runtime_is_whole([&] { err = cudaFreeHost(ptr); }, "free pinned host memory");
            return err;
        }
#endif

        static void release_cached_memory_here() {
            for (int s = 0; s < static_cast<int>(WorkspaceSlot::Count); ++s) workspace(static_cast<WorkspaceSlot>(s)).release();
            release_dfs_stacks();
            release_vq_box_queue();
            release_ff_box_queue();
            detail::device_output_pool().release();
        }

        void release_cached_memory() {
#if defined(__HIP_PLATFORM_SPIRV__)
            run_where_runtime_is_whole(&release_cached_memory_here, "free SCCD's cached device memory");
#else
            release_cached_memory_here();
#endif
        }

        // The exit-time release (cached_memory_allocated): what release_cached_memory() frees, and
        // the memory of the pool blocks that output buffers still hold, which a buffer destroyed
        // later, after the runtime's own teardown, could not free.
        static void release_cached_memory_at_exit() {
            release_cached_memory_here();
            detail::device_output_pool().release_at_exit();
        }

#if defined(__HIP_PLATFORM_SPIRV__)

        // Armed on each thread by its first allocation (cached_memory_allocated). Its constructor
        // first uses the thread's per-thread default queue, which creates chipStar's thread_local
        // if this thread has not yet, so that the guard, constructed after it, is destroyed before
        // it: thread_local destructors run in reverse order of construction. On the main thread
        // its destructor is the exit-time release, which runs at the end of main or in std::exit
        // before every exit handler and static destructor, with the runtime whole; on another
        // thread it only marks the thread's runtime state gone (thread_runtime), as that thread
        // may end mid-run.
        struct ThreadExitGuard {
            ThreadExitGuard() { (void)hipStreamSynchronize(hipStreamPerThread); }
            ~ThreadExitGuard() {
                if (on_main_thread()) {
                    release_cached_memory_at_exit();
                    main_thread_tls_gone.store(true);
                }
                thread_runtime = kGone;
            }
        };

        // Device memory SCCD's caches still hold, read without a runtime call.
        static size_t cached_bytes(size_t (&held)[4]) {
            held[0] = 0;
            for (int s = 0; s < static_cast<int>(WorkspaceSlot::Count); ++s) {
                held[0] += workspace(static_cast<WorkspaceSlot>(s)).capacity();
            }
            size_t stacks[2] = {0, 0};
            dfs_stack_bytes(stacks);
            held[1] = stacks[0];
            held[2] = stacks[1];
            held[3] = detail::device_output_pool().held_bytes();
            return held[0] + held[1] + held[2] + held[3];
        }
#endif

        // Whether the exit handler is registered and has not started yet.
        static std::atomic<bool> exit_release_registered{false};

        // The exit handler: the exit-time release. Under chipStar it runs on a new thread, when
        // memory is still held: the main thread never armed its guard (only other threads called
        // SCCD), std::exit was called from another thread, or SCCD allocated after the guard's
        // release.
        static void release_cached_memory_at_exit_handler() {
            // An allocation after this point (by a later exit handler or destructor) registers it again.
            exit_release_registered.store(false);
#if defined(__HIP_PLATFORM_SPIRV__)
            exit_started.store(true);
            size_t held[4];
            if (!cached_bytes(held)) return;
            run_where_runtime_is_whole(&release_cached_memory_at_exit, "free SCCD's cached device memory at exit");
#else
            release_cached_memory_at_exit();
#endif
        }

        void cached_memory_allocated() {
#if defined(__HIP_PLATFORM_SPIRV__)
#if defined(SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN)
            // smesh::Context's teardown releases too, when the context goes (sccd_broadphase.cuh).
            static const bool released_at_teardown = (smesh::at_context_teardown(&release_cached_memory), true);
            (void)released_at_teardown;
#endif
            // Not on a thread whose runtime state is gone, nor on the release thread.
            if (thread_runtime == kWhole) {
                thread_local ThreadExitGuard guard;
                (void)guard;
            }
#endif
            if (exit_release_registered.load(std::memory_order_acquire) || exit_release_registered.exchange(true)) {
                return;
            }
            if (std::atexit(&release_cached_memory_at_exit_handler) != 0) {
                fprintf(stderr, "sccd: std::atexit failed: SCCD's cached device memory would not be freed at exit\n");
                fflush(nullptr);
                std::abort();
            }
        }

    }  // namespace device

    namespace detail {
        DeviceOutputPool device_output_pool_;

        void device_output_pool_allocated() { device::cached_memory_allocated(); }
    }  // namespace detail
}  // namespace sccd

#define SCCD_BP_INSTANTIATE_CHOOSE_AXIS(T)             \
    template int sccd::device::choose_axis<T>( \
        const ptrdiff_t n, const T* const SCCD_RESTRICT* const SCCD_RESTRICT aabbs)

#define SCCD_BP_INSTANTIATE_ENUMERATE(T) \
    template void sccd::device::enumerate<T>(const ptrdiff_t begin, const ptrdiff_t end, T* const SCCD_RESTRICT idx)

#define SCCD_BP_INSTANTIATE_SORT_ALONG_AXIS(T, I)                                             \
    template void sccd::device::sort_along_axis<T, I>(                                \
                                                      const ptrdiff_t n,              \
                                                      const int sort_axis,            \
                                                      T** const SCCD_RESTRICT arrays, \
                                                      I* const SCCD_RESTRICT idx,     \
                                                      T* const SCCD_RESTRICT scratch)

#define SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(NXE, T, I)                                               \
    template void sccd::device::count_self_overlaps<NXE, T, I>(const int sort_axis,              \
                                                               const ptrdiff_t element_count,    \
                                                               T** const SCCD_RESTRICT aabbs,    \
                                                               I* const SCCD_RESTRICT idx,       \
                                                               const ptrdiff_t element_stride,           \
                                                               I** const SCCD_RESTRICT elements, \
                                                               ptrdiff_t* const SCCD_RESTRICT ccdptr)

#define SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(NXE, T, I)                                                          \
    template void sccd::device::collect_self_overlaps<NXE, T, I>(const int sort_axis,                         \
                                                                 const ptrdiff_t element_count,               \
                                                                 T** const SCCD_RESTRICT aabbs,               \
                                                                 I* const SCCD_RESTRICT idx,                  \
                                                                 const ptrdiff_t element_stride,                      \
                                                                 I** const SCCD_RESTRICT elements,            \
                                                                 const ptrdiff_t* const SCCD_RESTRICT ccdptr, \
                                                                 I* SCCD_RESTRICT first_out,                   \
                                                                 I* SCCD_RESTRICT second_out)

#define SCCD_BP_INSTANTIATE_CUMMAX(T)              \
    template void sccd::device::cummax<T>( \
        const ptrdiff_t n, const T* const SCCD_RESTRICT in, T* const SCCD_RESTRICT out)

#define SCCD_BP_INSTANTIATE_SOA_DEVICE_ROW(T) \
    template T* sccd::device::soa_device_row<T>(T * * const SCCD_RESTRICT arrays, const int row)

#define SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(FIRST_NXE, SECOND_NXE, T, I)                                                      \
    template void sccd::device::count_overlaps<FIRST_NXE, SECOND_NXE, T, I>(const int sort_axis,                     \
                                                                            const ptrdiff_t first_count,             \
                                                                            T** const SCCD_RESTRICT first_aabbs,     \
                                                                            I* const SCCD_RESTRICT first_idx,        \
                                                                            const ptrdiff_t first_element_stride,            \
                                                                            I** const SCCD_RESTRICT first_elements,  \
                                                                            const ptrdiff_t second_count,            \
                                                                            T** const SCCD_RESTRICT second_aabbs,    \
                                                                            I* const SCCD_RESTRICT second_idx,       \
                                                                            const ptrdiff_t second_element_stride,           \
                                                                            I** const SCCD_RESTRICT second_elements, \
                                                                            ptrdiff_t* const SCCD_RESTRICT ccdptr,   \
                                                                            const T* const SCCD_RESTRICT second_xmax_running)

#define SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(FIRST_NXE, SECOND_NXE, T, I)              \
    template void sccd::device::collect_overlaps<FIRST_NXE, SECOND_NXE, T, I>( \
        const int sort_axis,                                                   \
        const ptrdiff_t first_count,                                           \
        T** const SCCD_RESTRICT first_aabbs,                                   \
        I* const SCCD_RESTRICT first_idx,                                      \
        const ptrdiff_t first_element_stride,                                          \
        I** const SCCD_RESTRICT first_elements,                                \
        const ptrdiff_t second_count,                                          \
        T** const SCCD_RESTRICT second_aabbs,                                  \
        I* const SCCD_RESTRICT second_idx,                                     \
        const ptrdiff_t second_element_stride,                                         \
        I** const SCCD_RESTRICT second_elements,                               \
        const ptrdiff_t* const SCCD_RESTRICT ccdptr,                           \
        const T* const SCCD_RESTRICT second_xmax_running,                                   \
        I* SCCD_RESTRICT first_out,                                             \
        I* SCCD_RESTRICT second_out)



SCCD_BP_INSTANTIATE_CHOOSE_AXIS(float);
SCCD_BP_INSTANTIATE_CHOOSE_AXIS(double);
SCCD_BP_INSTANTIATE_ENUMERATE(int32_t);
SCCD_BP_INSTANTIATE_ENUMERATE(int64_t);
SCCD_BP_INSTANTIATE_SORT_ALONG_AXIS(float, int32_t);
SCCD_BP_INSTANTIATE_SORT_ALONG_AXIS(float, int64_t);
SCCD_BP_INSTANTIATE_SORT_ALONG_AXIS(double, int32_t);
SCCD_BP_INSTANTIATE_SORT_ALONG_AXIS(double, int64_t);

SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(2, float, int32_t);
SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(2, float, int64_t);
SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(2, double, int32_t);
SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(2, double, int64_t);
// Faces against faces, for the face-face query on quad skins.
SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(4, float, int32_t);
SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS(4, double, int32_t);

SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(2, float, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(2, float, int64_t);
SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(2, double, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(2, double, int64_t);
SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(4, float, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS(4, double, int32_t);

SCCD_BP_INSTANTIATE_CUMMAX(float);
SCCD_BP_INSTANTIATE_CUMMAX(double);

SCCD_BP_INSTANTIATE_SOA_DEVICE_ROW(float);
SCCD_BP_INSTANTIATE_SOA_DEVICE_ROW(double);

SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(3, 1, float, int32_t);
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(3, 1, float, int64_t);
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(3, 1, double, int32_t);
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(3, 1, double, int64_t);

SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(3, 1, float, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(3, 1, float, int64_t);
SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(3, 1, double, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(3, 1, double, int64_t);

// Quads. broad_phase_fv_step_device_ dispatches QUADSHELL4 to <4, 1>, so
// without these the CUDA build does not link at all once a quad mesh is
// reachable -- which it always is, the dispatch being on a runtime element type.
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(4, 1, float, int32_t);
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(4, 1, float, int64_t);
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(4, 1, double, int32_t);
SCCD_BP_INSTANTIATE_COUNT_OVERLAPS(4, 1, double, int64_t);

SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(4, 1, float, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(4, 1, float, int64_t);
SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(4, 1, double, int32_t);
SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS(4, 1, double, int64_t);

#undef SCCD_BP_INSTANTIATE_CHOOSE_AXIS
#undef SCCD_BP_INSTANTIATE_ENUMERATE
#undef SCCD_BP_INSTANTIATE_SORT_ALONG_AXIS
#undef SCCD_BP_INSTANTIATE_COUNT_SELF_OVERLAPS
#undef SCCD_BP_INSTANTIATE_COLLECT_SELF_OVERLAPS
#undef SCCD_BP_INSTANTIATE_CUMMAX
#undef SCCD_BP_INSTANTIATE_SOA_DEVICE_ROW
#undef SCCD_BP_INSTANTIATE_COUNT_OVERLAPS
#undef SCCD_BP_INSTANTIATE_COLLECT_OVERLAPS

// Clean-up kernel macros
#undef SCCD_BP_N_WARPS_PER_BLOCK
