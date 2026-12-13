#include "sccd_narrowphase_ff.cuh"

#include "sccd_cuda_base.cuh"
#include "sccd_device_free.cuh"
#include "sccd_rootfinder_ff.hpp"

#include <cfloat>
#include <cstdint>
#include <cstdio>

namespace sccd {
    namespace device {

        namespace {

            using ff::TC;

            static inline __device__ double atomic_min_double(double* addr, const double value) {
                unsigned long long int* as_ull = (unsigned long long int*)addr;
                unsigned long long int old = *as_ull;
                unsigned long long int assumed;
                do {
                    const double current = __longlong_as_double(old);
                    if (current <= value) return current;
                    assumed = old;
                    old = atomicCAS(as_ull, assumed, __double_as_longlong(value));
                } while (assumed != old);
                return __longlong_as_double(old);
            }

            template <typename T, typename I>
            static inline __device__ void load(const T* const* x0, const T* const* x1, const I* const* q,
                                               const size_t stride, const I fa, const I fb, ff::Query& out) {
#pragma unroll
                for (int k = 0; k < 4; ++k) {
                    const I na = q[k][fa * stride];
                    const I nb = q[k][fb * stride];
#pragma unroll
                    for (int d = 0; d < 3; ++d) {
                        out.a[0][k][d] = (TC)x0[d][na];
                        out.a[1][k][d] = (TC)x1[d][na];
                        out.b[0][k][d] = (TC)x0[d][nb];
                        out.b[1][k][d] = (TC)x1[d][nb];
                    }
                }
            }

            struct Rows3 {
                const void* r[3];
            };
            struct Rows4 {
                const void* r[4];
            };

            template <typename T, typename I>
            __global__ void narrow_phase_ff_kernel(const size_t n,
                                                   const I* const SCCD_RESTRICT a,
                                                   const I* const SCCD_RESTRICT b,
                                                   const Rows3 p0,
                                                   const Rows3 p1,
                                                   const size_t stride,
                                                   const Rows4 quads,
                                                   const TC max_toi,
                                                   double* const SCCD_RESTRICT shared_toi,
                                                   T* const SCCD_RESTRICT toi,
                                                   uint8_t* const SCCD_RESTRICT contact,
                                                   const int max_depth,
                                                   const TC tol,
                                                   const TC ms,
                                                   const ToiOutput toi_output) {
                const size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
                if (i >= n) return;

                ff::Query q;
                load<T, I>((const T* const*)p0.r, (const T* const*)p1.r, (const I* const*)quads.r, stride, a[i], b[i], q);

                TC t_max = (toi_output == ToiOutput::Earliest) ? *shared_toi : max_toi;
                if (t_max > max_toi) t_max = max_toi;
                ff::prepare(q, tol, ms, fmin(t_max, TC(1)));

                ff::Domain queue[ff::kQueueCap];
                TC t = t_max;
                ff::Domain box;
                const bool found = ff::find_root(q, max_depth, t_max, queue, t, box);

                if (toi_output == ToiOutput::Earliest) {
                    if (found) atomic_min_double(shared_toi, (double)t);
                } else {
                    // Narrow toward negative infinity: an earlier time is safe.
                    const TC tt = found ? t : max_toi;
                    toi[i] = sizeof(T) == sizeof(float) ? (T)__double2float_rd(tt) : (T)tt;
                    if (contact) contact[i] = found ? ff::contact_class(q, box) : ff::kNoContact;
                }
            }

            template <typename T, typename I>
            __global__ void narrow_phase_ff_static_kernel(const size_t n,
                                                          const I* const SCCD_RESTRICT a,
                                                          const I* const SCCD_RESTRICT b,
                                                          const Rows3 x,
                                                          const size_t stride,
                                                          const Rows4 quads,
                                                          uint8_t* const SCCD_RESTRICT result,
                                                          const int max_depth,
                                                          const TC tol,
                                                          unsigned long long* const SCCD_RESTRICT counts) {
                const size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
                if (i >= n) return;
                ff::Query q;
                load<T, I>((const T* const*)x.r, (const T* const*)x.r, (const I* const*)quads.r, stride, a[i], b[i], q);
                ff::prepare(q, tol, TC(0), TC(0));
                ff::Domain queue[ff::kQueueCap];
                ff::Domain box;
                const ff::Intersection r = ff::find_intersection(q, max_depth, queue, box);
                if (result) result[i] = (uint8_t)r;
                if (r == ff::kIntersects) atomicAdd(&counts[0], 1ull);
                if (r == ff::kUndecided) atomicAdd(&counts[1], 1ull);
            }

            template <typename I>
            __global__ void typed_contacts_kernel(const size_t n,
                                                  I* const SCCD_RESTRICT a,
                                                  I* const SCCD_RESTRICT b,
                                                  const uint8_t* const SCCD_RESTRICT contact,
                                                  const Rows4 quads,
                                                  const Rows4 face_edges,
                                                  int8_t* const SCCD_RESTRICT kind) {
                const size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
                if (i >= n) return;
                I first = a[i], second = b[i];
                kind[i] = (int8_t)ff::typed_contact<I>(contact[i], a[i], b[i], (const I* const*)quads.r,
                                                       (const I* const*)face_edges.r, first, second);
                a[i] = first;
                b[i] = second;
            }

            __global__ void write_shared_toi_f(const double* const s, float* const out) { *out = __double2float_rd(*s); }
            __global__ void write_shared_toi_d(const double* const s, double* const out) { *out = *s; }

            template <typename T>
            Rows3 rows3(T** const dev) {
                T* h[3];
                SCCD_CHECK_CUDA(cudaMemcpy(h, dev, sizeof(T*) * 3, cudaMemcpyDeviceToHost));
                return Rows3{{h[0], h[1], h[2]}};
            }

            template <typename I>
            Rows4 rows4(I** const dev) {
                I* h[4];
                SCCD_CHECK_CUDA(cudaMemcpy(h, dev, sizeof(I*) * 4, cudaMemcpyDeviceToHost));
                return Rows4{{h[0], h[1], h[2], h[3]}};
            }

            constexpr int kBlock = 128;

        }  // namespace

        template <typename T, typename I>
        int narrow_phase_ff(const size_t noverlaps,
                            const I* const SCCD_RESTRICT aoverlap,
                            const I* const SCCD_RESTRICT boverlap,
                            T** const SCCD_RESTRICT v0,
                            T** const SCCD_RESTRICT v1,
                            const size_t element_stride,
                            I** const SCCD_RESTRICT quads,
                            const T max_toi,
                            T* const SCCD_RESTRICT toi,
                            uint8_t* const SCCD_RESTRICT contact,
                            const int max_depth,
                            const T tol,
                            const T ms,
                            const ToiOutput toi_output) {
            if (noverlaps == 0) {
                if (toi != nullptr && toi_output == ToiOutput::Earliest) {
                    SCCD_CHECK_CUDA(cudaMemcpy(toi, &max_toi, sizeof(T), cudaMemcpyHostToDevice));
                }
                return 0;
            }
            double* d_shared = nullptr;
            SCCD_CHECK_CUDA(cudaMalloc(&d_shared, sizeof(double)));
            const double h_shared = (double)max_toi;
            SCCD_CHECK_CUDA(cudaMemcpy(d_shared, &h_shared, sizeof(double), cudaMemcpyHostToDevice));

            const int grid = (int)((noverlaps + kBlock - 1) / kBlock);
            narrow_phase_ff_kernel<T, I><<<grid, kBlock>>>(noverlaps, aoverlap, boverlap, rows3(v0), rows3(v1),
                                                           element_stride, rows4(quads), (TC)max_toi, d_shared, toi,
                                                           contact, max_depth, (TC)tol, (TC)ms, toi_output);
            SCCD_CUDA_LAST_ERROR();
            if (toi_output == ToiOutput::Earliest) {
                if constexpr (sizeof(T) == sizeof(float)) {
                    write_shared_toi_f<<<1, 1>>>(d_shared, (float*)toi);
                } else {
                    write_shared_toi_d<<<1, 1>>>(d_shared, (double*)toi);
                }
                SCCD_CUDA_LAST_ERROR();
            }
            SCCD_CHECK_CUDA(cudaDeviceSynchronize());
            SCCD_CHECK_CUDA(free_device(d_shared));
            return 0;
        }

        template <typename T, typename I>
        ptrdiff_t narrow_phase_ff_static(const size_t noverlaps,
                                         const I* const SCCD_RESTRICT aoverlap,
                                         const I* const SCCD_RESTRICT boverlap,
                                         T** const SCCD_RESTRICT x,
                                         const size_t element_stride,
                                         I** const SCCD_RESTRICT quads,
                                         uint8_t* const SCCD_RESTRICT result,
                                         const int max_depth,
                                         const T tol,
                                         ptrdiff_t* const undecided) {
            if (undecided) *undecided = 0;
            if (noverlaps == 0) return 0;
            unsigned long long* d_counts = nullptr;
            SCCD_CHECK_CUDA(cudaMalloc(&d_counts, 2 * sizeof(unsigned long long)));
            SCCD_CHECK_CUDA(cudaMemset(d_counts, 0, 2 * sizeof(unsigned long long)));
            const int grid = (int)((noverlaps + kBlock - 1) / kBlock);
            narrow_phase_ff_static_kernel<T, I><<<grid, kBlock>>>(noverlaps, aoverlap, boverlap, rows3(x),
                                                                  element_stride, rows4(quads), result, max_depth,
                                                                  (TC)tol, d_counts);
            SCCD_CUDA_LAST_ERROR();
            unsigned long long h[2] = {0, 0};
            SCCD_CHECK_CUDA(cudaMemcpy(h, d_counts, sizeof(h), cudaMemcpyDeviceToHost));
            SCCD_CHECK_CUDA(free_device(d_counts));
            if (undecided) *undecided = (ptrdiff_t)h[1];
            return (ptrdiff_t)h[0];
        }

        template <typename I>
        void typed_contacts(const size_t n,
                            I* const SCCD_RESTRICT a,
                            I* const SCCD_RESTRICT b,
                            const uint8_t* const SCCD_RESTRICT contact,
                            I** const SCCD_RESTRICT quads,
                            I** const SCCD_RESTRICT face_edges,
                            int8_t* const SCCD_RESTRICT kind) {
            if (n == 0) return;
            const int grid = (int)((n + kBlock - 1) / kBlock);
            typed_contacts_kernel<I><<<grid, kBlock>>>(n, a, b, contact, rows4(quads), rows4(face_edges), kind);
            SCCD_CUDA_LAST_ERROR();
        }

    }  // namespace device
}  // namespace sccd

#define SCCD_FF_INSTANTIATE(T, I)                                                                                   \
    template int sccd::device::narrow_phase_ff<T, I>(const size_t, const I* const, const I* const, T** const,       \
                                                     T** const, const size_t, I** const, const T, T* const,        \
                                                     uint8_t* const, const int, const T, const T,                  \
                                                     const sccd::ToiOutput);                                       \
    template ptrdiff_t sccd::device::narrow_phase_ff_static<T, I>(const size_t, const I* const, const I* const,      \
                                                                  T** const, const size_t, I** const,              \
                                                                  uint8_t* const, const int, const T,              \
                                                                  ptrdiff_t* const);

SCCD_FF_INSTANTIATE(float, int32_t)
SCCD_FF_INSTANTIATE(double, int32_t)
template void sccd::device::typed_contacts<int32_t>(const size_t, int32_t* const, int32_t* const,
                                                     const uint8_t* const, int32_t** const, int32_t** const,
                                                     int8_t* const);

#undef SCCD_FF_INSTANTIATE
