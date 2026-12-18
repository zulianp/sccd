#include "sccd_narrowphase_ff.cuh"

#include "sccd_cuda_base.cuh"
#include "sccd_device_box_search.cuh"
#include "sccd_device_free.cuh"
#include "sccd_device_workspace.cuh"
#include "sccd_rootfinder_ff.hpp"

#include <cfloat>
#include <cstdint>
#include <cstdio>

namespace sccd {
    namespace device {

        namespace {

            using ff::TC;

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

            /// The children of one split (box_search keeps one and shares the rest).
            struct KidSink {
                ff::Domain* k;
                int n;
                __device__ bool full() const { return false; }
                __device__ TC earliest() const { return TC(DBL_MAX); }
                __device__ void push(const ff::Domain& b) { k[n++] = b; }
            };

            /**
             * \brief The face-face search as a box_search problem: the split is
             * ff::split_box, the host's, and an acceptance's key carries its time
             * and its contact class (ff::contact_class; for the static search,
             * the box's flags at time 0).
             */
            template <typename T, typename I, bool Static>
            struct FfProblem {
                using Box = ff::Domain;
                using State = ff::Query;

                unsigned long long* keys;
                bool per_query;
                int n;
                const I* a;
                const I* b;
                Rows3 p0, p1;
                size_t stride;
                Rows4 quads;
                TC tol, ms, t_hi;
                int depth_limit;

                __device__ void load(const int i, State& q) const {
                    sccd::device::load<T, I>((const T* const*)p0.r, (const T* const*)p1.r, (const I* const*)quads.r,
                                             stride, a[i], b[i], q);
                    ff::prepare(q, tol, Static ? TC(0) : ms);
                }
                __device__ Box root(const State&) const { return ff::root_domain(Static ? TC(0) : t_hi); }
                __device__ double start(const Box& box) const { return box.lo[ff::TAU]; }
                __device__ void clip(Box& box, const double bound) const {
                    if (!Static) box.hi[ff::TAU] = fmin(box.hi[ff::TAU], bound);
                }
                // One split a call. Descending several levels a call, as the
                // vertex-quad search does (SCCD_VQ_LEVELS), measured slower here:
                // F2F per call on the HEX8 fold (GH200) 0.80 ms at 1 and 4 levels,
                // 1.14 at 16, 1.18 at 64. A face-face query keeps many live boxes
                // (witness regions, the 2D root set past first contact), and a
                // greedy descent in one thread holds work the block would share.
                __device__ int split(const State& q, const Box& box, double& bound, Box kids[box_search::kMaxKids],
                                     unsigned long long& key) const {
                    KidSink sink{kids, 0};
                    Box acc;
                    bool found = false;
                    TC t = bound;
                    ff::split_box<Static>(q, box, depth_limit, t, sink, acc, found);
                    if (found) {
                        if (Static) {
                            key = box_search::key_of(0.0, (unsigned)acc.flags);
                            bound = 0;
                            return 0;
                        }
                        key = box_search::key_of(t, ff::contact_class(q, acc));
                        bound = t;
                    }
                    return sink.n;
                }
                __device__ unsigned long long overflow_key(const State& q, const Box& box) const {
                    Box e = box;
                    e.flags = ff::kExhausted;
                    if (Static) return box_search::key_of(0.0, (unsigned)ff::kExhausted);
                    return box_search::key_of(box.lo[ff::TAU], ff::contact_class(q, e));
                }
            };

            /// The search's answer per query: its time (rounded down for float)
            /// and class, or max_toi and kNoContact where it found nothing.
            template <typename T>
            __global__ void ff_output_kernel(const int n,
                                             const unsigned long long* const SCCD_RESTRICT keys,
                                             const unsigned long long none,
                                             const TC max_toi,
                                             T* const SCCD_RESTRICT toi,
                                             uint8_t* const SCCD_RESTRICT contact) {
                const int i = (int)(blockIdx.x * blockDim.x + threadIdx.x);
                if (i >= n) return;
                const unsigned long long k = keys[i];
                const bool found = k != none;
                const TC t = found ? box_search::key_time(k) : max_toi;
                toi[i] = sizeof(T) == sizeof(float) ? (T)__double2float_rd(t) : (T)t;
                if (contact) contact[i] = found ? (uint8_t)box_search::key_payload(k) : ff::kNoContact;
            }

            __global__ void ff_static_output_kernel(const int n,
                                                    const unsigned long long* const SCCD_RESTRICT keys,
                                                    const unsigned long long none,
                                                    uint8_t* const SCCD_RESTRICT result,
                                                    unsigned long long* const SCCD_RESTRICT counts) {
                const int i = (int)(blockIdx.x * blockDim.x + threadIdx.x);
                if (i >= n) return;
                const unsigned long long k = keys[i];
                int r = ff::kClear;
                if (k != none) r = (box_search::key_payload(k) & ff::kRoot) ? ff::kIntersects : ff::kUndecided;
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

            /// The key no acceptance reaches: its time is \p t_max rounded up to
            /// a key boundary, so a box starting just below \p t_max is still
            /// searched, and its payload is 0xFF.
            unsigned long long none_key(const double t_max) {
                const unsigned long long k = box_search::key_of(t_max, 0xFF);
                return box_search::key_time(k) < t_max ? k + 0x100 : k;
            }

            unsigned long long* keys_for(const int n, const unsigned long long none) {
                auto* keys = workspace(WorkspaceSlot::BoxSearchKeys).get_as<unsigned long long>((size_t)n);
                box_search::init_keys_kernel<<<(n + kBlock - 1) / kBlock, kBlock>>>(keys, n, none);
                SCCD_CUDA_LAST_ERROR();
                return keys;
            }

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
            const bool per_query = toi_output == ToiOutput::PerPair;
            const int nslots = per_query ? (int)noverlaps : 1;
            const TC t_hi = fmin((TC)max_toi, TC(1));
            const unsigned long long none = none_key((double)max_toi);
            FfProblem<T, I, false> p;
            p.keys = keys_for(nslots, none);
            p.per_query = per_query;
            p.n = (int)noverlaps;
            p.a = aoverlap;
            p.b = boverlap;
            p.p0 = rows3(v0);
            p.p1 = rows3(v1);
            p.stride = element_stride;
            p.quads = rows4(quads);
            p.tol = (TC)tol;
            p.ms = (TC)ms;
            p.t_hi = t_hi;
            p.depth_limit = ff::scaled_depth(max_depth, ff::kAxes);
            box_search::run(p);
            ff_output_kernel<T><<<(nslots + kBlock - 1) / kBlock, kBlock>>>(nslots, p.keys, none, (TC)max_toi, toi,
                                                                             per_query ? contact : nullptr);
            SCCD_CUDA_LAST_ERROR();
            SCCD_CHECK_CUDA(cudaDeviceSynchronize());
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
            const unsigned long long none = none_key(1.0);
            FfProblem<T, I, true> p;
            p.keys = keys_for((int)noverlaps, none);
            p.per_query = true;
            p.n = (int)noverlaps;
            p.a = aoverlap;
            p.b = boverlap;
            p.p0 = rows3(x);
            p.p1 = p.p0;
            p.stride = element_stride;
            p.quads = rows4(quads);
            p.tol = (TC)tol;
            p.ms = TC(0);
            p.t_hi = TC(0);
            p.depth_limit = ff::scaled_depth(max_depth, ff::kAxes - 1);
            box_search::run(p);
            unsigned long long* const d_counts = workspace(WorkspaceSlot::Scratch).get_as<unsigned long long>(2);
            SCCD_CHECK_CUDA(cudaMemsetAsync(d_counts, 0, 2 * sizeof(unsigned long long)));
            ff_static_output_kernel<<<(int)((noverlaps + kBlock - 1) / kBlock), kBlock>>>((int)noverlaps, p.keys, none, result,
                                                                                         d_counts);
            SCCD_CUDA_LAST_ERROR();
            unsigned long long h[2] = {0, 0};
            SCCD_CHECK_CUDA(cudaMemcpy(h, d_counts, sizeof(h), cudaMemcpyDeviceToHost));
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

        // The face-face search's queue, for release_cached_memory (sccd_broadphase.cu).
        void release_ff_box_queue() { box_search::persistent_queue<ff::Domain>().release(); }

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
