#include "sccd_narrowphase_vq.cuh"

#include "sccd_cuda_base.cuh"
#include "sccd_device_box_search.cuh"
#include "sccd_device_free.cuh"
#include "sccd_device_workspace.cuh"
#include "sccd_tolerance.hpp"
#include "sccd_narrowphase_mode.hpp"

#include <cfloat>
#include <cstdint>
#include <cstdio>

// Bisections one split() call may make (see VqProblem::split). On the HEX8 fold
// (GH200, F2V narrow phase per call): 1 level 0.36 ms, 4 0.17 ms, 16 0.16 ms,
// 64 0.15 ms; the Relaxed search this replaced took 0.16 ms.
#ifndef SCCD_VQ_LEVELS
#define SCCD_VQ_LEVELS 16
#endif

namespace sccd {
    namespace device {

        namespace {

            // The search computes in double whatever the geometry is stored as.
            using TC = double;

            // Tight vertex-quad on the GPU: the CPU kernel's predicate
            // (sccd_narrowphase_tight.hpp, kTightVQ) on box_search
            // (sccd_device_box_search.cuh), the triangle narrow phase's scheme.
            //
            //  * corners: tight_corner_at<kTightVQ>'s expression, operation for
            //    operation, so numerical_error_bound_vq (40 eps M, derived in
            //    sccd_numerical_error.hpp) covers it;
            //  * tolerances: compute_vertex_quad_tolerance's (Lipschitz over the
            //    step, axis caps);
            //  * acceptance: TightInclusion's -- every domain width within its
            //    tolerance, or the function box inside the error box;
            //  * split: halve the axis with the largest width / tolerance ratio;
            //    a box at the depth limit, or whose midpoint no longer separates
            //    its endpoints, is accepted at its t lower bound.
            //
            // Like the CPU kernel, a box keeps its t range (no clip to the bound):
            // a box starting at or past the bound is dropped instead.

            struct VqBox {
                TC tlo, thi, ulo, uhi, vlo, vhi;
                int depth;
            };

            /// One query: points (vertex, q00, q10, q01, q11) at the start and
            /// their motion, per-axis domain tolerances and the rounding bound.
            struct VqState {
                TC start[5][3];
                TC delta[5][3];
                TC tol[3];
                TC err[3];
            };

            /// compute_vertex_quad_tolerance and numerical_error_bound_vq.
            static inline __device__ void vq_prepare(const TC codomain_tol, VqState& st) {
                TC lip[3] = {TC(0), TC(0), TC(0)};
#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    // Quad nodes s[k] = start[k + 1], e[k] = start + delta.
                    TC s[4], e[4];
#pragma unroll
                    for (int k = 0; k < 4; ++k) {
                        s[k] = st.start[k + 1][d];
                        e[k] = st.start[k + 1][d] + st.delta[k + 1][d];
                    }
                    const TC sv = st.start[0][d], ev = st.start[0][d] + st.delta[0][d];
                    const TC vt = ev - sv;
                    TC l0 = TC(0);
#pragma unroll
                    for (int k = 0; k < 4; ++k) l0 = fmax(l0, fabs(vt - (e[k] - s[k])));
                    const TC u_a0 = s[1] - s[0], u_a1 = e[1] - e[0];
                    const TC u_b0 = s[3] - s[2], u_b1 = e[3] - e[2];
                    const TC v_a0 = s[2] - s[0], v_a1 = e[2] - e[0];
                    const TC v_b0 = s[3] - s[1], v_b1 = e[3] - e[1];
                    lip[0] = fmax(lip[0], l0);
                    lip[1] = fmax(lip[1], fmax(fmax(fabs(u_a0), fabs(u_b0)), fmax(fabs(u_a1), fabs(u_b1))));
                    lip[2] = fmax(lip[2], fmax(fmax(fabs(v_a0), fabs(v_b0)), fmax(fabs(v_a1), fabs(v_b1))));

                    TC m = fmax(fabs(sv), fabs(ev));
#pragma unroll
                    for (int k = 0; k < 4; ++k) m = fmax(m, fmax(fabs(s[k]), fabs(e[k])));
                    st.err[d] = TC(40) * DBL_EPSILON * m;
                }
                const TC axis_tol = codomain_tol / TC(3);
                const TC caps[3] = {TC(SCCD_MAX_TIME_TOL), TC(SCCD_MAX_COORD_TOL), TC(SCCD_MAX_COORD_TOL)};
#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    const TC raw = lip[d] > DBL_EPSILON ? axis_tol / lip[d] : caps[d];
                    st.tol[d] = raw < caps[d] ? raw : caps[d];
                }
            }

            /// The vertex-quad search as a box_search problem.
            template <typename T, typename I>
            struct VqProblem {
                using Box = VqBox;
                using State = VqState;

                unsigned long long* keys;
                bool per_query;
                int n;
                const I* voverlap;
                const I* qoverlap;
                const T* x0[3];
                const T* x1[3];
                size_t stride;
                const I* q[4];
                TC tol, t_hi;
                int depth_limit;
                int levels;

                __device__ void load(const int i, State& st) const {
                    I node[5];
                    node[0] = voverlap[i];
#pragma unroll
                    for (int k = 0; k < 4; ++k) node[k + 1] = q[k][qoverlap[i] * stride];
#pragma unroll
                    for (int k = 0; k < 5; ++k) {
#pragma unroll
                        for (int d = 0; d < 3; ++d) {
                            // Widening float storage to double on load is exact.
                            const TC a = (TC)x0[d][node[k]];
                            st.start[k][d] = a;
                            st.delta[k][d] = (TC)x1[d][node[k]] - a;
                        }
                    }
                    vq_prepare(tol, st);
                }
                __device__ Box root(const State&) const { return VqBox{TC(0), t_hi, TC(0), TC(1), TC(0), TC(1), 0}; }
                __device__ double start(const Box& b) const { return b.tlo; }
                __device__ void clip(Box&, const double) const {}
                /// One box: 0 excluded, 1 accepted (a root to tolerance, or at a
                /// limit), 2 to be halved along \p axis at \p mid.
                __device__ int classify(const State& st, const Box& b, int& axis, TC& mid) const {
                    bool box_in = true;
#pragma unroll
                    for (int d = 0; d < 3; ++d) {
                        // tight_corner_at<kTightVQ>'s expression with its common
                        // parts shared: the points at the box's two times, the
                        // edge points at its two u's, then the eight corners.
                        TC lo = DBL_MAX, hi = -DBL_MAX;
#pragma unroll
                        for (int it = 0; it < 2; ++it) {
                            const TC t = it ? b.thi : b.tlo;
                            TC p[5];
#pragma unroll
                            for (int k = 0; k < 5; ++k) p[k] = st.delta[k][d] * t + st.start[k][d];
                            const TC e1 = p[2] - p[1], e3 = p[4] - p[3];
#pragma unroll
                            for (int iu = 0; iu < 2; ++iu) {
                                const TC u = iu ? b.uhi : b.ulo;
                                const TC el = e1 * u + p[1];
                                const TC ev = (e3 * u + p[3]) - el;
#pragma unroll
                                for (int iv = 0; iv < 2; ++iv) {
                                    const TC f = p[0] - (ev * (iv ? b.vhi : b.vlo) + el);
                                    lo = fmin(lo, f);
                                    hi = fmax(hi, f);
                                }
                            }
                        }
                        // One coordinate clear of zero excludes the box.
                        if (!((lo <= st.err[d]) && (hi >= -st.err[d]))) return 0;
                        box_in = box_in && (lo >= -st.err[d]) && (hi <= st.err[d]);
                    }

                    const TC w[3] = {b.thi - b.tlo, b.uhi - b.ulo, b.vhi - b.vlo};
                    const bool within_tol = (w[0] <= st.tol[0]) && (w[1] <= st.tol[1]) && (w[2] <= st.tol[2]);
                    axis = 0;
                    TC best = -TC(1);
#pragma unroll
                    for (int d = 0; d < 3; ++d) {
                        if (w[d] > st.tol[d]) {
                            const TC ratio = w[d] / st.tol[d];
                            if (ratio > best) {
                                best = ratio;
                                axis = d;
                            }
                        }
                    }
                    const TC lo = axis == 0 ? b.tlo : (axis == 1 ? b.ulo : b.vlo);
                    const TC hi = axis == 0 ? b.thi : (axis == 1 ? b.uhi : b.vhi);
                    mid = (lo + hi) * TC(0.5);
                    const bool can_split = lo < mid && mid < hi;
                    if (box_in || within_tol || b.depth >= depth_limit || !can_split) return 1;
                    return 2;
                }

                static __device__ void halves(const Box& b, const int axis, const TC mid, Box h[2]) {
                    h[0] = b;
                    h[1] = b;
                    h[0].depth = h[1].depth = b.depth + 1;
                    if (axis == 0) {
                        h[0].thi = mid;
                        h[1].tlo = mid;
                    } else if (axis == 1) {
                        h[0].uhi = mid;
                        h[1].ulo = mid;
                    } else {
                        h[0].vhi = mid;
                        h[1].vlo = mid;
                    }
                }

                static __device__ void accept(const Box& b, double& bound, unsigned long long& key) {
                    if (b.tlo < bound) {
                        bound = b.tlo;
                        key = box_search::key_of(b.tlo, 0);
                    }
                }

                /**
                 * Up to `levels` bisections in one call. The engine runs a round
                 * of its block loop (and a __syncthreads) per call, so a query
                 * that descends one level a call holds its block for as many
                 * rounds as it is deep: about 70 for a tight root at tol 1e-8.
                 * Here both halves are classified on the spot; the search goes on
                 * in the one starting first, and a surviving other half is handed
                 * back (classified again when popped). It stops, handing back
                 * both halves, when the kids array could not take another
                 * survivor and still hold them.
                 */
                __device__ int split(const State& st, const Box& b, double& bound, Box kids[box_search::kMaxKids],
                                     unsigned long long& key) const {
                    int axis;
                    TC mid;
                    int r = classify(st, b, axis, mid);
                    if (r == 0) return 0;
                    if (r == 1) {
                        accept(b, bound, key);
                        return 0;
                    }
                    Box c = b;
                    int nk = 0;
                    for (int level = 1;; ++level) {
                        Box h[2];
                        halves(c, axis, mid, h);
                        // nk <= kMaxKids - 2 here: room for both halves.
                        if (level >= levels) {
                            kids[nk++] = h[0];
                            kids[nk++] = h[1];
                            return nk;
                        }
                        int ra[2], ax[2];
                        TC md[2];
#pragma unroll
                        for (int i = 0; i < 2; ++i) {
                            ra[i] = h[i].tlo < bound ? classify(st, h[i], ax[i], md[i]) : 0;
                            if (ra[i] == 1) {
                                accept(h[i], bound, key);
                                ra[i] = 0;
                            }
                        }
                        // An acceptance in the lower half can pass the upper one.
                        if (ra[1] == 2 && !(h[1].tlo < bound)) ra[1] = 0;
                        if (ra[0] != 2 && ra[1] != 2) return nk;
                        // Go on in the half that starts first (the lower one on a tie).
                        const int go = ra[0] == 2 ? 0 : 1;
                        if (ra[0] == 2 && ra[1] == 2) {
                            if (nk + 3 > box_search::kMaxKids) {
                                kids[nk++] = h[0];
                                kids[nk++] = h[1];
                                return nk;
                            }
                            kids[nk++] = h[1];
                        }
                        c = h[go];
                        axis = ax[go];
                        mid = md[go];
                    }
                }
                __device__ unsigned long long overflow_key(const State&, const Box& b) const {
                    return box_search::key_of(b.tlo, 0);
                }
            };

            template <typename T>
            __global__ void vq_output_kernel(const int n,
                                             const unsigned long long* const SCCD_RESTRICT keys,
                                             const unsigned long long none,
                                             const TC max_toi,
                                             T* const SCCD_RESTRICT toi) {
                const int i = (int)(blockIdx.x * blockDim.x + threadIdx.x);
                if (i >= n) return;
                const unsigned long long k = keys[i];
                // Narrow toward negative infinity: an earlier time of impact is
                // safe, a later one is the failure this exists to prevent.
                const TC t = k != none ? box_search::key_time(k) : max_toi;
                toi[i] = sizeof(T) == sizeof(float) ? (T)__double2float_rd(t) : (T)t;
            }

        }  // namespace

        template <typename T, typename I>
        int narrow_phase_vq(const size_t noverlaps,
                            const I* const SCCD_RESTRICT voverlap,
                            const I* const SCCD_RESTRICT qoverlap,
                            T** const SCCD_RESTRICT v0,
                            T** const SCCD_RESTRICT v1,
                            const size_t element_stride,
                            I** const SCCD_RESTRICT quads,
                            const T max_toi,
                            T* const SCCD_RESTRICT toi,
                            const int max_depth,
                            const T tol,
                            const ToiOutput toi_output) {
            if (noverlaps == 0) {
                if (toi != nullptr && toi_output == ToiOutput::Earliest) {
                    SCCD_CHECK_CUDA(cudaMemcpy(toi, &max_toi, sizeof(T), cudaMemcpyHostToDevice));
                }
                return 0;
            }

            // v0, v1 and quads are *device* arrays of device pointers -- the same
            // convention narrow_phase_vf and narrow_phase_ee take, and what the
            // CCD integration hands all three. The rows are brought back to the
            // host to be passed by value: indexing v0[0] here would dereference
            // device memory on the host.
            T* h_v0[3];
            T* h_v1[3];
            I* h_quads[4];
            SCCD_CHECK_CUDA(cudaMemcpy(h_v0, v0, sizeof(T*) * 3, cudaMemcpyDeviceToHost));
            SCCD_CHECK_CUDA(cudaMemcpy(h_v1, v1, sizeof(T*) * 3, cudaMemcpyDeviceToHost));
            SCCD_CHECK_CUDA(cudaMemcpy(h_quads, quads, sizeof(I*) * 4, cudaMemcpyDeviceToHost));

            const bool per_query = toi_output == ToiOutput::PerPair;
            const int nslots = per_query ? (int)noverlaps : 1;
            const int block = 128;
            // The key no acceptance reaches (its time max_toi rounded up to a key
            // boundary, so a box starting just below max_toi is still searched).
            unsigned long long none = box_search::key_of((double)max_toi, 0xFF);
            if (box_search::key_time(none) < (double)max_toi) none += 0x100;

            VqProblem<T, I> p;
            p.keys = workspace(WorkspaceSlot::BoxSearchKeys).get_as<unsigned long long>((size_t)nslots);
            box_search::init_keys_kernel<<<(nslots + block - 1) / block, block>>>(p.keys, nslots, none);
            SCCD_CUDA_LAST_ERROR();
            p.per_query = per_query;
            p.n = (int)noverlaps;
            p.voverlap = voverlap;
            p.qoverlap = qoverlap;
            for (int d = 0; d < 3; ++d) {
                p.x0[d] = h_v0[d];
                p.x1[d] = h_v1[d];
            }
            p.stride = element_stride;
            for (int k = 0; k < 4; ++k) p.q[k] = h_quads[k];
            p.tol = (TC)tol;
            p.t_hi = fmin((TC)max_toi, TC(1));
            p.depth_limit = max_depth;
            p.levels = SCCD_VQ_LEVELS < 1 ? 1 : SCCD_VQ_LEVELS;
            box_search::run(p);

            vq_output_kernel<T><<<(nslots + block - 1) / block, block>>>(nslots, p.keys, none, (TC)max_toi, toi);
            SCCD_CUDA_LAST_ERROR();
            SCCD_CHECK_CUDA(cudaDeviceSynchronize());
            return 0;
        }

        // The vertex-quad search's queue, for release_cached_memory (sccd_broadphase.cu).
        void release_vq_box_queue() { box_search::persistent_queue<VqBox>().release(); }

    }  // namespace device
}  // namespace sccd

#define SCCD_VQ_INSTANTIATE(T, I)                                                        \
    template int sccd::device::narrow_phase_vq<T, I>(const size_t,                       \
                                                     const I* const,                     \
                                                     const I* const,                     \
                                                     T** const,                          \
                                                     T** const,                          \
                                                     const size_t,                       \
                                                     I** const,                          \
                                                     const T,                            \
                                                     T* const,                           \
                                                     const int,                           \
                                                     const T,                            \
                                                     const sccd::ToiOutput);

SCCD_VQ_INSTANTIATE(float, int32_t)
SCCD_VQ_INSTANTIATE(double, int32_t)

#undef SCCD_VQ_INSTANTIATE
