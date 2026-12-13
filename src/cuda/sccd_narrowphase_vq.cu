#include "sccd_narrowphase_vq.cuh"

#include "sccd_cuda_base.cuh"
#include "sccd_device_box_search.cuh"
#include "sccd_device_free.cuh"
#include "sccd_device_workspace.cuh"
#include "sccd_tolerance.hpp"

#include <cfloat>
#include <cstdint>
#include <cstdio>

namespace sccd {
    namespace device {

        namespace {

            // The search computes in double whatever the geometry is stored as.
            // See the note in the header: in single precision the certified error
            // bound and the tolerances that terminate the search are close enough
            // together that the guarantee does not survive.
            using TC = double;

            // Splits per axis, matching SCCD_ADAPTIVE_NUM_SPLITS on the host so the two
            // explore the same tree.
            constexpr int kSplits = 2;
            constexpr int kSamples = kSplits + 2;

            // The search runs on box_search (sccd_device_box_search.cuh), the
            // triangle narrow phase's scheme: one thread per query to start, its
            // boxes shared out through a block stack and a global queue. It used
            // to run each query to the end in one thread with a 257-box stack in
            // local memory, which made every launch wait on its heaviest query.
            // The depth limit is the caller's max_depth, no longer clamped to
            // what that stack held (SCCD_VQ_MAX_DEPTH).

            struct VqBox {
                TC tlo, thi, ulo, uhi, vlo, vhi;
                int depth;
            };

            struct Frame {
                TC V[3];
                TC P[4][3];
            };

            // ----------------------------------------------------------------
            // The inclusion function, factored over the quad's parameter domain.
            //
            //   F(t,u,v) = V(t) - SUM_k w_k(u,v) P_k(t)
            //
            // The weights do not depend on t, so P_k and V can be computed once
            // per t and reused across the (u, v) corners. Same regrouping as the
            // host, and the host test checks it against the reference form.
            // ----------------------------------------------------------------
            static inline __device__ void frame_at(const TC sv[3],
                                                   const TC s[4][3],
                                                   const TC ev[3],
                                                   const TC e[4][3],
                                                   const TC t,
                                                   Frame& f) {
                const TC omt = TC(1) - t;
#pragma unroll
                for (int d = 0; d < 3; ++d) f.V[d] = omt * sv[d] + t * ev[d];
#pragma unroll
                for (int k = 0; k < 4; ++k) {
#pragma unroll
                    for (int d = 0; d < 3; ++d) f.P[k][d] = omt * s[k][d] + t * e[k][d];
                }
            }

            static inline __device__ void eval_frame(const Frame& f, const TC u, const TC v, TC F[3]) {
                const TC omu = TC(1) - u;
                const TC omv = TC(1) - v;
                const TC w0 = omu * omv;
                const TC w1 = u * omv;
                const TC w2 = omu * v;
                const TC w3 = u * v;
#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    F[d] = f.V[d] - (w0 * f.P[0][d] + w1 * f.P[1][d] + w2 * f.P[2][d] + w3 * f.P[3][d]);
                }
            }

            static inline __device__ void diff_vq(const TC sv[3],
                                                  const TC s[4][3],
                                                  const TC ev[3],
                                                  const TC e[4][3],
                                                  const TC t,
                                                  const TC u,
                                                  const TC v,
                                                  TC F[3]) {
                Frame f;
                frame_at(sv, s, ev, e, t, f);
                eval_frame(f, u, v, F);
            }

            // ----------------------------------------------------------------
            // Per-query reductions: the Lipschitz constants (which are also the
            // codomain widths), the per-axis tolerances derived from them, and the
            // certified numerical error bound. One pass, as on the host.
            // ----------------------------------------------------------------
            static inline __device__ void prepare(const TC codomain_tol,
                                                  const TC t_upper,
                                                  const TC sv[3],
                                                  const TC s[4][3],
                                                  const TC ev[3],
                                                  const TC e[4][3],
                                                  TC tols[3],
                                                  TC widths[3],
                                                  TC err[3]) {
                TC lip[3] = {TC(0), TC(0), TC(0)};
                // Over [0, t_upper] only, for the split-axis scale; `lip` stays
                // over the whole step because it is the tolerance denominator.
                // Mirrors VQBounds::split_widths on the host.
                TC swid[3] = {TC(0), TC(0), TC(0)};
                TC maxc[3];

#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    const TC vt = ev[d] - sv[d];

                    TC l0 = TC(0), l1 = TC(0), l2 = TC(0);
#pragma unroll
                    for (int k = 0; k < 4; ++k) {
                        l0 = fmax(l0, fabs(vt - (e[k][d] - s[k][d])));
                    }
                    const TC u_a0 = s[1][d] - s[0][d], u_a1 = e[1][d] - e[0][d];
                    const TC u_b0 = s[3][d] - s[2][d], u_b1 = e[3][d] - e[2][d];
                    const TC v_a0 = s[2][d] - s[0][d], v_a1 = e[2][d] - e[0][d];
                    const TC v_b0 = s[3][d] - s[1][d], v_b1 = e[3][d] - e[1][d];

                    l1 = fmax(fmax(fabs(u_a0), fabs(u_b0)), fmax(fabs(u_a1), fabs(u_b1)));
                    l2 = fmax(fmax(fabs(v_a0), fabs(v_b0)), fmax(fabs(v_a1), fabs(v_b1)));

                    lip[0] = fmax(lip[0], l0);
                    lip[1] = fmax(lip[1], l1);
                    lip[2] = fmax(lip[2], l2);

                    // The edge vectors are linear in t, so the max over
                    // [0, t_upper] sits at an endpoint.
                    const TC u_at = u_a0 + (u_a1 - u_a0) * t_upper;
                    const TC u_bt = u_b0 + (u_b1 - u_b0) * t_upper;
                    const TC v_at = v_a0 + (v_a1 - v_a0) * t_upper;
                    const TC v_bt = v_b0 + (v_b1 - v_b0) * t_upper;

                    swid[0] = fmax(swid[0], l0);
                    swid[1] = fmax(swid[1],
                                   fmax(fmax(fabs(u_a0), fabs(u_b0)), fmax(fabs(u_at), fabs(u_bt))));
                    swid[2] = fmax(swid[2],
                                   fmax(fmax(fabs(v_a0), fabs(v_b0)), fmax(fabs(v_at), fabs(v_bt))));

                    TC m = fmax(fabs(sv[d]), fabs(ev[d]));
#pragma unroll
                    for (int k = 0; k < 4; ++k) {
                        m = fmax(m, fmax(fabs(s[k][d]), fabs(e[k][d])));
                    }
                    // fmin, not fmax: TightInclusion's bound is
                    // `filter * min(max_coord, 1)^3`, so the cube is 1 on any
                    // scene at unit scale or larger. Clamping the other way
                    // grows the pad as the cube of the scene size.
                    maxc[d] = fmin(TC(1), m);
                }

                const TC axis_tol = codomain_tol / TC(3);
                const TC eps = DBL_EPSILON;
                // 38 eps max_coord^3 for the five-point vertex-quad form, matching
                // sccd_get_numerical_error_vq_soa on the host. This is the bound
                // the rejection pads by, and substituting the user's tolerance for
                // it is exactly the unsound rejection this project has already
                // found once.
                const TC filter = TC(38) * eps;

                // The same caps as the host's compute_vertex_quad_tolerance and
                // vq_prepare: axis 0 is time, axes 1 and 2 are the quad's
                // parameters. Without them the division grows without bound as
                // the motion slows, and below epsilon it fell back to 1.0 -- a
                // tolerance as wide as the whole domain.
                // Spelled out rather than calling sccd::clamp_domain_tol, which
                // is host-only; this is the same expression, and the same
                // clamp_tol lambda the triangle kernel uses.
                const TC caps[3] = {TC(SCCD_MAX_TIME_TOL), TC(SCCD_MAX_COORD_TOL),
                                    TC(SCCD_MAX_COORD_TOL)};
                auto clamp_tol = [](const TC v, const TC cap) { return (v < cap) ? v : cap; };
#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    const TC raw = lip[d] > eps ? axis_tol / lip[d] : caps[d];
                    tols[d] = clamp_tol(raw, caps[d]);
                    widths[d] = swid[d];
                    err[d] = maxc[d] * maxc[d] * maxc[d] * filter;
                }

                // Normalise exactly as normalize_vertex_quad_codomain_widths does:
                // share of the total, floored at 1e-4 so a degenerate axis still
                // gets split eventually rather than never being chosen.
                const TC total = widths[0] + widths[1] + widths[2] + eps;
#pragma unroll
                for (int d = 0; d < 3; ++d) widths[d] = fmax(TC(1e-4), widths[d] / total);
            }

            static inline __device__ bool codomain_acceptance(const TC fmin[3],
                                                              const TC fmax_[3],
                                                              const TC tol,
                                                              const TC tols[3],
                                                              const TC err[3],
                                                              bool& accept) {
                bool contains_zero = true;
                bool smaller_than_axis_tol = true;
                bool inside_epsilon_box = true;
                bool smaller_than_scalar_tol = true;
                bool degenerate_interval = true;

#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    const TC width = fmax_[d] - fmin[d];
                    contains_zero = contains_zero && (fmin[d] <= err[d]) && (fmax_[d] >= -err[d]);
                    smaller_than_axis_tol = smaller_than_axis_tol && (width <= tols[d]);
                    inside_epsilon_box =
                        inside_epsilon_box && (fmin[d] >= -err[d]) && (fmax_[d] <= err[d]);
                    smaller_than_scalar_tol = smaller_than_scalar_tol && (width < tol);
                    degenerate_interval = degenerate_interval && (fmin[d] >= fmax_[d]);
                }

                accept = contains_zero && (smaller_than_axis_tol || inside_epsilon_box ||
                                           smaller_than_scalar_tol || degenerate_interval);
                return contains_zero;
            }

            // The Gauss-Newton splitters, ported from the host so the two explore
            // the same tree rather than merely the same answer.
            template <int SplitDim>
            static inline __device__ void axis_splitters(const VqBox& box,
                                                         const TC sv[3],
                                                         const TC s[4][3],
                                                         const TC ev[3],
                                                         const TC e[4][3],
                                                         TC splitters[kSplits]) {
                const TC lo = (SplitDim == 0) ? box.tlo : (SplitDim == 1 ? box.ulo : box.vlo);
                const TC hi = (SplitDim == 0) ? box.thi : (SplitDim == 1 ? box.uhi : box.vhi);
                const TC h = (hi - lo) / TC(kSplits + 1);
                const TC radius = h * TC(0.45);

                const TC mid_t = (box.tlo + box.thi) * TC(0.5);
                const TC mid_u = (box.ulo + box.uhi) * TC(0.5);
                const TC mid_v = (box.vlo + box.vhi) * TC(0.5);

                TC F_base[3];
                const TC base_t = (SplitDim == 0) ? TC(0) : mid_t;
                const TC base_u = (SplitDim == 1) ? TC(0) : mid_u;
                const TC base_v = (SplitDim == 2) ? TC(0) : mid_v;
                diff_vq(sv, s, ev, e, base_t, base_u, base_v, F_base);

                const TC omt = TC(1) - mid_t;
                const TC omu = TC(1) - mid_u;
                const TC omv = TC(1) - mid_v;

                TC J[3];
                TC H = TC(0);
#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    if (SplitDim == 0) {
                        const TC sq = omu * omv * s[0][d] + mid_u * omv * s[1][d] +
                                      omu * mid_v * s[2][d] + mid_u * mid_v * s[3][d];
                        const TC eq = omu * omv * e[0][d] + mid_u * omv * e[1][d] +
                                      omu * mid_v * e[2][d] + mid_u * mid_v * e[3][d];
                        J[d] = (ev[d] - sv[d]) - (eq - sq);
                    } else if (SplitDim == 1) {
                        const TC du_s = omv * (s[1][d] - s[0][d]) + mid_v * (s[3][d] - s[2][d]);
                        const TC du_e = omv * (e[1][d] - e[0][d]) + mid_v * (e[3][d] - e[2][d]);
                        J[d] = -(omt * du_s + mid_t * du_e);
                    } else {
                        const TC dv_s = omu * (s[2][d] - s[0][d]) + mid_u * (s[3][d] - s[1][d]);
                        const TC dv_e = omu * (e[2][d] - e[0][d]) + mid_u * (e[3][d] - e[1][d]);
                        J[d] = -(omt * dv_s + mid_t * dv_e);
                    }
                    H += J[d] * J[d];
                }

                const TC step_scale = H > DBL_EPSILON ? TC(1) / H : TC(0.00001);
#pragma unroll
                for (int i = 0; i < kSplits; ++i) {
                    const TC x0 = lo + h * TC(i + 1);
                    const TC xmin = fmax(lo, x0 - radius);
                    const TC xmax = fmin(hi, x0 + radius);
                    TC g = TC(0);
#pragma unroll
                    for (int d = 0; d < 3; ++d) g += (F_base[d] + x0 * J[d]) * J[d];
                    splitters[i] = fmin(xmax, fmax(xmin, x0 - g * step_scale));
                }
            }

            /// One query's data: the vertex and the quad at both ends of the step,
            /// and what prepare() derives.
            struct VqState {
                TC sv[3], ev[3];
                TC s[4][3], e[4][3];
                TC tols[3], widths[3], err[3];
            };

            /**
             * \brief Split \p box (clipped to \p t) into kSplits + 1 sub-boxes along
             * its widest axis at the Gauss-Newton splitters, as the host does.
             * Accepted sub-boxes lower \p t to their earliest time; the others are
             * returned in \p kids. Returns how many.
             */
            static inline __device__ int vq_split(const VqState& st,
                                                  const VqBox& box,
                                                  const TC tol,
                                                  const int depth_limit,
                                                  TC& t,
                                                  bool& found,
                                                  VqBox kids[kSplits + 1]) {
                const TC(&sv)[3] = st.sv;
                const TC(&ev)[3] = st.ev;
                const TC(&s)[4][3] = st.s;
                const TC(&e)[4][3] = st.e;
                int nk = 0;

                // Widest axis in the codomain metric. The comparison order is
                // Box::widest_dimension's, ties included: t wins a tie with u,
                // and u wins a tie with v.
                const TC dt = (box.thi - box.tlo) * st.widths[0];
                const TC du = (box.uhi - box.ulo) * st.widths[1];
                const TC dv = (box.vhi - box.vlo) * st.widths[2];
                // Which of t, u, v to split -- not a spatial dimension.
                const int split_axis = (du > dt && du >= dv) ? 1 : ((dv > dt && dv > du) ? 2 : 0);

                TC splitters[kSplits];
                if (split_axis == 0) {
                    axis_splitters<0>(box, sv, s, ev, e, splitters);
                } else if (split_axis == 1) {
                    axis_splitters<1>(box, sv, s, ev, e, splitters);
                } else {
                    axis_splitters<2>(box, sv, s, ev, e, splitters);
                }

                const TC lo = (split_axis == 0) ? box.tlo : (split_axis == 1 ? box.ulo : box.vlo);
                const TC hi = (split_axis == 0) ? box.thi : (split_axis == 1 ? box.uhi : box.vhi);
                TC samples[kSamples];
                samples[0] = lo;
                samples[kSamples - 1] = hi;
#pragma unroll
                for (int k = 0; k < kSplits; ++k) samples[k + 1] = splitters[k];

                // The t-cutoff is re-read for each sub-box, because it tightens
                // whenever one accepts.
                TC plane_a[4][3];
                bool have_a = false;

                for (int k = 0; k < kSplits + 1; ++k) {
                    const TC smin = samples[k];
                    const TC smax = samples[k + 1];
                    const TC tt_min = (split_axis == 0) ? smin : box.tlo;
                    if (tt_min >= t) {
                        have_a = false;
                        continue;
                    }

                    // The four corners on each of the two bounding planes.
                    TC plane_b[4][3];
                    const TC a_lo = (split_axis == 0) ? box.ulo : box.tlo;
                    const TC a_hi = (split_axis == 0) ? box.uhi : box.thi;
                    const TC b_lo = (split_axis == 2) ? box.ulo : box.vlo;
                    const TC b_hi = (split_axis == 2) ? box.uhi : box.vhi;

                    for (int pass = 0; pass < 2; ++pass) {
                        if (pass == 0 && have_a) continue;
                        const TC sample = (pass == 0) ? smin : smax;
                        TC(*dst)[3] = (pass == 0) ? plane_a : plane_b;

                        if (split_axis == 0) {
                            Frame f;
                            frame_at(sv, s, ev, e, sample, f);
#pragma unroll
                            for (int c = 0; c < 4; ++c) {
                                eval_frame(f, (c & 1) ? a_hi : a_lo, (c & 2) ? b_hi : b_lo, dst[c]);
                            }
                        } else {
                            Frame flo, fhi;
                            frame_at(sv, s, ev, e, box.tlo, flo);
                            frame_at(sv, s, ev, e, box.thi, fhi);
#pragma unroll
                            for (int c = 0; c < 4; ++c) {
                                const Frame& f = (c & 1) ? fhi : flo;
                                const TC other = (c & 2) ? b_hi : b_lo;
                                const TC uu = (split_axis == 1) ? sample : other;
                                const TC vv = (split_axis == 1) ? other : sample;
                                eval_frame(f, uu, vv, dst[c]);
                            }
                        }
                    }
                    have_a = true;

                    TC fmin_[3] = {DBL_MAX, DBL_MAX, DBL_MAX};
                    TC fmax_[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
#pragma unroll
                    for (int c = 0; c < 4; ++c) {
#pragma unroll
                        for (int d = 0; d < 3; ++d) {
                            fmin_[d] = fmin(fmin_[d], fmin(plane_a[c][d], plane_b[c][d]));
                            fmax_[d] = fmax(fmax_[d], fmax(plane_a[c][d], plane_b[c][d]));
                        }
                    }

                    bool accepted = false;
                    const bool may_contain = codomain_acceptance(fmin_, fmax_, tol, st.tols, st.err, accepted);

                    // Carry this sub-box's upper face forward as the next
                    // sub-box's lower face.
#pragma unroll
                    for (int c = 0; c < 4; ++c) {
#pragma unroll
                        for (int d = 0; d < 3; ++d) plane_a[c][d] = plane_b[c][d];
                    }

                    if (!may_contain) continue;

                    // TightInclusion's no_zero_toi policy, as on the host: a
                    // contact reported at exactly t == 0 stalls a solver.
                    accepted = accepted && (tt_min > TC(0));

                    VqBox sub = box;
                    if (split_axis == 0) {
                        sub.tlo = smin;
                        sub.thi = smax;
                    } else if (split_axis == 1) {
                        sub.ulo = smin;
                        sub.uhi = smax;
                    } else {
                        sub.vlo = smin;
                        sub.vhi = smax;
                    }
                    sub.depth = box.depth + 1;

                    // Exhaustion accepts. Dropping a box that may contain a
                    // root is the one way this algorithm loses a collision.
                    if (accepted || sub.depth > depth_limit) {
                        if (sub.tlo < t) {
                            t = sub.tlo;
                            found = true;
                        }
                        continue;
                    }
                    kids[nk++] = sub;
                }
                return nk;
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

                __device__ void load(const int i, State& st) const {
                    const I vi = voverlap[i];
                    const I qi = qoverlap[i];
#pragma unroll
                    for (int d = 0; d < 3; ++d) {
                        // Widening float storage to double on load is exact.
                        st.sv[d] = (TC)x0[d][vi];
                        st.ev[d] = (TC)x1[d][vi];
                    }
#pragma unroll
                    for (int k = 0; k < 4; ++k) {
                        const I nk = q[k][qi * stride];
#pragma unroll
                        for (int d = 0; d < 3; ++d) {
                            st.s[k][d] = (TC)x0[d][nk];
                            st.e[k][d] = (TC)x1[d][nk];
                        }
                    }
                    prepare(tol, t_hi, st.sv, st.s, st.ev, st.e, st.tols, st.widths, st.err);
                }
                __device__ Box root(const State&) const { return VqBox{TC(0), t_hi, TC(0), TC(1), TC(0), TC(1), 0}; }
                __device__ double start(const Box& b) const { return b.tlo; }
                __device__ void clip(Box& b, const double bound) const { b.thi = fmin(b.thi, bound); }
                __device__ int split(const State& st, const Box& b, double& bound, Box kids[box_search::kMaxKids],
                                     unsigned long long& key) const {
                    TC t = bound;
                    bool found = false;
                    const int nk = vq_split(st, b, tol, depth_limit, t, found, kids);
                    if (found) {
                        key = box_search::key_of(t, 0);
                        bound = t;
                    }
                    return nk;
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
