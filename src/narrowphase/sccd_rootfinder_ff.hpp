#ifndef SCCD_ROOTFINDER_FF_HPP
#define SCCD_ROOTFINDER_FF_HPP

/**
 * \file
 * \brief Face-face continuous collision detection for bilinear patches.
 *
 * ## Why a face-face query
 *
 * Vertex-face and edge-edge queries find every first contact between flat
 * triangles: two flat faces can only start touching at a vertex or along an
 * edge. Curved faces break that. A bilinear quad (the skin of a HEX8 mesh) is a
 * saddle in general, and two such patches can touch
 *
 *  - edge to face: an edge's interior meets a face's interior while both of the
 *    edge's ends and all of the face's edges stay clear (observed on a twisted
 *    HEX8 sheet: the endpoints were 4 mm off, the middle 4.6 mm through), and
 *  - face to face: the interiors meet at a point and then cut each other along
 *    a closed curve that no edge ever crosses (z = 2x^2 - y^2 against
 *    z = 0.5x^2 - 3y^2 + c, for instance).
 *
 * Neither is seen by vertex-face or edge-edge. The query here is the complete
 * one: it looks for the earliest time at which the two patches share a point,
 * over the closed parameter domains, so the vertex-face, edge-face and
 * edge-edge events are its boundary cases and the face-face event is its
 * interior.
 *
 * ## The function and its inclusion
 *
 * Patch A has nodes a_k(tau) = (1 - tau) a_k^0 + tau a_k^1, k = 0..3, in the
 * lexicographic order of sccd_narrowphase_quad.hpp, and
 *
 *     X_A(s, t, tau) = (1-s)(1-t) a_0 + s(1-t) a_1 + (1-s)t a_2 + st a_3,
 *
 * likewise X_B. The query solves
 *
 *     F(tau, s1, t1, s2, t2) = X_A(s1, t1, tau) - X_B(s2, t2, tau) = 0
 *
 * on [0, 1]^5 for the smallest tau. F is affine in each of its five arguments
 * separately (multi-affine), so on any box its range lies in the convex hull of
 * its 32 corner values, and those corner values are its Bernstein coefficients:
 * the inclusion is exact at the corners and needs no derivative bound.
 *
 * The 32 corners need only 16 point evaluations. For a fixed tau the two
 * patches are independent, so the minimum of a coordinate of F over the box's
 * corners at that tau is min over A's 4 corners minus max over B's 4 corners:
 *
 *     min F_d = min_{tau end} ( min_A X_A,d - max_B X_B,d ),
 *     max F_d = max_{tau end} ( max_A X_A,d - min_B X_B,d ).
 *
 * The same holds for any fixed linear functional of F, and for a fixed tau it
 * is then the exact range over the box, not just a bound: each patch's part is
 * bilinear in its own two parameters, so its extremes are at corners. The
 * search uses two functionals besides the coordinates: the normals of A and B
 * at the centre of the box being split. Nearly parallel faces are the common
 * case in a contact solve, and for them the coordinates hardly ever exclude a
 * box (the tangential components vanish wherever the two points face each
 * other), while the local normal component is the gap up to a term of second
 * order in the box's size.
 *
 * ## Rounding: the pad
 *
 * A box is rejected only when a functional's computed hull misses zero by more
 * than a bound on the rounding error in the computed corner values. Let u be
 * the unit roundoff (eps / 2) and M_d the largest |coordinate d| over the 16
 * nodal positions (8 nodes at both ends of the step). The evaluation below is
 *
 *     node at tau:   p = (1 - tau) x0 + tau x1
 *     along s:       q = (1 - s) p_lo + s p_hi        (twice)
 *     along t:       X = (1 - t) q_lo + t q_hi
 *
 * Each of these three steps is a convex combination of inputs bounded by
 * M_d (1 + O(u)), and one such step, with its weight 1 - w rounded, adds at
 * most 3u M_d: one rounding for 1 - w, one per product, one for the sum. The
 * propagated error is a convex combination of the inputs' errors and so does
 * not grow. A point of either patch is therefore within 9u M_d = 4.5 eps M_d of
 * its exact value, and the difference of two of them, rounded once more, is
 * within 9 eps M_d + 2u M_d = 10 eps M_d of the exact difference. The pad for
 * coordinate d is 12 eps M_d; the slack absorbs the O(u^2) terms.
 *
 * For a direction n the functional n . X is a three-term dot product of
 * computed points: (sum_d |n_d| 4.5 eps M_d) from the points, plus
 * gamma_3 sum_d |n_d| M_d (1.5 eps) from the dot itself, per patch, plus eps
 * sum_d |n_d| M_d from the final subtraction, 13 eps sum_d |n_d| M_d in all.
 * The pad is 16 eps sum_d |n_d| M_d. Any direction is sound, so the normals
 * need no accuracy of their own.
 *
 * Neither bound clamps M_d: the error grows with the coordinates' magnitude
 * and the pad has to grow with it. sccd_rootfinder_ff_test checks the
 * coordinate bound against a double-double evaluation on random patches.
 *
 * Contraction into fused multiply-adds only removes roundings, so it cannot
 * break these bounds.
 *
 * ## The search
 *
 * Best first: a binary heap of boxes ordered by their earliest time (deeper
 * first among equal times). The predicate is TightInclusion's (the triangle
 * queries' Tight mode, and the vertex-quad search's), extended to five axes.
 * Each box popped is halved along the axis with the largest width / domain
 * tolerance, with the middle plane shared by the two halves. A half whose
 * hull misses zero is dropped; one that cannot be dropped is accepted if
 *
 *  - it is within the domain tolerance in every axis, or its hull lies within
 *    the pad (TightInclusion's error box): a root. The domain tolerances
 *    (prepare) are the codomain tolerance tol shared out over the five axes
 *    and divided by a bound on |dF/dx| along each, so such a box holds F to
 *    within tol; or
 *  - (when ms > 0) F at the box's earliest time and the centre of its
 *    parameters is no longer than ms: a witness that the patches are within ms
 *    of each other at that time;
 *
 * and is otherwise queued. Accepting lowers the reported time to the box's
 * earliest time; the search goes on while a queued box starts earlier.
 *
 * The reported time is never later than the first contact: no box holding a
 * root is ever dropped, and every box starting before the reported time is
 * resolved. Depth-first, as the vertex-quad search runs, is not workable here:
 * once two patches have met they cut each other along a curve, so the roots
 * after the first contact form a two-dimensional set, and a depth-first search
 * keeps finding slightly earlier roots on it, a full-depth descent each.
 *
 * The witness is what makes tangential contact affordable. Two curved patches
 * approaching face to face (and an edge approaching a curved face) close their
 * gap g over a region of size ~ sqrt(g / curvature), and no box larger than
 * that can be excluded: proving there is no contact down to a gap g costs
 * ~ (curvature L^2) / g boxes. With pure root finding g is the tolerance (1e-8
 * in a contact solve), which no budget covers; with the witness it is ms. A
 * solver keeping contacts at an offset delta passes ms as a fraction of delta.
 *
 * Time is refined first when a box's earliest instant is clear of contact
 * (kClearStart): any root is then later in its window, and narrowing time
 * before space keeps the search near the first contact instead of covering
 * the later ones. SCCD_FF_TAU_BIAS stops that once time's width / tolerance
 * falls below that share of the largest axis'. On 2000 planted queries it
 * takes the share that ran out of work from 386 (pure largest-ratio
 * bisection) to 14, and the mean time from 0.27 to 0.09 ms (Apple M-series).
 *
 * The witness is relative to where the patches start: the point tested must
 * also have closed its own gap at tau = 0 to SCCD_FF_WITNESS_RATIO of it.
 * Two patches already within ms then report the time some point halves its
 * distance, not 0: a solver moving 0.9 of the reported time along its path
 * keeps moving, where a plain witness stopped it for good (an active pair of
 * a contact solve can sit at any distance below its offset), and patches
 * parting report nothing. A per-point test, not one against the patches'
 * start distance: a distance found by local search can come from a local
 * minimum, and the plain test then fires at the start again. Like every
 * acceptance it only ends the search earlier, so the time is still never
 * late.
 *
 * A box starting at tau = 0 is not accepted as a root (TightInclusion's
 * no_zero_toi: a contact reported at exactly the start stalls a solver); it
 * splits along time next (kSplitTau). A witness at tau = 0 needs a point that is
 * already touching.
 *
 * Bounded work: a box at the depth limit is accepted (the caller's max_depth
 * is in the three-axis queries' units: it is scaled by 5/3 here, 4/3 in the
 * static search, so each axis is halved as often; see scaled_depth), and a search that fills
 * its queue (SCCD_FF_QUEUE_CAP boxes) or splits SCCD_FF_MAX_BOXES boxes stops
 * and reports the earliest time of any box it has not resolved. All three
 * report an early time, never a late one.
 *
 * The static variant fixes tau = 0 (the two ends of the step are the same
 * positions), searches the four parameters only, without witness or
 * no_zero_toi, and answers "do the two patches intersect, within tol?", or
 * that it could not tell within its budget.
 *
 * ## Which features meet
 *
 * A contact is named by the features of the two patches' closest points at the
 * reported time (contact_class): a few projected Gauss-Newton steps from the
 * accepted box's centre, over the closed squares, and a corner, side or
 * interior within kFeatureTol of the parameters. So a vertex-face or edge-edge
 * event -- which this query also sees, since its domain is closed -- is named
 * as one, and a caller can merge it with the same event from those queries,
 * while an edge-face or face-face event is named as what it is. A search that
 * ran out of work locates nothing and names the two faces, for which a caller
 * takes the closest points over the whole of both.
 */

#include "sccd_base.hpp"
#include "sccd_tolerance.hpp"

#include <cfloat>
#include <cmath>
#include <cstdint>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define SCCD_FF_HD __host__ __device__
#else
#define SCCD_FF_HD
#endif

// The depth limit in bisections (a box at it is accepted), the queue's
// capacity in boxes and the most boxes one query splits. A query that runs out of queue or of boxes
// stops with an early, never a late, time. The queue is per thread on the
// device: 88 bytes a box.
#ifndef SCCD_FF_MAX_DEPTH
#define SCCD_FF_MAX_DEPTH 256
#endif
#ifndef SCCD_FF_QUEUE_CAP
#define SCCD_FF_QUEUE_CAP 512
#endif
#ifndef SCCD_FF_MAX_BOXES
#define SCCD_FF_MAX_BOXES 16384
#endif
// A witness point must have closed its distance at the start of the step to
// this share of it.
// A box whose first instant is clear of contact is split in time while time's
// width / tolerance is at least this share of the largest one (0: never).
#ifndef SCCD_FF_TAU_BIAS
#define SCCD_FF_TAU_BIAS 0.25
#endif
#ifndef SCCD_FF_WITNESS_RATIO
#define SCCD_FF_WITNESS_RATIO 0.5
#endif

SCCD_FP_STRICT_BEGIN

namespace sccd {
    namespace ff {

        using TC = double;

        /// Axes of the search box: time, then A's parameters, then B's.
        enum Axis : int { TAU = 0, S1 = 1, T1 = 2, S2 = 3, T2 = 4 };
        constexpr int kAxes = 5;
        /// Functionals the hull is taken of: the coordinates, then A's and B's local normals.
        constexpr int kFun = 5;
        constexpr int kQueueCap = SCCD_FF_QUEUE_CAP;
        constexpr int kMaxDepth = SCCD_FF_MAX_DEPTH;
        constexpr int kMaxBoxes = SCCD_FF_MAX_BOXES;
        static_assert(kQueueCap > 2, "the queue must hold one split");

        /// Box flags.
        enum Flag : int {
            kSplitTau = 1,   ///< refused as a root at tau = 0 (no_zero_toi): split time next
            kRoot = 2,       ///< accepted as a root located to tol
            kWitness = 4,    ///< accepted on a witness within ms
            kExhausted = 8,  ///< accepted at the depth limit, or reported when the queue or budget ran out
            kClearStart = 16,  ///< its first instant is clear of contact: prefer time (SCCD_FF_TAU_BIAS)
        };

        /// No contact (contact_class).
        constexpr uint8_t kNoContact = 0xFF;

        /// Static search results.
        enum Intersection : int { kClear = 0, kIntersects = 1, kUndecided = 2 };

        struct Domain {
            TC lo[kAxes];
            TC hi[kAxes];
            int depth;
            int flags;
        };

        /// One query: the two patches at both ends of the step, and what prepare() derives.
        struct Query {
            TC a[2][4][3];     ///< [end of step][lexicographic corner][coordinate]
            TC b[2][4][3];
            TC M[3];           ///< largest |coordinate| over the 16 nodal positions
            TC pad[3];         ///< rounding bound per coordinate of F
            TC dtol[kAxes];    ///< domain tolerance per axis (TightInclusion's)
            TC tol;            ///< root tolerance (codomain)
            TC ms;             ///< witness distance (0: roots only)
        };

        /// The two directions of one split, and their pads.
        struct Dirs {
            TC n[2][3];
            TC pad[2];
        };

        // ------------------------------------------------------------------
        // Evaluation
        // ------------------------------------------------------------------

        /// Nodes of one patch at time tau: (1 - tau) x0 + tau x1.
        SCCD_FF_HD inline void frame_at(const TC x[2][4][3], const TC tau, TC p[4][3]) {
            const TC w = TC(1) - tau;
#pragma unroll
            for (int k = 0; k < 4; ++k) {
#pragma unroll
                for (int d = 0; d < 3; ++d) p[k][d] = w * x[0][k][d] + tau * x[1][k][d];
            }
        }

        /// Bilinear point of a frame: lerp in s on both t-rows, then in t.
        SCCD_FF_HD inline void eval_frame(const TC p[4][3], const TC s, const TC t, TC X[3]) {
            const TC ws = TC(1) - s;
            const TC wt = TC(1) - t;
#pragma unroll
            for (int d = 0; d < 3; ++d) {
                const TC q0 = ws * p[0][d] + s * p[1][d];
                const TC q1 = ws * p[2][d] + s * p[3][d];
                X[d] = wt * q0 + t * q1;
            }
        }

        /// F at a parameter point.
        SCCD_FF_HD inline void eval_F(const Query& q, const TC x[kAxes], TC F[3]) {
            TC pa[4][3], pb[4][3], XA[3], XB[3];
            frame_at(q.a, x[TAU], pa);
            frame_at(q.b, x[TAU], pb);
            eval_frame(pa, x[S1], x[T1], XA);
            eval_frame(pb, x[S2], x[T2], XB);
#pragma unroll
            for (int d = 0; d < 3; ++d) F[d] = XA[d] - XB[d];
        }

        /// The functionals of a point: x, y, z, n_A . X, n_B . X.
        SCCD_FF_HD inline void functionals(const Dirs& dr, const TC X[3], TC f[kFun]) {
            f[0] = X[0];
            f[1] = X[1];
            f[2] = X[2];
            f[3] = dr.n[0][0] * X[0] + dr.n[0][1] * X[1] + dr.n[0][2] * X[2];
            f[4] = dr.n[1][0] * X[0] + dr.n[1][1] * X[1] + dr.n[1][2] * X[2];
        }

        /// Running extremes of the functionals over a set of points of one patch.
        struct Ext {
            TC lo[kFun];
            TC hi[kFun];
        };

        SCCD_FF_HD inline void ext_clear(Ext& e) {
#pragma unroll
            for (int f = 0; f < kFun; ++f) {
                e.lo[f] = DBL_MAX;
                e.hi[f] = -DBL_MAX;
            }
        }

        SCCD_FF_HD inline void ext_add(Ext& e, const TC v[kFun]) {
#pragma unroll
            for (int f = 0; f < kFun; ++f) {
                e.lo[f] = fmin(e.lo[f], v[f]);
                e.hi[f] = fmax(e.hi[f], v[f]);
            }
        }

        SCCD_FF_HD inline void ext_union(Ext& e, const Ext& o) {
#pragma unroll
            for (int f = 0; f < kFun; ++f) {
                e.lo[f] = fmin(e.lo[f], o.lo[f]);
                e.hi[f] = fmax(e.hi[f], o.hi[f]);
            }
        }

        /// Extremes over the corners of a parameter rectangle of a frame.
        SCCD_FF_HD inline void ext_rect(const Dirs& dr,
                                        const TC p[4][3],
                                        const TC slo,
                                        const TC shi,
                                        const TC tlo,
                                        const TC thi,
                                        Ext& e) {
            ext_clear(e);
            TC X[3], v[kFun];
#pragma unroll
            for (int c = 0; c < 4; ++c) {
                eval_frame(p, (c & 1) ? shi : slo, (c & 2) ? thi : tlo, X);
                functionals(dr, X, v);
                ext_add(e, v);
            }
        }

        /// Extremes over the two corners of a segment of a frame (one parameter fixed).
        SCCD_FF_HD inline void ext_segment(const Dirs& dr,
                                           const TC p[4][3],
                                           const bool fixed_is_s,
                                           const TC fixed,
                                           const TC lo,
                                           const TC hi,
                                           Ext& e) {
            ext_clear(e);
            TC X[3], v[kFun];
#pragma unroll
            for (int c = 0; c < 2; ++c) {
                const TC other = c ? hi : lo;
                eval_frame(p, fixed_is_s ? fixed : other, fixed_is_s ? other : fixed, X);
                functionals(dr, X, v);
                ext_add(e, v);
            }
        }

        /// Hull of F's functionals from A's and B's extremes at the two tau ends.
        SCCD_FF_HD inline void hull(const Ext a[2], const Ext b[2], TC lo[kFun], TC hi[kFun]) {
#pragma unroll
            for (int f = 0; f < kFun; ++f) {
                lo[f] = fmin(a[0].lo[f] - b[0].hi[f], a[1].lo[f] - b[1].hi[f]);
                hi[f] = fmax(a[0].hi[f] - b[0].lo[f], a[1].hi[f] - b[1].lo[f]);
            }
        }

        // ------------------------------------------------------------------
        // Preparation
        // ------------------------------------------------------------------

        /// Unit normal of a frame at (s, t), or zero where it degenerates.
        SCCD_FF_HD inline void normal_at(const TC p[4][3], const TC s, const TC t, TC n[3]) {
            TC ds[3], dt[3];
#pragma unroll
            for (int d = 0; d < 3; ++d) {
                ds[d] = (TC(1) - t) * (p[1][d] - p[0][d]) + t * (p[3][d] - p[2][d]);
                dt[d] = (TC(1) - s) * (p[2][d] - p[0][d]) + s * (p[3][d] - p[1][d]);
            }
            const TC m[3] = {ds[1] * dt[2] - ds[2] * dt[1], ds[2] * dt[0] - ds[0] * dt[2], ds[0] * dt[1] - ds[1] * dt[0]};
            const TC len = sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
            const TC inv = len > TC(0) ? TC(1) / len : TC(0);
#pragma unroll
            for (int d = 0; d < 3; ++d) n[d] = m[d] * inv;
        }

        /// The directions for splitting \p box: each patch's normal at the box's centre.
        SCCD_FF_HD inline void local_dirs(const Query& q, const Domain& box, Dirs& dr) {
            const TC tm = TC(0.5) * (box.lo[TAU] + box.hi[TAU]);
            TC p[4][3];
            frame_at(q.a, tm, p);
            normal_at(p, TC(0.5) * (box.lo[S1] + box.hi[S1]), TC(0.5) * (box.lo[T1] + box.hi[T1]), dr.n[0]);
            frame_at(q.b, tm, p);
            normal_at(p, TC(0.5) * (box.lo[S2] + box.hi[S2]), TC(0.5) * (box.lo[T2] + box.hi[T2]), dr.n[1]);
#pragma unroll
            for (int s = 0; s < 2; ++s) {
                dr.pad[s] = TC(16) * DBL_EPSILON *
                            (fabs(dr.n[s][0]) * q.M[0] + fabs(dr.n[s][1]) * q.M[1] + fabs(dr.n[s][2]) * q.M[2]);
            }
        }

        /**
         * \brief Fill the derived fields of \p q.
         *
         * \p tol is the root tolerance and \p ms the witness distance (0 for
         * roots only). The domain tolerances are TightInclusion's, extended to
         * five axes: the codomain tolerance shared out evenly (tol / 5 each),
         * divided by a bound on |dF/dx| along the axis over the whole step, and
         * capped as the other queries' (SCCD_MAX_TIME_TOL, SCCD_MAX_COORD_TOL).
         * A box no wider than them in every axis holds F to within tol.
         */
        SCCD_FF_HD inline void prepare(Query& q, const TC tol, const TC ms) {
            q.tol = tol;
            q.ms = ms;

            const TC eps = DBL_EPSILON;
            TC lip[kAxes] = {TC(0), TC(0), TC(0), TC(0), TC(0)};
#pragma unroll
            for (int d = 0; d < 3; ++d) {
                TC M = TC(0), va = TC(0), vb = TC(0);
#pragma unroll
                for (int k = 0; k < 4; ++k) {
#pragma unroll
                    for (int e = 0; e < 2; ++e) M = fmax(M, fmax(fabs(q.a[e][k][d]), fabs(q.b[e][k][d])));
                    va = fmax(va, fabs(q.a[1][k][d] - q.a[0][k][d]));
                    vb = fmax(vb, fabs(q.b[1][k][d] - q.b[0][k][d]));
                }
                q.M[d] = M;
                q.pad[d] = TC(12) * eps * M;
                // tau: dF/dtau is a convex combination of A's node motions minus
                // one of B's.
                lip[TAU] = fmax(lip[TAU], va + vb);

                // Patch parameters: dX/ds is a convex combination of the sides
                // along s, which are affine in tau: their extremes are at the
                // two ends of the step.
#pragma unroll
                for (int side = 0; side < 2; ++side) {
                    const TC(*x)[4][3] = side ? q.b : q.a;
                    TC ls = TC(0), lt = TC(0);
#pragma unroll
                    for (int e = 0; e < 2; ++e) {
                        ls = fmax(ls, fmax(fabs(x[e][1][d] - x[e][0][d]), fabs(x[e][3][d] - x[e][2][d])));
                        lt = fmax(lt, fmax(fabs(x[e][2][d] - x[e][0][d]), fabs(x[e][3][d] - x[e][1][d])));
                    }
                    lip[side ? S2 : S1] = fmax(lip[side ? S2 : S1], ls);
                    lip[side ? T2 : T1] = fmax(lip[side ? T2 : T1], lt);
                }
            }

            const TC axis_tol = tol / TC(kAxes);
#pragma unroll
            for (int k = 0; k < kAxes; ++k) {
                const TC cap = k == TAU ? TC(SCCD_MAX_TIME_TOL) : TC(SCCD_MAX_COORD_TOL);
                const TC raw = lip[k] > eps ? axis_tol / lip[k] : cap;
                q.dtol[k] = raw < cap ? raw : cap;
            }
        }

        // ------------------------------------------------------------------
        // Acceptance
        // ------------------------------------------------------------------

        /// Whether the hull may contain zero; \p inside says whether it lies
        /// within the rounding pad (TightInclusion's error box) in every coordinate.
        SCCD_FF_HD inline bool contains_zero(const Query& q,
                                             const Dirs& dr,
                                             const TC lo[kFun],
                                             const TC hi[kFun],
                                             bool& inside) {
            bool z = true;
#pragma unroll
            for (int d = 0; d < 3; ++d) z = z && (lo[d] <= q.pad[d]) && (hi[d] >= -q.pad[d]);
#pragma unroll
            for (int s = 0; s < 2; ++s) z = z && (lo[3 + s] <= dr.pad[s]) && (hi[3 + s] >= -dr.pad[s]);
            inside = true;
#pragma unroll
            for (int d = 0; d < 3; ++d) inside = inside && (lo[d] >= -q.pad[d]) && (hi[d] <= q.pad[d]);
            return z;
        }

        /// Whether the hull at one tau end of a box excludes zero.
        SCCD_FF_HD inline bool face_clear(const Query& q, const Dirs& dr, const Ext& a, const Ext& b) {
            bool clear = false;
#pragma unroll
            for (int d = 0; d < 3; ++d) {
                clear = clear || (a.lo[d] - b.hi[d] > q.pad[d]) || (a.hi[d] - b.lo[d] < -q.pad[d]);
            }
#pragma unroll
            for (int s = 0; s < 2; ++s) {
                clear = clear || (a.lo[3 + s] - b.hi[3 + s] > dr.pad[s]) || (a.hi[3 + s] - b.lo[3 + s] < -dr.pad[s]);
            }
            return clear;
        }

        /// Whether \p box is within the domain tolerance in every searched axis.
        template <bool Static>
        SCCD_FF_HD inline bool within_tol(const Query& q, const Domain& box) {
            bool w = true;
#pragma unroll
            for (int k = Static ? S1 : TAU; k < kAxes; ++k) w = w && (box.hi[k] - box.lo[k] <= q.dtol[k]);
            return w;
        }

        /// Whether F at the box's earliest time and parameter centre is within ms,
        /// and within SCCD_FF_WITNESS_RATIO of F there at tau = 0.
        SCCD_FF_HD inline bool witness(const Query& q, const Domain& box) {
            TC x[kAxes];
            x[TAU] = box.lo[TAU];
#pragma unroll
            for (int k = 1; k < kAxes; ++k) x[k] = TC(0.5) * (box.lo[k] + box.hi[k]);
            TC F[3], F0[3];
            eval_F(q, x, F);
            const TC f2 = F[0] * F[0] + F[1] * F[1] + F[2] * F[2];
            if (!(f2 <= q.ms * q.ms)) return false;
            x[TAU] = TC(0);
            eval_F(q, x, F0);
            const TC r = TC(SCCD_FF_WITNESS_RATIO);
            return f2 <= r * r * (F0[0] * F0[0] + F0[1] * F0[1] + F0[2] * F0[2]);
        }

        // ------------------------------------------------------------------
        // Splitting
        // ------------------------------------------------------------------

        /**
         * \brief The axis to split: TightInclusion's, the one with the largest
         * width / domain tolerance (time excluded in the static search), or
         * time for a box refused as a root at tau = 0 (kSplitTau), which is
         * already within tolerance and would otherwise be split forever in
         * space.
         */
        template <bool Static>
        SCCD_FF_HD inline int split_axis(const Query& q, const Domain& box) {
            if (!Static && (box.flags & kSplitTau)) return TAU;
            int best = Static ? S1 : TAU;
            TC r = (box.hi[best] - box.lo[best]) / q.dtol[best];
#pragma unroll
            for (int k = best + 1; k < kAxes; ++k) {
                const TC rk = (box.hi[k] - box.lo[k]) / q.dtol[k];
                if (rk > r) {
                    r = rk;
                    best = k;
                }
            }
            if (!Static && (box.flags & kClearStart) &&
                (box.hi[TAU] - box.lo[TAU]) / q.dtol[TAU] >= TC(SCCD_FF_TAU_BIAS) * r) {
                return TAU;
            }
            return best;
        }

        /**
         * \brief Extremes on one split plane, per tau end.
         *
         * For a tau split the plane is one time, and [0] holds A and [1] B. For a
         * patch-parameter split, [e] holds the split patch's extremes at the box's
         * tau end e over the plane's segment.
         */
        SCCD_FF_HD inline void plane_ext(const Query& q,
                                         const Dirs& dr,
                                         const Domain& box,
                                         const int axis,
                                         const TC value,
                                         const TC (*pa)[4][3],
                                         const TC (*pb)[4][3],
                                         Ext out[2]) {
            if (axis == TAU) {
                TC fa[4][3], fb[4][3];
                frame_at(q.a, value, fa);
                frame_at(q.b, value, fb);
                ext_rect(dr, fa, box.lo[S1], box.hi[S1], box.lo[T1], box.hi[T1], out[0]);
                ext_rect(dr, fb, box.lo[S2], box.hi[S2], box.lo[T2], box.hi[T2], out[1]);
                return;
            }
            const bool on_a = axis <= T1;
            const bool fixed_is_s = (axis == S1 || axis == S2);
            const int other = on_a ? (fixed_is_s ? T1 : S1) : (fixed_is_s ? T2 : S2);
#pragma unroll
            for (int e = 0; e < 2; ++e) {
                ext_segment(dr, on_a ? pa[e] : pb[e], fixed_is_s, value, box.lo[other], box.hi[other], out[e]);
            }
        }

        // ------------------------------------------------------------------
        // The queue: a binary min-heap on (earliest time, deeper first)
        // ------------------------------------------------------------------

        /// Whether \p a is visited before \p b.
        SCCD_FF_HD inline bool before(const Domain& a, const Domain& b) {
            return a.lo[TAU] < b.lo[TAU] || (a.lo[TAU] == b.lo[TAU] && a.depth > b.depth);
        }

        SCCD_FF_HD inline void heap_push(Domain* const h, int& n, const Domain& x) {
            int i = n++;
            while (i > 0) {
                const int parent = (i - 1) >> 1;
                if (!before(x, h[parent])) break;
                h[i] = h[parent];
                i = parent;
            }
            h[i] = x;
        }

        SCCD_FF_HD inline Domain heap_pop(Domain* const h, int& n) {
            const Domain top = h[0];
            const Domain last = h[--n];
            int i = 0;
            for (;;) {
                int c = 2 * i + 1;
                if (c >= n) break;
                if (c + 1 < n && before(h[c + 1], h[c])) ++c;
                if (!before(h[c], last)) break;
                h[i] = h[c];
                i = c;
            }
            if (n > 0) h[i] = last;
            return top;
        }

        /// Outcome of one split.
        enum Step : int { kContinue = 0, kFull = 1 };

        /// Where split_box puts the sub-boxes it keeps. The host's searches hold
        /// a query's boxes in a heap (by time) or a stack (static); the device's
        /// take the children of one split and share them out (sccd_narrowphase_ff.cu).
        struct HeapSink {
            Domain* q;
            int& n;
            SCCD_FF_HD bool full() const { return n >= kQueueCap; }
            SCCD_FF_HD TC earliest() const { return n > 0 ? q[0].lo[TAU] : TC(DBL_MAX); }
            SCCD_FF_HD void push(const Domain& b) { heap_push(q, n, b); }
        };

        struct StackSink {
            Domain* q;
            int& n;
            SCCD_FF_HD bool full() const { return n >= kQueueCap; }
            SCCD_FF_HD TC earliest() const { return TC(DBL_MAX); }
            SCCD_FF_HD void push(const Domain& b) { q[n++] = b; }
        };

        /**
         * \brief Split \p box, accept the sub-boxes that qualify (lowering \p t to
         * their earliest time and recording the box in \p accepted), queue the
         * others.
         *
         * Static: the first acceptance ends the search (returned through \p t =
         * 0 and \p accepted). Returns kFull when \p sink could not take a
         * sub-box; then \p t and \p accepted hold what to report.
         */
        template <bool Static, class Sink>
        SCCD_FF_HD inline Step split_box(const Query& q,
                                         const Domain& box,
                                         const int depth_limit,
                                         TC& t,
                                         Sink& sink,
                                         Domain& accepted,
                                         bool& found) {
            const int axis = split_axis<Static>(q, box);

            // The midpoint, exact for the dyadic box ends the search makes. When
            // it no longer separates them the box is as small as the format
            // allows: accept it, as at the depth limit.
            TC samples[3];
            samples[0] = box.lo[axis];
            samples[1] = TC(0.5) * (box.lo[axis] + box.hi[axis]);
            samples[2] = box.hi[axis];
            if (!(samples[0] < samples[1] && samples[1] < samples[2])) {
                if (Static || box.lo[TAU] < t) {
                    t = box.lo[TAU];
                    accepted = box;
                    accepted.flags = kRoot;
                    found = true;
                }
                return Static ? kFull : kContinue;
            }

            Dirs dr;
            local_dirs(q, box, dr);

            // The frames at the box's two tau ends, and the extremes of the
            // patch that is not split, shared by all sub-boxes.
            TC pa[2][4][3], pb[2][4][3];
            Ext fixed_ext[2];
            if (axis != TAU) {
                const bool on_a = axis <= T1;
#pragma unroll
                for (int e = 0; e < 2; ++e) {
                    const TC te = e ? box.hi[TAU] : box.lo[TAU];
                    frame_at(q.a, te, pa[e]);
                    frame_at(q.b, te, pb[e]);
                    if (on_a) {
                        ext_rect(dr, pb[e], box.lo[S2], box.hi[S2], box.lo[T2], box.hi[T2], fixed_ext[e]);
                    } else {
                        ext_rect(dr, pa[e], box.lo[S1], box.hi[S1], box.lo[T1], box.hi[T1], fixed_ext[e]);
                    }
                }
            }

            Ext plane_lo[2], plane_hi[2];
            bool have_lo = false;

            for (int k = 0; k < 2; ++k) {
                const TC smin = samples[k];
                const TC smax = samples[k + 1];
                const TC tt_min = (axis == TAU) ? smin : box.lo[TAU];
                if (!Static && tt_min >= t) {
                    have_lo = false;
                    continue;
                }
                if (!have_lo) plane_ext(q, dr, box, axis, smin, pa, pb, plane_lo);
                plane_ext(q, dr, box, axis, smax, pa, pb, plane_hi);
                have_lo = true;

                Ext ea[2], eb[2];
                if (axis == TAU) {
                    ea[0] = plane_lo[0];
                    eb[0] = plane_lo[1];
                    ea[1] = plane_hi[0];
                    eb[1] = plane_hi[1];
                } else if (axis <= T1) {
#pragma unroll
                    for (int e = 0; e < 2; ++e) {
                        ea[e] = plane_lo[e];
                        ext_union(ea[e], plane_hi[e]);
                        eb[e] = fixed_ext[e];
                    }
                } else {
#pragma unroll
                    for (int e = 0; e < 2; ++e) {
                        eb[e] = plane_lo[e];
                        ext_union(eb[e], plane_hi[e]);
                        ea[e] = fixed_ext[e];
                    }
                }
                // The next sub-box's lower plane is this one's upper plane.
                plane_lo[0] = plane_hi[0];
                plane_lo[1] = plane_hi[1];

                TC fmn[kFun], fmx[kFun];
                hull(ea, eb, fmn, fmx);
                bool inside = false;
                if (!contains_zero(q, dr, fmn, fmx, inside)) continue;

                Domain sub = box;
                sub.lo[axis] = smin;
                sub.hi[axis] = smax;
                sub.depth = box.depth + 1;
                sub.flags = 0;

                // TightInclusion's acceptance: the box is within the domain
                // tolerances, or its hull within the rounding pad.
                const bool root = inside || within_tol<Static>(q, sub);
                int accept = 0;
                if (Static) {
                    accept = root ? kRoot : 0;
                } else {
                    if (root && tt_min > TC(0)) accept = kRoot;
                    if (!accept && q.ms > TC(0) && witness(q, sub)) accept = kWitness;
                    // Refused at the start of the step (no_zero_toi): refine time.
                    if (!accept && root) sub.flags = kSplitTau;
                    // Its first instant is clear: any root is later; prefer time.
                    if (!accept && !root && SCCD_FF_TAU_BIAS > 0 && face_clear(q, dr, ea[0], eb[0])) {
                        sub.flags = kClearStart;
                    }
                }
                if (!accept && sub.depth > depth_limit) accept = kExhausted;

                if (accept) {
                    if (Static || tt_min < t) {
                        t = tt_min;
                        accepted = sub;
                        accepted.flags = accept;
                        found = true;
                    }
                    if (Static) return kFull;  // done: intersects
                    continue;
                }

                if (sink.full()) {
                    // Every box queued, and this one, is unresolved; the time
                    // search visits them by their start, so the earliest start
                    // among them is no later than any contact they hold.
                    TC first = tt_min;
                    if (!Static) first = fmin(first, sink.earliest());
                    if (Static || first < t) {
                        t = first;
                        accepted = sub;
                        accepted.flags = kExhausted;
                        found = true;
                    }
                    return kFull;
                }
                sink.push(sub);
            }
            return kContinue;
        }

        SCCD_FF_HD inline Domain root_domain(const TC t_hi) {
            Domain root;
            root.lo[TAU] = TC(0);
            root.hi[TAU] = t_hi;
#pragma unroll
            for (int k = 1; k < kAxes; ++k) {
                root.lo[k] = TC(0);
                root.hi[k] = TC(1);
            }
            root.depth = 0;
            root.flags = 0;
            return root;
        }

        /**
         * \brief Earliest time of contact of the two patches of \p q in [0, t_max].
         *
         * \p q must have been prepared; \p queue holds kQueueCap boxes. Returns
         * whether a contact was found; then \p t is its time and \p box the
         * accepted box (its flags say how: kRoot, kWitness or kExhausted).
         */
        SCCD_FF_HD inline int scaled_depth(const int max_depth, const int axes) {
            // max_depth is in the units of the three-axis queries (vertex-face,
            // edge-edge, vertex-quad): bisections that halve each axis
            // max_depth / 3 times. Here that takes axes / 3 times as many.
            const int d = (int)(((long long)max_depth * axes + 2) / 3);
            return d < kMaxDepth ? d : kMaxDepth;
        }

        SCCD_FF_HD inline bool find_root(const Query& q,
                                         const int max_depth,
                                         const TC t_max,
                                         Domain* const queue,
                                         TC& t,
                                         Domain& box_out) {
            const int limit = scaled_depth(max_depth, kAxes);
            t = t_max;
            int n = 0;
            queue[n++] = root_domain(fmin(t_max, TC(1)));

            bool found = false;
            int splits = 0;
            while (n > 0) {
                // Best first: nothing left starts before the contact found.
                if (queue[0].lo[TAU] >= t) break;
                if (splits++ >= kMaxBoxes) {
                    // Out of budget: the earliest unresolved start.
                    t = queue[0].lo[TAU];
                    box_out = queue[0];
                    box_out.flags = kExhausted;
                    return true;
                }
                Domain box = heap_pop(queue, n);
                box.hi[TAU] = fmin(box.hi[TAU], t);
                HeapSink sink{queue, n};
                if (split_box<false>(q, box, limit, t, sink, box_out, found) == kFull) break;
            }
            return found;
        }

        /**
         * \brief Whether the two patches of \p q, taken at the start of the step,
         * intersect within tol (kIntersects), are clear (kClear) or could not be
         * told apart within the budget (kUndecided). \p q.a[1] and \p q.b[1] must
         * equal \p q.a[0] and \p q.b[0].
         */
        SCCD_FF_HD inline Intersection find_intersection(const Query& q,
                                                         const int max_depth,
                                                         Domain* const queue,
                                                         Domain& box_out) {
            const int limit = scaled_depth(max_depth, kAxes - 1);
            TC t = TC(0);
            int n = 0;
            queue[n++] = root_domain(TC(0));
            bool found = false;
            int splits = 0;
            while (n > 0) {
                if (splits++ >= kMaxBoxes) return kUndecided;
                const Domain box = queue[--n];
                StackSink sink{queue, n};
                if (split_box<true>(q, box, limit, t, sink, box_out, found) == kFull) {
                    return (found && (box_out.flags & kRoot)) ? kIntersects : kUndecided;
                }
            }
            return kClear;
        }

        // ------------------------------------------------------------------
        // Classification
        // ------------------------------------------------------------------

        /**
         * \brief Closest points of the two patches at time \p tau, from \p x
         * (s1, t1, s2, t2), over the closed squares: projected Gauss-Newton on
         * |F|^2 with the bound-constrained variables held. A handful of steps
         * from inside a small accepted box; the result only names features.
         */
        SCCD_FF_HD inline void closest_params(const Query& q, const TC tau, TC x[4]) {
            TC pa[4][3], pb[4][3];
            frame_at(q.a, tau, pa);
            frame_at(q.b, tau, pb);
            for (int it = 0; it < 12; ++it) {
                TC XA[3], XB[3], J[3][4];
                eval_frame(pa, x[0], x[1], XA);
                eval_frame(pb, x[2], x[3], XB);
#pragma unroll
                for (int d = 0; d < 3; ++d) {
                    J[d][0] = (TC(1) - x[1]) * (pa[1][d] - pa[0][d]) + x[1] * (pa[3][d] - pa[2][d]);
                    J[d][1] = (TC(1) - x[0]) * (pa[2][d] - pa[0][d]) + x[0] * (pa[3][d] - pa[1][d]);
                    J[d][2] = -((TC(1) - x[3]) * (pb[1][d] - pb[0][d]) + x[3] * (pb[3][d] - pb[2][d]));
                    J[d][3] = -((TC(1) - x[2]) * (pb[2][d] - pb[0][d]) + x[2] * (pb[3][d] - pb[1][d]));
                }
                TC F[3], g[4], H[4][4];
#pragma unroll
                for (int d = 0; d < 3; ++d) F[d] = XA[d] - XB[d];
                TC trace = TC(0);
#pragma unroll
                for (int i = 0; i < 4; ++i) {
                    g[i] = J[0][i] * F[0] + J[1][i] * F[1] + J[2][i] * F[2];
#pragma unroll
                    for (int j = 0; j < 4; ++j) H[i][j] = J[0][i] * J[0][j] + J[1][i] * J[1][j] + J[2][i] * J[2][j];
                    trace += H[i][i];
                }
                // Free variables: not at a bound the gradient pushes against.
                bool free_[4];
#pragma unroll
                for (int i = 0; i < 4; ++i) free_[i] = !((x[i] <= TC(0) && g[i] > TC(0)) || (x[i] >= TC(1) && g[i] < TC(0)));
                const TC mu = TC(1e-12) * trace + DBL_MIN;
#pragma unroll
                for (int i = 0; i < 4; ++i) {
#pragma unroll
                    for (int j = 0; j < 4; ++j) {
                        if (!free_[i] || !free_[j]) H[i][j] = (i == j) ? TC(1) : TC(0);
                    }
                    if (free_[i]) H[i][i] += mu;
                    g[i] = free_[i] ? -g[i] : TC(0);
                }
                // H d = g by Gaussian elimination (symmetric positive definite).
#pragma unroll
                for (int k = 0; k < 4; ++k) {
                    const TC inv = TC(1) / H[k][k];
                    for (int i = k + 1; i < 4; ++i) {
                        const TC f = H[i][k] * inv;
                        for (int j = k; j < 4; ++j) H[i][j] -= f * H[k][j];
                        g[i] -= f * g[k];
                    }
                }
                TC dx[4];
                for (int k = 3; k >= 0; --k) {
                    TC r = g[k];
                    for (int j = k + 1; j < 4; ++j) r -= H[k][j] * dx[j];
                    dx[k] = r / H[k][k];
                }
                TC step = TC(0);
#pragma unroll
                for (int i = 0; i < 4; ++i) {
                    const TC xi = fmin(TC(1), fmax(TC(0), x[i] + dx[i]));
                    step = fmax(step, fabs(xi - x[i]));
                    x[i] = xi;
                }
                if (step < TC(1e-12)) break;
            }
        }

        /// Feature of one patch holding a contact.
        enum Feature : int { VERTEX = 0, EDGE = 1, FACE = 2 };

        /**
         * \brief The feature of a patch at parameters (s, t) of its square:
         * within \p ptol of a corner, a vertex; of a side, an edge; else the face.
         *
         * \p index is the lexicographic corner for a vertex, and for an edge its
         * side: 0 = (t = 0: corners 0 1), 1 = (s = 1: 1 3), 2 = (t = 1: 2 3),
         * 3 = (s = 0: 0 2).
         */
        SCCD_FF_HD inline Feature feature_at(const TC s, const TC t, const TC ptol, int& index) {
            const bool s0 = s <= ptol, s1 = s >= TC(1) - ptol, t0 = t <= ptol, t1 = t >= TC(1) - ptol;
            const bool on_s = s0 || s1, on_t = t0 || t1;
            if (on_s && on_t) {
                index = (s0 ? 0 : 1) + (t0 ? 0 : 2);
                return VERTEX;
            }
            if (on_t) {
                index = t0 ? 0 : 2;
                return EDGE;
            }
            if (on_s) {
                index = s0 ? 3 : 1;
                return EDGE;
            }
            index = 0;
            return FACE;
        }

        /// Lexicographic corners of the side index of feature_at.
        SCCD_FF_HD inline void side_corners(const int side, int& c0, int& c1) {
            switch (side) {
                case 0: c0 = 0; c1 = 1; break;
                case 1: c0 = 1; c1 = 3; break;
                case 2: c0 = 2; c1 = 3; break;
                default: c0 = 0; c1 = 2; break;
            }
        }

        /**
         * \brief Packed class of a contact: per patch (A in the low nibble, B in
         * the high one) the feature in bits 0-1 and its index in bits 2-3.
         * kNoContact (0xFF) for none.
         */
        SCCD_FF_HD inline uint8_t pack_class(const Feature fa, const int ia, const Feature fb, const int ib) {
            return (uint8_t)(((unsigned)fa | ((unsigned)ia << 2)) | (((unsigned)fb | ((unsigned)ib << 2)) << 4));
        }

        SCCD_FF_HD inline void unpack_class(const uint8_t c, Feature& fa, int& ia, Feature& fb, int& ib) {
            fa = (Feature)(c & 3u);
            ia = (int)((c >> 2) & 3u);
            fb = (Feature)((c >> 4) & 3u);
            ib = (int)((c >> 6) & 3u);
        }

        /// Parameter tolerance for naming the features of a contact.
        constexpr TC kFeatureTol = TC(1e-4);

        /**
         * \brief The class of the contact the search accepted in \p box: the
         * features of the two patches' closest points at the box's earliest
         * time, refined from the box's centre. A contact the search did not
         * locate (out of work) is the two faces.
         */
        SCCD_FF_HD inline uint8_t contact_class(const Query& q, const Domain& box) {
            if (box.flags & kExhausted) return pack_class(FACE, 0, FACE, 0);
            TC x[4];
#pragma unroll
            for (int k = 0; k < 4; ++k) x[k] = TC(0.5) * (box.lo[1 + k] + box.hi[1 + k]);
            closest_params(q, box.lo[TAU], x);
            int ia, ib;
            const Feature fa = feature_at(x[0], x[1], kFeatureTol, ia);
            const Feature fb = feature_at(x[2], x[3], kFeatureTol, ib);
            return pack_class(fa, ia, fb, ib);
        }

        /// Kinds of typed contacts (the numbering of the vertex-face and edge-edge queries' pairs, extended).
        enum ContactKind : int { kNone = -1, kVertexFace = 0, kEdgeEdge = 1, kEdgeFace = 2, kFaceFace = 3 };

        /**
         * \brief The typed contact between quads \p fa and \p fb named by \p c
         * (contact_class).
         *
         * Returns the kind and sets the ids: vertex-face (node, face), edge-edge
         * (lower edge, higher edge), edge-face (edge, face), face-face (fa, fb).
         * A vertex of either quad, against anything of the other, is that vertex
         * against the other face: the vertex-face pair is the one that holds it.
         * \p q0..q3 are the lexicographic node rows of the quads (stride 1) and
         * \p e0..e3 their edges, by the side numbering of feature_at.
         */
        template <typename I>
        SCCD_FF_HD inline int typed_contact(const uint8_t c,
                                            const I fa,
                                            const I fb,
                                            const I* const* const quads,
                                            const I* const* const face_edges,
                                            I& first,
                                            I& second) {
            if (c == kNoContact) return kNone;
            Feature ka, kb;
            int ia, ib;
            unpack_class(c, ka, ia, kb, ib);
            if (ka == VERTEX) {
                first = quads[ia][fa];
                second = fb;
                return kVertexFace;
            }
            if (kb == VERTEX) {
                first = quads[ib][fb];
                second = fa;
                return kVertexFace;
            }
            if (ka == EDGE && kb == EDGE) {
                const I ea = face_edges[ia][fa], eb = face_edges[ib][fb];
                first = ea < eb ? ea : eb;
                second = ea < eb ? eb : ea;
                return kEdgeEdge;
            }
            if (ka == EDGE) {
                first = face_edges[ia][fa];
                second = fb;
                return kEdgeFace;
            }
            if (kb == EDGE) {
                first = face_edges[ib][fb];
                second = fa;
                return kEdgeFace;
            }
            first = fa < fb ? fa : fb;
            second = fa < fb ? fb : fa;
            return kFaceFace;
        }

    }  // namespace ff
}  // namespace sccd

SCCD_FP_STRICT_END

#endif  // SCCD_ROOTFINDER_FF_HPP
