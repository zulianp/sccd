#include "sccd_narrowphase.cuh"

#include <stdint.h>
#include <stdlib.h>

#include <cassert>
#include <cstdio>
#include <climits>
#include <limits>
#include <type_traits>
#include <algorithm>
#include <vector>

// For SCCD_MAX_TIME_TOL / SCCD_MAX_COORD_TOL, the caps the domain tolerances
// share with the host. They must be the same numbers on both sides or the two
// searches terminate at different depths.
#include "sccd_tolerance.hpp"

#include <thrust/device_ptr.h>
#include <thrust/extrema.h>
#include <thrust/functional.h>
#include <thrust/memory.h>
#include <thrust/reduce.h>

#include "sccd_cuda_base.cuh"
#include "sccd_device_workspace.cuh"
#include "sccd_narrowphase_mode.hpp"
#include "sccd_device_dfs_stack.cuh"
#include "sccd_reduce.cuh"


#ifndef SCCD_NP_THREADS_PER_BLOCK
#define SCCD_NP_THREADS_PER_BLOCK 128
#endif

#ifndef SCCD_CUDA_ADAPTIVE_SPLIT
#define SCCD_CUDA_ADAPTIVE_SPLIT 1
#endif

// How many boxes one block takes off the global stack per launch. Bounded only
// so a pathological run cannot spin a block forever; the host loop relaunches
// while anything remains, so lowering this costs rounds but never correctness.
// Shared-stack depth below which the best-first reorder is skipped. Only read
// when SCCD_NP_BEST_FIRST is defined.
//
// 1 means "never skip", which is the configuration that has actually been
// measured. 8 and 32 were tried and read *slower* on cloth-ball, which is the
// wrong sign for a knob that removes work -- but the timing at that workload size
// is not resolvable (see wip/CUDA_NARROWPHASE_PLAN.md), so that is an unexplained
// sample rather than a result. Left as a knob for when there is a workload big
// enough to tune against.
#ifndef SCCD_NP_BEST_FIRST_MIN_TOP
#define SCCD_NP_BEST_FIRST_MIN_TOP 1
#endif

#ifndef SCCD_NP_DRAIN_PER_BLOCK
#define SCCD_NP_DRAIN_PER_BLOCK 4096
#endif

// Levels of breadth-first bisection used to seed a block on the conservative
// path. Enough to fill 128 threads when the tree branches (2^7), with headroom;
// a tree too narrow to fill the block in this many levels is handed to the DFS
// rather than pursued single-file here.
// Levels of breadth-first bisection used to seed a block on the conservative
// path. 7 levels is enough to fill 128 threads when the tree branches; the extra
// is headroom for levels that prune. A tree too narrow to fill the block within
// this many levels is handed to the DFS rather than pursued single-file here.
#ifndef SCCD_NP_RAMP_LEVELS
#define SCCD_NP_RAMP_LEVELS 12
#endif

// How many times a batch may be regrown and rerun before the driver gives up.
// See the comment at the retry site: giving up keeps the result conservative,
// where spinning does not keep it finite.
#ifndef SCCD_NP_MAX_RETRY_ROUNDS
#define SCCD_NP_MAX_RETRY_ROUNDS 32
#endif

// The drain loop reads its write cursor back after every launch, and once the
// queue is empty reads the overflow counter with a second blocking copy. The
// three counters are adjacent words, so one 12-byte copy can serve both: the
// last cursor read already follows the last launch. On MI300A a blocking copy
// costs tens of microseconds of host latency, paid twice per narrow-phase call
// (vertex-face and edge-edge). On by default for HIP and CUDA alike; 0 restores
// the two copies.
#ifndef SCCD_NP_FUSED_COUNTER_READ
#define SCCD_NP_FUSED_COUNTER_READ 1
#endif

// Without a bound, nvcc budgets registers for the largest block it must support
// rather than the 128 threads these kernels are always launched with, and it is
// free to let the register count drift between toolkit versions. Stating the
// block size costs nothing and pins that down.
//
// The second argument -- a minimum number of resident blocks per SM -- is the
// occupancy/spill tuning knob and is deliberately NOT set by default: these
// kernels inline adaptive_split_longest_axis, which is large, and forcing the
// budget down would trade a visible occupancy number for invisible local-memory
// spills. Set SCCD_NP_MIN_BLOCKS_PER_SM only against a measured -Xptxas -v run
// on the target architecture (see SCCD_CUDA_VERBOSE_PTXAS).
//
// HIP reads a second argument as a minimum number of waves per execution unit,
// which is a different quantity, so it is not passed there.
// SCCD_NP_HIP_MIN_WAVES_PER_EU is that HIP quantity: set, the compiler caps the
// registers so that many waves fit on each SIMD (4 waves allow 128 VGPRs, 5
// allow 96). Unset by default, as on CUDA, for the same spill risk.
#if defined(SCCD_NP_MIN_BLOCKS_PER_SM) && !defined(SCCD_ENABLE_HIP)
#define SCCD_NP_LAUNCH_BOUNDS(N) __launch_bounds__(N, SCCD_NP_MIN_BLOCKS_PER_SM)
#elif defined(SCCD_NP_HIP_MIN_WAVES_PER_EU) && defined(SCCD_ENABLE_HIP)
#define SCCD_NP_LAUNCH_BOUNDS(N) __launch_bounds__(N, SCCD_NP_HIP_MIN_WAVES_PER_EU)
#else
#define SCCD_NP_LAUNCH_BOUNDS(N) __launch_bounds__(N)
#endif

namespace sccd {
    namespace device {

        /**
         * \brief atomicMin on a T-typed time of impact, from a double the search
         *        computed, rounding the narrowing DOWN.
         *
         * Round-to-nearest is wrong here. Narrowing a double time of impact to
         * float can round *up*, which would publish a value later than the one
         * the search actually proved -- and a time of impact later than the truth
         * is the failure this whole kernel exists to prevent. Rounding toward
         * negative infinity can only report earlier, which is always safe.
         *
         * Returns the running minimum, widened back to double.
         */
        template <typename T>
        static inline __device__ double atomic_min_toi(T* const address, const double value);

        // The global bound through the hardware double min, read first
        // (atomic_min_test_first). On an MI300A (ROCm 6.4.1, two repeats) the
        // earliest-impact narrow phase ran 1.97x / 1.29x / 1.01x faster on
        // armadillo-rollers / cloth-funnel / puffer-ball than with the CAS loop,
        // and the per-pair narrow phase the same as before. On by default where
        // HIP has the hardware min; define it to 0 for the loop everywhere. The
        // address is the caller's output, which may be fine-grained memory, so
        // narrow_phase_generic hands the kernels an internal coarse-grained
        // buffer whenever the output is not plain device memory.
#ifndef SCCD_HIP_HW_ATOMIC_MIN_GLOBAL
#define SCCD_HIP_HW_ATOMIC_MIN_GLOBAL 1
#endif
#define SCCD_NP_TOI_HW_MIN (SCCD_HIP_HW_ATOMIC_MIN_GLOBAL && SCCD_HIP_HAS_UNSAFE_ATOMIC_MIN)

        template <>
        inline __device__ double atomic_min_toi<double>(double* const address, const double value) {
#if SCCD_NP_TOI_HW_MIN
            return device::atomic_min_test_first(address, value);
#else
            return device::atomic_min(address, value);
#endif
        }

        template <>
        inline __device__ double atomic_min_toi<float>(float* const address, const double value) {
            return (double)device::atomic_min(address, __double2float_rd(value));
        }

        /**
         * \brief The scalar type the narrow-phase search computes in: always double.
         *
         * The conservativeness argument rests on TightInclusion's numerical error
         * bound and on tolerances derived from it, and single precision is not
         * accurate enough to carry them: measured on GH200, the float search
         * reported nine times of impact later than the true root on
         * armadillo-rollers, which is an invariant violation.
         *
         * The template parameter T stays the *storage* type. Geometry is read as
         * T and widened on load, which is exact, so a float caller keeps float
         * buffers and gets a float time of impact -- only the search itself is
         * double. The host kernel does the same thing:
         * sccd_vnarrowphase_ti.hpp opens with `using T_HP = double`.
         */
        using TC = double;

        // Corner-evaluation counter, for answering "is the gap work or cost?".
        //
        // Compiled out unless SCCD_NP_COUNT_BOXES is defined, so the shipped
        // kernel is untouched -- it is a diagnostic, and one that changes what it
        // measures: a global atomicAdd on every evaluation serialises the kernel,
        // so an instrumented build's *timings* mean nothing. Only the counts do.
#ifdef SCCD_NP_COUNT_BOXES
        __device__ unsigned long long g_np_evals = 0;
        // Per-query counts, so the mean can be taken apart. Null unless the
        // driver allocated it for this call.
        __device__ unsigned long long* g_np_perq = nullptr;
        // Boxes by DFS level, and how many were accepted only because the depth
        // cap forced it. Together these say whether the search converges: a
        // converging search empties out well before the cap and almost never
        // accepts at it.
        __device__ unsigned long long g_np_level[80] = {0};
        __device__ unsigned long long g_np_depth_accept = 0;
        // Where pushed boxes land: the block's shared stack, the shared global
        // queue when that is full, or nowhere when the queue is full too. Says
        // whether the flush-and-drain machinery is being exercised at all.
        __device__ unsigned long long g_np_push_shared = 0;
        __device__ unsigned long long g_np_push_global = 0;
        __device__ unsigned long long g_np_push_lost = 0;
        // Boxes this side evaluated and then discarded because the bound had
        // already passed them. The host never counts these: it drops such a box
        // in its refill loop, before it is classified and before its tick. So
        // `corner_evals - bound_killed` is the count that means the same thing on
        // both machines, and the raw `corner_evals` overstates the device.
        __device__ unsigned long long g_np_bound_killed = 0;
        // Occupancy of a block's own threads, iteration by iteration. The loop
        // already reduces `active` across the block to decide when to stop; this
        // accumulates it. Divided by the iteration count it gives the mean number
        // of the N threads that had a box in hand, which is what a divergence
        // bound looks like from the inside: three __syncthreads() per iteration
        // and everyone waiting for the deepest thread.
        __device__ unsigned long long g_np_active_sum = 0;
        __device__ unsigned long long g_np_iters = 0;
#define SCCD_NP_ACTIVE_TICK(n)                                                \
    do {                                                                       \
        if (threadIdx.x == 0) {                                                \
            atomicAdd(&g_np_active_sum, (unsigned long long)(n));              \
            atomicAdd(&g_np_iters, 1ull);                                      \
        }                                                                      \
    } while (0)
#define SCCD_NP_BOUND_KILL_TICK() atomicAdd(&g_np_bound_killed, 1ull)
#define SCCD_NP_EVAL_TICK() atomicAdd(&g_np_evals, 1ull)
#define SCCD_NP_PERQ_TICK(qid, n)                                             \
    do {                                                                      \
        if (g_np_perq != nullptr && (qid) >= 0) {                             \
            atomicAdd(&g_np_perq[(qid)], (unsigned long long)(n));            \
        }                                                                     \
    } while (0)
#else
#define SCCD_NP_EVAL_TICK() ((void)0)
#define SCCD_NP_BOUND_KILL_TICK() ((void)0)
#define SCCD_NP_ACTIVE_TICK(n) ((void)0)
#define SCCD_NP_PERQ_TICK(qid, n) ((void)0)
#endif
        template <bool is_vf, typename T>
        static inline __device__ bool is_domain_valid(const Domain<T>& domain,
                                                      const T toi,
                                                      const T* const SCCD_RESTRICT tols) {
            if constexpr (is_vf) {
                return domain.tlower < toi && (domain.ulower + domain.vlower < 1 + tols[1] + tols[2]);
            } else {
                return domain.tlower < toi;
            }
        }

        /**
         * \brief Per-axis domain tolerances for an edge-edge query.
         *
         * A direct transcription of the host's
         * `compute_edge_edge_tolerance_soa`, which is itself written from
         * TightInclusion's `compute_edge_edge_tolerances`. The three axes get
         * three different denominators -- the maximum L-infinity displacement of
         * the eight difference-function corners along t, along u, and along v --
         * and each quotient is capped, because an axis with (near) no motion
         * divides by ~0 and would otherwise yield an infinite tolerance that
         * accepts the root box on sight.
         *
         * The version this replaces came from the SymPy generator and computed
         * only two denominators, assigning them (dl, dl, edge0). So `tol1` was
         * the *t* tolerance and `tol2` the *u* tolerance, and the v denominator
         * was never computed at all. Measured on a cloth-funnel query, that made
         * tol1 286x too large. Nothing unsafe follows -- a larger domain
         * tolerance only accepts sooner, which is the conservative direction, and
         * every gate stayed green -- but the split rule picks the axis with the
         * largest width/tolerance ratio, so a u tolerance 286x too large starves
         * the u axis of splits. The search then refines t and v against a u
         * interval pinned at full width and never converges.
         */
        template <typename T, typename Vec4>
        static inline __device__ void compute_edge_edge_tolerance(const T codomain_tol,
                                                                  const Vec4 sx,
                                                                  const Vec4 sy,
                                                                  const Vec4 sz,
                                                                  const Vec4 ex,
                                                                  const Vec4 ey,
                                                                  const Vec4 ez,
                                                                  T* const SCCD_RESTRICT tol0,
                                                                  T* const SCCD_RESTRICT tol1,
                                                                  T* const SCCD_RESTRICT tol2) {
            // The eight corners of the (t, u, v) cube through the difference
            // function, named as in TightInclusion: p<t><u><v>.
            const T p000[3] = {sx.x - sx.z, sy.x - sy.z, sz.x - sz.z};
            const T p001[3] = {sx.x - sx.w, sy.x - sy.w, sz.x - sz.w};
            const T p010[3] = {sx.y - sx.z, sy.y - sy.z, sz.y - sz.z};
            const T p011[3] = {sx.y - sx.w, sy.y - sy.w, sz.y - sz.w};
            const T p100[3] = {ex.x - ex.z, ey.x - ey.z, ez.x - ez.z};
            const T p101[3] = {ex.x - ex.w, ey.x - ey.w, ez.x - ez.w};
            const T p110[3] = {ex.y - ex.z, ey.y - ey.z, ez.y - ez.z};
            const T p111[3] = {ex.y - ex.w, ey.y - ey.w, ez.y - ez.w};

            auto linf = [](const T a[3], const T b[3]) {
                return device::max<T>(device::abs<T>(b[0] - a[0]),
                                      device::max<T>(device::abs<T>(b[1] - a[1]),
                                                     device::abs<T>(b[2] - a[2])));
            };
            auto max4 = [&](const T a0[3], const T a1[3], const T a2[3], const T a3[3],
                            const T b0[3], const T b1[3], const T b2[3], const T b3[3]) {
                return device::max<T>(device::max<T>(linf(a0, b0), linf(a1, b1)),
                                      device::max<T>(linf(a2, b2), linf(a3, b3)));
            };

            const T dl = T(3) * max4(p000, p001, p011, p010, p100, p101, p111, p110);
            const T edge0 = T(3) * max4(p000, p100, p101, p001, p010, p110, p111, p011);
            const T edge1 = T(3) * max4(p000, p100, p110, p010, p001, p101, p111, p011);

            auto clamp_tol = [](const T v, const T cap) { return (v < cap) ? v : cap; };
            *tol0 = clamp_tol(codomain_tol / dl, T(SCCD_MAX_TIME_TOL));
            *tol1 = clamp_tol(codomain_tol / edge0, T(SCCD_MAX_COORD_TOL));
            *tol2 = clamp_tol(codomain_tol / edge1, T(SCCD_MAX_COORD_TOL));
        }

        template <typename T, typename Vec4>
        static inline __device__ void compute_face_vertex_tolerance(const T codomain_tol,
                                                                    const Vec4 sx,
                                                                    const Vec4 sy,
                                                                    const Vec4 sz,
                                                                    const Vec4 ex,
                                                                    const Vec4 ey,
                                                                    const Vec4 ez,
                                                                    T* const SCCD_RESTRICT tol0,
                                                                    T* const SCCD_RESTRICT tol1,
                                                                    T* const SCCD_RESTRICT tol2) {
            const T v0sx = sx.x;
            const T v0sy = sy.x;
            const T v0sz = sz.x;

            const T v1sx = sx.y;
            const T v1sy = sy.y;
            const T v1sz = sz.y;

            const T v2sx = sx.z;
            const T v2sy = sy.z;
            const T v2sz = sz.z;

            const T v3sx = sx.w;
            const T v3sy = sy.w;
            const T v3sz = sz.w;

            const T v0ex = ex.x;
            const T v0ey = ey.x;
            const T v0ez = ez.x;

            const T v1ex = ex.y;
            const T v1ey = ey.y;
            const T v1ez = ez.y;

            const T v2ex = ex.z;
            const T v2ey = ey.z;
            const T v2ez = ez.z;

            const T v3ex = ex.w;
            const T v3ey = ey.w;
            const T v3ez = ez.w;

            const T ssa0 = v0ex - v0sx;
            const T ssa1 = -v2ex;
            const T ssa2 = ssa0 + v2sx;
            const T ssa3 = -v3ex;
            const T ssa4 = ssa3 + v3sx;
            const T ssa5 = v0ey - v0sy;
            const T ssa6 = -v2ey;
            const T ssa7 = ssa5 + v2sy;
            const T ssa8 = -v3ey;
            const T ssa9 = ssa8 + v3sy;
            const T ssa10 = v0ez - v0sz;
            const T ssa11 = -v2ez;
            const T ssa12 = ssa10 + v2sz;
            const T ssa13 = -v3ez;
            const T ssa14 = ssa13 + v3sz;
            const T ssa15 = ssa1 + v1ex;
            const T ssa16 = ssa6 + v1ey;
            const T ssa17 = ssa11 + v1ez;
            const T ssa18 = T(1.0 / 3.0) * codomain_tol;
            *tol0 = ssa18 /
                    device::max<T>(
                        device::abs<T>(ssa0 + ssa4),
                        device::max<T>(
                            device::abs<T>(ssa1 + ssa2),
                            device::max<T>(
                                device::abs<T>(ssa10 + ssa14),
                                device::max<T>(
                                    device::abs<T>(ssa11 + ssa12),
                                    device::max<T>(
                                        device::abs<T>(ssa5 + ssa9),
                                        device::max<T>(
                                            device::abs<T>(ssa6 + ssa7),
                                            device::max<T>(
                                                device::abs<T>(ssa0 - v1ex + v1sx),
                                                device::max<T>(
                                                    device::abs<T>(ssa10 - v1ez + v1sz),
                                                    device::max<T>(
                                                        device::abs<T>(ssa5 - v1ey + v1sy),
                                                        device::max<T>(
                                                            device::abs<T>(ssa12 + ssa14 + ssa17 - v1sz),
                                                            device::max<T>(
                                                                device::abs<T>(ssa15 + ssa2 + ssa4 - v1sx),
                                                                device::abs<T>(ssa16 + ssa7 + ssa9 - v1sy))))))))))));
            *tol1 = ssa18 /
                    device::max<T>(
                        device::abs<T>(ssa15),
                        device::max<T>(device::abs<T>(ssa16),
                                       device::max<T>(device::abs<T>(ssa17),
                                                      device::max<T>(device::abs<T>(v1sx - v2sx),
                                                                     device::max<T>(device::abs<T>(v1sy - v2sy),
                                                                                    device::abs<T>(v1sz - v2sz))))));
            *tol2 = ssa18 /
                    device::max<T>(
                        device::abs<T>(ssa13 + v1ez),
                        device::max<T>(device::abs<T>(ssa3 + v1ex),
                                       device::max<T>(device::abs<T>(ssa8 + v1ey),
                                                      device::max<T>(device::abs<T>(v1sx - v3sx),
                                                                     device::max<T>(device::abs<T>(v1sy - v3sy),
                                                                                    device::abs<T>(v1sz - v3sz))))));

            // The caps the host applies and this side did not. Each tolerance is
            // a codomain tolerance divided by a rate of change, so an axis with
            // (near) no motion divides by ~0 and yields an effectively infinite
            // tolerance. Every box then trivially satisfies "width <= tol" and the
            // root box is accepted on sight: conservative, since accepting always
            // is, and wrong by however far the root's t lower bound sits from the
            // true contact.
            //
            // Unlike the edge-edge fix this makes the search do *more* work, and
            // the point of it is accuracy rather than speed.
            auto clamp_tol = [](const T v, const T cap) { return (v < cap) ? v : cap; };
            *tol0 = clamp_tol(*tol0, T(SCCD_MAX_TIME_TOL));
            *tol1 = clamp_tol(*tol1, T(SCCD_MAX_COORD_TOL));
            *tol2 = clamp_tol(*tol2, T(SCCD_MAX_COORD_TOL));
        }

        template <typename T, typename Vec4>
        __device__ void sample_f_ee(const T tl,
                                    const T tu,
                                    const T ul,
                                    const T uu,
                                    const T vl,
                                    const T vu,
                                    const Vec4 sx,
                                    const Vec4 ex,
                                    T* const f) {
            // Compute spatial displacements range
            Vec4 dx = ex - sx;

            {
                Vec4 xt = tl * dx + sx;
                const T pa_l = (xt.y - xt.x) * ul + xt.x;
                const T pa_u = (xt.y - xt.x) * uu + xt.x;
                const T pb_l = (xt.w - xt.z) * vl + xt.z;
                const T pb_u = (xt.w - xt.z) * vu + xt.z;
                f[0] = pa_l - pb_l;
                f[1] = pa_l - pb_u;
                f[2] = pa_u - pb_l;
                f[3] = pa_u - pb_u;
            }

            {
                Vec4 xt = tu * dx + sx;
                const T pa_l = (xt.y - xt.x) * ul + xt.x;
                const T pa_u = (xt.y - xt.x) * uu + xt.x;
                const T pb_l = (xt.w - xt.z) * vl + xt.z;
                const T pb_u = (xt.w - xt.z) * vu + xt.z;
                f[4] = pa_l - pb_l;
                f[5] = pa_l - pb_u;
                f[6] = pa_u - pb_l;
                f[7] = pa_u - pb_u;
            }
        }

        template <typename T, typename Vec4>
        __device__ void sample_f_vf(const T tl,
                                    const T tu,
                                    const T ul,
                                    const T uu,
                                    const T vl,
                                    const T vu,
                                    const Vec4 sx,
                                    const Vec4 ex,
                                    T* const SCCD_RESTRICT F) {
            Vec4 dx = ex - sx;

            {
                Vec4 xt = tl * dx + sx;
                const T vertex = xt.x;

                const T face0 = (xt.z - xt.y) * ul + (xt.w - xt.y) * vl + xt.y;
                const T face1 = (xt.z - xt.y) * ul + (xt.w - xt.y) * vu + xt.y;
                const T face2 = (xt.z - xt.y) * uu + (xt.w - xt.y) * vl + xt.y;
                const T face3 = (xt.z - xt.y) * uu + (xt.w - xt.y) * vu + xt.y;

                F[0] = vertex - face0;
                F[1] = vertex - face1;
                F[2] = vertex - face2;
                F[3] = vertex - face3;
            }

            {
                Vec4 xt = tu * dx + sx;
                const T vertex = xt.x;

                const T face0 = (xt.z - xt.y) * ul + (xt.w - xt.y) * vl + xt.y;
                const T face1 = (xt.z - xt.y) * ul + (xt.w - xt.y) * vu + xt.y;
                const T face2 = (xt.z - xt.y) * uu + (xt.w - xt.y) * vl + xt.y;
                const T face3 = (xt.z - xt.y) * uu + (xt.w - xt.y) * vu + xt.y;

                F[4] = vertex - face0;
                F[5] = vertex - face1;
                F[6] = vertex - face2;
                F[7] = vertex - face3;
            }
        }

        template <typename T>
        __device__ void fminmax(const T* const SCCD_RESTRICT f, T& fmin, T& fmax) {
            fmin = f[0];
            fmax = f[0];
            for (int i = 1; i < 8; i++) {
                fmin = SCCD_MIN(fmin, f[i]);
                fmax = SCCD_MAX(fmax, f[i]);
            }
        }

        template <bool is_vf, typename T, typename Vec4>
        static inline __device__ void sample_f(const T tl,
                                               const T tu,
                                               const T ul,
                                               const T uu,
                                               const T vl,
                                               const T vu,
                                               const Vec4 s,
                                               const Vec4 e,
                                               T* const SCCD_RESTRICT f) {
            if constexpr (is_vf) {
                sample_f_vf<T, Vec4>(tl, tu, ul, uu, vl, vu, s, e, f);
            } else {
                sample_f_ee<T, Vec4>(tl, tu, ul, uu, vl, vu, s, e, f);
            }
        }

#define SCCD_MASK_FULL 0xf
#define SCCD_MASK_DOMAIN_SMALLER_THAN_TOL 1
#define SCCD_MASK_BOX_INSIDE_EPSILON_BOX 2
#define SCCD_MASK_REAL_TOLERANCE_SMALLER_THAN_INT_TOLERANCE 4
#define SCCD_MASK_INTERVAL_TERMINAL 8

        template <typename T>
        __device__ uint8_t cond_mask(const T fmin, const T fmax, const T tol, const T adaptive_tol) {
            bool cond1 = (fmax - fmin <= adaptive_tol);
            bool cond2 = (fmin > -tol) & (fmax < tol);
            bool cond3 = (fmax - fmin < tol);
            bool cond4 = (fmin >= fmax);

            uint8_t cond_mask = (cond1 ? SCCD_MASK_DOMAIN_SMALLER_THAN_TOL : 0);
            cond_mask |= (cond2 ? SCCD_MASK_BOX_INSIDE_EPSILON_BOX : 0);
            cond_mask |= (cond3 ? SCCD_MASK_REAL_TOLERANCE_SMALLER_THAN_INT_TOLERANCE : 0);
            cond_mask |= (cond4 ? SCCD_MASK_INTERVAL_TERMINAL : 0);
            cond_mask &= ((fmin <= tol) && (fmax >= -tol)) ? SCCD_MASK_FULL : 0;
            return cond_mask;
        }

        /**
         * \brief Mode-0 acceptance test.
         *
         * The origin-containment test -- the only test here whose failure
         * *rejects* a box -- is padded by `max(tol, aerr[d])` and not by `tol`
         * alone. Padding by the tolerance alone is unsound whenever the caller
         * asks for a distance tolerance below the certified numerical error
         * bound: the pad is then narrower than the error in the corner values,
         * and a box holding a root can be discarded. In double, with the bound at
         * `(vf ? 30 : 28) * eps * min(max_coord, 1)^3 <= 6.7e-15`, a typical
         * tolerance of 3e-8 is far wider and nothing changes -- which is why the
         * scenes measured never saw it. Taking the max makes that structural
         * instead of a property of the tolerance the caller happened to pass.
         *
         * The acceptance conditions keep using `tol`. Accepting a box is always
         * safe however loose the test, so those are an accuracy question, not a
         * soundness one.
         */
        template <bool is_vf, typename T, typename Vec4>
        static inline __device__ void evaluate_cell_3d(const Domain<T>& cell,
                                                       const Vec4 sx,
                                                       const Vec4 sy,
                                                       const Vec4 sz,
                                                       const Vec4 ex,
                                                       const Vec4 ey,
                                                       const Vec4 ez,
                                                       const T tol,
                                                       const T* const SCCD_RESTRICT adaptive_tol,
                                                       const T* const SCCD_RESTRICT aerr,
                                                       int& contains_origin,
                                                       int& accept) {
            const T tl = cell.tlower, tu = cell.tupper;
            const T ul = cell.ulower, uu = cell.uupper;
            const T vl = cell.vlower, vu = cell.vupper;

            T fmin, fmax;
            T f[8];

            sample_f<is_vf, T, Vec4>(tl, tu, ul, uu, vl, vu, sx, ex, f);

            fminmax<T>(f, fmin, fmax);
            const T x_width = fmax - fmin;
            const uint8_t x_mask = cond_mask<T>(fmin, fmax, tol, adaptive_tol[0]);
            const T x_pad = device::max<T>(tol, aerr[0]);
            int co = (fmin <= x_pad) & (fmax >= -x_pad);

            sample_f<is_vf, T, Vec4>(tl, tu, ul, uu, vl, vu, sy, ey, f);

            fminmax<T>(f, fmin, fmax);
            const T y_width = fmax - fmin;
            const uint8_t y_mask = cond_mask<T>(fmin, fmax, tol, adaptive_tol[1]);
            const T y_pad = device::max<T>(tol, aerr[1]);
            co &= (fmin <= y_pad) & (fmax >= -y_pad);

            sample_f<is_vf, T, Vec4>(tl, tu, ul, uu, vl, vu, sz, ez, f);

            fminmax<T>(f, fmin, fmax);
            const T z_width = fmax - fmin;
            const uint8_t z_mask = cond_mask<T>(fmin, fmax, tol, adaptive_tol[2]);
            const T z_pad = device::max<T>(tol, aerr[2]);
            co &= (fmin <= z_pad) & (fmax >= -z_pad);

            const uint8_t and_mask = (x_mask & y_mask & z_mask);
            const T true_tol = device::max<T>(x_width, device::max<T>(y_width, z_width));

            const bool cond1 = and_mask & SCCD_MASK_DOMAIN_SMALLER_THAN_TOL;
            const bool cond2 = and_mask & SCCD_MASK_BOX_INSIDE_EPSILON_BOX;
            const bool cond3 = (tl > T(0)) && (true_tol < tol);
            const bool cond4 = and_mask & SCCD_MASK_INTERVAL_TERMINAL;

            contains_origin = co;
            accept = co && (cond1 || cond2 || cond3 || cond4);
        }

        // ---------------------------------------------------------------------
        // TightInclusion-equivalent predicate and split.
        //
        // The kernels above implement the host's mode-0 acceptance test. It is
        // looser than TightInclusion's -- it compares a *codomain* width against a
        // *domain* tolerance -- but looseness is on the accepting side and costs
        // accuracy, not safety. Its rejection is padded by the same certified
        // error bound as the kernels below (see evaluate_cell_3d). Padding it by
        // the caller's distance tolerance instead is the unsound rejection that
        // costs late times of impact in single precision on GH200
        // (benchmark/oracle/README.md).
        //
        // What follows is the device twin of src/narrowphase/sccd_narrowphase_tight.hpp, which
        // reproduces TightInclusion exactly and is the host's mode 2.
        // ---------------------------------------------------------------------

        template <typename T>
        struct FpTraits;

        template <>
        struct FpTraits<float> {
            static inline __device__ float epsilon() { return 1.1920928955078125e-7f; }
        };

        template <>
        struct FpTraits<double> {
            static inline __device__ double epsilon() { return 2.220446049250313e-16; }
        };

        /**
         * \brief Per-axis numerical error bound, the device twin of
         *        snumerical_error.hpp's numerical_error_bound_component.
         *
         * The host spells the cube as std::pow(delta, 3) to stay bit-identical
         * with TightInclusion. There is no reason to pay a libm call here: a
         * plain cube is within two roundings of it, and scaling by (1 + 4 eps)
         * puts the result at or above the correctly rounded value. Erring large
         * is the conservative direction -- a wider pad keeps boxes that would
         * otherwise be rejected, and a rejected box that held a root is a missed
         * collision.
         */
        template <bool is_vf, typename T, typename Vec4>
        static inline __device__ T numerical_error_bound_component(const Vec4 s, const Vec4 e) {
            const T max_abs =
                device::max<T>(device::max<T>(device::max<T>(device::abs<T>(s.x), device::abs<T>(s.y)),
                                              device::max<T>(device::abs<T>(s.z), device::abs<T>(s.w))),
                               device::max<T>(device::max<T>(device::abs<T>(e.x), device::abs<T>(e.y)),
                                              device::max<T>(device::abs<T>(e.z), device::abs<T>(e.w))));
            const T delta = device::min<T>(max_abs, T(1));
            const T eps = FpTraits<T>::epsilon();
            const T filter = T(is_vf ? 30 : 28) * eps;
            const T cube = delta * delta * delta;
            return filter * cube * (T(1) + T(4) * eps);
        }

        /**
         * \brief TightInclusion's acceptance test on one box.
         *
         * Three conditions and nothing else, transcribed from tight_classify in
         * src/narrowphase/sccd_narrowphase_tight.hpp:
         *   reject  if the origin is outside the padded range on any axis;
         *   accept  if the whole range is inside the error box on every axis;
         *   accept  if the DOMAIN width is within the domain tolerance on every
         *           axis -- a domain width against a domain tolerance, which is
         *           the comparison the mode-0 test gets wrong.
         */
        template <bool is_vf, typename T, typename Vec4>
        static inline __device__ void evaluate_cell_3d_tight(const Domain<T>& cell,
                                                          const Vec4 sx,
                                                          const Vec4 sy,
                                                          const Vec4 sz,
                                                          const Vec4 ex,
                                                          const Vec4 ey,
                                                          const Vec4 ez,
                                                          const T* const SCCD_RESTRICT atol,
                                                          const T* const SCCD_RESTRICT aerr,
                                                          int& contains_origin,
                                                          int& accept) {
            const T tl = cell.tlower, tu = cell.tupper;
            const T ul = cell.ulower, uu = cell.uupper;
            const T vl = cell.vlower, vu = cell.vupper;

            T f[8];
            T fmin, fmax;

            int co = 1;
            int box_in = 1;

            sample_f<is_vf, T, Vec4>(tl, tu, ul, uu, vl, vu, sx, ex, f);
            fminmax<T>(f, fmin, fmax);
            co &= (fmin <= aerr[0]) & (fmax >= -aerr[0]);
            box_in &= (fmin >= -aerr[0]) & (fmax <= aerr[0]);

            sample_f<is_vf, T, Vec4>(tl, tu, ul, uu, vl, vu, sy, ey, f);
            fminmax<T>(f, fmin, fmax);
            co &= (fmin <= aerr[1]) & (fmax >= -aerr[1]);
            box_in &= (fmin >= -aerr[1]) & (fmax <= aerr[1]);

            sample_f<is_vf, T, Vec4>(tl, tu, ul, uu, vl, vu, sz, ez, f);
            fminmax<T>(f, fmin, fmax);
            co &= (fmin <= aerr[2]) & (fmax >= -aerr[2]);
            box_in &= (fmin >= -aerr[2]) & (fmax <= aerr[2]);

            const int within_tol = ((tu - tl) <= atol[0]) & ((uu - ul) <= atol[1]) & ((vu - vl) <= atol[2]);

            contains_origin = co;
            accept = co & (box_in | within_tol);
        }

        /**
         * \brief Whether TightInclusion's split can still make progress on this box.
         *
         * False once the chosen axis' midpoint no longer separates its endpoints,
         * i.e. the interval has reached the resolution of the format. Checked
         * before splitting rather than reported from inside it, so the caller
         * handles it next to the depth cutoff, which is the same situation: the
         * box must be accepted at its t lower bound, never dropped.
         */
        template <typename T>
        static inline __device__ bool tight_can_split(const Domain<T>& in, const T* const SCCD_RESTRICT atol) {
            const T width[3] = {in.tupper - in.tlower, in.uupper - in.ulower, in.vupper - in.vlower};
            int axis = 0;
            T best = -T(1);
            for (int d = 0; d < 3; ++d) {
                if (width[d] > atol[d]) {
                    const T ratio = width[d] / atol[d];
                    if (ratio > best) {
                        best = ratio;
                        axis = d;
                    }
                }
            }
            const T lo = (axis == 0) ? in.tlower : ((axis == 1) ? in.ulower : in.vlower);
            const T hi = (axis == 0) ? in.tupper : ((axis == 1) ? in.uupper : in.vupper);
            const T mid = (lo + hi) * T(0.5);
            return lo < mid && mid < hi;
        }

        /**
         * \brief TightInclusion's split: the axis furthest past its tolerance,
         *        halved at the midpoint.
         *
         * Returns false when the midpoint fails to separate the endpoints, i.e.
         * the interval has reached the resolution of the format. The caller must
         * then accept the box rather than split it: accepting reports the box's t
         * lower bound, which is early and therefore safe, while dropping it could
         * lose a root.
         */
        template <typename T>
        static inline __device__ bool bisect_ti_axis(const Domain<T>& in,
                                                     const T* const SCCD_RESTRICT atol,
                                                     Domain<T>& left,
                                                     Domain<T>& right) {
            const T width[3] = {in.tupper - in.tlower, in.uupper - in.ulower, in.vupper - in.vlower};

            int axis = 0;
            T best = -T(1);
            for (int d = 0; d < 3; ++d) {
                if (width[d] > atol[d]) {
                    const T ratio = width[d] / atol[d];
                    if (ratio > best) {
                        best = ratio;
                        axis = d;
                    }
                }
            }

            const T lo = (axis == 0) ? in.tlower : ((axis == 1) ? in.ulower : in.vlower);
            const T hi = (axis == 0) ? in.tupper : ((axis == 1) ? in.uupper : in.vupper);
            const T mid = (lo + hi) * T(0.5);
            if (!(lo < mid && mid < hi)) {
                return false;
            }

            left = in;
            right = in;
            if (axis == 0) {
                left.tupper = mid;
                right.tlower = mid;
            } else if (axis == 1) {
                left.uupper = mid;
                right.ulower = mid;
            } else {
                left.vupper = mid;
                right.vlower = mid;
            }
            return true;
        }

        template <bool is_vf, bool conservative, typename T, typename Vec4>
        static inline __device__ void evaluate_cell_3d_policy(const Domain<T>& cell,
                                                              const Vec4 sx,
                                                              const Vec4 sy,
                                                              const Vec4 sz,
                                                              const Vec4 ex,
                                                              const Vec4 ey,
                                                              const Vec4 ez,
                                                              const T tol,
                                                              const T* const SCCD_RESTRICT atol,
                                                              const T* const SCCD_RESTRICT aerr,
                                                              int& contains_origin,
                                                              int& accept);

        template <bool is_vf, bool conservative, typename T, typename Vec4>
        static inline __device__ void sample_cell_3d(const int ti,
                                                     const int ui,
                                                     const int vi,
                                                     const int nt,
                                                     const int nu,
                                                     const int nv,
                                                     const Domain<T>& parent,
                                                     const Vec4 sx,
                                                     const Vec4 sy,
                                                     const Vec4 sz,
                                                     const Vec4 ex,
                                                     const Vec4 ey,
                                                     const Vec4 ez,
                                                     const T tol,
                                                     const T* const SCCD_RESTRICT adaptive_tol,
                                                     const T* const SCCD_RESTRICT aerr,
                                                     int& contains_origin,
                                                     int& accept,
                                                     Domain<T>& cell) {
            const T t_h = (parent.tupper - parent.tlower) / nt;
            const T u_h = (parent.uupper - parent.ulower) / nu;
            const T v_h = (parent.vupper - parent.vlower) / nv;

            cell.tlower = parent.tlower + ti * t_h;
            cell.tupper = cell.tlower + t_h;
            cell.ulower = parent.ulower + ui * u_h;
            cell.uupper = cell.ulower + u_h;
            cell.vlower = parent.vlower + vi * v_h;
            cell.vupper = cell.vlower + v_h;

            evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                cell, sx, sy, sz, ex, ey, ez, tol, adaptive_tol, aerr, contains_origin, accept);
        }

        template <typename T, typename Vec4, typename I>
        static inline __device__ void load_query_ee(const int qid,
                                                    const I* const SCCD_RESTRICT overlap0,
                                                    const I* const SCCD_RESTRICT overlap1,
                                                    T** const SCCD_RESTRICT sp,
                                                    T** const SCCD_RESTRICT ep,
                                                    const size_t element_stride,
                                                    I** const SCCD_RESTRICT elements,
                                                    Vec4& sx,
                                                    Vec4& sy,
                                                    Vec4& sz,
                                                    Vec4& ex,
                                                    Vec4& ey,
                                                    Vec4& ez) {
            const I ea = overlap0[qid];
            const I eb = overlap1[qid];

            const ptrdiff_t idxa0 = elements[0][ea * element_stride];
            const ptrdiff_t idxa1 = elements[1][ea * element_stride];
            const ptrdiff_t idxb0 = elements[0][eb * element_stride];
            const ptrdiff_t idxb1 = elements[1][eb * element_stride];

            sx.x = sp[0][idxa0];
            sx.y = sp[0][idxa1];
            sx.z = sp[0][idxb0];
            sx.w = sp[0][idxb1];
            sy.x = sp[1][idxa0];
            sy.y = sp[1][idxa1];
            sy.z = sp[1][idxb0];
            sy.w = sp[1][idxb1];
            sz.x = sp[2][idxa0];
            sz.y = sp[2][idxa1];
            sz.z = sp[2][idxb0];
            sz.w = sp[2][idxb1];

            ex.x = ep[0][idxa0];
            ex.y = ep[0][idxa1];
            ex.z = ep[0][idxb0];
            ex.w = ep[0][idxb1];
            ey.x = ep[1][idxa0];
            ey.y = ep[1][idxa1];
            ey.z = ep[1][idxb0];
            ey.w = ep[1][idxb1];
            ez.x = ep[2][idxa0];
            ez.y = ep[2][idxa1];
            ez.z = ep[2][idxb0];
            ez.w = ep[2][idxb1];
        }

        template <typename T, typename Vec4, typename I>
        static inline __device__ void load_query_vf(const int qid,
                                                    const I* const SCCD_RESTRICT voverlap,
                                                    const I* const SCCD_RESTRICT first_out,
                                                    T** const SCCD_RESTRICT sp,
                                                    T** const SCCD_RESTRICT ep,
                                                    const size_t element_stride,
                                                    I** const SCCD_RESTRICT elements,
                                                    Vec4& sx,
                                                    Vec4& sy,
                                                    Vec4& sz,
                                                    Vec4& ex,
                                                    Vec4& ey,
                                                    Vec4& ez) {
            const I va = voverlap[qid];
            const I vb = first_out[qid];

            const auto i0 = elements[0][vb * element_stride];
            const auto i1 = elements[1][vb * element_stride];
            const auto i2 = elements[2][vb * element_stride];

            // ---------------
            // Start
            // ---------------
            sx.x = sp[0][va];
            sx.y = sp[0][i0];
            sx.z = sp[0][i1];
            sx.w = sp[0][i2];

            sy.x = sp[1][va];
            sy.y = sp[1][i0];
            sy.z = sp[1][i1];
            sy.w = sp[1][i2];

            sz.x = sp[2][va];
            sz.y = sp[2][i0];
            sz.z = sp[2][i1];
            sz.w = sp[2][i2];

            // ---------------
            // End
            // ---------------
            ex.x = ep[0][va];
            ex.y = ep[0][i0];
            ex.z = ep[0][i1];
            ex.w = ep[0][i2];

            ey.x = ep[1][va];
            ey.y = ep[1][i0];
            ey.z = ep[1][i1];
            ey.w = ep[1][i2];

            ez.x = ep[2][va];
            ez.y = ep[2][i0];
            ez.z = ep[2][i1];
            ez.w = ep[2][i2];
        }

        /**
         * \brief Load a query's geometry and its per-axis domain tolerances.
         *
         * With \p conservative the per-axis numerical error bound is filled in
         * too. It is templated rather than always computed because these kernels
         * are register-bound -- the double instantiations sit at 164-220
         * registers with no spills -- so three extra live values are not free for
         * a path that never reads them.
         */
        template <bool is_vf, bool conservative, typename TS, typename Vec4, typename I>
        static inline __device__ void load_query_and_tol(const int qid,
                                                         const I* const SCCD_RESTRICT overlap0,
                                                         const I* const SCCD_RESTRICT overlap1,
                                                         TS** const SCCD_RESTRICT sp,
                                                         TS** const SCCD_RESTRICT ep,
                                                         const size_t element_stride,
                                                         I** const SCCD_RESTRICT elements,
                                                         const TC tol,
                                                         Vec4& sx,
                                                         Vec4& sy,
                                                         Vec4& sz,
                                                         Vec4& ex,
                                                         Vec4& ey,
                                                         Vec4& ez,
                                                         TC* const SCCD_RESTRICT atol,
                                                         TC* const SCCD_RESTRICT aerr) {
            // TS is the storage type and Vec4 the double vector: the loads below
            // widen float geometry on the way into registers, which is exact.
            if constexpr (is_vf) {
                load_query_vf<TS, Vec4, I>(
                    qid, overlap0, overlap1, sp, ep, element_stride, elements, sx, sy, sz, ex, ey, ez);
                compute_face_vertex_tolerance<TC, Vec4>(tol, sx, sy, sz, ex, ey, ez, &atol[0], &atol[1], &atol[2]);
            } else {
                load_query_ee<TS, Vec4, I>(
                    qid, overlap0, overlap1, sp, ep, element_stride, elements, sx, sy, sz, ex, ey, ez);
                compute_edge_edge_tolerance<TC, Vec4>(tol, sx, sy, sz, ex, ey, ez, &atol[0], &atol[1], &atol[2]);
            }

            // Both paths need this, not just the conservative one. Mode 0's
            // origin-containment test pads with the caller's distance tolerance,
            // which is only wide enough when that tolerance happens to exceed the
            // certified bound; see evaluate_cell_3d.
            aerr[0] = numerical_error_bound_component<is_vf, TC, Vec4>(sx, ex);
            aerr[1] = numerical_error_bound_component<is_vf, TC, Vec4>(sy, ey);
            aerr[2] = numerical_error_bound_component<is_vf, TC, Vec4>(sz, ez);
        }

        // Sentinel written into the qid array when the shared stack is
        // initialised, so an unclaimed slot holds a determinate value.
        //
        // It is not a validity tag and is never tested: a slot is live exactly
        // when its index is below `s_top`, which the pop path decides with an
        // atomicCAS on that counter. What orders a writer against a reader is
        // the push writing `qid` last, after the six interval bounds and the
        // level, followed by the __syncthreads() that ends the push phase.
        static constexpr int SCCD_QID_EMPTY = -1;

        template <typename T>
        __global__ void init_narrow_phase_kernel(const size_t toi_n, const T max_toi, T* SCCD_RESTRICT toi) {
            const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
            if (i < toi_n) toi[i] = max_toi;
        }

        // How a block of N threads divides into warps. A block narrower than a
        // warp -- 32 threads on a 64-wide AMD wavefront -- is a single partial
        // warp, and its warp reductions span only the N lanes that exist.
        template <int N>
        struct BlockWarps {
            static constexpr int lanes = N < SCCD_WARP_SIZE ? N : SCCD_WARP_SIZE;
            static constexpr int count = (N + SCCD_WARP_SIZE - 1) / SCCD_WARP_SIZE;
        };

        template <int N>
        struct DfsSplit;

        // A single warp per block. The DFS loop carries a __syncthreads() per
        // iteration, so a block runs at the pace of the deepest subtree any of its
        // threads holds; at N == 32 that barrier degenerates to a warp and the
        // imbalance is bounded by 32 rather than by the block. It also quadruples
        // the number of resident blocks, which matters when 220-240 registers
        // already cap a 128-thread block at 2 per SM.
        template <>
        struct DfsSplit<32> {
            static constexpr int NT = 2;
            static constexpr int NU = 4;
            static constexpr int NV = 4;
        };

        template <>
        struct DfsSplit<64> {
            static constexpr int NT = 4;
            static constexpr int NU = 4;
            static constexpr int NV = 4;
        };

        template <>
        struct DfsSplit<128> {
            static constexpr int NT = 4;
            static constexpr int NU = 4;
            static constexpr int NV = 8;
        };

        template <>
        struct DfsSplit<256> {
            static constexpr int NT = 4;
            static constexpr int NU = 8;
            static constexpr int NV = 8;
        };

        /**
         * \brief Move the block-shared stack's smallest-t box to the top.
         *
         * The search wants the *earliest* time of impact, and the box that could
         * contain it is the one with the smallest `tlower`. A LIFO refill hands an
         * idle thread the most recently pushed box instead, which is whatever the
         * last split produced -- often a deep box of some other query whose t
         * interval starts far above the answer. Expanding that box cannot tighten
         * the bound, and until the bound tightens nothing else prunes.
         *
         * One argmin over at most SCCD_NP_SHARED_STACK_CAP entries, then one swap,
         * makes the next claim take the minimum. It does not make the block fully
         * best-first -- the second and later claimers in the same round still take
         * LIFO order -- but it puts the most promising box in front on every
         * refill, which is the part that moves the bound.
         *
         * Costs one block reduction per refill round against eight corner
         * evaluations per box, so it is cheap in the units that matter here.
         */
        template <int N, typename TC>
        static inline __device__ void promote_min_tlower(TC* SCCD_RESTRICT s_tlower,
                                                         TC* SCCD_RESTRICT s_tupper,
                                                         TC* SCCD_RESTRICT s_ulower,
                                                         TC* SCCD_RESTRICT s_uupper,
                                                         TC* SCCD_RESTRICT s_vlower,
                                                         TC* SCCD_RESTRICT s_vupper,
                                                         int* SCCD_RESTRICT s_level,
                                                         int* SCCD_RESTRICT s_qid,
                                                         const int top,
                                                         int* SCCD_RESTRICT warp_sums) {
            // Nothing to reorder below two entries. The threshold is a knob for
            // skipping shallow stacks, where the argmin is a fixed cost per refill
            // round against little to choose between; it defaults to off.
            if (top <= SCCD_NP_BEST_FIRST_MIN_TOP) return;

            // Argmin over the live entries, one per thread, reduced across the
            // block. Ties break on the lower index so the choice is deterministic.
            int best = -1;
            TC best_t = TC(0);
            for (int i = (int)threadIdx.x; i < top; i += N) {
                const TC t = s_tlower[i];
                if (best < 0 || t < best_t) {
                    best = i;
                    best_t = t;
                }
            }

            const int lane = threadIdx.x & (SCCD_WARP_SIZE - 1);
            for (int o = BlockWarps<N>::lanes / 2; o > 0; o >>= 1) {
                const TC other_t = device::warp_shfl_xor(best_t, o);
                const int other = device::warp_shfl_xor(best, o);
                if (other >= 0 && (best < 0 || other_t < best_t || (other_t == best_t && other < best))) {
                    best = other;
                    best_t = other_t;
                }
            }
            // warp_sums doubles as the cross-warp scratch; it has one entry per
            // warp and is free at this point in the loop.
            const int warp = threadIdx.x / SCCD_WARP_SIZE;
            if (lane == 0) warp_sums[warp] = best;
            __syncthreads();
            if (threadIdx.x == 0) {
                int win = -1;
                TC win_t = TC(0);
                for (int w = 0; w < BlockWarps<N>::count; ++w) {
                    const int cand = warp_sums[w];
                    if (cand < 0) continue;
                    const TC t = s_tlower[cand];
                    if (win < 0 || t < win_t || (t == win_t && cand < win)) {
                        win = cand;
                        win_t = t;
                    }
                }
                const int last = top - 1;
                if (win >= 0 && win != last) {
                    TC tmp;
                    int itmp;
                    tmp = s_tlower[win]; s_tlower[win] = s_tlower[last]; s_tlower[last] = tmp;
                    tmp = s_tupper[win]; s_tupper[win] = s_tupper[last]; s_tupper[last] = tmp;
                    tmp = s_ulower[win]; s_ulower[win] = s_ulower[last]; s_ulower[last] = tmp;
                    tmp = s_uupper[win]; s_uupper[win] = s_uupper[last]; s_uupper[last] = tmp;
                    tmp = s_vlower[win]; s_vlower[win] = s_vlower[last]; s_vlower[last] = tmp;
                    tmp = s_vupper[win]; s_vupper[win] = s_vupper[last]; s_vupper[last] = tmp;
                    itmp = s_level[win]; s_level[win] = s_level[last]; s_level[last] = itmp;
                    itmp = s_qid[win];   s_qid[win]   = s_qid[last];   s_qid[last]   = itmp;
                }
            }
            __syncthreads();
        }

        template <int N>
        static inline __device__ int block_popc(const int pred, int* SCCD_RESTRICT warp_sums) {
            const int lane = threadIdx.x & (SCCD_WARP_SIZE - 1);
            const int warp = threadIdx.x / SCCD_WARP_SIZE;
            int v = pred;
            for (int o = BlockWarps<N>::lanes / 2; o > 0; o >>= 1) {
                v += device::warp_shfl_xor(v, o);
            }
            if (lane == 0) warp_sums[warp] = v;
            __syncthreads();
            if (warp == 0) {
                v = (lane < BlockWarps<N>::count) ? warp_sums[lane] : 0;
                for (int o = BlockWarps<N>::lanes / 2; o > 0; o >>= 1) {
                    v += device::warp_shfl_xor(v, o);
                }
                if (lane == 0) warp_sums[0] = v;
            }
            __syncthreads();
            return warp_sums[0];
        }

        template <typename T>
        // Splits the longest axis in absolute width, not in units of the
        // per-axis tolerance.
        static inline __device__ void bisect_longest_axis(const Domain<T>& in,
                                                          Domain<T>& left,
                                                          Domain<T>& right) {
            left = in;
            right = in;

            const T dt = (in.tupper - in.tlower);
            const T du = (in.uupper - in.ulower);
            const T dv = (in.vupper - in.vlower);

            if (dt >= du && dt >= dv) {
                const T m = (in.tlower + in.tupper) * T(0.5);
                left.tupper = m;
                right.tlower = m;
            } else if (du >= dv) {
                const T m = (in.ulower + in.uupper) * T(0.5);
                left.uupper = m;
                right.ulower = m;
            } else {
                const T m = (in.vlower + in.vupper) * T(0.5);
                left.vupper = m;
                right.vlower = m;
            }
        }

        template <typename T>
        static inline __device__ int widest_dimension(const Domain<T>& in) {
            const T dt = in.tupper - in.tlower;
            const T du = in.uupper - in.ulower;
            const T dv = in.vupper - in.vlower;
            if (du > dt && du >= dv) return 1;
            if (dv > dt && dv > du) return 2;
            return 0;
        }

        template <bool is_vf, typename T, typename Vec4>
        static inline __device__ void adaptive_axis_terms_component(const int split_dim,
                                                                    const Vec4 s,
                                                                    const Vec4 e,
                                                                    const T mid_t,
                                                                    const T mid_u,
                                                                    const T mid_v,
                                                                    T& F_base,
                                                                    T& J_axis) {
            const T base_t = split_dim == 0 ? T(0) : mid_t;
            const T base_u = split_dim == 1 ? T(0) : mid_u;
            const T base_v = split_dim == 2 ? T(0) : mid_v;

            if constexpr (is_vf) {
                const T base_omt = T(1) - base_t;
                const T base_o = T(1) - base_u - base_v;
                const T vertex = base_omt * s.x + base_t * e.x;
                const T face = base_omt * (base_o * s.y + base_u * s.z + base_v * s.w) +
                               base_t * (base_o * e.y + base_u * e.z + base_v * e.w);
                F_base = vertex - face;

                if (split_dim == 0) {
                    const T o = T(1) - mid_u - mid_v;
                    J_axis = (e.x - s.x) - (o * (e.y - s.y) + mid_u * (e.z - s.z) + mid_v * (e.w - s.w));
                } else if (split_dim == 1) {
                    J_axis = -((T(1) - mid_t) * (s.z - s.y) + mid_t * (e.z - e.y));
                } else {
                    J_axis = -((T(1) - mid_t) * (s.w - s.y) + mid_t * (e.w - e.y));
                }
            } else {
                const T ea0 = (e.x - s.x) * base_t + s.x;
                const T ea1 = (e.y - s.y) * base_t + s.y;
                const T eb0 = (e.z - s.z) * base_t + s.z;
                const T eb1 = (e.w - s.w) * base_t + s.w;
                F_base = ((ea1 - ea0) * base_u + ea0) - ((eb1 - eb0) * base_v + eb0);

                if (split_dim == 0) {
                    J_axis = (T(1) - mid_u) * (e.x - s.x) + mid_u * (e.y - s.y) - (T(1) - mid_v) * (e.z - s.z) -
                             mid_v * (e.w - s.w);
                } else if (split_dim == 1) {
                    J_axis = (T(1) - mid_t) * (s.y - s.x) + mid_t * (e.y - e.x);
                } else {
                    J_axis = -((T(1) - mid_t) * (s.w - s.z) + mid_t * (e.w - e.z));
                }
            }
        }

        template <bool is_vf, typename T, typename Vec4>
        static inline __device__ void adaptive_split_longest_axis(const Domain<T>& in,
                                                                  const Vec4 sx,
                                                                  const Vec4 sy,
                                                                  const Vec4 sz,
                                                                  const Vec4 ex,
                                                                  const Vec4 ey,
                                                                  const Vec4 ez,
                                                                  Domain<T>& left,
                                                                  Domain<T>& right) {
            left = in;
            right = in;
#if SCCD_ENABLE_CODOMAIN_SCALING
            const T t0 = in.tlower;
            const T t1 = in.tupper;
            const T u0 = in.ulower;
            const T u1 = in.uupper;
            const T v0 = in.vlower;
            const T v1 = in.vupper;
            T wt = T(0);
            T wu = T(0);
            T wv = T(0);

            if constexpr (is_vf) {
                const T tvx = ex.x - sx.x;
                const T tp1x = ex.y - sx.y;
                const T tp2x = ex.z - sx.z;
                const T tp3x = ex.w - sx.w;
                const T jtx0 = tvx - tp1x;
                const T jtxu = tp1x - tp2x;
                const T jtxv = tp1x - tp3x;
                wt = device::max<T>(
                    wt,
                    device::max<T>(
                        device::max<T>(device::abs<T>(jtx0 + jtxu * u0 + jtxv * v0),
                                       device::abs<T>(jtx0 + jtxu * u1 + jtxv * v0)),
                        device::max<T>(device::abs<T>(jtx0 + jtxu * u0 + jtxv * v1),
                                       device::abs<T>(jtx0 + jtxu * u1 + jtxv * v1))));
                const T sux = sx.z - sx.y;
                const T eux = ex.z - ex.y;
                const T svx = sx.w - sx.y;
                const T evx = ex.w - ex.y;
                wu = device::max<T>(wu, device::max<T>(device::abs<T>(sux + (eux - sux) * t0),
                                                       device::abs<T>(sux + (eux - sux) * t1)));
                wv = device::max<T>(wv, device::max<T>(device::abs<T>(svx + (evx - svx) * t0),
                                                       device::abs<T>(svx + (evx - svx) * t1)));

                const T tvy = ey.x - sy.x;
                const T tp1y = ey.y - sy.y;
                const T tp2y = ey.z - sy.z;
                const T tp3y = ey.w - sy.w;
                const T jty0 = tvy - tp1y;
                const T jtyu = tp1y - tp2y;
                const T jtyv = tp1y - tp3y;
                wt = device::max<T>(
                    wt,
                    device::max<T>(
                        device::max<T>(device::abs<T>(jty0 + jtyu * u0 + jtyv * v0),
                                       device::abs<T>(jty0 + jtyu * u1 + jtyv * v0)),
                        device::max<T>(device::abs<T>(jty0 + jtyu * u0 + jtyv * v1),
                                       device::abs<T>(jty0 + jtyu * u1 + jtyv * v1))));
                const T suy = sy.z - sy.y;
                const T euy = ey.z - ey.y;
                const T svy = sy.w - sy.y;
                const T evy = ey.w - ey.y;
                wu = device::max<T>(wu, device::max<T>(device::abs<T>(suy + (euy - suy) * t0),
                                                       device::abs<T>(suy + (euy - suy) * t1)));
                wv = device::max<T>(wv, device::max<T>(device::abs<T>(svy + (evy - svy) * t0),
                                                       device::abs<T>(svy + (evy - svy) * t1)));

                const T tvz = ez.x - sz.x;
                const T tp1z = ez.y - sz.y;
                const T tp2z = ez.z - sz.z;
                const T tp3z = ez.w - sz.w;
                const T jtz0 = tvz - tp1z;
                const T jtzu = tp1z - tp2z;
                const T jtzv = tp1z - tp3z;
                wt = device::max<T>(
                    wt,
                    device::max<T>(
                        device::max<T>(device::abs<T>(jtz0 + jtzu * u0 + jtzv * v0),
                                       device::abs<T>(jtz0 + jtzu * u1 + jtzv * v0)),
                        device::max<T>(device::abs<T>(jtz0 + jtzu * u0 + jtzv * v1),
                                       device::abs<T>(jtz0 + jtzu * u1 + jtzv * v1))));
                const T suz = sz.z - sz.y;
                const T euz = ez.z - ez.y;
                const T svz = sz.w - sz.y;
                const T evz = ez.w - ez.y;
                wu = device::max<T>(wu, device::max<T>(device::abs<T>(suz + (euz - suz) * t0),
                                                       device::abs<T>(suz + (euz - suz) * t1)));
                wv = device::max<T>(wv, device::max<T>(device::abs<T>(svz + (evz - svz) * t0),
                                                       device::abs<T>(svz + (evz - svz) * t1)));
            } else {
                const T a0x = ex.x - sx.x;
                const T a1x = ex.y - sx.y;
                const T b0x = ex.z - sx.z;
                const T b1x = ex.w - sx.w;
                const T jtx0 = a0x - b0x;
                const T jtxu = a1x - a0x;
                const T jtxv = b0x - b1x;
                wt = device::max<T>(
                    wt,
                    device::max<T>(
                        device::max<T>(device::abs<T>(jtx0 + jtxu * u0 + jtxv * v0),
                                       device::abs<T>(jtx0 + jtxu * u1 + jtxv * v0)),
                        device::max<T>(device::abs<T>(jtx0 + jtxu * u0 + jtxv * v1),
                                       device::abs<T>(jtx0 + jtxu * u1 + jtxv * v1))));
                const T sux = sx.y - sx.x;
                const T eux = ex.y - ex.x;
                const T svx = sx.w - sx.z;
                const T evx = ex.w - ex.z;
                wu = device::max<T>(wu, device::max<T>(device::abs<T>(sux + (eux - sux) * t0),
                                                       device::abs<T>(sux + (eux - sux) * t1)));
                wv = device::max<T>(wv, device::max<T>(device::abs<T>(svx + (evx - svx) * t0),
                                                       device::abs<T>(svx + (evx - svx) * t1)));

                const T a0y = ey.x - sy.x;
                const T a1y = ey.y - sy.y;
                const T b0y = ey.z - sy.z;
                const T b1y = ey.w - sy.w;
                const T jty0 = a0y - b0y;
                const T jtyu = a1y - a0y;
                const T jtyv = b0y - b1y;
                wt = device::max<T>(
                    wt,
                    device::max<T>(
                        device::max<T>(device::abs<T>(jty0 + jtyu * u0 + jtyv * v0),
                                       device::abs<T>(jty0 + jtyu * u1 + jtyv * v0)),
                        device::max<T>(device::abs<T>(jty0 + jtyu * u0 + jtyv * v1),
                                       device::abs<T>(jty0 + jtyu * u1 + jtyv * v1))));
                const T suy = sy.y - sy.x;
                const T euy = ey.y - ey.x;
                const T svy = sy.w - sy.z;
                const T evy = ey.w - ey.z;
                wu = device::max<T>(wu, device::max<T>(device::abs<T>(suy + (euy - suy) * t0),
                                                       device::abs<T>(suy + (euy - suy) * t1)));
                wv = device::max<T>(wv, device::max<T>(device::abs<T>(svy + (evy - svy) * t0),
                                                       device::abs<T>(svy + (evy - svy) * t1)));

                const T a0z = ez.x - sz.x;
                const T a1z = ez.y - sz.y;
                const T b0z = ez.z - sz.z;
                const T b1z = ez.w - sz.w;
                const T jtz0 = a0z - b0z;
                const T jtzu = a1z - a0z;
                const T jtzv = b0z - b1z;
                wt = device::max<T>(
                    wt,
                    device::max<T>(
                        device::max<T>(device::abs<T>(jtz0 + jtzu * u0 + jtzv * v0),
                                       device::abs<T>(jtz0 + jtzu * u1 + jtzv * v0)),
                        device::max<T>(device::abs<T>(jtz0 + jtzu * u0 + jtzv * v1),
                                       device::abs<T>(jtz0 + jtzu * u1 + jtzv * v1))));
                const T suz = sz.y - sz.x;
                const T euz = ez.y - ez.x;
                const T svz = sz.w - sz.z;
                const T evz = ez.w - ez.z;
                wu = device::max<T>(wu, device::max<T>(device::abs<T>(suz + (euz - suz) * t0),
                                                       device::abs<T>(suz + (euz - suz) * t1)));
                wv = device::max<T>(wv, device::max<T>(device::abs<T>(svz + (evz - svz) * t0),
                                                       device::abs<T>(svz + (evz - svz) * t1)));
            }

            const T inv_total = T(1) / (wt + wu + wv + T(1e-16));
            wt = device::max<T>(T(1e-4), wt * inv_total);
            wu = device::max<T>(T(1e-4), wu * inv_total);
            wv = device::max<T>(T(1e-4), wv * inv_total);

            const T dt = (in.tupper - in.tlower) * wt;
            const T du = (in.uupper - in.ulower) * wu;
            const T dv = (in.vupper - in.vlower) * wv;
            const int split_dim = (du > dt && du >= dv) ? 1 : ((dv > dt && dv > du) ? 2 : 0);
#else
            const int split_dim = widest_dimension<T>(in);
#endif
            const T lo = split_dim == 0 ? in.tlower : (split_dim == 1 ? in.ulower : in.vlower);
            const T hi = split_dim == 0 ? in.tupper : (split_dim == 1 ? in.uupper : in.vupper);
            const T h = (hi - lo) * T(0.5);
            const T radius = h * T(0.6);
            const T x0 = lo + h;
            const T mid_t = (in.tlower + in.tupper) * T(0.5);
            const T mid_u = (in.ulower + in.uupper) * T(0.5);
            const T mid_v = (in.vlower + in.vupper) * T(0.5);

            T Fx;
            T Fy;
            T Fz;
            T Jx;
            T Jy;
            T Jz;
            adaptive_axis_terms_component<is_vf, T, Vec4>(split_dim, sx, ex, mid_t, mid_u, mid_v, Fx, Jx);
            adaptive_axis_terms_component<is_vf, T, Vec4>(split_dim, sy, ey, mid_t, mid_u, mid_v, Fy, Jy);
            adaptive_axis_terms_component<is_vf, T, Vec4>(split_dim, sz, ez, mid_t, mid_u, mid_v, Fz, Jz);

            const T H_axis = Jx * Jx + Jy * Jy + Jz * Jz;
            const T eps = sizeof(T) == sizeof(float) ? T(1.1920928955078125e-7) : T(2.2204460492503131e-16);
            const T step_scale = H_axis > eps ? T(1) / H_axis : T(0.00001);
            const T g = (Fx + x0 * Jx) * Jx + (Fy + x0 * Jy) * Jy + (Fz + x0 * Jz) * Jz;
            const T xmin = device::max<T>(lo, x0 - radius);
            const T xmax = device::min<T>(hi, x0 + radius);
            const T m = device::min<T>(xmax, device::max<T>(xmin, x0 - g * step_scale));

            if (split_dim == 0) {
                left.tupper = m;
                right.tlower = m;
            } else if (split_dim == 1) {
                left.uupper = m;
                right.ulower = m;
            } else {
                left.vupper = m;
                right.vlower = m;
            }
        }

        /**
         * \brief Evaluate one box under whichever acceptance test the kernel was
         *        instantiated for.
         *
         * One seam rather than an `if constexpr` at each of the five call sites,
         * so the two predicates cannot drift apart in how they are invoked.
         */
        template <bool is_vf, bool conservative, typename T, typename Vec4>
        static inline __device__ void evaluate_cell_3d_policy(const Domain<T>& cell,
                                                              const Vec4 sx,
                                                              const Vec4 sy,
                                                              const Vec4 sz,
                                                              const Vec4 ex,
                                                              const Vec4 ey,
                                                              const Vec4 ez,
                                                              const T tol,
                                                              const T* const SCCD_RESTRICT atol,
                                                              const T* const SCCD_RESTRICT aerr,
                                                              int& contains_origin,
                                                              int& accept) {
            SCCD_NP_EVAL_TICK();
            if constexpr (conservative) {
                evaluate_cell_3d_tight<is_vf, T, Vec4>(
                    cell, sx, sy, sz, ex, ey, ez, atol, aerr, contains_origin, accept);
            } else {
                evaluate_cell_3d<is_vf, T, Vec4>(
                    cell, sx, sy, sz, ex, ey, ez, tol, atol, aerr, contains_origin, accept);
            }
        }

        /**
         * \brief Split one box under whichever rule the kernel was instantiated for.
         *
         * Returns false only in the conservative case, when the interval has hit
         * the resolution of the format and the caller must accept rather than
         * split. The mode-0 splitters always produce two children.
         */
        template <bool is_vf, bool conservative, typename T, typename Vec4>
        static inline __device__ bool split_cell_policy(const Domain<T>& cur,
                                                        const Vec4 sx,
                                                        const Vec4 sy,
                                                        const Vec4 sz,
                                                        const Vec4 ex,
                                                        const Vec4 ey,
                                                        const Vec4 ez,
                                                        const T* const SCCD_RESTRICT atol,
                                                        Domain<T>& left,
                                                        Domain<T>& right) {
            if constexpr (conservative) {
                return bisect_ti_axis<T>(cur, atol, left, right);
            } else {
                if (SCCD_CUDA_ADAPTIVE_SPLIT) {
                    adaptive_split_longest_axis<is_vf, T, Vec4>(cur, sx, sy, sz, ex, ey, ez, left, right);
                } else {
                    bisect_longest_axis<T>(cur, left, right);
                }
                return true;
            }
        }

        /**
         * \brief One thread per query, depth-first, with a block-shared work stack.
         *
         * \tparam per_query  false: every thread prunes against one shared
         *                     minimum in `toi[0]`, which is what
         *                     `find_earliest_impact_time` wants. true: each
         *                     thread carries its own query's bound and writes
         *                     `toi[qid]`, which is what `find_impact_times`
         *                     wants -- and is the point of the variant, because
         *                     the block-per-query kernel that path used costs
         *                     one block per query and is bound by scheduling
         *                     them rather than by the search.
         */
        template <bool is_vf, bool conservative, bool per_query, int N, typename T, typename I>
        static __device__ void narrow_phase_dfs_zero_stride_body(const I* const SCCD_RESTRICT overlap0,
                                                                 const I* const SCCD_RESTRICT overlap1,
                                                                 T** const SCCD_RESTRICT sp,
                                                                 T** const SCCD_RESTRICT ep,
                                                                 const size_t element_stride,
                                                                 I** const SCCD_RESTRICT elements,
                                                                 const T tol,
                                                                 const int max_depth,
                                                                 T* SCCD_RESTRICT toi,
                                                                 Stack<TC> g_out,
                                                                 int qid_in,
                                                                 Domain<TC> cur_in,
                                                                 int level_in,
                                                                 int active_in) {
            static_assert(N == 32 || N == 64 || N == 128 || N == 256,
                          "SCCD_NP_THREADS_PER_BLOCK must be one of 32/64/128/256");
            using Vec4 = typename device::Vec4Type<TC>::type;
            constexpr int S_CAP = SharedStackCap<T>::value;
            __shared__ TC s_tlower[S_CAP];
            __shared__ TC s_tupper[S_CAP];
            __shared__ TC s_ulower[S_CAP];
            __shared__ TC s_uupper[S_CAP];
            __shared__ TC s_vlower[S_CAP];
            __shared__ TC s_vupper[S_CAP];
            __shared__ int s_level[S_CAP];
            __shared__ int s_qid[S_CAP];
            __shared__ int s_top;
            __shared__ TC s_toi;
            __shared__ int warp_sums[BlockWarps<N>::count];

            const int tid = threadIdx.x;

            if (tid == 0) {
                s_top = 0;
                s_toi = (TC)toi[0];
            }
            __syncthreads();

            // With per_query the bound is per thread: a thread prunes only
            // against its own query's best, because another query's answer says
            // nothing about this one. The shared scalar is unused on that path.
            TC my_toi = TC(0);
            auto bound = [&]() -> TC { return per_query ? my_toi : s_toi; };
            auto lower_bound_to = [&](const TC v) {
                if (per_query) {
                    if (v < my_toi) my_toi = v;
                } else {
                    // One shared atomic per accept. Collecting a thread's accepts
                    // in a register and reducing them across the wavefront once
                    // per iteration (ballot, shuffle-min, one atomic from the
                    // lowest lane) was measured on an MI300A (ROCm 6.4.1, two
                    // repeats, earliest-impact narrow phase) and dropped: alone
                    // 1.33x / 1.05x / 0.88x on armadillo-rollers / cloth-funnel /
                    // puffer-ball, and with the global bound's hardware min
                    // 1.95x / 1.15x / 0.88x against 1.97x / 1.29x / 1.01x for that
                    // min alone. The bound then lands at the end of the iteration
                    // instead of at the accept, and the pruning that costs is worth
                    // more than the shared atomics saved.
                    device::atomic_min_shared(&s_toi, v);
                }
            };
            // Publish this thread's bound before it takes on another query, and
            // once more on the way out.
            auto flush_bound = [&](const int q) {
                if (per_query && q >= 0) atomic_min_toi<T>(&toi[q], my_toi);
            };

            Stack<TC> s_stack = {s_tlower,
                                s_tupper,
                                s_ulower,
                                s_uupper,
                                s_vlower,
                                s_vupper,
                                s_level,
                                s_qid,
                                &s_top,
                                /*request=*/(int*)nullptr,
                                S_CAP};

            int qid = qid_in;
            Domain<TC> cur = cur_in;
            int level = level_in;
            int active = active_in;
            Vec4 sx, sy, sz, ex, ey, ez;
            TC atol[3] = {TC(0), TC(0), TC(0)};
            // The certified error bound, per axis. Both acceptance policies read
            // it now: the conservative one for all three of its conditions, mode 0
            // as the floor under its rejection pad.
            TC aerr[3] = {TC(0), TC(0), TC(0)};

            if (active) {
                load_query_and_tol<is_vf, conservative, T, Vec4, I>(
                    qid, overlap0, overlap1, sp, ep, element_stride, elements, tol, sx, sy, sz, ex, ey, ez, atol, aerr);
            }
            // An inactive thread never reads its bound; any value is fine.
            if (per_query) my_toi = (qid >= 0) ? (TC)toi[qid] : TC(1);

            while (true) {
                // Refreshed every iteration, deliberately. Every resident block
                // hits this one word atomically, which looks like the kind of
                // contention worth batching away, and is not: refreshing every
                // 4th, 16th, 64th and 256th iteration instead was measured
                // monotonically worse on all three scenes -- 638 -> 3377 ms on
                // cloth-funnel at 256 -- because the pruning a fresh bound buys is
                // worth more than the atomic costs. See wip/ASSESSMENT.md.
                if (!per_query) {
                    if (tid == 0) {
                        const TC g = atomic_min_toi<T>(&toi[0], s_toi);
                        if (g < s_toi) s_toi = g;
                    }
                    __syncthreads();
                }

                if (active && cur.tlower >= bound()) active = 0;

#ifdef SCCD_NP_COUNT_BOXES
                if (active) atomicAdd(&g_np_level[level < 80 ? level : 79], 1ull);
#endif

                if (active && level >= max_depth) {
#ifdef SCCD_NP_COUNT_BOXES
                    atomicAdd(&g_np_depth_accept, 1ull);
#endif
                    // Same guard as the block-per-query body: a box outside the
                    // barycentric simplex holds no contact, so accepting it would
                    // report a time of impact for a point that is not on the
                    // triangle. The test is already padded by the u and v
                    // tolerances, so it cannot reject a box that straddles the
                    // edge.
                    if (is_domain_valid<is_vf>(cur, bound(), atol)) {
                        lower_bound_to(cur.tlower);
                    }
                    active = 0;
                }

                // The conservative split halves an interval, so it eventually runs
                // out of representable midpoints. That is the same situation as
                // the depth cutoff and gets the same answer: accept the box at its
                // t lower bound, which is early and therefore safe.
                if (conservative && active && !tight_can_split<TC>(cur, atol)) {
                    if (is_domain_valid<is_vf>(cur, bound(), atol)) {
                        lower_bound_to(cur.tlower);
                    }
                    active = 0;
                }

                Domain<TC> push_box;
                int push_level = 0;
                int will_push = 0;

                if (active) {
                    Domain<TC> left, right;
                    SCCD_NP_PERQ_TICK(qid, 2);
                    cur.tupper = device::min<TC>(cur.tupper, bound());

                    // Guarded by the tight_can_split check above, so this cannot fail.
                    split_cell_policy<is_vf, conservative, TC, Vec4>(
                        cur, sx, sy, sz, ex, ey, ez, atol, left, right);
                    int cl = 0, cr = 0, al = 0, ar = 0;
                    evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                        left, sx, sy, sz, ex, ey, ez, tol, atol, aerr, cl, al);
                    evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                        right, sx, sy, sz, ex, ey, ez, tol, atol, aerr, cr, ar);

                    if (!is_domain_valid<is_vf>(left, bound(), atol)) {
                        if (cl || al) SCCD_NP_BOUND_KILL_TICK();
                        cl = 0;
                        al = 0;
                    }
                    if (!is_domain_valid<is_vf>(right, bound(), atol)) {
                        if (cr || ar) SCCD_NP_BOUND_KILL_TICK();
                        cr = 0;
                        ar = 0;
                    }

                    if (al) {
                        lower_bound_to(left.tlower);
                        cl = 0;
                    }
                    if (ar) {
                        lower_bound_to(right.tlower);
                        cr = 0;
                    }

                    if (cl && cr) {
                        const bool left_first = left.tlower <= right.tlower;
                        cur = left_first ? left : right;
                        push_box = left_first ? right : left;
                        push_level = level + 1;
                        will_push = 1;
                        level += 1;
                    } else if (cl) {
                        cur = left;
                        level += 1;
                    } else if (cr) {
                        cur = right;
                        level += 1;
                    } else {
                        active = 0;
                    }
                }

                if (will_push) {
                    const int slot = reserve_slots(&s_top, 1, S_CAP);
#ifdef SCCD_NP_COUNT_BOXES
                    atomicAdd((slot >= 0 && slot < S_CAP) ? &g_np_push_shared : &g_np_push_global, 1ull);
#endif
                    if (slot >= 0 && slot < S_CAP) {
                        s_stack.tlower[slot] = push_box.tlower;
                        s_stack.tupper[slot] = push_box.tupper;
                        s_stack.ulower[slot] = push_box.ulower;
                        s_stack.uupper[slot] = push_box.uupper;
                        s_stack.vlower[slot] = push_box.vlower;
                        s_stack.vupper[slot] = push_box.vupper;
                        s_stack.level[slot] = push_level;
                        s_stack.qid[slot] = qid;
                    } else if (!push_global<TC>(g_out, push_box, push_level, qid) && g_out.accept_overflow) {
                        atomic_min_toi<T>(&toi[per_query ? qid : 0], push_box.tlower);
                    }
                }

                __syncthreads();

#ifdef SCCD_NP_BEST_FIRST
                // Best-first refill: put the smallest-t box in front before the
                // claims run. See promote_min_tlower.
                {
                    const int n_idle = block_popc<N>(!active, warp_sums);
                    if (n_idle > 0) {
                        promote_min_tlower<N, TC>(s_tlower, s_tupper, s_ulower, s_uupper,
                                                  s_vlower, s_vupper, s_level, s_qid,
                                                  atomicAdd(&s_top, 0), warp_sums);
                    }
                }
#endif

                if (!active) {
                    int t = atomicAdd(&s_top, 0);
                    while (t > 0) {
                        const int prev = atomicCAS(&s_top, t, t - 1);
                        if (prev == t) {
                            const int slot = t - 1;
                            if (slot >= 0 && slot < S_CAP) {
                                const int new_qid = s_stack.qid[slot];
                                cur.tlower = s_stack.tlower[slot];
                                cur.tupper = s_stack.tupper[slot];
                                cur.ulower = s_stack.ulower[slot];
                                cur.uupper = s_stack.uupper[slot];
                                cur.vlower = s_stack.vlower[slot];
                                cur.vupper = s_stack.vupper[slot];
                                level = s_stack.level[slot];
                                if (new_qid != qid) {
                                    flush_bound(qid);
                                    qid = new_qid;
                                    if (per_query) my_toi = (TC)toi[qid];
                                    load_query_and_tol<is_vf, conservative, T, Vec4, I>(qid,
                                                                          overlap0,
                                                                          overlap1,
                                                                          sp,
                                                                          ep,
                                                                          element_stride,
                                                                          elements,
                                                                          tol,
                                                                          sx,
                                                                          sy,
                                                                          sz,
                                                                          ex,
                                                                          ey,
                                                                          ez,
                                                                          atol,
                                                                          aerr);
                                }
                                active = 1;
                            }
                            break;
                        }
                        t = prev;
                    }
                }

                __syncthreads();

                const int n_active = block_popc<N>(active, warp_sums);
                SCCD_NP_ACTIVE_TICK(n_active);
                if (n_active == 0) {
                    const int s_now = atomicAdd(&s_top, 0);
                    if (s_now <= 0) break;
                }
            }

            if (per_query) {
                flush_bound(qid);
            } else if (tid == 0) {
                atomic_min_toi<T>(&toi[0], s_toi);
            }
        }

        template <bool is_vf, bool conservative, bool per_query, int N, typename T, typename I>
        __global__ SCCD_NP_LAUNCH_BOUNDS(N)
        void narrow_phase_dfs_zero_stride_kernel(const I* const SCCD_RESTRICT overlap0,
                                                 const I* const SCCD_RESTRICT overlap1,
                                                 T** const SCCD_RESTRICT sp,
                                                 T** const SCCD_RESTRICT ep,
                                                 const size_t element_stride,
                                                 I** const SCCD_RESTRICT elements,
                                                 const T tol,
                                                 const int max_depth,
                                                 T* SCCD_RESTRICT toi,
                                                 Stack<TC> g_out,
                                                 const int seed_begin,
                                                 const int seed_end) {
            using Vec4 = typename device::Vec4Type<TC>::type;

            const int tid = threadIdx.x;
            const int my_seed = seed_begin + (int)blockIdx.x * N + tid;
            const bool has_seed = my_seed < seed_end;

            int qid = -1;
            Domain<TC> cur = {TC(0), TC(0), TC(0), TC(0), TC(0), TC(0)};
            int level = 0;
            int active = 0;

            if (has_seed) {
                qid = my_seed;
                Vec4 sx, sy, sz, ex, ey, ez;
                TC atol[3];
                TC aerr[3] = {TC(0), TC(0), TC(0)};
                load_query_and_tol<is_vf, conservative, T, Vec4, I>(
                    qid, overlap0, overlap1, sp, ep, element_stride, elements, tol, sx, sy, sz, ex, ey, ez, atol, aerr);

                Domain<TC> root = {TC(0), TC(1), TC(0), TC(1), TC(0), TC(1)};
                int contains = 0;
                int accept = 0;
                SCCD_NP_PERQ_TICK(qid, 1);
                evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                    root, sx, sy, sz, ex, ey, ez, tol, atol, aerr, contains, accept);

                // toi[qid] with one bound per query, toi[0] when they share
                // one. Reading toi[0] unconditionally made every query prune its
                // root box against *query zero's* answer, and since a root box
                // has tlower == 0 and is_domain_valid is `tlower < toi`, it bit
                // exactly when query zero reported 0 -- a contact already present
                // at the start of the step, which these datasets produce
                // constantly. Every query whose block seeded after that answer
                // was published saw `0 < 0`, never became active, and was
                // reported as no collision. Whether it happened depended on
                // block scheduling, so the same input missed collisions in one
                // run and not the next.
                const TC seed_bound = (TC)toi[per_query ? qid : 0];
                if (contains && is_domain_valid<is_vf>(root, seed_bound, atol)) {
                    cur = root;
                    level = 0;
                    active = 1;
                }
            }

            narrow_phase_dfs_zero_stride_body<is_vf, conservative, per_query, N, T, I>(overlap0,
                                                              overlap1,
                                                              sp,
                                                              ep,
                                                              element_stride,
                                                              elements,
                                                              tol,
                                                              max_depth,
                                                              toi,
                                                              g_out,
                                                              qid,
                                                              cur,
                                                              level,
                                                              active);
        }

        template <bool is_vf, bool conservative, bool per_query, int N, typename T, typename I>
        __global__ SCCD_NP_LAUNCH_BOUNDS(N)
        void narrow_phase_dfs_zero_stride_from_stack_kernel(const I* const SCCD_RESTRICT overlap0,
                                                            const I* const SCCD_RESTRICT overlap1,
                                                            T** const SCCD_RESTRICT sp,
                                                            T** const SCCD_RESTRICT ep,
                                                            const size_t element_stride,
                                                            I** const SCCD_RESTRICT elements,
                                                            const T tol,
                                                            const int max_depth,
                                                            T* SCCD_RESTRICT toi,
                                                            Stack<TC> g_in,
                                                            Stack<TC> g_out) {
            int qid = -1;
            Domain<TC> cur = {TC(0), TC(0), TC(0), TC(0), TC(0), TC(0)};
            int level = 0;
            int active = 0;

            if (pop_global<TC>(g_in, cur, level, qid)) {
                active = 1;
            }

            narrow_phase_dfs_zero_stride_body<is_vf, conservative, per_query, N, T, I>(overlap0,
                                                              overlap1,
                                                              sp,
                                                              ep,
                                                              element_stride,
                                                              elements,
                                                              tol,
                                                              max_depth,
                                                              toi,
                                                              g_out,
                                                              qid,
                                                              cur,
                                                              level,
                                                              active);
        }

        template <bool is_vf, bool conservative, int N, typename T, typename I>
        static __device__ void narrow_phase_dfs_body(const I* const SCCD_RESTRICT overlap0,
                                                     const I* const SCCD_RESTRICT overlap1,
                                                     T** const SCCD_RESTRICT sp,
                                                     T** const SCCD_RESTRICT ep,
                                                     const size_t element_stride,
                                                     I** const SCCD_RESTRICT elements,
                                                     const T tol,
                                                     const int max_depth,
                                                     T* SCCD_RESTRICT toi,
                                                     const ToiOutput toi_output,
                                                     Stack<TC> g_out,
                                                     const T alpha,
                                                     const int qid,
                                                     Domain<TC> sampling_root,
                                                     const int initial_level,
                                                     const bool do_hard_defer) {
            static_assert(N == 32 || N == 64 || N == 128 || N == 256,
                          "SCCD_NP_THREADS_PER_BLOCK must be one of 32/64/128/256");
            using Vec4 = typename device::Vec4Type<TC>::type;
            constexpr int NT = DfsSplit<N>::NT;
            constexpr int NU = DfsSplit<N>::NU;
            constexpr int NV = DfsSplit<N>::NV;
            constexpr int S_CAP = SharedStackCap<T>::value;
            const int tid = threadIdx.x;

            __shared__ TC s_tlower[S_CAP];
            __shared__ TC s_tupper[S_CAP];
            __shared__ TC s_ulower[S_CAP];
            __shared__ TC s_uupper[S_CAP];
            __shared__ TC s_vlower[S_CAP];
            __shared__ TC s_vupper[S_CAP];
            __shared__ int s_level[S_CAP];
            __shared__ int s_qid[S_CAP];
            __shared__ int s_top;
            __shared__ TC s_toi;
            __shared__ int s_hard;
            __shared__ int s_defer_base;
            __shared__ int s_defer_cursor;
            __shared__ int warp_sums[BlockWarps<N>::count];
            __shared__ int s_root_live;

            // Was `qid * toi_stride`, which is where that name came from: the int
            // doubled as an index multiplier, 0 collapsing every query onto
            // toi[0]. The enum says which output is wanted and the index follows
            // from it, rather than the caller's flag being arithmetic.
            const int toi_idx = (toi_output == ToiOutput::PerPair) ? qid : 0;

            for (int i = tid; i < S_CAP; i += N) s_qid[i] = SCCD_QID_EMPTY;
            if (tid == 0) {
                s_top = 0;
                s_toi = (TC)toi[toi_idx];
                s_hard = 0;
                s_defer_base = -1;
                s_defer_cursor = 0;
            }
            __syncthreads();

            Stack<TC> s_stack = {s_tlower,
                                s_tupper,
                                s_ulower,
                                s_uupper,
                                s_vlower,
                                s_vupper,
                                s_level,
                                s_qid,
                                &s_top,
                                /*request=*/(int*)nullptr,
                                S_CAP};

            TC atol[3];
            TC aerr[3] = {TC(0), TC(0), TC(0)};
            Vec4 sx, sy, sz, ex, ey, ez;

            load_query_and_tol<is_vf, conservative, T, Vec4, I>(
                qid, overlap0, overlap1, sp, ep, element_stride, elements, tol, sx, sy, sz, ex, ey, ez, atol, aerr);

            // Test the root box before dicing it.
            //
            // The dice below evaluates NT*NU*NV = 128 subboxes of the root
            // unconditionally, which is the floor on what any query costs here:
            // measured on the broad-phase candidate sets, this path averages
            // 166-182 boxes per query, so the dice is 70-77% of all of it. Most
            // of those queries are pairs whose swept boxes overlap and which
            // never come close, and the multilinear hull over the root is exact,
            // so if the root does not contain the origin then no subbox of it
            // does either -- all 128 evaluations are spent proving something one
            // evaluation already proved. The earliest-impact kernel has always tested
            // the root first; this one never has.
            //
            // Reject only, deliberately. The root also satisfies the acceptance
            // test sometimes, and accepting it would report the root's t lower
            // bound -- safe, and far earlier than the answer the dice refines to.
            // Using this purely as a filter cannot change any reported value.
            if (tid == 0) {
                Domain<TC> root = {TC(0), TC(1), TC(0), TC(1), TC(0), TC(1)};
                int rc = 0, ra = 0;
                evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                    root, sx, sy, sz, ex, ey, ez, tol, atol, aerr, rc, ra);
                SCCD_NP_PERQ_TICK(qid, 1);
                s_root_live = (rc || ra) && is_domain_valid<is_vf>(root, s_toi, atol);
            }
            __syncthreads();
            if (!s_root_live) {
                if (tid == 0) atomic_min_toi<T>(&toi[toi_idx], s_toi);
                return;
            }

#ifdef SCCD_NP_SINGLE_SEED
            // One seed, the root box, on thread 0. The dice below fills the block
            // with NT*NU*NV subboxes of the root, which is what a block wants for
            // occupancy and is the opposite of what a branch-and-bound wants: all
            // of them start before any accept exists, so 128 subtrees expand in
            // lock-step with nothing to prune them. On toi_output=0 another query
            // supplies a bound; on toi_output=1 the block is alone with its query
            // and there is no bound until one of its own subtrees reaches a leaf.
            //
            // This is the switch that tests that. It was tried once before, read
            // 803 -> 871 ms on armadillo edge-edge, and was kept out on that
            // basis -- a time measurement, on a baseline since shown to swing
            // 28-48%, taken before anyone knew the path costs thousands of boxes
            // per query. Re-measure with box counts, split by output mode.
            const int ti = 0;
            const int ui = 0;
            const int vi = 0;
            const int seed_NT = 1, seed_NU = 1, seed_NV = 1;
            const bool seeded = (tid == 0);
#else
            const int ti = tid / (NU * NV);
            const int rem = tid % (NU * NV);
            const int ui = rem / NV;
            const int vi = rem % NV;
            const int seed_NT = NT, seed_NU = NU, seed_NV = NV;
            const bool seeded = true;
#endif

            // Seeding is the uniform NT*NU*NV dice on both paths.
            //
            // The dice is the wrong shape for the conservative search in
            // principle -- it commits to splitting u and v whether those axes
            // need it, where TightInclusion splits the one axis furthest past its
            // tolerance -- but measurement says that is not what costs. Replacing
            // it with a single root seed, which removes the shape mismatch
            // entirely, moved armadillo-rollers edge-edge from 803 ms to 871 ms:
            // no better, and the opposite sign from a work multiplier. A
            // breadth-first bisection ramp, which fixes the shape *and* fills the
            // block, was worse still and needed a larger shared stack merely to
            // finish.
            //
            // So the cost is in the search loop below, not in how it is seeded.
            // See benchmark/oracle/README.md for where the evidence points next.
            Domain<TC> cur;
            int contains = 0;
            int accept = 0;
            if (seeded) SCCD_NP_PERQ_TICK(qid, 1);
            sample_cell_3d<is_vf, conservative, TC, Vec4>(ti,
                                                          ui,
                                                          vi,
                                                          seed_NT,
                                                          seed_NU,
                                                          seed_NV,
                                                          sampling_root,
                                                          sx,
                                                          sy,
                                                          sz,
                                                          ex,
                                                          ey,
                                                          ez,
                                                          tol,
                                                          atol,
                                                          aerr,
                                                          contains,
                                                          accept,
                                                          cur);

            if (seeded && accept && is_domain_valid<is_vf>(cur, s_toi, atol)) {
                device::atomic_min_shared(&s_toi, cur.tlower);
            }
            __syncthreads();

            const int active_seed = seeded && contains && !accept && (cur.tlower < s_toi);

            const int co_count = block_popc<N>(active_seed, warp_sums);
            if (!co_count) {
                if (tid == 0) atomic_min_toi<T>(&toi[toi_idx], s_toi);
                return;
            }

            if (do_hard_defer && tid == 0) {
                if ((T)co_count > alpha * (T)N) {
                    s_hard = 1;
                    const int base = atomicAdd(g_out.top, co_count);
                    if (base + co_count > g_out.capacity) {
                        // Deficit will be allocated on the host's retry pass.
                        atomicAdd(g_out.request, co_count);
                    }
                    s_defer_base = base;
                    s_defer_cursor = 0;
                }
            }
            __syncthreads();

            if (s_hard) {
                if (active_seed && s_defer_base >= 0) {
                    const int rank = atomicAdd(&s_defer_cursor, 1);
                    const int slot = s_defer_base + rank;
                    if (!(slot >= 0 && slot < g_out.capacity)) {
                        // Did not fit: dropped, or accepted in the host's last round.
                        if (g_out.accept_overflow) atomic_min_toi<T>(&toi[toi_idx], cur.tlower);
                    } else {
                        g_out.tlower[slot] = cur.tlower;
                        g_out.tupper[slot] = device::min<TC>(cur.tupper, s_toi);
                        g_out.ulower[slot] = cur.ulower;
                        g_out.uupper[slot] = cur.uupper;
                        g_out.vlower[slot] = cur.vlower;
                        g_out.vupper[slot] = cur.vupper;
                        g_out.level[slot] = initial_level;
                        g_out.qid[slot] = qid;
                    }
                }
                if (tid == 0) atomic_min_toi<T>(&toi[toi_idx], s_toi);
                return;
            }

            int active = active_seed;
            int level = initial_level + 1;
            while (true) {
                if (toi_output == ToiOutput::Earliest) {
                    if (tid == 0) {
                        const TC g = atomic_min_toi<T>(&toi[toi_idx], s_toi);
                        if (g < s_toi) s_toi = g;
                    }
                    __syncthreads();
                }

                if (active && cur.tlower >= s_toi) active = 0;

                if (active && level >= max_depth) {
                    if (is_domain_valid<is_vf>(cur, s_toi, atol)) {
                        device::atomic_min_shared(&s_toi, cur.tlower);
                    }
                    active = 0;
                }

                // The conservative split halves an interval, so it eventually runs
                // out of representable midpoints. That is the same situation as
                // the depth cutoff and gets the same answer: accept the box at its
                // t lower bound, which is early and therefore safe.
                if (conservative && active && !tight_can_split<TC>(cur, atol)) {
                    if (is_domain_valid<is_vf>(cur, s_toi, atol)) {
                        device::atomic_min_shared(&s_toi, cur.tlower);
                    }
                    active = 0;
                }

                Domain<TC> push_box;
                int push_level = 0;
                int will_push = 0;

                if (active) {
                    Domain<TC> left, right;

                    cur.tupper = device::min<TC>(cur.tupper, s_toi);

                    // Guarded by the tight_can_split check above, so this cannot fail.
                    split_cell_policy<is_vf, conservative, TC, Vec4>(
                        cur, sx, sy, sz, ex, ey, ez, atol, left, right);

                    SCCD_NP_PERQ_TICK(qid, 2);
                    int cl = 0, cr = 0, al = 0, ar = 0;
                    evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                        left, sx, sy, sz, ex, ey, ez, tol, atol, aerr, cl, al);
                    evaluate_cell_3d_policy<is_vf, conservative, TC, Vec4>(
                        right, sx, sy, sz, ex, ey, ez, tol, atol, aerr, cr, ar);

                    if (!is_domain_valid<is_vf>(left, s_toi, atol)) {
                        if (cl || al) SCCD_NP_BOUND_KILL_TICK();
                        cl = 0;
                        al = 0;
                    }
                    if (!is_domain_valid<is_vf>(right, s_toi, atol)) {
                        if (cr || ar) SCCD_NP_BOUND_KILL_TICK();
                        cr = 0;
                        ar = 0;
                    }

                    if (al) {
                        device::atomic_min_shared(&s_toi, left.tlower);
                        cl = 0;
                    }
                    if (ar) {
                        device::atomic_min_shared(&s_toi, right.tlower);
                        cr = 0;
                    }

                    if (cl && cr) {
                        const bool left_first = left.tlower <= right.tlower;
                        cur = left_first ? left : right;
                        push_box = left_first ? right : left;
                        push_level = level + 1;
                        will_push = 1;
                        level += 1;
                    } else if (cl) {
                        cur = left;
                        level += 1;
                    } else if (cr) {
                        cur = right;
                        level += 1;
                    } else {
                        active = 0;
                    }
                }

                if (will_push) {
                    const int slot = reserve_slots(&s_top, 1, S_CAP);
                    if (slot >= 0 && slot < S_CAP) {
                        s_stack.tlower[slot] = push_box.tlower;
                        s_stack.tupper[slot] = push_box.tupper;
                        s_stack.ulower[slot] = push_box.ulower;
                        s_stack.uupper[slot] = push_box.uupper;
                        s_stack.vlower[slot] = push_box.vlower;
                        s_stack.vupper[slot] = push_box.vupper;
                        s_stack.level[slot] = push_level;
                        s_stack.qid[slot] = qid;
                    } else if (!push_global<TC>(g_out, push_box, push_level, qid) && g_out.accept_overflow) {
                        atomic_min_toi<T>(&toi[toi_idx], push_box.tlower);
                    }
                }

                __syncthreads();

                if (!active) {
                    int t = atomicAdd(&s_top, 0);
                    while (t > 0) {
                        const int prev = atomicCAS(&s_top, t, t - 1);
                        if (prev == t) {
                            const int slot = t - 1;
                            if (slot >= 0 && slot < S_CAP) {
                                cur.tlower = s_stack.tlower[slot];
                                cur.tupper = s_stack.tupper[slot];
                                cur.ulower = s_stack.ulower[slot];
                                cur.uupper = s_stack.uupper[slot];
                                cur.vlower = s_stack.vlower[slot];
                                cur.vupper = s_stack.vupper[slot];
                                level = s_stack.level[slot];
                                active = 1;
                            }
                            break;
                        }
                        t = prev;
                    }
                }

                __syncthreads();

                const int n_active = block_popc<N>(active, warp_sums);
                if (n_active == 0 && s_top == 0) break;
            }

            if (tid == 0) atomic_min_toi<T>(&toi[toi_idx], s_toi);
        }

        template <bool is_vf, bool conservative, int N, typename T, typename I>
        __global__ SCCD_NP_LAUNCH_BOUNDS(N)
        void narrow_phase_dfs_kernel(const I* const SCCD_RESTRICT overlap0,
                                     const I* const SCCD_RESTRICT overlap1,
                                     T** const SCCD_RESTRICT sp,
                                     T** const SCCD_RESTRICT ep,
                                     const size_t element_stride,
                                     I** const SCCD_RESTRICT elements,
                                     const T tol,
                                     const int max_depth,
                                     T* SCCD_RESTRICT toi,
                                     const ToiOutput toi_output,
                                     Stack<TC> g_out,
                                     const T alpha,
                                     const int seed_begin,
                                     const int seed_end) {
            const int qid = seed_begin + (int)blockIdx.x;
            if (qid >= seed_end) return;

            Domain<TC> root = {TC(0), TC(1), TC(0), TC(1), TC(0), TC(1)};
            narrow_phase_dfs_body<is_vf, conservative, N, T, I>(overlap0,
                                                  overlap1,
                                                  sp,
                                                  ep,
                                                  element_stride,
                                                  elements,
                                                  tol,
                                                  max_depth,
                                                  toi,
                                                  toi_output,
                                                  g_out,
                                                  alpha,
                                                  qid,
                                                  root,
                                                  /*initial_level=*/0,
                                                  /*do_hard_defer=*/true);
        }

        template <bool is_vf, bool conservative, int N, typename T, typename I>
        __global__ SCCD_NP_LAUNCH_BOUNDS(N)
        void narrow_phase_dfs_from_stack_kernel(const I* const SCCD_RESTRICT overlap0,
                                                const I* const SCCD_RESTRICT overlap1,
                                                T** const SCCD_RESTRICT sp,
                                                T** const SCCD_RESTRICT ep,
                                                const size_t element_stride,
                                                I** const SCCD_RESTRICT elements,
                                                const T tol,
                                                const int max_depth,
                                                T* SCCD_RESTRICT toi,
                                                const ToiOutput toi_output,
                                                Stack<TC> g_in,
                                                Stack<TC> g_out) {
            __shared__ int b_qid;
            __shared__ int b_level;
            __shared__ int b_have_work;
            __shared__ Domain<TC> b_cur;

            // Drain boxes until the global stack is empty, rather than one per
            // launch.
            //
            // Every round of the host's drain loop costs a kernel launch, a
            // device sync and a blocking readback, and consumes at most
            // base_grid_blocks boxes -- 264 on this part, because occupancy is
            // register-bound at 2 blocks/SM. A conservative search produces far
            // more boxes than that on hard geometry, so the run degenerated into
            // tens of thousands of near-empty rounds: measured at 11.5 s for 39k
            // edge-edge queries on armadillo-rollers, against 26 ms for the
            // mode-0 kernel.
            //
            // This is purely an optimization. A block stops as soon as the stack
            // looks empty, and the host loop still relaunches while g_top > 0, so
            // work pushed by another block after this one gave up is not lost.
            for (int drained = 0; drained < SCCD_NP_DRAIN_PER_BLOCK; ++drained) {
                if (threadIdx.x == 0) {
                    Domain<TC> popped_cur;
                    int popped_level = 0;
                    int popped_qid = -1;
                    if (pop_global<TC>(g_in, popped_cur, popped_level, popped_qid)) {
                        b_qid = popped_qid;
                        b_level = popped_level;
                        b_cur = popped_cur;
                        b_have_work = 1;
                    } else {
                        b_have_work = 0;
                    }
                }
                __syncthreads();

                if (!b_have_work) return;

                narrow_phase_dfs_body<is_vf, conservative, N, T, I>(overlap0,
                                                      overlap1,
                                                      sp,
                                                      ep,
                                                      element_stride,
                                                      elements,
                                                      tol,
                                                      max_depth,
                                                      toi,
                                                      toi_output,
                                                      g_out,
                                                      TC(0),
                                                      b_qid,
                                                      b_cur,
                                                      b_level,
                                                      /*do_hard_defer=*/false);

                // b_cur is about to be overwritten by the next pop.
                __syncthreads();
            }
        }

#if SCCD_NP_TOI_HW_MIN
        /**
         * \brief Whether the hardware double min is guaranteed to act on \p ptr.
         *
         * It is on coarse-grained device memory, which is what hipMalloc and
         * hipMallocAsync return. It is not guaranteed on fine-grained memory:
         * hipExtMallocWithFlags with hipDeviceMallocFinegrained or
         * hipDeviceMallocUncached, pinned host memory, managed memory, and, on
         * an APU, plain system memory. Anything the runtime does not describe as
         * device memory with default allocation flags answers no.
         */
        inline bool toi_supports_hw_min(const void* const ptr) {
            hipPointerAttribute_t attr{};
            if (hipPointerGetAttributes(&attr, ptr) != hipSuccess) {
                (void)hipGetLastError();  // an unknown pointer is an answer, not an error
                return false;
            }
            // ROCm 5 names the field memoryType; type exists alone only from ROCm 6.0.
#if HIP_VERSION_MAJOR >= 6
            const hipMemoryType type = attr.type;
#else
            const hipMemoryType type = attr.memoryType;
#endif
            // allocationFlags holds the flags hipExtMallocWithFlags was given, 0 for hipMalloc and
            // hipMallocAsync: any flag (fine-grained, uncached, contiguous, which is uncached too, or
            // signal memory) answers no.
            return type == hipMemoryTypeDevice && !attr.isManaged && attr.allocationFlags == 0;
        }
#endif

        template <bool is_vf, bool conservative, typename T, typename I>
        int narrow_phase_generic(const size_t noverlaps,
                                 const I* const SCCD_RESTRICT overlap0,
                                 const I* const SCCD_RESTRICT overlap1,
                                 // Geometric data
                                 T** const SCCD_RESTRICT v0,
                                 T** const SCCD_RESTRICT v1,
                                 const size_t element_stride,
                                 I** const SCCD_RESTRICT elements,
                                 // Output
                                 const T max_toi,
                                 T* const SCCD_RESTRICT d_toi_out,
                                 const int max_depth,
                                 const T tol,
                                 const ToiOutput toi_output,
                                 const ToiMemory toi_memory) {
            SCCD_CUDA_LAST_ERROR();

            // 0, not max_toi. This is an int-returning function and the return
            // is a status, as in narrow_phase_tight_vf: 0 means the call
            // succeeded. Returning the time of impact here narrowed a T to an
            // int, so the device vf/ee entry points reported 1 on an empty
            // candidate list and 0 otherwise -- two different meanings from one
            // function, neither documented. Nothing checked it, which is why it
            // survived.
            if (noverlaps == 0) return 0;
            assert(d_toi_out != nullptr);

            // toi length: 1 for ToiOutput::Earliest (all candidates share toi[0]),
            //             noverlaps for ToiOutput::PerPair (one per candidate).
            const size_t toi_n = (toi_output == ToiOutput::Earliest) ? 1 : noverlaps;

            // Where the kernels keep the time of impact. With the hardware min
            // (SCCD_NP_TOI_HW_MIN) that has to be coarse-grained device memory:
            // the caller's output when it is, otherwise an internal buffer whose
            // result is copied out at the end. The search initialises it below,
            // so nothing has to be copied in.
#if SCCD_NP_TOI_HW_MIN
            // A caller that states coarse-grained device memory (ToiMemory::Device) skips the query.
            const bool toi_staged = std::is_same<T, double>::value && toi_memory != ToiMemory::Device &&
                                    !toi_supports_hw_min(d_toi_out);
            T* const SCCD_RESTRICT d_toi =
                toi_staged ? workspace(WorkspaceSlot::NarrowPhaseToi).get_as<T>(toi_n) : d_toi_out;
#else
            (void)toi_memory;
            T* const SCCD_RESTRICT d_toi = d_toi_out;
#endif

            // SCCD_READ_ENV stringifies the variable name, so the local must
            // carry the prefixed spelling: a local named `alpha` would read a
            // bare lowercase `alpha` from the environment, and an unprefixed
            // name in a library's process is a collision waiting to happen.
            double SCCD_NP_ALPHA = 0.5;
            SCCD_READ_ENV(SCCD_NP_ALPHA, atof);
            const T np_alpha = (T)SCCD_NP_ALPHA;


            // ----------------------------------------------------------------
            // Auto-sized hyperparameters.
            //
            //   SCCD_BLOCKS_PER_SM    -> from CUDA occupancy API
            //   SCCD_GSTACK_CAP_MAX   -> soft cap on a single grow step
            //   SCCD_BATCH_SIZE       -> candidates per outer iteration
            //                            (default: noverlaps)
            //
            // The global stack starts empty and is grown on demand from the
            // deficit the kernel reports. There is no SCCD_GSTACK_CAP_INIT: it
            // was documented here for a while but never read anywhere.
            //
            // Any of these can be overridden via the matching env var.
            // ----------------------------------------------------------------
            // Cached: see device_properties() for why it is not queried per call.
            const cudaDeviceProp& prop = device_properties();

            constexpr int N = SCCD_NP_THREADS_PER_BLOCK;
#ifdef SCCD_NP_COUNT_BOXES
            const int S_CAP_DIAG = SharedStackCap<T>::value;
            int drain_rounds_total = 0;
#endif

            int SCCD_BLOCKS_PER_SM = 4;
            {
                int occ = 0;
                if (cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                        &occ, (const void*)narrow_phase_dfs_zero_stride_from_stack_kernel<is_vf, conservative, false, N, T, I>, N, 0) ==
                        cudaSuccess &&
                    occ > 0) {
                    SCCD_BLOCKS_PER_SM = occ;
                }
            }

            SCCD_READ_ENV(SCCD_BLOCKS_PER_SM, atoi);
            // printf("SCCD_BLOCKS_PER_SM: %d, SCCD_NP_THREADS_PER_BLOCK: %d\n",
            //        SCCD_BLOCKS_PER_SM,
            //        SCCD_NP_THREADS_PER_BLOCK);

            int base_grid_blocks = prop.multiProcessorCount * SCCD_BLOCKS_PER_SM;
            if (base_grid_blocks <= 0) base_grid_blocks = 1;

            // Batch size: candidates processed per outer iteration.
            int SCCD_BATCH_SIZE = 0;
            SCCD_READ_ENV(SCCD_BATCH_SIZE, atoi);
            const size_t batch_size = (SCCD_BATCH_SIZE > 0) ? (size_t)SCCD_BATCH_SIZE : noverlaps;

            int gstack_cap = 0;

            int SCCD_GSTACK_CAP_MAX = INT_MAX;
            SCCD_READ_ENV(SCCD_GSTACK_CAP_MAX, atoi);

            // Keyed on the compute type, not the interface type: the stack carries
            // box bounds, which the search holds in double whatever the caller's
            // geometry is stored as. A float and a double caller therefore share
            // one persistent stack rather than each growing their own.
            PersistentDfsStack<TC>& gstack = persistent_dfs_stack<TC>();

            if (!gstack.counters) {
                SCCD_CHECK_CUDA(cudaMalloc(&gstack.counters, 4 * sizeof(int)));
                // Pinned staging: these two words are read back once per drain
                // iteration, and a pageable destination forces the driver
                // through an extra bounce buffer each time.
                SCCD_CHECK_CUDA(cudaHostAlloc(&gstack.host_counters, 4 * sizeof(int), cudaHostAllocDefault));
                // The stack's arrays grow only once the counters exist, so this covers them too.
                cached_memory_allocated();
            }
            // Two write cursors, one per buffer, and one deficit counter.
            int* const g_cursor[2] = {gstack.counters, gstack.counters + 1};
            int* const g_request = gstack.counters + 2;

            TC* g_tlower = gstack.tlower;
            TC* g_tupper = gstack.tupper;
            TC* g_ulower = gstack.ulower;
            TC* g_uupper = gstack.uupper;
            TC* g_vlower = gstack.vlower;
            TC* g_vupper = gstack.vupper;
            int* g_level = gstack.level;
            int* g_qid = gstack.qid;
            gstack_cap = gstack.cap;

            // Bytes one unit of capacity costs, across all eight arrays. Each is
            // double-buffered, so a unit buys two slots.
            const size_t gstack_bytes_per_cap = 2 * (6 * sizeof(TC) + 2 * sizeof(int));

            // Largest capacity the device can actually hold, leaving the geometry,
            // the overlap list and the output where they are. The request the
            // caller derives from the deficit is a count of boxes the search
            // produced, not of boxes that must be resident at once, so on a deep
            // tree it can ask for far more than exists -- clamp it here rather
            // than letting the allocation fail.
            auto gstack_cap_ceiling = [&]() -> int {
                size_t free_bytes = 0, total_bytes = 0;
                if (cudaMemGetInfo(&free_bytes, &total_bytes) != cudaSuccess) return INT_MAX;
                // Spend at most three quarters of what is free, so growing the
                // stack never starves the next allocation the pipeline makes.
                const size_t budget = (free_bytes / 4) * 3;
                const size_t cap = budget / gstack_bytes_per_cap;
                return (cap > (size_t)INT_MAX) ? INT_MAX : (int)cap;
            };

            // Grow into temporaries and commit only once every allocation has
            // succeeded. Freeing first and trusting the mallocs leaves the stack
            // as null pointers with a capacity that says otherwise, and the only
            // guard the device push has is that capacity -- so the next launch
            // scatters through null, and the fault surfaces at whatever
            // synchronisation comes next rather than where it was caused. This is
            // the contract DeviceWorkspace::get already follows.
            auto grow_stack = [&](int new_cap) {
                if (new_cap <= gstack_cap) return;
                const int ceiling = gstack_cap_ceiling();
                if (new_cap > ceiling) new_cap = ceiling;
                if (new_cap <= gstack_cap) return;

                TC* n_tlower = nullptr;
                TC* n_tupper = nullptr;
                TC* n_ulower = nullptr;
                TC* n_uupper = nullptr;
                TC* n_vlower = nullptr;
                TC* n_vupper = nullptr;
                int* n_level = nullptr;
                int* n_qid = nullptr;

                const size_t nreal = 2 * (size_t)new_cap * sizeof(TC);
                const size_t nint = 2 * (size_t)new_cap * sizeof(int);

                const bool ok = cudaMalloc(&n_tlower, nreal) == cudaSuccess &&
                                cudaMalloc(&n_tupper, nreal) == cudaSuccess &&
                                cudaMalloc(&n_ulower, nreal) == cudaSuccess &&
                                cudaMalloc(&n_uupper, nreal) == cudaSuccess &&
                                cudaMalloc(&n_vlower, nreal) == cudaSuccess &&
                                cudaMalloc(&n_vupper, nreal) == cudaSuccess &&
                                cudaMalloc(&n_level, nint) == cudaSuccess &&
                                cudaMalloc(&n_qid, nint) == cudaSuccess;

                if (!ok) {
                    // Keep the stack that already works. The caller sees that the
                    // capacity did not change and runs one last round that accepts
                    // what does not fit, which keeps the result conservative.
                    free_device(n_tlower);
                    free_device(n_tupper);
                    free_device(n_ulower);
                    free_device(n_uupper);
                    free_device(n_vlower);
                    free_device(n_vupper);
                    free_device(n_level);
                    free_device(n_qid);
                    cudaGetLastError();
                    fprintf(stderr,
                            "sccd: narrow phase could not grow the global stack to %d "
                            "(%.2f GiB); staying at %d.\n",
                            new_cap,
                            (double)new_cap * (double)gstack_bytes_per_cap / (1024.0 * 1024.0 * 1024.0),
                            gstack_cap);
                    return;
                }

                free_device(g_tlower);
                free_device(g_tupper);
                free_device(g_ulower);
                free_device(g_uupper);
                free_device(g_vlower);
                free_device(g_vupper);
                free_device(g_level);
                free_device(g_qid);

                g_tlower = n_tlower;
                g_tupper = n_tupper;
                g_ulower = n_ulower;
                g_uupper = n_uupper;
                g_vlower = n_vlower;
                g_vupper = n_vupper;
                g_level = n_level;
                g_qid = n_qid;
                gstack_cap = new_cap;
            };

#ifdef SCCD_NP_COUNT_BOXES
            unsigned long long* d_perq = nullptr;
            {
                const unsigned long long zero = 0;
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_evals, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_depth_accept, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_push_shared, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_push_global, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_push_lost, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_bound_killed, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_active_sum, &zero, sizeof(zero)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_iters, &zero, sizeof(zero)));
                unsigned long long lvl_zero[80] = {0};
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_level, lvl_zero, sizeof(lvl_zero)));
                SCCD_CHECK_CUDA(cudaMalloc(&d_perq, noverlaps * sizeof(unsigned long long)));
                SCCD_CHECK_CUDA(cudaMemset(d_perq, 0, noverlaps * sizeof(unsigned long long)));
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_perq, &d_perq, sizeof(d_perq)));
            }
#endif

            // One-time toi init.  Stack arrays are sized on demand below.
            {
                const int block = 256;
                const size_t grid_sz = (toi_n + block - 1) / block;
                const int grid = (grid_sz > (size_t)INT_MAX) ? INT_MAX : (int)grid_sz;
                init_narrow_phase_kernel<T><<<grid, block>>>(toi_n, max_toi, d_toi);
                SCCD_CUDA_LAST_ERROR();
            }

            dim3 block_pass1(SCCD_NP_THREADS_PER_BLOCK, 1, 1);

            // Batch loop.  Each batch runs Pass 1 (seed-driven) then a
            // Pass 2 drain loop on whatever spilled to g_out.  If any
            // push overflowed (g_request > 0) the entire batch is
            // retried after growing the stack -- TOIs are preserved
            // across retries, so subsequent attempts prune more
            // aggressively.
            for (size_t begin = 0; begin < noverlaps; begin += batch_size) {
                const size_t end = (begin + batch_size < noverlaps) ? (begin + batch_size) : noverlaps;
                const int this_batch = (int)(end - begin);

                int retry_rounds = 0;
                bool stalled = false;  // the last grow could not add capacity
                while (true) {
                    // The last round the host will run, by count or because the
                    // queue cannot grow: overflowing boxes are accepted, not dropped.
                    const bool last_chance = stalled || retry_rounds + 1 >= SCCD_NP_MAX_RETRY_ROUNDS;
                    // g_top and g_request are adjacent ints, so one memset
                    // replaces what was a full kernel launch to zero two words.
                    SCCD_CHECK_CUDA(cudaMemsetAsync(gstack.counters, 0, 3 * sizeof(int)));
#ifdef SCCD_NP_COUNT_BOXES
                    fprintf(stderr,
                            "sccd-np-retry batch=[%zu,%zu) attempt=%d gstack_cap=%d\n",
                            begin,
                            end,
                            retry_rounds,
                            gstack_cap);
#endif

                    // The two halves of the queue. A launch reads one and writes
                    // the other, so `make_buf(w)` is the write buffer for round w
                    // and `make_buf(w ^ 1)` the read buffer, with the roles
                    // swapping each drain round.
                    const auto make_buf = [&](const int half, const int count) {
                        const size_t off = (size_t)half * (size_t)gstack_cap;
                        Stack<TC> b = {g_tlower + off,
                                       g_tupper + off,
                                       g_ulower + off,
                                       g_uupper + off,
                                       g_vlower + off,
                                       g_vupper + off,
                                       g_level + off,
                                       g_qid + off,
                                       g_cursor[half],
                                       g_request,
                                       gstack_cap,
                                       count,
                                       last_chance ? 1 : 0};
                        return b;
                    };

                    int write_half = 0;
                    Stack<TC> g_out = make_buf(write_half, 0);

                    // Pass 1: seed-driven.
                    //
                    // ToiOutput::PerPair runs one thread per query, as Earliest does,
                    // with a per-thread bound and a per-query output slot.
                    //
                    // A block per query is the obvious alternative and is
                    // slower: it is bound by scheduling the blocks rather than by
                    // the search -- 843,414 of them on cloth-funnel, each
                    // classifying 63 boxes across 128 threads, half a box per
                    // thread. One thread per query measures 4.47x, 2.76x and
                    // 4.43x faster on the three scenes, with identical false
                    // positives and no missed collisions.
                    //
                    // SCCD_NP_S1_BLOCK_PER_QUERY=1 restores the old kernel. It is
                    // kept because the thread-per-query path has one session's
                    // measurement behind it, and because a query heavy enough to
                    // want a whole block is exactly what the global queue is for
                    // -- if such a workload turns up, this is the switch to try.
                    const bool s1_thread_per_query = [] {
                        const char* e = getenv("SCCD_NP_S1_BLOCK_PER_QUERY");
                        return !(e != nullptr && atoi(e) != 0);
                    }();
                    if (toi_output == ToiOutput::Earliest || s1_thread_per_query) {
                        const int grid_blocks_zs = (this_batch + N - 1) / N;
                        dim3 grid_pass1_zs(grid_blocks_zs, 1, 1);
                        if (toi_output == ToiOutput::Earliest) {
                        narrow_phase_dfs_zero_stride_kernel<is_vf, conservative, false, N, T, I>
                            <<<grid_pass1_zs, block_pass1>>>(overlap0,
                                                             overlap1,
                                                             v0,
                                                             v1,
                                                             element_stride,
                                                             elements,
                                                             tol,
                                                             max_depth,
                                                             d_toi,
                                                             g_out,
                                                             (int)begin,
                                                             (int)end);
                        } else {
                            narrow_phase_dfs_zero_stride_kernel<is_vf, conservative, true, N, T, I>
                                <<<grid_pass1_zs, block_pass1>>>(overlap0,
                                                                 overlap1,
                                                                 v0,
                                                                 v1,
                                                                 element_stride,
                                                                 elements,
                                                                 tol,
                                                                 max_depth,
                                                                 d_toi,
                                                                 g_out,
                                                                 (int)begin,
                                                                 (int)end);
                        }
                    } else {
                        dim3 grid_pass1(this_batch, 1, 1);
                        narrow_phase_dfs_kernel<is_vf, conservative, SCCD_NP_THREADS_PER_BLOCK, T, I>
                            <<<grid_pass1, block_pass1>>>(overlap0,
                                                          overlap1,
                                                          v0,
                                                          v1,
                                                          element_stride,
                                                          elements,
                                                          tol,
                                                          max_depth,
                                                          d_toi,
                                                          toi_output,
                                                          g_out,
                                                          np_alpha,
                                                          (int)begin,
                                                          (int)end);
                    }
                    SCCD_CUDA_LAST_ERROR();

#if SCCD_NP_FUSED_COUNTER_READ
                    // The three counters are adjacent, so each read takes all of
                    // them and the deficit check after the drain uses the copy
                    // the last read already made. Nothing is launched between
                    // that read and the check, so the value is the same one the
                    // separate copy would return -- minus one blocking copy.
                    auto read_cursor = [&](const int half) {
                        SCCD_CHECK_CUDA(cudaMemcpy(
                            gstack.host_counters, gstack.counters, 3 * sizeof(int), cudaMemcpyDeviceToHost));
                        const int n = gstack.host_counters[half];
                        return n > gstack_cap ? gstack_cap : n;
                    };
#else
                    auto read_cursor = [&](const int half) {
                        SCCD_CHECK_CUDA(cudaMemcpy(
                            gstack.host_counters, g_cursor[half], sizeof(int), cudaMemcpyDeviceToHost));
                        const int n = gstack.host_counters[0];
                        return n > gstack_cap ? gstack_cap : n;
                    };
#endif

                    int h_g_top = read_cursor(write_half);

                    // Pass 2: drain what Pass 1 wrote. Each round reads the buffer
                    // the previous round filled and writes the other one, so a
                    // launch never touches a buffer anyone else is touching and
                    // neither side has to wait for the other. Relaunch until the
                    // round produces nothing.
                    while (h_g_top > 0) {
#ifdef SCCD_NP_COUNT_BOXES
                        ++drain_rounds_total;
#endif
                        const Stack<TC> g_in = make_buf(write_half, h_g_top);
                        write_half ^= 1;
                        // The write cursor for the buffer we are about to fill has
                        // to start at zero, and the read cursor for g_in is the
                        // same word we just read the count from -- reset it so the
                        // claims in pop_global start from the first entry.
                        SCCD_CHECK_CUDA(cudaMemsetAsync(g_cursor[write_half], 0, sizeof(int)));
                        SCCD_CHECK_CUDA(cudaMemsetAsync(g_cursor[write_half ^ 1], 0, sizeof(int)));
                        g_out = make_buf(write_half, 0);

                        // The grid must cover every entry in the read buffer,
                        // uncapped. A cap works only when the loop relaunches
                        // against the same stack until it empties; with two
                        // buffers the unread remainder is discarded at the swap.
                        // One thread per entry for the earliest-impact kernel;
                        // the block-per-query kernel claims up to
                        // SCCD_NP_DRAIN_PER_BLOCK each.
                        long long need = (toi_output == ToiOutput::Earliest || s1_thread_per_query)
                                             ? ((long long)h_g_top + N - 1) / N
                                             : ((long long)h_g_top + SCCD_NP_DRAIN_PER_BLOCK - 1) /
                                                   SCCD_NP_DRAIN_PER_BLOCK;
                        if (need < 1) need = 1;
                        if (need > 2147483647LL) need = 2147483647LL;
                        dim3 grid_pass2((unsigned)need, 1, 1);

                        if (toi_output == ToiOutput::Earliest) {
                            narrow_phase_dfs_zero_stride_from_stack_kernel<is_vf, conservative, false, N, T, I><<<grid_pass2, block_pass1>>>(
                                overlap0, overlap1, v0, v1, element_stride, elements, tol, max_depth, d_toi, g_in, g_out);
                        } else if (s1_thread_per_query) {
                            narrow_phase_dfs_zero_stride_from_stack_kernel<is_vf, conservative, true, N, T, I><<<grid_pass2, block_pass1>>>(
                                overlap0, overlap1, v0, v1, element_stride, elements, tol, max_depth, d_toi, g_in, g_out);
                        } else {
                            narrow_phase_dfs_from_stack_kernel<is_vf, conservative, N, T, I>
                                <<<grid_pass2, block_pass1>>>(overlap0,
                                                              overlap1,
                                                              v0,
                                                              v1,
                                                              element_stride,
                                                              elements,
                                                              tol,
                                                              max_depth,
                                                              d_toi,
                                                              toi_output,
                                                              g_in,
                                                              g_out);
                        }
                        SCCD_CUDA_LAST_ERROR();

                        h_g_top = read_cursor(write_half);
                    }

                    // Did anything overflow during Pass 1 or Pass 2?
                    // Grow and retry the entire batch from seeds; the
                    // tighter TOIs from this attempt cut the work tree
                    // on the next pass.
#if SCCD_NP_FUSED_COUNTER_READ
                    const int h_g_request = gstack.host_counters[2];
#else
                    SCCD_CHECK_CUDA(
                        cudaMemcpy(gstack.host_counters + 1, g_request, sizeof(int), cudaMemcpyDeviceToHost));
                    const int h_g_request = gstack.host_counters[1];
#endif
                    if (h_g_request <= 0) break;

                    // Bound the grow-and-retry. Each round reruns the whole batch,
                    // and the growth step is only as large as the deficit the last
                    // round happened to report, so a search that keeps overflowing
                    // can spin here for an unbounded number of full-batch reruns --
                    // which is how a kernel that produced too many boxes showed up
                    // as a hang rather than as a slow run. A dropped box can hold
                    // the earliest root, so a round with drops can answer late; the
                    // last round therefore accepted its overflow at the boxes'
                    // lower bounds in t, which is early, never late, and stopping
                    // after it is safe. The toi carried over from earlier rounds are
                    // lower bounds of accepted boxes and are kept.
                    if (last_chance) {
                        fprintf(stderr,
                                "sccd: narrow phase stopped growing the global stack after %d rounds "
                                "(deficit %d, capacity %d); boxes that did not fit were accepted, so "
                                "the result is conservative but may be early.\n",
                                retry_rounds + 1,
                                h_g_request,
                                gstack_cap);
                        break;
                    }
                    ++retry_rounds;

                    // printf("Overflowed: %d\n", h_g_request);

                    // Grow by the deficit, deliberately, not geometrically.
                    //
                    // Doubling looks like the textbook fix for repeated reallocs,
                    // and it is a regression here: every call memsets the whole
                    // stack capacity to restore the empty slot marker, so an
                    // oversized stack is paid for on every subsequent call, not
                    // once. Measured on armadillo-rollers edge-edge, doubling cost
                    // 803 -> ~950 ms. The retry count is bounded by
                    // SCCD_NP_MAX_RETRY_ROUNDS instead, which is what actually
                    // needed fixing.
                    int grow_by = h_g_request;
                    if (grow_by > SCCD_GSTACK_CAP_MAX) grow_by = SCCD_GSTACK_CAP_MAX;
                    const long long target_ll = (long long)gstack_cap + (long long)grow_by;
                    const int new_cap = (target_ll > (long long)INT_MAX) ? INT_MAX : (int)target_ll;
                    const int cap_before = gstack_cap;
                    grow_stack(new_cap);
                    stalled = (gstack_cap == cap_before);
                }
            }

            // Hand the (possibly grown) buffers back for the next call.
            gstack.tlower = g_tlower;
            gstack.tupper = g_tupper;
            gstack.ulower = g_ulower;
            gstack.uupper = g_uupper;
            gstack.vlower = g_vlower;
            gstack.vupper = g_vupper;
            gstack.level = g_level;
            gstack.qid = g_qid;
            gstack.cap = gstack_cap;

#if SCCD_NP_TOI_HW_MIN
            // The null stream, as the kernels, so the copy follows them and the
            // caller sees the result on the terms it would have without staging.
            // HIP-only code, hence the hip* names.
            if (toi_staged) {
                SCCD_CHECK_CUDA(hipMemcpyAsync(d_toi_out, d_toi, toi_n * sizeof(T), hipMemcpyDefault, 0));
                // Waited for: the output may be host memory (pinned, managed, an APU's), which the
                // caller reads without a device call, and without staging the result is complete on
                // return (the last counter read waits for the last kernel). The kernels are done, so
                // this waits only for the copy. Only the staged path pays it.
                SCCD_CHECK_CUDA(hipStreamSynchronize(0));
            }
#endif

            SCCD_CUDA_LAST_ERROR();

#ifdef SCCD_NP_COUNT_BOXES
            {
                unsigned long long evals = 0, bound_killed = 0;
                SCCD_CHECK_CUDA(cudaDeviceSynchronize());
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&evals, g_np_evals, sizeof(evals)));
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&bound_killed, g_np_bound_killed, sizeof(bound_killed)));
                unsigned long long act = 0, iters = 0;
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&act, g_np_active_sum, sizeof(act)));
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&iters, g_np_iters, sizeof(iters)));
                fprintf(stderr,
                        "sccd-np-active per_pair=%d threads_per_block=%d iters=%llu mean_active=%.2f occupancy=%.1f%%\n",
                        toi_output, SCCD_NP_THREADS_PER_BLOCK, iters,
                        iters ? (double)act / (double)iters : 0.0,
                        iters ? 100.0 * (double)act / ((double)iters * SCCD_NP_THREADS_PER_BLOCK) : 0.0);
                fprintf(stderr,
                        "sccd-np-count %s %s stride=%d queries=%zu corner_evals=%llu per_query=%.1f "
                        "bound_killed=%llu comparable=%llu\n",
                        is_vf ? "vf" : "ee",
                        conservative ? "conservative" : "mode0",
                        toi_output,
                        noverlaps,
                        evals,
                        noverlaps ? (double)evals / (double)noverlaps : 0.0,
                        bound_killed,
                        evals - bound_killed);

                std::vector<unsigned long long> perq(noverlaps, 0ull);
                SCCD_CHECK_CUDA(cudaMemcpy(perq.data(),
                                           d_perq,
                                           noverlaps * sizeof(unsigned long long),
                                           cudaMemcpyDeviceToHost));
                unsigned long long hist[24] = {0}, worst = 0;
                size_t worst_q = 0;
                for (size_t q = 0; q < noverlaps; ++q) {
                    unsigned long long n = perq[q];
                    if (n > worst) {
                        worst = n;
                        worst_q = q;
                    }
                    int b = 0;
                    while (n > 1 && b < 23) {
                        n >>= 1;
                        ++b;
                    }
                    ++hist[b];
                }
                fprintf(stderr,
                        "sccd-np-hist device stride=%d queries=%zu worst=%llu at=%zu hist=",
                        toi_output,
                        noverlaps,
                        worst,
                        worst_q);
                for (int b = 0; b < 24; ++b) fprintf(stderr, "%llu%s", hist[b], b == 23 ? "\n" : ",");

                // The histogram says a few queries carry almost everything and
                // says nothing about *which*, so there has never been a way to
                // look at one. SCCD_NP_WORST_CSV names a file; the geometry of
                // the costliest queries is appended to it in the datasets' own
                // query-CSV format, which sccd_np_trace reads, so one of them can
                // be run on both machines and diffed box by box.
                //
                // Written as value/1 rather than as a dyadic rational: the
                // coordinates have already been through the mesh (float) or the
                // parser (double) by this point, so there is no exact rational to
                // recover, and %.17g round-trips a double exactly.
                if (const char* worst_csv = getenv("SCCD_NP_WORST_CSV")) {
                    int want = 4;
                    if (const char* n = getenv("SCCD_NP_WORST_N")) {
                        want = atoi(n);
                        if (want < 1) want = 1;
                    }
                    std::vector<size_t> order(noverlaps);
                    for (size_t q = 0; q < noverlaps; ++q) order[q] = q;
                    const size_t take = (size_t)want < noverlaps ? (size_t)want : noverlaps;
                    std::partial_sort(order.begin(), order.begin() + take, order.end(),
                                      [&](size_t a, size_t b) { return perq[a] > perq[b]; });

                    // Everything needed to reconstruct a query lives on the
                    // device: two index arrays, three or four element rows, and
                    // the point rows behind two arrays of device pointers.
                    std::vector<I> h_o0(noverlaps), h_o1(noverlaps);
                    SCCD_CHECK_CUDA(cudaMemcpy(h_o0.data(), overlap0, noverlaps * sizeof(I), cudaMemcpyDeviceToHost));
                    SCCD_CHECK_CUDA(cudaMemcpy(h_o1.data(), overlap1, noverlaps * sizeof(I), cudaMemcpyDeviceToHost));
                    T* h_sp[3];
                    T* h_ep[3];
                    SCCD_CHECK_CUDA(cudaMemcpy(h_sp, v0, 3 * sizeof(T*), cudaMemcpyDeviceToHost));
                    SCCD_CHECK_CUDA(cudaMemcpy(h_ep, v1, 3 * sizeof(T*), cudaMemcpyDeviceToHost));
                    const int nrows = is_vf ? 3 : 2;
                    I* h_elem[4] = {nullptr, nullptr, nullptr, nullptr};
                    SCCD_CHECK_CUDA(cudaMemcpy(h_elem, elements, nrows * sizeof(I*), cudaMemcpyDeviceToHost));

                    auto node_at = [&](I* row, const I e) {
                        I v = 0;
                        SCCD_CHECK_CUDA(cudaMemcpy(&v, row + (size_t)e * element_stride, sizeof(I),
                                                   cudaMemcpyDeviceToHost));
                        return v;
                    };
                    auto point_at = [&](T* const rows[3], const I node, double out[3]) {
                        for (int d = 0; d < 3; ++d) {
                            T v = T(0);
                            SCCD_CHECK_CUDA(cudaMemcpy(&v, rows[d] + (size_t)node, sizeof(T),
                                                       cudaMemcpyDeviceToHost));
                            out[d] = (double)v;
                        }
                    };

                    FILE* f = fopen(worst_csv, "a");
                    if (f) {
                        for (size_t k = 0; k < take; ++k) {
                            const size_t q = order[k];
                            if (perq[q] == 0) break;  // nothing left worth dumping
                            I node[4];
                            if (is_vf) {
                                node[0] = h_o0[q];
                                for (int r = 0; r < 3; ++r) node[r + 1] = node_at(h_elem[r], h_o1[q]);
                            } else {
                                node[0] = node_at(h_elem[0], h_o0[q]);
                                node[1] = node_at(h_elem[1], h_o0[q]);
                                node[2] = node_at(h_elem[0], h_o1[q]);
                                node[3] = node_at(h_elem[1], h_o1[q]);
                            }
                            fprintf(stderr, "sccd-np-worst %s stride=%d q=%zu boxes=%llu -> %s\n",
                                    is_vf ? "vf" : "ee", toi_output, q, perq[q], worst_csv);
                            // Four start points then four end points, one row
                            // each: the layout every query CSV in data/ uses.
                            for (int half = 0; half < 2; ++half) {
                                T* const* rows = half == 0 ? h_sp : h_ep;
                                for (int k4 = 0; k4 < 4; ++k4) {
                                    double xyz[3];
                                    point_at(rows, node[k4], xyz);
                                    fprintf(f, "%.17g,1,%.17g,1,%.17g,1\n", xyz[0], xyz[1], xyz[2]);
                                }
                            }
                        }
                        fclose(f);
                    } else {
                        fprintf(stderr, "sccd-np-worst: could not open %s\n", worst_csv);
                    }
                }

                unsigned long long lvl[80] = {0}, depth_acc = 0;
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(lvl, g_np_level, sizeof(lvl)));
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&depth_acc, g_np_depth_accept, sizeof(depth_acc)));
                unsigned long long ps = 0, pg = 0, pl = 0;
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&ps, g_np_push_shared, sizeof(ps)));
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&pg, g_np_push_global, sizeof(pg)));
                SCCD_CHECK_CUDA(cudaMemcpyFromSymbol(&pl, g_np_push_lost, sizeof(pl)));
                fprintf(stderr,
                        "sccd-np-push stride=%d s_cap=%d shared=%llu global=%llu lost=%llu drains=%d\n",
                        toi_output,
                        S_CAP_DIAG,
                        ps,
                        pg,
                        pl,
                        drain_rounds_total);
                fprintf(stderr, "sccd-np-level device depth_accept=%llu levels=", depth_acc);
                for (int b = 0; b < 80; ++b) fprintf(stderr, "%llu%s", lvl[b], b == 79 ? "\n" : ",");

                const unsigned long long* np = nullptr;
                SCCD_CHECK_CUDA(cudaMemcpyToSymbol(g_np_perq, &np, sizeof(np)));
                SCCD_CHECK_CUDA(free_device(d_perq));
            }
#endif
            return 0;
        }

        template <typename T, typename I>
        int narrow_phase_ee(const size_t noverlaps,
                            const I* const SCCD_RESTRICT overlap0,
                            const I* const SCCD_RESTRICT overlap1,
                            // Geometric data
                            T** const SCCD_RESTRICT v0,
                            T** const SCCD_RESTRICT v1,
                            const size_t element_stride,
                            I** const SCCD_RESTRICT edges,
                            // Output
                            const T max_toi,
                            T* const SCCD_RESTRICT toi,
                            const int max_depth,
                            const T tol,
                            const ToiOutput toi_output,
                            const ToiMemory toi_memory) {
            if (narrow_phase_mode_is_tight(narrow_phase_mode())) {
                return narrow_phase_generic<false, true, T, I>(
                    noverlaps, overlap0, overlap1, v0, v1, element_stride, edges, max_toi, toi, max_depth, tol, toi_output, toi_memory);
            }
            return narrow_phase_generic<false, false, T, I>(
                noverlaps, overlap0, overlap1, v0, v1, element_stride, edges, max_toi, toi, max_depth, tol, toi_output, toi_memory);
        }

        template <typename T, typename I>
        int narrow_phase_vf(const size_t noverlaps,
                            const I* const SCCD_RESTRICT voverlap,
                            const I* const SCCD_RESTRICT first_out,
                            // Geometric data
                            T** const SCCD_RESTRICT v0,
                            T** const SCCD_RESTRICT v1,
                            const size_t element_stride,
                            I** const SCCD_RESTRICT faces,
                            const T max_toi,
                            T* const SCCD_RESTRICT toi,
                            const int max_depth,
                            const T tol,
                            const ToiOutput toi_output,
                            const ToiMemory toi_memory) {
            if (narrow_phase_mode_is_tight(narrow_phase_mode())) {
                return narrow_phase_generic<true, true, T, I>(
                    noverlaps, voverlap, first_out, v0, v1, element_stride, faces, max_toi, toi, max_depth, tol, toi_output, toi_memory);
            }
            return narrow_phase_generic<true, false, T, I>(
                noverlaps, voverlap, first_out, v0, v1, element_stride, faces, max_toi, toi, max_depth, tol, toi_output, toi_memory);
        }

        template <typename T>
        int minmax(const T* const SCCD_RESTRICT data, const size_t n, T* const h_min, T* const h_max) {
            if (n == 0) {
                *h_min = std::numeric_limits<T>::max();
                *h_max = std::numeric_limits<T>::lowest();
                return 0;
            }

            auto begin = thrust::device_pointer_cast(data);
            auto minmax = thrust::minmax_element(begin, begin + n);
            SCCD_CHECK_CUDA(
                cudaMemcpy(h_min, thrust::raw_pointer_cast(minmax.first), sizeof(*h_min), cudaMemcpyDeviceToHost));
            SCCD_CHECK_CUDA(
                cudaMemcpy(h_max, thrust::raw_pointer_cast(minmax.second), sizeof(*h_max), cudaMemcpyDeviceToHost));
            return 0;
        }

        // The narrow phase's traversal stacks, released for release_cached_memory (sccd_broadphase.cu).
        void release_dfs_stacks() {
            persistent_dfs_stack<float>().release();
            persistent_dfs_stack<double>().release();
        }

#if defined(__HIP_PLATFORM_SPIRV__)
        // The device memory the traversal stacks hold, float and double (sccd_broadphase.cu).
        void dfs_stack_bytes(size_t (&bytes)[2]) {
            const auto held = [](const auto& stack, const size_t scalar) -> size_t {
                return (stack.counters ? 4 * sizeof(int) : 0) + 2 * (size_t)stack.cap * (6 * scalar + 2 * sizeof(int));
            };
            bytes[0] = held(persistent_dfs_stack<float>(), sizeof(float));
            bytes[1] = held(persistent_dfs_stack<double>(), sizeof(double));
        }
#endif

    }  // namespace device
}  // namespace sccd

#define SCCD_NP_NARROW_PHASE_EE(T, I)                                                   \
    template int sccd::device::narrow_phase_ee<T, I>(const size_t noverlaps,                \
                                                     const I* const SCCD_RESTRICT overlap0, \
                                                     const I* const SCCD_RESTRICT overlap1, \
                                                     T** const SCCD_RESTRICT v0,            \
                                                     T** const SCCD_RESTRICT v1,            \
                                                     const size_t element_stride,           \
                                                     I** const SCCD_RESTRICT elements,      \
                                                     const T max_toi,                       \
                                                     T* const SCCD_RESTRICT toi,            \
                                                     const int max_depth,                   \
                                                     const T tol,                           \
                                                     const ToiOutput toi_output,            \
                                                     const ToiMemory toi_memory);

#define SCCD_NP_NARROW_PHASE_VF(T, I)                                                   \
    template int sccd::device::narrow_phase_vf<T, I>(const size_t noverlaps,                \
                                                          const I* const SCCD_RESTRICT voverlap, \
                                                          const I* const SCCD_RESTRICT first_out, \
                                                          T** const SCCD_RESTRICT v0,            \
                                                          T** const SCCD_RESTRICT v1,            \
                                                          const size_t element_stride,           \
                                                          I** const SCCD_RESTRICT elements,      \
                                                          const T max_toi,                       \
                                                          T* const SCCD_RESTRICT toi,            \
                                                          const int max_depth,                   \
                                                          const T tol,                           \
                                                          const ToiOutput toi_output,            \
                                                          const ToiMemory toi_memory);

SCCD_NP_NARROW_PHASE_EE(float, int32_t);
SCCD_NP_NARROW_PHASE_EE(float, int64_t);
SCCD_NP_NARROW_PHASE_EE(double, int32_t);
SCCD_NP_NARROW_PHASE_EE(double, int64_t);

SCCD_NP_NARROW_PHASE_VF(float, int32_t);
SCCD_NP_NARROW_PHASE_VF(float, int64_t);
SCCD_NP_NARROW_PHASE_VF(double, int32_t);
SCCD_NP_NARROW_PHASE_VF(double, int64_t);

template int sccd::device::minmax<float>(const float* const SCCD_RESTRICT data,
                                         const size_t n,
                                         float* const h_min,
                                         float* const h_max);
template int sccd::device::minmax<double>(const double* const SCCD_RESTRICT data,
                                          const size_t n,
                                          double* const h_min,
                                          double* const h_max);

#undef SCCD_NP_NARROW_PHASE_EE
#undef SCCD_NP_NARROW_PHASE_VF
