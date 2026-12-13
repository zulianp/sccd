#ifndef SCCD_NARROWPHASE_FF_HPP
#define SCCD_NARROWPHASE_FF_HPP

/**
 * \file
 * \brief Face-face narrow phase for bilinear quads (host).
 *
 * The quads are given as in sccd_narrowphase_quad.hpp: four node rows in
 * lexicographic order over the parameter square. The search and its guarantees
 * are described in sccd_rootfinder_ff.hpp.
 *
 * Candidate pairs must not share a node. Two faces sharing a node touch there
 * for the whole step, so the query would report a contact at the start of every
 * step; contacts between adjacent faces are left to the vertex-face and
 * edge-edge queries.
 */

#include "sccd_base.hpp"
#include "sccd_narrowphase_mode.hpp"
#include "sccd_parallel.hpp"
#include "sccd_rootfinder_ff.hpp"

#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace sccd {

    namespace ff {
        /// Load the two quads \p fa and \p fb of a candidate into \p q (at both ends of the step).
        template <typename T, typename I>
        inline void load_query(T **const SCCD_RESTRICT v0,
                               T **const SCCD_RESTRICT v1,
                               const size_t element_stride,
                               I **const SCCD_RESTRICT quads,
                               const I fa,
                               const I fb,
                               Query &q) {
            for (int k = 0; k < 4; ++k) {
                const I na = quads[k][fa * element_stride];
                const I nb = quads[k][fb * element_stride];
                for (int d = 0; d < 3; ++d) {
                    q.a[0][k][d] = (TC)v0[d][na];
                    q.a[1][k][d] = (TC)v1[d][na];
                    q.b[0][k][d] = (TC)v0[d][nb];
                    q.b[1][k][d] = (TC)v1[d][nb];
                }
            }
        }
    }  // namespace ff

    /**
     * \brief Face-face times of impact of \p noverlaps candidate quad pairs.
     *
     * \p tol is the root tolerance and \p ms the witness distance: a pair is
     * reported at the earliest time found at which the two faces are within ms
     * of each other, or meet to within tol, and never later than they first
     * meet (sccd_rootfinder_ff.hpp; ms = 0 finds roots only, which tangential
     * contact makes expensive).
     *
     * With ToiOutput::Earliest, `toi[0]` is the earliest over all pairs and
     * \p contact is not written. With ToiOutput::PerPair, `toi[i]` is pair i's
     * time (\p max_toi if none) and, when \p contact is not null,
     * `contact[i]` the features that meet (ff::contact_class, unpacked by
     * ff::unpack_class), or ff::kNoContact.
     */
    template <typename T, typename I>
    int narrow_phase_ff(const size_t noverlaps,
                        const I *const SCCD_RESTRICT aoverlap,
                        const I *const SCCD_RESTRICT boverlap,
                        T **const SCCD_RESTRICT v0,
                        T **const SCCD_RESTRICT v1,
                        const size_t element_stride,
                        I **const SCCD_RESTRICT quads,
                        const T max_toi,
                        T *const SCCD_RESTRICT toi,
                        uint8_t *const SCCD_RESTRICT contact,
                        const int max_depth,
                        const T tol,
                        const T ms,
                        const ToiOutput toi_output = ToiOutput::Earliest) {
        using ff::TC;

        if (noverlaps == 0) {
            if (toi != nullptr && toi_output == ToiOutput::Earliest) toi[0] = max_toi;
            return 0;
        }
        assert(toi != nullptr);

        std::atomic<T> min_t = max_toi;

        sccd::parallel_for_br_dynamic(0, (ptrdiff_t)noverlaps, [&](const ptrdiff_t rbegin, const ptrdiff_t rend) {
            static thread_local std::vector<ff::Domain> queue;
            queue.resize(ff::kQueueCap);

            for (ptrdiff_t i = rbegin; i < rend; ++i) {
                ff::Query q;
                ff::load_query<T, I>(v0, v1, element_stride, quads, aoverlap[i], boverlap[i], q);

                const TC t_max = toi_output == ToiOutput::Earliest ? (TC)min_t.load(std::memory_order_relaxed)
                                                                   : (TC)max_toi;
                ff::prepare(q, (TC)tol, (TC)ms, t_max < TC(1) ? t_max : TC(1));

                TC t = t_max;
                ff::Domain box;
                const bool found = ff::find_root(q, max_depth, t_max, queue.data(), t, box);

                if (toi_output == ToiOutput::Earliest) {
                    if (found) sccd::atomic_min<T>(min_t, T(t));
                } else {
                    // An earlier time is safe, a later one is not: narrow down.
                    T tt = T(t);
                    if (found && (TC)tt > t) tt = std::nextafter(tt, T(0));
                    toi[i] = found ? tt : max_toi;
                    if (contact) contact[i] = found ? ff::contact_class(q, box) : ff::kNoContact;
                }
            }
        });

        if (toi_output == ToiOutput::Earliest) toi[0] = min_t.load(std::memory_order_relaxed);
        return 0;
    }

    /**
     * \brief Whether each of \p noverlaps candidate quad pairs intersects at
     * the positions \p x, within \p tol.
     *
     * \p result, when not null, gets ff::kClear, ff::kIntersects or
     * ff::kUndecided (the search ran out of work: two faces touching
     * tangentially to within a tiny gap) per pair. Returns the number that
     * intersect; \p undecided, when not null, gets the number undecided.
     */
    template <typename T, typename I>
    ptrdiff_t narrow_phase_ff_static(const size_t noverlaps,
                                     const I *const SCCD_RESTRICT aoverlap,
                                     const I *const SCCD_RESTRICT boverlap,
                                     T **const SCCD_RESTRICT x,
                                     const size_t element_stride,
                                     I **const SCCD_RESTRICT quads,
                                     uint8_t *const SCCD_RESTRICT result,
                                     const int max_depth,
                                     const T tol,
                                     ptrdiff_t *const undecided = nullptr) {
        using ff::TC;
        std::atomic<ptrdiff_t> count{0}, unknown{0};

        sccd::parallel_for_br_dynamic(0, (ptrdiff_t)noverlaps, [&](const ptrdiff_t rbegin, const ptrdiff_t rend) {
            static thread_local std::vector<ff::Domain> queue;
            queue.resize(ff::kQueueCap);
            ptrdiff_t hits = 0, unk = 0;
            for (ptrdiff_t i = rbegin; i < rend; ++i) {
                ff::Query q;
                ff::load_query<T, I>(x, x, element_stride, quads, aoverlap[i], boverlap[i], q);
                ff::prepare(q, (TC)tol, TC(0), TC(0));
                ff::Domain box;
                const ff::Intersection r = ff::find_intersection(q, max_depth, queue.data(), box);
                if (result) result[i] = (uint8_t)r;
                hits += r == ff::kIntersects;
                unk += r == ff::kUndecided;
            }
            count += hits;
            unknown += unk;
        });
        if (undecided) *undecided = unknown.load();
        return count.load();
    }

}  // namespace sccd

#endif  // SCCD_NARROWPHASE_FF_HPP
