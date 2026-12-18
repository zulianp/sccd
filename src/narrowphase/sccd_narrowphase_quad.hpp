#ifndef SCCD_NARROWPHASE_QUAD_HPP
#define SCCD_NARROWPHASE_QUAD_HPP

/**
 * \file
 * \brief Vertex-quad narrow phase.
 *
 * ## Node order: lexicographic, not cyclic
 *
 * The four quad nodes handed to every entry point here -- `quads[0..3][qi]` --
 * are in **lexicographic** order over the parameter square, not wound around the
 * quad. The bilinear form weights node k by
 *
 *     w1 = (1-u)(1-v)   w2 = u(1-v)   w3 = (1-u)v   w4 = uv
 *
 * so the nodes are the corners `(0,0)`, `(1,0)`, `(0,1)`, `(1,1)` in that order.
 * A cyclic winding swaps the last two.
 *
 * This is worth stating loudly because getting it wrong is silent. The solver
 * does not validate the quad; it simply searches a bilinear patch through the
 * nodes in the order given, which for a cyclic winding is a saddle stretched
 * across the diagonal rather than the quad the caller meant. Contacts against
 * the real quad are then not found, and nothing reports an error -- the answer
 * is a correct time of impact for the wrong surface.
 */

#include "sccd_base.hpp"
#include "sccd_narrowphase_mode.hpp"
#include "sccd_narrowphase_tight.hpp"

#include <cstddef>

namespace sccd {

    /**
     * \brief Vertex-quad times of impact (host).
     *
     * Runs the tight kernel (sccd_narrowphase_tight.hpp): TightInclusion's
     * acceptance predicate and bisection on the bilinear quad, lane-packed like
     * the vertex-face and edge-edge queries. There is no Relaxed variant for
     * quads.
     */
    template <typename T, typename I>
    int narrow_phase_vq(const size_t noverlaps,
                        const I *const SCCD_RESTRICT voverlap,
                        const I *const SCCD_RESTRICT qoverlap,
                        T **const SCCD_RESTRICT v0,
                        T **const SCCD_RESTRICT v1,
                        const size_t element_stride,
                        I **const SCCD_RESTRICT quads,
                        const T max_toi,
                        T *const SCCD_RESTRICT toi,
                        const int max_depth,
                        const T tol,
                        const ToiOutput toi_output = ToiOutput::Earliest) {
        narrow_phase_mode_note_quads_ignore();
        return narrow_phase_tight_vq<T, I>(
                noverlaps, voverlap, qoverlap, v0, v1, element_stride, quads, max_toi, toi, max_depth, tol, toi_output);
    }

} // namespace sccd

#endif
