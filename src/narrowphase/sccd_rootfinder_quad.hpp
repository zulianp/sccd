#ifndef SCCD_ROOTFINDER_QUAD_HPP
#define SCCD_ROOTFINDER_QUAD_HPP

/**
 * \file
 * \brief Vertex-quad helpers: the reference form of the function and the
 * domain tolerances. The search is the tight kernel's (sccd_narrowphase_tight.hpp,
 * kTightVQ), reached through narrow_phase_vq (sccd_narrowphase_quad.hpp).
 */

#include "sccd_base.hpp"
#include "sccd_tolerance.hpp"

#include <limits>

namespace sccd {

    /// The vertex-quad function F(t, u, v) = V(t) - Q(t, u, v), in the plain
    /// form a test can trust: blend the quad in (u, v) at both ends, then in t.
    template <typename T>
    inline void diff_vq(const T sv[3],
                        const T s1[3],
                        const T s2[3],
                        const T s3[3],
                        const T s4[3],
                        const T ev[3],
                        const T e1[3],
                        const T e2[3],
                        const T e3[3],
                        const T e4[3],
                        const T t,
                        const T u,
                        const T v,
                        T *const SCCD_RESTRICT diff) {
        const T omt = T(1) - t;
        const T omu = T(1) - u;
        const T omv = T(1) - v;
        const T w1 = omu * omv;
        const T w2 = u * omv;
        const T w3 = omu * v;
        const T w4 = u * v;

        for (int d = 0; d < 3; ++d) {
            const T vertex = omt * sv[d] + t * ev[d];
            const T quad_s = w1 * s1[d] + w2 * s2[d] + w3 * s3[d] + w4 * s4[d];
            const T quad_e = w1 * e1[d] + w2 * e2[d] + w3 * e3[d] + w4 * e4[d];
            diff[d] = vertex - (omt * quad_s + t * quad_e);
        }
    }

    /**
     * \brief Per-axis domain tolerances for a vertex-quad query: TightInclusion's
     * (the codomain tolerance shared out over the three axes, divided by a bound
     * on |dF/dx| along each over the whole step), with the vertex-face and
     * edge-edge caps. Axis 0 is time, axes 1 and 2 the quad's parameters.
     */
    template <typename T>
    inline void compute_vertex_quad_tolerance(const T codomain_tol,
                                              const T sv[3],
                                              const T s1[3],
                                              const T s2[3],
                                              const T s3[3],
                                              const T s4[3],
                                              const T ev[3],
                                              const T e1[3],
                                              const T e2[3],
                                              const T e3[3],
                                              const T e4[3],
                                              T *const SCCD_RESTRICT tol) {
        T lip[3] = {T(0), T(0), T(0)};
        for (int d = 0; d < 3; ++d) {
            // dF/dt at a corner: the vertex's motion minus the corner's.
            const T vt = ev[d] - sv[d];
            lip[0] = sccd::max<T>(
                lip[0],
                sccd::max<T>(sccd::max<T>(sccd::abs<T>(vt - (e1[d] - s1[d])), sccd::abs<T>(vt - (e2[d] - s2[d]))),
                             sccd::max<T>(sccd::abs<T>(vt - (e3[d] - s3[d])), sccd::abs<T>(vt - (e4[d] - s4[d])))));
            // dF/du and dF/dv: the quad's edges, affine in t, so their extremes
            // are at the two ends of the step.
            lip[1] = sccd::max<T>(lip[1],
                                  sccd::max<T>(sccd::max<T>(sccd::abs<T>(s2[d] - s1[d]), sccd::abs<T>(s4[d] - s3[d])),
                                               sccd::max<T>(sccd::abs<T>(e2[d] - e1[d]), sccd::abs<T>(e4[d] - e3[d]))));
            lip[2] = sccd::max<T>(lip[2],
                                  sccd::max<T>(sccd::max<T>(sccd::abs<T>(s3[d] - s1[d]), sccd::abs<T>(s4[d] - s2[d])),
                                               sccd::max<T>(sccd::abs<T>(e3[d] - e1[d]), sccd::abs<T>(e4[d] - e2[d]))));
        }

        const T axis_tol = codomain_tol / T(3);
        const T eps = std::numeric_limits<T>::epsilon();
        const T caps[3] = {T(SCCD_MAX_TIME_TOL), T(SCCD_MAX_COORD_TOL), T(SCCD_MAX_COORD_TOL)};
        for (int d = 0; d < 3; ++d) {
            const T raw = lip[d] > eps ? axis_tol / lip[d] : caps[d];
            tol[d] = sccd::clamp_domain_tol<T>(raw, caps[d]);
        }
    }

}  // namespace sccd

#endif
