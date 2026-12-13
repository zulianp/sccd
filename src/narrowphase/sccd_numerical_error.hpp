#ifndef SCCD_NUMERICAL_ERROR_HPP
#define SCCD_NUMERICAL_ERROR_HPP

#include "sccd_base.hpp"
#include "sccd_math.hpp"

#include <cmath>
#include <limits>

namespace sccd {

    SCCD_FP_STRICT_BEGIN

    template <bool is_vertex_face, typename T>
    static inline T numerical_error_bound_component(const T s0,
                                                     const T s1,
                                                     const T s2,
                                                     const T s3,
                                                     const T e0,
                                                     const T e1,
                                                     const T e2,
                                                     const T e3) {
        const T max_abs = sccd::max<T>(
            sccd::max<T>(sccd::max<T>(sccd::abs<T>(s0), sccd::abs<T>(s1)),
                          sccd::max<T>(sccd::abs<T>(s2), sccd::abs<T>(s3))),
            sccd::max<T>(sccd::max<T>(sccd::abs<T>(e0), sccd::abs<T>(e1)),
                          sccd::max<T>(sccd::abs<T>(e2), sccd::abs<T>(e3))));
        const T delta = sccd::min<T>(max_abs, T(1));
        const T filter = T(is_vertex_face ? 30 : 28) * std::numeric_limits<T>::epsilon();
        return filter * std::pow(delta, T(3));
    }

    template <bool is_vertex_face, typename T>
    static inline void numerical_error_bound(const T s0[3],
                                             const T s1[3],
                                             const T s2[3],
                                             const T s3[3],
                                             const T e0[3],
                                             const T e1[3],
                                             const T e2[3],
                                             const T e3[3],
                                             T error[3]) {
        for (int d = 0; d < 3; ++d) {
            error[d] = numerical_error_bound_component<is_vertex_face, T>(
                s0[d], s1[d], s2[d], s3[d], e0[d], e1[d], e2[d], e3[d]);
        }
    }

    /**
     * \brief Rounding bound per coordinate of the tight vertex-quad corner,
     * tight_corner_at<kTightVQ> (sccd_narrowphase_tight.hpp).
     *
     * Derived for that expression, with u = eps / 2 and M_d the largest
     * |coordinate d| over the 10 nodal positions (5 points at both ends of the
     * step). The parameters t, u, v in [0, 1] are exact (dyadic box endpoints).
     *
     *     delta = end - start            |delta| <= 2M, error <= 2uM
     *     p = delta * t + start          error <= 2uM (delta) + 2uM (product)
     *                                              + uM (sum)        = 5uM
     *     lo = (p2 - p1) * u + p1        (p2 - p1): 10uM + 2uM; * u: + 2uM;
     *                                    + p1: + 5uM + uM            = 20uM
     *     hi                                                         = 20uM
     *     face = (hi - lo) * v + lo      (hi - lo): 40uM + 2uM; * v: + 2uM;
     *                                    + lo: + 20uM + uM           = 65uM
     *     p0 - face                      5uM + 65uM + 2uM            = 72uM
     *
     * 72u = 36 eps; the bound is 40 eps M_d, the slack covering the O(u^2)
     * terms. Fused multiply-adds only remove roundings. Unlike the triangle
     * bound above (TightInclusion's, which the tight kernel reproduces), M is
     * not clamped: the error grows with the coordinates and so must the pad.
     * sccd_rootfinder_quad_test checks it against a double-double evaluation.
     */
    template <typename T>
    static inline void numerical_error_bound_vq(const T start[][3], const T end[][3], T error[3]) {
        for (int d = 0; d < 3; ++d) {
            T m = T(0);
            for (int k = 0; k < 5; ++k) {
                m = sccd::max<T>(m, sccd::max<T>(sccd::abs<T>(start[k][d]), sccd::abs<T>(end[k][d])));
            }
            error[d] = T(40) * std::numeric_limits<T>::epsilon() * m;
        }
    }

    SCCD_FP_STRICT_END

}  // namespace sccd

#endif
