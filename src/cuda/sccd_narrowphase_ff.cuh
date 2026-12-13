#ifndef SCCD_NARROWPHASE_FF_CUH
#define SCCD_NARROWPHASE_FF_CUH

#include "sccd_base.hpp"
#include "sccd_narrowphase_mode.hpp"

#include <cstddef>
#include <cstdint>

/**
 * \file
 * \brief Face-face narrow phase for bilinear quads on the device.
 *
 * The split, the inclusion, the witness and the classification are the
 * host's (sccd_rootfinder_ff.hpp), in double whatever the storage type. The
 * search runs on box_search (sccd_device_box_search.cuh), the scheme of the
 * triangle narrow phase: a thread per candidate to start, a query's boxes
 * shared out through a block stack and a global queue, and each query's
 * earliest acceptance kept in one key that every thread working on it prunes
 * against. Which acceptance a query ends on can therefore depend on scheduling
 * (never later than the true contact); the host explores its boxes best-first
 * and is deterministic. A float time of impact is rounded down.
 *
 * As everywhere in the device API, \p v0, \p v1, \p x and \p quads are device
 * arrays of device row pointers, and the index and output arrays are device
 * memory.
 */

namespace sccd {
    namespace device {

        /// Face-face times of impact and contact classes; mirrors the host narrow_phase_ff.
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
                            const ToiOutput toi_output = ToiOutput::Earliest);

        /// Static intersections; mirrors the host narrow_phase_ff_static.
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
                                         ptrdiff_t* const undecided = nullptr);

        /**
         * \brief Typed contacts from the classes of narrow_phase_ff, in place:
         * \p a and \p b become (first, second) and \p kind the kind
         * (ff::typed_contact; -1 where \p contact is ff::kNoContact).
         * \p quads and \p face_edges are device arrays of 4 device rows.
         */
        template <typename I>
        void typed_contacts(const size_t n,
                            I* const SCCD_RESTRICT a,
                            I* const SCCD_RESTRICT b,
                            const uint8_t* const SCCD_RESTRICT contact,
                            I** const SCCD_RESTRICT quads,
                            I** const SCCD_RESTRICT face_edges,
                            int8_t* const SCCD_RESTRICT kind);

    }  // namespace device
}  // namespace sccd

#endif  // SCCD_NARROWPHASE_FF_CUH
