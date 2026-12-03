#ifndef SCCD_BROADPHASE_CUH
#define SCCD_BROADPHASE_CUH

#include "sccd_base.hpp"

#include <cstddef>

namespace sccd {
    namespace device {

        template <typename T>
        int choose_axis(const ptrdiff_t n, const T* const SCCD_RESTRICT* const SCCD_RESTRICT aabbs);

        template <typename T>
        void enumerate(const ptrdiff_t begin, const ptrdiff_t end, T* const SCCD_RESTRICT idx);

        template <typename T, typename I>
        void sort_along_axis(const ptrdiff_t n,
                             const int sort_axis,
                             T** const SCCD_RESTRICT arrays,
                             I* const SCCD_RESTRICT idx,
                             T* const SCCD_RESTRICT scratch);

        template <int nxe, typename T, typename I>
        void count_self_overlaps(const int sort_axis,
                                 const ptrdiff_t element_count,
                                 T** const SCCD_RESTRICT aabbs,
                                 I* const SCCD_RESTRICT idx,
                                 const ptrdiff_t element_stride,
                                 I** const SCCD_RESTRICT elements,
                                 ptrdiff_t* const SCCD_RESTRICT ccdptr);

        template <int nxe, typename T, typename I>
        void collect_self_overlaps(const int sort_axis,
                                   const ptrdiff_t element_count,
                                   T** const SCCD_RESTRICT aabbs,
                                   I* const SCCD_RESTRICT idx,
                                   const ptrdiff_t element_stride,
                                   I** const elements,
                                   const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                                   I* SCCD_RESTRICT first_out,
                                   I* SCCD_RESTRICT second_out);

        template <typename T>
        void cummax(const ptrdiff_t n, const T* const SCCD_RESTRICT in, T* const SCCD_RESTRICT out);

        /** Row pointer for SoA device buffers (same host/device table rules as sort_along_axis). */
        template <typename T>
        T* soa_device_row(T** const SCCD_RESTRICT arrays, const int row);

        template <int first_nxe, int second_nxe, typename T, typename I>
        void count_overlaps(const int sort_axis,
                            const ptrdiff_t first_count,
                            T** const SCCD_RESTRICT first_aabbs,
                            I* const SCCD_RESTRICT first_idx,
                            const ptrdiff_t first_element_stride,
                            I** const SCCD_RESTRICT first_elements,
                            const ptrdiff_t second_count,
                            T** const SCCD_RESTRICT second_aabbs,
                            I* const SCCD_RESTRICT second_idx,
                            const ptrdiff_t second_element_stride,
                            I** const SCCD_RESTRICT second_elements,
                            ptrdiff_t* const SCCD_RESTRICT ccdptr,
                            const T* const SCCD_RESTRICT second_xmax_running);

        template <int first_nxe, int second_nxe, typename T, typename I>
        void collect_overlaps(const int sort_axis,
                              const ptrdiff_t first_count,
                              T** const SCCD_RESTRICT first_aabbs,
                              I* const SCCD_RESTRICT first_idx,
                              const ptrdiff_t first_element_stride,
                              I** SCCD_RESTRICT const first_elements,
                              const ptrdiff_t second_count,
                              T** const SCCD_RESTRICT second_aabbs,
                              I* const SCCD_RESTRICT second_idx,
                              const ptrdiff_t second_element_stride,
                              I** SCCD_RESTRICT const second_elements,
                              const ptrdiff_t* const SCCD_RESTRICT ccdptr,
                              const T* const SCCD_RESTRICT second_xmax_running,
                              I* SCCD_RESTRICT first_out,
                              I* SCCD_RESTRICT second_out);



        /// Frees the device memory the pipeline keeps between calls (its scratch workspaces and the
        /// narrow phase's traversal stacks); the next call allocates it again. chipStar (HIP on
        /// SPIR-V, Intel GPUs) faults when device memory is freed after main returns: its per-thread
        /// queue, through which a free synchronises, is destroyed before static destructors and
        /// atexit handlers run. So under chipStar the caches' destructors free nothing and the
        /// memory goes back with the process; this call frees it while the runtime is whole. SCCD's
        /// drivers call it before main returns and before std::exit, and with an smesh that has
        /// smesh::at_context_teardown (SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN in sccd_config.hpp)
        /// smesh::Context's destructor does. On CUDA and AMD the destructors free at exit as before;
        /// the call is harmless there. It also releases the smesh integration's pool of step
        /// outputs (SCCD_DEVICE_OUTPUT_POOL in sccd_smesh_ccd.hpp, its storage in
        /// sccd_device_output_pool.cuh), which follows the same rules: a block no output buffer
        /// holds is freed now, and one a buffer still holds is freed when that buffer goes.
        /// Under chipStar, a buffer the smesh integration's pool handed out (a CCD's overlaps and
        /// times of impact, or a caller's copy of one) has its memory freed by this call too, so
        /// that nothing is left to free after main returns: it must not be read afterwards. A cache
        /// destroyed still holding memory, because this was not called, stops the program with a
        /// message (unreleased_at_exit) rather than leak it.
        void release_cached_memory();

#if defined(__HIP_PLATFORM_SPIRV__)
        /// Under chipStar: what a cache's destructor calls when it still holds device memory. Prints
        /// the cache, its bytes and the remedy (release_cached_memory) and ends the program with
        /// EXIT_FAILURE, so a missing release is a failure and not a silent leak.
        [[noreturn]] void unreleased_at_exit(const char* cache, size_t bytes);
#endif
    }  // namespace device
}  // namespace sccd

#endif  // SCCD_BROADPHASE_CUH