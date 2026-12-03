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
        /// narrow phase's traversal stacks); the next call allocates it again. It also releases the
        /// smesh integration's pool of step outputs (SCCD_DEVICE_OUTPUT_POOL in sccd_smesh_ccd.hpp,
        /// its storage in sccd_device_output_pool.cuh): a block no output buffer holds is freed now,
        /// and one a buffer still holds (a CCD's overlaps and times of impact, or a caller's copy)
        /// keeps its contents and is freed when that buffer goes. The same on every platform.
        ///
        /// A program need not call it: the memory is freed as the program ends by the exit-time
        /// release (cached_memory_allocated). With an smesh that has smesh::at_context_teardown
        /// (SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN in sccd_config.hpp), smesh::Context's destructor
        /// calls it under chipStar as well. Under chipStar, called on a thread whose runtime state
        /// is gone (cached_memory_allocated), it frees on a new thread.
        void release_cached_memory();

        /// Called by each cache (workspaces, traversal stacks, the output pool) after it allocated:
        /// arms the exit-time release. That release frees what release_cached_memory() frees and
        /// the memory of the pool blocks that output buffers still hold, so a buffer must not be
        /// read after it; a buffer destroyed later finds its block's memory freed and frees nothing,
        /// and one destroyed earlier frees its block itself. The caches have no destructors that
        /// free: a static destructor can run after the runtime's own exit-time teardown, where a
        /// free fails or faults.
        ///
        /// On CUDA and AMD the release is an exit handler (std::atexit), registered once until it
        /// has run. Registered after an allocation succeeded, so after the runtime started, it runs
        /// before the runtime's exit-time teardown (handlers and static destructors run in reverse
        /// order of registration). An allocation after the release has run (by a later exit
        /// handler or static destructor) registers it again, which C's exit calls too. A buffer
        /// that outlives it (a global, or one on a stack that std::exit leaves) could not free its
        /// block later: its destructor runs after the runtime's teardown, or never.
        ///
        /// Under chipStar a free synchronises the device, which reads the calling thread's
        /// per-thread default queue, a thread_local of chipStar's: on a thread whose thread_local
        /// destructors have run (an ended thread, or the exiting thread in an exit handler or
        /// static destructor) it faults. So the first allocation on each thread first uses that
        /// queue, creating chipStar's thread_local, and then constructs a thread_local guard of
        /// SCCD's, which is therefore destroyed before chipStar's. The main thread's guard is the
        /// exit-time release, at the end of main or in std::exit, before every exit handler and
        /// static destructor. Another
        /// thread's guard only marks that thread's runtime state gone; the main thread's state is
        /// also marked gone, whether or not it allocated, by a thread_local armed as the library
        /// is loaded. The same exit handler as on CUDA and AMD frees what is still held (the main
        /// thread never called SCCD, std::exit was called on another thread, or SCCD allocated
        /// after the guard's release) on a new thread, whose runtime state is whole. Every free
        /// SCCD makes (free_device, free_pinned_host in sccd_device_free.cuh) runs on a new thread
        /// too when the calling thread's state is gone or the handler has started; if no thread
        /// can be started it runs where it is and says so. chipStar's own teardown is a library
        /// destructor, which runs after every exit handler and static destructor. dlclose of
        /// libsccd is not supported under chipStar: the handler and guards are its functions.
        void cached_memory_allocated();
    }  // namespace device
}  // namespace sccd

#endif  // SCCD_BROADPHASE_CUH