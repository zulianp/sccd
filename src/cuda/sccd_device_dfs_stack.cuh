#ifndef SCCD_DEVICE_DFS_STACK_CUH
#define SCCD_DEVICE_DFS_STACK_CUH

#include "sccd_base.hpp"

#include "sccd_gpu_runtime.h"

#if defined(__HIP_PLATFORM_SPIRV__) && defined(SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN)
#include "smesh_context.hpp"
#endif

/**
 * \file
 * \brief The branch-and-bound work stack shared by the device narrow phases.
 *
 * Every device narrow phase searches boxes in (t, u, v) by the same scheme: a
 * small per-block stack in shared memory, and a global queue for the boxes that
 * do not fit in it, double-buffered so that a launch reads one buffer and writes
 * the other. What differs between the vertex-face, edge-edge and vertex-quad
 * kernels is the inclusion function, not the bookkeeping.
 *
 * This lived inside sccd_narrowphase.cu, which meant the vertex-quad kernel in
 * its own translation unit could not reach it and kept its stack in thread-local
 * memory instead -- an 8 KB stack frame and 255 registers, the only kernel in
 * the build that spilled.
 */

// Entries in the per-block shared stack. An entry is six scalars plus two ints,
// so 1024 entries is 32,800 bytes of static __shared__ for float and 57,376 for
// double. See SharedStackCap below for why that is legal and what it costs.
#ifndef SCCD_NP_SHARED_STACK_CAP
#define SCCD_NP_SHARED_STACK_CAP 64
#endif

namespace sccd {
    namespace device {
#if defined(__HIP_PLATFORM_SPIRV__)
        [[noreturn]] void unreleased_at_exit(const char* cache, size_t bytes);  // sccd_broadphase.cuh
#endif


        // Shared-stack capacity for scalar type T.
        //
        // Small on purpose. The block-local stack is where a query's subtree
        // lives, so a large one keeps a heavy query inside the block that seeded
        // it: measured per query over all 25,192,698 candidate pairs of
        // cloth-funnel, the conservative search needs one box or none for seven
        // queries in ten and over sixteen thousand for 61 of them, with a worst
        // of 101,246; at 1024 entries per block 99% of pushes never reach the
        // global queue at all, so one block grinds through such a query while
        // its neighbours finish and idle. (An earlier count here read "over a
        // million for 208 of them" with a worst of 19.7 million. That was the
        // pre-redesign kernel, and it is what this capacity and the global queue
        // were changed to fix.)
        //
        // Spilling early hands those boxes to the global queue, which the next
        // drain round redistributes across every block. Measured on GH200, mode 2,
        // 16 cases (narrow-phase milliseconds):
        //
        //                        cap 1024   cap 256   cap 64
        //   cloth-funnel           4059.2     198.2     37.2
        //   armadillo-rollers      3133.7     277.2     75.8
        //   cloth-ball              129.8     110.2    105.9
        //
        // False positives and negatives are identical at every capacity, and mode
        // 0 -- which averages under four boxes per query and so never fills even a
        // small stack -- is unaffected.
        //
        // This only became available once the global queue stopped deadlocking
        // under sustained use; see the Stack comment above. Before that, shrinking
        // this number hung the kernel, which is why it was 1024.
        //
        // 64 entries is 3,584 bytes for double against 57,376 at 1024. That does
        // not buy occupancy -- at 238 registers per thread the kernel is capped at
        // two blocks per SM either way -- it buys balance.
        template <typename T>
        struct SharedStackCap {
            static constexpr int value = SCCD_NP_SHARED_STACK_CAP;
        };

        // Axis-aligned subdomain in (t, u, v) parameter space.
        template <typename T>
        struct Domain {
            T tlower;
            T tupper;
            T ulower;
            T uupper;
            T vlower;
            T vupper;
        };

        /**
         * \brief One half of the double-buffered global work queue.
         *
         * A launch reads from one buffer and writes to the other, never both, so
         * there is no producer/consumer handshake here and no spinning. Reading
         * uses `top` as a claim cursor over the `count` entries a previous launch
         * left; writing uses `top` as a bump allocator and `count` is unused.
         *
         * This replaces a single shared buffer in which producers and consumers
         * ran concurrently and coordinated through the `qid` array: a writer
         * spun on `atomicCAS(&qid[slot], EMPTY, WRITING)` until a reader released
         * the slot, and a reader spun until the writer committed. With the queue
         * lightly used that handshake was invisible; driven hard -- which is
         * exactly what using it to balance the load requires -- it hung the
         * kernel. Separating the buffers removes the interaction rather than
         * tuning around it.
         */
        template <typename T>
        struct Stack {
            T* tlower;
            T* tupper;
            T* ulower;
            T* uupper;
            T* vlower;
            T* vupper;
            int* level;
            int* qid;
            int* top;      // write cursor when writing, claim cursor when reading
            int* request;  // boxes that did not fit, for the host to size the retry
            int capacity;
            int count;     // entries available to readers; 0 for a write buffer
            // Set by the host for the last round it will run: a box that does not
            // fit is then accepted at its lower bound in t instead of dropped, so
            // the result stays conservative when the host stops retrying.
            int accept_overflow;
        };

        /**
         * \brief Claim one slot and write a box to it. No waiting, ever.
         *
         * The index comes from a bump allocator, so it belongs to this thread
         * alone and nobody reads the buffer until the launch ends. A box that does
         * not fit is counted in `request` and dropped, and false is returned. A
         * dropped box can hold the earliest root, so its round's answer can be
         * late: the host grows the queue and reruns the batch, and in the last
         * round it runs (`accept_overflow`) the caller accepts the box instead.
         */
        template <typename T>
        static inline __device__ bool push_global(const Stack<T>& out,
                                                  const Domain<T>& box,
                                                  const int level,
                                                  const int qid) {
            const int slot = atomicAdd(out.top, 1);
            // A dropped push still bumps the cursor, so this counts attempts, not
            // residents, and a launch that attempts more than 2^31 pushes wraps it
            // negative. Reject a negative slot for the same reason an oversized
            // one is rejected: both are outside the buffer.
            if (slot < 0 || slot >= out.capacity) {
                atomicAdd(out.request, 1);
                return false;
            }
            out.tlower[slot] = box.tlower;
            out.tupper[slot] = box.tupper;
            out.ulower[slot] = box.ulower;
            out.uupper[slot] = box.uupper;
            out.vlower[slot] = box.vlower;
            out.vupper[slot] = box.vupper;
            out.level[slot] = level;
            out.qid[slot] = qid;
            return true;
        }

        /**
         * \brief Take the next box from the read buffer, or return 0 when empty.
         *
         * A plain claim on a cursor over entries a previous launch committed, so
         * the loads need no ordering against a concurrent writer -- there is none.
         */
        template <typename T>
        static inline __device__ int pop_global(const Stack<T>& in,
                                                Domain<T>& d,
                                                int& level,
                                                int& qid) {
            if (in.count <= 0) return 0;
            const int slot = atomicAdd(in.top, 1);
            // Claims past the end keep bumping the cursor, so it can wrap negative
            // on a long drain round. An exhausted buffer and a wrapped one are the
            // same answer: nothing left to take.
            if (slot < 0 || slot >= in.count) return 0;

            d.tlower = in.tlower[slot];
            d.tupper = in.tupper[slot];
            d.ulower = in.ulower[slot];
            d.uupper = in.uupper[slot];
            d.vlower = in.vlower[slot];
            d.vupper = in.vupper[slot];
            level = in.level[slot];
            qid = in.qid[slot];
            return 1;
        }


        /**
         * \brief DFS stack buffers that persist between narrow-phase calls.
         *
         * cudaMalloc and cudaFree synchronize the whole device. Allocating and
         * releasing the eight stack arrays plus the two counters on every
         * invocation put twenty such stalls into each CCD step, and because the
         * capacity was a local it always restarted from zero and re-grew.
         * Keeping them alive across calls also preserves the capacity the
         * previous step converged on, so steady state does no allocation at all.
         *
         * One instance per scalar type; like the rest of the device pipeline it
         * assumes a single host thread drives it.
         */
        template <typename T>
        struct PersistentDfsStack {
            T* tlower{nullptr};
            T* tupper{nullptr};
            T* ulower{nullptr};
            T* uupper{nullptr};
            T* vlower{nullptr};
            T* vupper{nullptr};
            int* level{nullptr};
            int* qid{nullptr};
            int* counters{nullptr};       // device, [0]/[1] = write cursors for the
                                          // two buffers, [2] = g_request
            int* host_counters{nullptr};  // pinned staging for reading them back
            int cap{0};

            // Under chipStar the destructor frees nothing: the cache is a static, destroyed at exit
            // after chipStar's per-thread queue, through which its free synchronises, so a free
            // there faults. The memory goes back with the process; release() and
            // release_cached_memory() (sccd_broadphase.cuh) still free it while the runtime is whole.
            // Holding memory then means nothing released it: the program stops with a message
            // naming the cache (unreleased_at_exit) instead of leaking it.
            ~PersistentDfsStack() {
#if !defined(__HIP_PLATFORM_SPIRV__)
                release();
#else
                if (tlower || tupper || ulower || uupper || vlower || vupper || level || qid || counters ||
                    host_counters) {
                    unreleased_at_exit("the narrow phase's traversal stack",
                                       2 * (size_t)cap * (6 * sizeof(T) + 2 * sizeof(int)) + 4 * sizeof(int));
                }
#endif
            }

            void release() {
                // Nothing allocated, no runtime call: cudaFree(nullptr) creates the CUDA context (HIP's
                // initialises the runtime), which a host-only run releasing at exit must not do, and
                // chipStar's synchronises the device, which faults after main returns.
                if (!tlower && !tupper && !ulower && !uupper && !vlower && !vupper && !level && !qid && !counters &&
                    !host_counters) {
                    return;
                }
                cudaFree(tlower);
                cudaFree(tupper);
                cudaFree(ulower);
                cudaFree(uupper);
                cudaFree(vlower);
                cudaFree(vupper);
                cudaFree(level);
                cudaFree(qid);
                cudaFree(counters);
                cudaFreeHost(host_counters);
                tlower = tupper = ulower = uupper = vlower = vupper = nullptr;
                level = qid = counters = nullptr;
                host_counters = nullptr;
                cap = 0;
            }
        };

#if defined(__HIP_PLATFORM_SPIRV__)
        void release_cached_memory();  // sccd_broadphase.cuh
#endif

        // inline, not static: one stack per type for the program, which release_dfs_stacks reaches
        // from whichever translation unit uses it.
        template <typename T>
        inline PersistentDfsStack<T>& persistent_dfs_stack() {
#if defined(__HIP_PLATFORM_SPIRV__) && defined(SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN)
            // Released at smesh::Context's teardown under chipStar (sccd_broadphase.cuh), not at exit.
            static const bool released_at_teardown = (smesh::at_context_teardown(&release_cached_memory), true);
            (void)released_at_teardown;
#endif
            static PersistentDfsStack<T> stack;
            return stack;
        }


        static inline __device__ int reserve_slots(int* SCCD_RESTRICT counter, int k, int capacity) {
            int old = atomicAdd(counter, 0);
            while (true) {
                if (old + k > capacity) return -1;
                const int prev = atomicCAS(counter, old, old + k);
                if (prev == old) return old;
                old = prev;
            }
        }




    }  // namespace device
}  // namespace sccd

#endif  // SCCD_DEVICE_DFS_STACK_CUH
