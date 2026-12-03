#ifndef SCCD_DEVICE_OUTPUT_POOL_CUH
#define SCCD_DEVICE_OUTPUT_POOL_CUH

#include <cstddef>
#include <memory>
#include <mutex>

#include "sccd_gpu_runtime.h"

// The storage behind the smesh integration's pool of step outputs
// (SCCD_DEVICE_OUTPUT_POOL, pooled_device_buffer in sccd_smesh_ccd.hpp). It lives
// in the device library, next to release_cached_memory (sccd_broadphase.cuh),
// so that one call frees every block the pipeline keeps between calls; it knows
// nothing of smesh.

namespace sccd {
#if defined(__HIP_PLATFORM_SPIRV__)
    namespace device {
        [[noreturn]] void unreleased_at_exit(const char* cache, size_t bytes);  // sccd_broadphase.cuh
    }  // namespace device
#endif

    namespace detail {
        /** \brief The outputs a device step allocates, one pool slot each. */
        enum DeviceOutputSlot { kFOverlap = 0, kVOverlap, kE0Overlap, kE1Overlap, kVfTois, kEeTois, kNumDeviceOutputSlots };

        struct DeviceOutputPool;

        /**
         * \brief A grow-only device block, shared by the pool slot that made it and
         * the buffers handed out on it. Freed when the last of them lets go.
         */
        struct DeviceBlock {
            void* ptr{nullptr};
            size_t bytes{0};
#if defined(__HIP_PLATFORM_SPIRV__)
            // Under chipStar a block with memory is on its pool's list (DeviceOutputPool::blocks),
            // so that release() frees it even when only output buffers hold it, and its destructor,
            // which may run after main returns, then frees nothing. Linked and unlinked under the
            // pool's mutex; pool is set when it is linked, before the block is shared.
            DeviceOutputPool* pool{nullptr};
            DeviceBlock* prev{nullptr};
            DeviceBlock* next{nullptr};
            inline ~DeviceBlock();
#else
            ~DeviceBlock() {
                if (ptr) (void)cudaFree(ptr);
            }
#endif
        };

        struct DeviceOutputPool {
            std::mutex mutex;
            std::shared_ptr<DeviceBlock> slots[kNumDeviceOutputSlots];

#if defined(__HIP_PLATFORM_SPIRV__)
            DeviceBlock* blocks{nullptr};  // every block that has memory, slot-held or not
#endif

            DeviceOutputPool() = default;
            DeviceOutputPool(const DeviceOutputPool&) = delete;
            DeviceOutputPool& operator=(const DeviceOutputPool&) = delete;

            /**
             * \brief Records a block that has just been given memory. Call with mutex held.
             *
             * Under chipStar it joins the list release() frees; elsewhere nothing.
             */
            void track(DeviceBlock& block) {
#if defined(__HIP_PLATFORM_SPIRV__)
                block.pool = this;
                block.next = blocks;
                if (blocks) blocks->prev = &block;
                blocks = &block;
#else
                (void)block;
#endif
            }

            /**
             * \brief Drops the pool's hold on its blocks.
             *
             * A block no buffer holds is freed here; one a caller's buffer still
             * holds is freed when that buffer goes. The next pooled output
             * allocates again. No runtime call when the pool holds nothing.
             */
            void release() {
                // Under chipStar a block a buffer still holds is freed here too, slot-held or
                // not, and marked (ptr null), so that the buffer's going, possibly after main
                // returns, frees nothing: such a buffer must not be dereferenced after
                // release_cached_memory(). The dropped blocks are destroyed after the lock,
                // as their destructors take it.
                std::shared_ptr<DeviceBlock> dropped[kNumDeviceOutputSlots];
                {
                    std::lock_guard<std::mutex> lock(mutex);
                    for (int s = 0; s < kNumDeviceOutputSlots; ++s) dropped[s] = std::move(slots[s]);
#if defined(__HIP_PLATFORM_SPIRV__)
                    for (DeviceBlock* b = blocks; b; b = b->next) {
                        if (b->ptr) (void)cudaFree(b->ptr);
                        b->ptr = nullptr;
                    }
#endif
                }
            }

            // Released before this runs: by release_cached_memory() (sccd_broadphase.cuh),
            // which SCCD's drivers call before main returns and, under chipStar,
            // smesh::Context's teardown (SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN); otherwise,
            // off chipStar, by the exit handler that device_output_pool_allocated
            // registers. The slots are empty then and this is a no-op. A still-held
            // block is not freed here under chipStar, as in ~DeviceWorkspace
            // (sccd_device_workspace.cuh): the pool is a static destroyed at exit, after
            // chipStar's per-thread queue through which a free synchronises.
            // Under chipStar, memory still held here means no release ran: it cannot be
            // freed now, so the program is stopped with a message naming the pool rather
            // than left to leak it. Released, the blocks left are detached, as buffers
            // destroyed after the pool must not take its mutex.
            ~DeviceOutputPool() {
#if defined(__HIP_PLATFORM_SPIRV__)
                std::lock_guard<std::mutex> lock(mutex);
                size_t held = 0;
                for (DeviceBlock* b = blocks; b; b = b->next) held += b->ptr ? b->bytes : 0;
                if (held) device::unreleased_at_exit("the smesh integration's pool of step outputs", held);
                for (DeviceBlock* b = blocks; b; b = b->next) b->pool = nullptr;
                blocks = nullptr;
#else
                release();
#endif
            }
        };

#if defined(__HIP_PLATFORM_SPIRV__)
        // Unlinks the block and frees its memory if release() has not. Never linked (its
        // allocation failed) or detached at exit: nothing to do.
        inline DeviceBlock::~DeviceBlock() {
            if (!pool) return;
            void* own = nullptr;
            {
                std::lock_guard<std::mutex> lock(pool->mutex);
                if (prev) prev->next = next;
                else pool->blocks = next;
                if (next) next->prev = prev;
                own = ptr;
                ptr = nullptr;
            }
            if (own) (void)cudaFree(own);
        }
#endif

        /**
         * \brief The process's pool of step outputs.
         *
         * One object, defined in sccd_broadphase.cu, so every user of the library
         * shares it and release_cached_memory() reaches it. Constant-initialised
         * (std::mutex and std::shared_ptr have constexpr constructors), so it needs
         * no guard on the hot path and is ready before any code runs.
         */
        extern DeviceOutputPool device_output_pool_;

        inline DeviceOutputPool& device_output_pool() { return device_output_pool_; }

        /**
         * \brief Called after the pool has allocated a block; registers its release once.
         *
         * Off chipStar, an exit handler that releases the pool. It is registered
         * after the runtime has started (an allocation just succeeded), so it runs
         * before the runtime's own exit-time teardown, while a free still works; a
         * static constructed earlier would be destroyed after it. Under chipStar
         * with SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN, release_cached_memory() with
         * smesh::Context's teardown instead. Off the hot path: only when a block is
         * (re)allocated.
         */
        void device_output_pool_allocated();
    }  // namespace detail
}  // namespace sccd

#endif  // SCCD_DEVICE_OUTPUT_POOL_CUH
