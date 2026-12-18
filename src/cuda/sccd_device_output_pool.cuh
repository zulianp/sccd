#ifndef SCCD_DEVICE_OUTPUT_POOL_CUH
#define SCCD_DEVICE_OUTPUT_POOL_CUH

#include <atomic>
#include <cstddef>
#include <memory>
#include <mutex>

#include "sccd_device_free.cuh"
#include "sccd_gpu_runtime.h"

// The storage behind the smesh integration's pool of step outputs
// (SCCD_DEVICE_OUTPUT_POOL, pooled_device_buffer in sccd_smesh_ccd.hpp). It lives
// in the device library, next to release_cached_memory (sccd_broadphase.cuh),
// so that one call frees every block the pipeline keeps between calls; it knows
// nothing of smesh.

namespace sccd {
    namespace detail {
        /** \brief The outputs a device step allocates, one pool slot each. */
        enum DeviceOutputSlot {
            kFOverlap = 0,
            kVOverlap,
            kE0Overlap,
            kE1Overlap,
            kVfTois,
            kEeTois,
            kFfFirst,
            kFfSecond,
            kFfTois,
            kFfContact,
            kFfKind,
            kNumDeviceOutputSlots
        };

        struct DeviceOutputPool;

        /**
         * \brief A grow-only device block, shared by the pool slot that made it and
         * the buffers handed out on it. Freed when the last of them lets go.
         */
        struct DeviceBlock {
            void* ptr{nullptr};
            size_t bytes{0};
            // A block with memory is on its pool's list (DeviceOutputPool::blocks), so that the
            // exit-time release (release_at_exit) frees it even when only output buffers hold it,
            // and its destructor, which may run after the runtime's teardown, then frees nothing.
            // Linked and unlinked under the pool's mutex; pool is set when it is linked, before
            // the block is shared, and cleared under the mutex when the pool detaches it. Atomic:
            // the block's destructor reads it before it can take that mutex.
            std::atomic<DeviceOutputPool*> pool{nullptr};
            DeviceBlock* prev{nullptr};
            DeviceBlock* next{nullptr};
            inline ~DeviceBlock();
        };

        struct DeviceOutputPool {
            std::mutex mutex;
            std::shared_ptr<DeviceBlock> slots[kNumDeviceOutputSlots];
            DeviceBlock* blocks{nullptr};  // every block that has memory, slot-held or not

            DeviceOutputPool() = default;
            DeviceOutputPool(const DeviceOutputPool&) = delete;
            DeviceOutputPool& operator=(const DeviceOutputPool&) = delete;

            /**
             * \brief Records a block that has just been given memory. Call with mutex held.
             *
             * It joins the list release_at_exit() frees.
             */
            void track(DeviceBlock& block) {
                block.pool.store(this, std::memory_order_relaxed);
                block.next = blocks;
                if (blocks) blocks->prev = &block;
                blocks = &block;
            }

            /**
             * \brief Drops the pool's hold on its blocks.
             *
             * A block no buffer holds is freed here; one a caller's buffer still
             * holds is freed when that buffer goes. The next pooled output
             * allocates again. No runtime call when the pool holds nothing.
             */
            void release() {
                // The dropped blocks are destroyed after the lock, as their destructors take it.
                std::shared_ptr<DeviceBlock> dropped[kNumDeviceOutputSlots];
                {
                    std::lock_guard<std::mutex> lock(mutex);
                    for (int s = 0; s < kNumDeviceOutputSlots; ++s) dropped[s] = std::move(slots[s]);
                }
            }

            /**
             * \brief The exit-time release: release(), then frees the memory of every block a
             * buffer still holds and marks it (ptr null), so that the buffer's going later
             * frees nothing.
             *
             * Only for the release that runs as the program ends (sccd_broadphase.cuh), while the
             * runtime is whole: a buffer destroyed after it, after the runtime's own teardown,
             * then has nothing to free. Such a buffer must not be read after it.
             */
            void release_at_exit() {
                release();
                std::lock_guard<std::mutex> lock(mutex);
                for (DeviceBlock* b = blocks; b; b = b->next) {
                    if (b->ptr) (void)device::free_device(b->ptr);
                    b->ptr = nullptr;
                }
            }

            /** \brief Bytes of device memory the pool's blocks hold, slot-held or not. */
            size_t held_bytes() {
                std::lock_guard<std::mutex> lock(mutex);
                size_t held = 0;
                for (DeviceBlock* b = blocks; b; b = b->next) held += b->ptr ? b->bytes : 0;
                return held;
            }

            // Destroyed at exit after the exit-time release (it is constant-initialised in the
            // library, so its destructor is registered before any allocation registers that
            // release), which has freed every block: the slots' blocks allocated since are freed
            // here, and the blocks left are detached, as buffers destroyed after the pool must not
            // take its mutex; one that still has memory is freed by the last buffer that holds it.
            ~DeviceOutputPool() {
                release();
                std::lock_guard<std::mutex> lock(mutex);
                // Released: a block's destructor that reads null reads its ptr after this.
                for (DeviceBlock* b = blocks; b; b = b->next) b->pool.store(nullptr, std::memory_order_release);
                blocks = nullptr;
            }
        };

        // Unlinks the block and frees its memory if release_at_exit() has not. Never linked (its
        // allocation failed): nothing to do. Detached at exit (the pool is gone): only the free.
        // ptr is read under the pool's mutex while the block is linked, as release_at_exit()
        // writes it there, and after the acquiring read of a null pool once detached.
        inline DeviceBlock::~DeviceBlock() {
            void* own = nullptr;
            if (DeviceOutputPool* const p = pool.load(std::memory_order_acquire)) {
                std::lock_guard<std::mutex> lock(p->mutex);
                if (pool.load(std::memory_order_relaxed)) {
                    if (prev) prev->next = next;
                    else p->blocks = next;
                    if (next) next->prev = prev;
                }
                own = ptr;
            } else {
                own = ptr;
            }
            ptr = nullptr;
            if (own) (void)device::free_device(own);
        }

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
         * \brief Called after the pool has allocated a block: registers the exit-time release
         * (sccd::device::cached_memory_allocated, sccd_broadphase.cuh). Off the hot path: only
         * when a block is (re)allocated.
         */
        void device_output_pool_allocated();
    }  // namespace detail
}  // namespace sccd

#endif  // SCCD_DEVICE_OUTPUT_POOL_CUH
