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
    namespace detail {
        /** \brief The outputs a device step allocates, one pool slot each. */
        enum DeviceOutputSlot { kFOverlap = 0, kVOverlap, kE0Overlap, kE1Overlap, kVfTois, kEeTois, kNumDeviceOutputSlots };

        /**
         * \brief A grow-only device block, shared by the pool slot that made it and
         * the buffers handed out on it. Freed when the last of them lets go.
         */
        struct DeviceBlock {
            void* ptr{nullptr};
            size_t bytes{0};
            ~DeviceBlock() {
                if (ptr) (void)cudaFree(ptr);
            }
        };

        struct DeviceOutputPool {
            std::mutex mutex;
            std::shared_ptr<DeviceBlock> slots[kNumDeviceOutputSlots];

            DeviceOutputPool() = default;
            DeviceOutputPool(const DeviceOutputPool&) = delete;
            DeviceOutputPool& operator=(const DeviceOutputPool&) = delete;

            /**
             * \brief Drops the pool's hold on its blocks.
             *
             * A block no buffer holds is freed here; one a caller's buffer still
             * holds is freed when that buffer goes. The next pooled output
             * allocates again. No runtime call when the pool holds nothing.
             */
            void release() {
                std::shared_ptr<DeviceBlock> dropped[kNumDeviceOutputSlots];
                {
                    std::lock_guard<std::mutex> lock(mutex);
                    for (int s = 0; s < kNumDeviceOutputSlots; ++s) dropped[s] = std::move(slots[s]);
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
            ~DeviceOutputPool() {
#if defined(__HIP_PLATFORM_SPIRV__)
                for (auto& s : slots) {
                    if (s && s.use_count() == 1) s->ptr = nullptr;
                }
#else
                release();
#endif
            }
        };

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
