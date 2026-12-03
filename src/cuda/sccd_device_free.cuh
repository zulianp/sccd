#ifndef SCCD_DEVICE_FREE_CUH
#define SCCD_DEVICE_FREE_CUH

#include "sccd_gpu_runtime.h"

// Every free of device or pinned host memory that the SCCD library makes goes through these
// two. On CUDA and AMD they are the runtime's frees. Under chipStar a free synchronises the
// device, which reads the calling thread's per-thread default queue, a thread_local of
// chipStar's: on a thread whose thread_locals are gone (an ended thread, the exiting thread in an
// exit handler or static destructor) the free runs on a new thread instead (sccd_broadphase.cu).
// A null pointer is no runtime call there: chipStar's free of null still synchronises.

namespace sccd {
    namespace device {
#if defined(__HIP_PLATFORM_SPIRV__)
        cudaError_t free_device(void* ptr);
        cudaError_t free_pinned_host(void* ptr);
#else
        inline cudaError_t free_device(void* ptr) { return cudaFree(ptr); }
        inline cudaError_t free_pinned_host(void* ptr) { return cudaFreeHost(ptr); }
#endif
    }  // namespace device
}  // namespace sccd

#endif  // SCCD_DEVICE_FREE_CUH
