#ifndef SCCD_CUDA_BASE_CUH
#define SCCD_CUDA_BASE_CUH

#include "sccd_base.hpp"

#include <array>
#include <cstddef>
#include <cstdio>
#include <mutex>

#include "sccd_gpu_runtime.h"

#ifndef SCCD_MIN
#define SCCD_MIN(a, b) ((a) < (b) ? (a) : (b))
#endif
#ifndef SCCD_MAX
#define SCCD_MAX(a, b) ((a) > (b) ? (a) : (b))
#endif

// Threads per warp -- per wavefront on AMD. Launch grids are sized with it on
// the host, so it has to be a compile-time constant in both compilation passes,
// and on HIP the build supplies it for the target architecture: 64 on the CDNA
// parts (MI200, MI300), 32 on RDNA.
#if defined(SCCD_ENABLE_HIP)
#ifndef SCCD_HIP_WAVEFRONT_SIZE
#error "SCCD_HIP_WAVEFRONT_SIZE must be set for a HIP build (CMake sets it from SCCD_HIP_WAVEFRONT_SIZE)"
#endif
#define SCCD_WARP_SIZE SCCD_HIP_WAVEFRONT_SIZE
#if defined(__HIP_PLATFORM_SPIRV__)
// chipStar (HIP on SPIR-V, Intel GPUs) has no wavefront-size macro: it fixes its warp at 32 lanes
// when it is built (DEFAULT_WARP_SIZE), the same for every device the SPIR-V runs on.
static_assert(SCCD_WARP_SIZE == 32,
              "SCCD_HIP_WAVEFRONT_SIZE must be 32 on SPIR-V (chipStar): configure with -DCMAKE_HIP_PLATFORM=spirv");
// ROCm 7's clang no longer predefines __AMDGCN_WAVEFRONT_SIZE, so on AMD the check
// runs where the compiler still states the width and is skipped where it does not.
// Either spelling is taken (__AMDGCN_WAVEFRONT_SIZE__ may outlive the other); clang 19 (ROCm 6.4)
// deprecates both and warns on any use, defined() included, hence the push before the test.
// Where neither is defined, device_properties() checks the device's wavefront size at run time.
#elif defined(__HIP_DEVICE_COMPILE__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-pragma"
#if defined(__AMDGCN_WAVEFRONT_SIZE__)
static_assert(__AMDGCN_WAVEFRONT_SIZE__ == SCCD_WARP_SIZE,
              "SCCD_HIP_WAVEFRONT_SIZE does not match the target's wavefront size");
#elif defined(__AMDGCN_WAVEFRONT_SIZE)
static_assert(__AMDGCN_WAVEFRONT_SIZE == SCCD_WARP_SIZE,
              "SCCD_HIP_WAVEFRONT_SIZE does not match the target's wavefront size");
#endif
#pragma clang diagnostic pop
#endif
#else
#define SCCD_WARP_SIZE 32
#endif
#define SCCD_WARP_FULL_MASK 0xffffffff

namespace sccd {
    namespace device {

#if defined(SCCD_ENABLE_HIP) && defined(__HIP_PLATFORM_AMD__)
        /**
         * \brief Stops the program when the device's wavefronts are not SCCD_WARP_SIZE wide.
         *
         * The run-time form of the static_assert above, for a compiler that no longer
         * states the width (ROCm 7). Called once per device, where its properties are
         * first read, so it costs no call after the first.
         */
        inline void check_warp_size(const cudaDeviceProp& prop, const int dev) {
            if (prop.warpSize != SCCD_WARP_SIZE) {
                fprintf(stderr,
                        "sccd: device %d runs %d-lane wavefronts, but SCCD was built for %d "
                        "(SCCD_HIP_WAVEFRONT_SIZE): configure with -DSCCD_HIP_WAVEFRONT_SIZE=%d\n",
                        dev, prop.warpSize, SCCD_WARP_SIZE, prop.warpSize);
                fflush(stderr);
                exit(1);
            }
        }
#endif

        /**
         * \brief The current device's properties, queried once per device and cached.
         *
         * cudaGetDeviceProperties fills in every attribute and is slow: on a GH200
         * (driver 13.2, runtime 12.6) it takes 1.72 ms per call. The narrow phase
         * used to call it on every call, which was most of the ~2 ms the device
         * path paid per step on small steps. The properties of a device do not
         * change during a process, so the first call pays and every later call
         * reads the cache.
         */
        inline const cudaDeviceProp& device_properties() {
            constexpr int kMaxDevices = 64;
            static std::array<std::once_flag, kMaxDevices> once;
            static std::array<cudaDeviceProp, kMaxDevices> props{};
            int dev = 0;
            cudaGetDevice(&dev);
            if (dev < 0 || dev >= kMaxDevices) {
                // More devices than the cache holds: answer correctly, uncached.
                thread_local cudaDeviceProp uncached{};
                cudaGetDeviceProperties(&uncached, dev);
#if defined(SCCD_ENABLE_HIP) && defined(__HIP_PLATFORM_AMD__)
                check_warp_size(uncached, dev);
#endif
                return uncached;
            }
            std::call_once(once[dev], [dev] {
                cudaGetDeviceProperties(&props[dev], dev);
#if defined(SCCD_ENABLE_HIP) && defined(__HIP_PLATFORM_AMD__)
                check_warp_size(props[dev], dev);
#endif
            });
            return props[dev];
        }

        // One bit per lane of a warp.
#if defined(SCCD_ENABLE_HIP)
        using lane_mask_t = unsigned long long;
#else
        using lane_mask_t = unsigned;
#endif

        // Warp-wide primitives over every lane of the warp. CUDA needs the
        // explicit full mask; an AMD wavefront executes in lockstep, so HIP's
        // unmasked forms are the same operation over all SCCD_WARP_SIZE lanes.
        static inline __device__ lane_mask_t warp_ballot(const int predicate) {
#if defined(SCCD_ENABLE_HIP)
            return __ballot(predicate);
#else
            return __ballot_sync(SCCD_WARP_FULL_MASK, predicate);
#endif
        }

        static inline __device__ int warp_popc(const lane_mask_t mask) {
#if defined(SCCD_ENABLE_HIP)
            return __popcll(mask);
#else
            return __popc(mask);
#endif
        }

        // The lanes strictly below `lane`, as a mask.
        static inline __device__ lane_mask_t lanes_below(const unsigned lane) {
            return (lane_mask_t(1) << lane) - lane_mask_t(1);
        }

        template <typename T>
        static inline __device__ T warp_shfl_xor(const T value, const int lane_mask) {
#if defined(SCCD_ENABLE_HIP)
            return __shfl_xor(value, lane_mask, SCCD_WARP_SIZE);
#else
            return __shfl_xor_sync(SCCD_WARP_FULL_MASK, value, lane_mask, SCCD_WARP_SIZE);
#endif
        }

        template <typename T>
        static inline __device__ T warp_shfl_down(const T value, const unsigned delta) {
#if defined(SCCD_ENABLE_HIP)
            return __shfl_down(value, delta, SCCD_WARP_SIZE);
#else
            return __shfl_down_sync(SCCD_WARP_FULL_MASK, value, delta, SCCD_WARP_SIZE);
#endif
        }

        static void cuda_check(const cudaError_t error) {
            if (error != cudaSuccess) {
                fprintf(stderr, "CUDA error: %s\n", cudaGetErrorString(error));
                fflush(stderr);
                exit(1);
            }
        }

        static void cuda_check(const cudaError_t error, const char* file, const int line) {
            if (error != cudaSuccess) {
                fprintf(stderr, "CUDA error: %s in %s:%d\n", cudaGetErrorString(error), file, line);
                fflush(stderr);
                exit(1);
            }
        }

        template <typename T>
        static inline __device__ T max(const T a, const T b) {
            return (a > b) ? a : b;
        }

        template <typename T>
        static inline __device__ T min(const T a, const T b) {
            return (a < b) ? a : b;
        }

        template <typename T>
        static inline __device__ T abs(const T x) {
            return x < 0 ? -x : x;
        }

        template <typename T>
        static inline __device__ T pow3(const T x) {
            return x * x * x;
        }

        template <typename T>
        struct Vec4Type {};

        template <>
        struct Vec4Type<float> {
            using type = float4;
        };

        template <>
        struct Vec4Type<double> {
            using type = double4;
        };

        inline __device__ float4 operator-(const float4& a, const float4& b) {
            return make_float4(a.x - b.x, a.y - b.y, a.z - b.z, a.w - b.w);
        }

        inline __device__ double4 operator-(const double4& a, const double4& b) {
            return make_double4(a.x - b.x, a.y - b.y, a.z - b.z, a.w - b.w);
        }

        inline __device__ float4 operator*(const float4& a, const float4& b) {
            return make_float4(a.x * b.x, a.y * b.y, a.z * b.z, a.w * b.w);
        }

        inline __device__ double4 operator*(const double4& a, const double4& b) {
            return make_double4(a.x * b.x, a.y * b.y, a.z * b.z, a.w * b.w);
        }

        inline __device__ float4 operator+(const float4& a, const float4& b) {
            return make_float4(a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w);
        }

        inline __device__ double4 operator+(const double4& a, const double4& b) {
            return make_double4(a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w);
        }

        inline __device__ double4 operator/(const double4& a, const double4& b) {
            return make_double4(a.x / b.x, a.y / b.y, a.z / b.z, a.w / b.w);
        }

        inline __device__ float4 operator/(const float4& a, const float4& b) {
            return make_float4(a.x / b.x, a.y / b.y, a.z / b.z, a.w / b.w);
        }

        inline __device__ float4 operator*(const float alpha, const float4& b) {
            return make_float4(alpha * b.x, alpha * b.y, alpha * b.z, alpha * b.w);
        }

        inline __device__ double4 operator*(const double alpha, const double4& b) {
            return make_double4(alpha * b.x, alpha * b.y, alpha * b.z, alpha * b.w);
        }

        // CAS-based atomic-min for float/double, works on both global and shared addresses.
        static inline __device__ float atomic_min(float* address, float val) {
            int* a = reinterpret_cast<int*>(address);
            int old = __float_as_int(*address), assumed;
            do {
                if (__int_as_float(old) <= val) return __int_as_float(old);
                assumed = old;
                old = atomicCAS(a, assumed, __float_as_int(val));
            } while (assumed != old);
            return __int_as_float(old);
        }

        static inline __device__ double atomic_min(double* address, double val) {
            unsigned long long* a = reinterpret_cast<unsigned long long*>(address);
            unsigned long long old = __double_as_longlong(*address), assumed;
            do {
                if (__longlong_as_double(old) <= val) return __longlong_as_double(old);
                assumed = old;
                old = atomicCAS(a, assumed, __double_as_longlong(val));
            } while (assumed != old);
            return __longlong_as_double(old);
        }

        // HIP's hardware double min, unsafeAtomicMin (ROCm 5.3 and later). HIP
        // compiles it to one instruction (flat_atomic_fmin_f64) on gfx90a and
        // gfx94x, and from ROCm 7 on gfx950, and to a compare-and-swap loop on
        // every other AMD target, so it is a correct minimum wherever it builds.
        // "Unsafe" refers to fine-grained memory, where the instruction is not
        // guaranteed to act: callers pass only shared memory or coarse-grained
        // device memory (see narrow_phase_generic). CUDA, HIP on NVIDIA, and
        // older ROCm use the loop above instead.
#if defined(SCCD_ENABLE_HIP) && defined(__HIP_PLATFORM_AMD__) && defined(HIP_VERSION) && \
    HIP_VERSION >= 50300000
#define SCCD_HIP_HAS_UNSAFE_ATOMIC_MIN 1
#else
#define SCCD_HIP_HAS_UNSAFE_ATOMIC_MIN 0
#endif

        // The hardware min with the loop's early exit kept: most calls carry a
        // value that does not lower the bound, and those read it and return
        // without an atomic, as the loop does. Only a lower value pays for one.
        // Without the read, every call was an atomic, and on puffer-ball the
        // narrow phase's many blocks queued at the point of coherence: 0.50x
        // the loop's speed on an MI300A, against 1.01x with it.
        static inline __device__ double atomic_min_test_first(double* address, double val) {
#if SCCD_HIP_HAS_UNSAFE_ATOMIC_MIN
            const double cur = __hip_atomic_load(address, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_AGENT);
            if (cur <= val) return cur;
            return unsafeAtomicMin(address, val);
#else
            return atomic_min(address, val);
#endif
        }

        // The narrow phase's bound in shared memory: every thread of a block
        // lowers it, every search iteration. A __shared__ variable is never
        // fine-grained, so the hardware min is safe here. Off by default: on an
        // MI300A (ROCm 6.4.1, two repeats), on top of the global bound's hardware
        // min, it moved the earliest-impact narrow phase from 1.97x / 1.29x /
        // 1.01x to 2.03x / 1.38x / 0.90x on armadillo-rollers / cloth-funnel /
        // puffer-ball, against the loop.
#ifndef SCCD_HIP_HW_ATOMIC_MIN_SHARED
#define SCCD_HIP_HW_ATOMIC_MIN_SHARED 0
#endif

        static inline __device__ double atomic_min_shared(double* address, double val) {
#if SCCD_HIP_HW_ATOMIC_MIN_SHARED
            return atomic_min_test_first(address, val);
#else
            return atomic_min(address, val);
#endif
        }

    }  // namespace device
}  // namespace sccd

// The synchronize is a debugging aid, not part of the check: cudaGetLastError
// and the API return codes are meaningful without it. Leaving it in release
// builds put a full device sync after every launch, which on the narrow phase's
// drain loop doubled the per-round cost of the very loop that turned out to
// dominate a hard edge-edge run. Define SCCD_CUDA_SYNC_CHECKS to get it back
// when chasing an async fault to its launch.
#if defined(SCCD_CUDA_SYNC_CHECKS) || !defined(NDEBUG)
#define SCCD_CUDA_SYNC_FOR_CHECK() cudaDeviceSynchronize()
#else
#define SCCD_CUDA_SYNC_FOR_CHECK() ((void)0)
#endif

#define SCCD_CHECK_CUDA(error)   \
    SCCD_CUDA_SYNC_FOR_CHECK();  \
    cuda_check(error, __FILE__, __LINE__)

#define SCCD_CUDA_LAST_ERROR() SCCD_CHECK_CUDA(cudaGetLastError())

#endif  // SCCD_CUDA_BASE_CUH
