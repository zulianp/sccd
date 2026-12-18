#ifndef SCCD_DEVICE_BOX_SEARCH_CUH
#define SCCD_DEVICE_BOX_SEARCH_CUH

/**
 * \file
 * \brief The device branch-and-bound engine for searches whose box is not the
 *        triangle kernels' (t, u, v): vertex-quad and face-face.
 *
 * The scheme is the triangle narrow phase's (sccd_narrowphase.cu,
 * sccd_device_dfs_stack.cuh), for the same reason: a search's cost per query is
 * heavy-tailed, and a thread that owns a query to the end makes every launch
 * wait on its heaviest one. Measured on the HEX8 fold, the face-face queries
 * average 4.3 boxes and the heaviest split about a thousand; run one thread per
 * query, the kernel took 1.9 ms a call against 0.24 ms for vertex-quad and 0.13
 * ms for edge-edge.
 *
 *  - Pass 1 seeds one query per thread. A thread splits its box, keeps the
 *    child that starts earliest and pushes the others on its block's shared
 *    stack (SCCD_BOX_SHARED_CAP boxes, small on purpose: see SharedStackCap in
 *    sccd_device_dfs_stack.cuh), or, when that is full, on the global queue.
 *    An idle thread takes a box off the shared stack, of whichever query.
 *  - Pass 2 drains the global queue in rounds, one box per thread, a launch
 *    reading one half of the double-buffered queue and writing the other.
 *  - A push that finds the global queue full is counted; the host grows the
 *    queue by the deficit and reruns the batch. The last round it runs accepts
 *    such a box at its earliest time instead of dropping it, which is early,
 *    never late.
 *
 * What a problem supplies (struct P, passed to the kernels by value):
 *
 *   using Box;                      box with a depth, POD
 *   using State;                    one query's prepared data
 *   unsigned long long* keys;       per slot: the best acceptance (key_of)
 *   bool per_query;                 a slot per query, or one shared slot
 *   int n;                          queries
 *   __device__ void load(int qid, State&) const;
 *   __device__ Box root(const State&) const;
 *   __device__ double start(const Box&) const;        the box's earliest time
 *   __device__ void clip(Box&, double bound) const;   its time range to the bound
 *   __device__ int split(const State&, const Box&, double& bound,
 *                        Box kids[kMaxKids], unsigned long long& key) const;
 *       splits the box: returns the children left to search (none starting at
 *       or after the bound), lowers the bound on an acceptance and sets key to
 *       the best one (~0 for none)
 *   __device__ unsigned long long overflow_key(const State&, const Box&) const;
 *       the key for accepting a box the queue cannot take
 *
 * The answer is a time of impact per slot that is never later than the first
 * contact. Which acceptance wins can depend on the order the boxes are
 * searched in, as for the triangle kernels: a box's time range is clipped to
 * the best time known for its query before it is split, and that depends on
 * what else has been searched. (Not clipping makes the result independent of
 * the order, and the search far slower: a box reaching past a contact found
 * later cannot be excluded until time is split again.)
 */

#include "sccd_base.hpp"
#include "sccd_broadphase.cuh"
#include "sccd_cuda_base.cuh"
#include "sccd_device_dfs_stack.cuh"
#include "sccd_device_free.cuh"
#include "sccd_gpu_runtime.h"

#include <climits>
#include <cstdio>
#include <cstring>
#include <type_traits>

#ifndef SCCD_BOX_SHARED_CAP
#define SCCD_BOX_SHARED_CAP 64
#endif
#ifndef SCCD_BOX_THREADS_PER_BLOCK
#define SCCD_BOX_THREADS_PER_BLOCK 128
#endif
#ifndef SCCD_BOX_MAX_RETRY_ROUNDS
#define SCCD_BOX_MAX_RETRY_ROUNDS 32
#endif

namespace sccd {
    namespace device {
        namespace box_search {

            constexpr int kMaxKids = 3;
            constexpr unsigned long long kNoKey = ~0ull;

            /// A time and a payload byte as one key whose order is the time's:
            /// the time's low byte is cleared (rounding a non-negative time down,
            /// by at most 255 units in the last place: earlier, never later) and
            /// the payload put there. Ties on the time go to the smaller payload.
            inline __host__ __device__ unsigned long long key_of(const double t, const unsigned payload) {
                unsigned long long bits;
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
                bits = (unsigned long long)__double_as_longlong(t);
#else
                std::memcpy(&bits, &t, sizeof(bits));
#endif
                return (bits & ~0xFFull) | (unsigned long long)(payload & 0xFFu);
            }

            inline __host__ __device__ double key_time(const unsigned long long key) {
                const unsigned long long bits = key & ~0xFFull;
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
                return __longlong_as_double((long long)bits);
#else
                double t;
                std::memcpy(&t, &bits, sizeof(t));
                return t;
#endif
            }

            inline __host__ __device__ unsigned key_payload(const unsigned long long key) { return (unsigned)(key & 0xFFull); }

            /// One half of the double-buffered global queue (see Stack in
            /// sccd_device_dfs_stack.cuh: a launch reads one half and writes the
            /// other, so neither side waits).
            template <class Box>
            struct Queue {
                Box* box;
                int* qid;
                int* top;      // write cursor when writing, claim cursor when reading
                int* request;  // pushes that did not fit
                int capacity;
                int count;  // entries to read; 0 for a write half
                int accept_overflow;
            };

            template <class Box>
            static inline __device__ bool push_global(const Queue<Box>& out, const Box& b, const int qid) {
                const int slot = atomicAdd(out.top, 1);
                if (slot < 0 || slot >= out.capacity) {
                    atomicAdd(out.request, 1);
                    return false;
                }
                out.box[slot] = b;
                out.qid[slot] = qid;
                return true;
            }

            template <class Box>
            static inline __device__ bool pop_global(const Queue<Box>& in, Box& b, int& qid) {
                if (in.count <= 0) return false;
                const int slot = atomicAdd(in.top, 1);
                if (slot < 0 || slot >= in.count) return false;
                b = in.box[slot];
                qid = in.qid[slot];
                return true;
            }

            /// The global queue's buffers, kept between calls (cudaMalloc and
            /// cudaFree synchronise the device; see PersistentDfsStack). One per box
            /// type; freed by release_cached_memory.
            template <class Box>
            struct PersistentQueue {
                Box* box{nullptr};  // 2 * cap
                int* qid{nullptr};  // 2 * cap
                int* counters{nullptr};
                int* host_counters{nullptr};
                int cap{0};

                void release() {
                    if (!box && !qid && !counters && !host_counters) return;
                    free_device(box);
                    free_device(qid);
                    free_device(counters);
                    free_pinned_host(host_counters);
                    box = nullptr;
                    qid = counters = host_counters = nullptr;
                    cap = 0;
                }
            };

            template <class Box>
            inline PersistentQueue<Box>& persistent_queue() {
                static_assert(std::is_trivially_destructible<PersistentQueue<Box>>::value,
                              "freed by the exit-time release, not at static destruction");
                static PersistentQueue<Box> q;
                return q;
            }

            static inline __device__ double load_bound(const unsigned long long* const keys, const int slot) {
                return key_time(*(volatile const unsigned long long*)(keys + slot));
            }

            /**
             * \brief One block's search: every thread holds at most one box and
             * shares the rest through the block's stack and the global queue.
             */
            template <class P, int N>
            static __device__ void body(const P& p,
                                        const Queue<typename P::Box>& g_out,
                                        int qid,
                                        typename P::Box cur,
                                        int active) {
                using Box = typename P::Box;
                constexpr int S_CAP = SCCD_BOX_SHARED_CAP;
                __shared__ Box s_box[S_CAP];
                __shared__ int s_qid[S_CAP];
                __shared__ int s_top;

                if (threadIdx.x == 0) s_top = 0;
                __syncthreads();

                typename P::State st;
                int slot = 0;
                double bound = 1;
                if (active) {
                    p.load(qid, st);
                    slot = p.per_query ? qid : 0;
                    bound = load_bound(p.keys, slot);
                }

                while (true) {
                    Box kids[kMaxKids];
                    int nk = 0;
                    if (active) {
                        // Other threads may have lowered this query's bound.
                        bound = fmin(bound, load_bound(p.keys, slot));
                        if (p.start(cur) >= bound) {
                            active = 0;
                        } else {
                            p.clip(cur, bound);
                            unsigned long long key = kNoKey;
                            nk = p.split(st, cur, bound, kids, key);
                            if (key != kNoKey) atomicMin(p.keys + slot, key);
                            // Keep the child that starts earliest; the rest go out.
                            int m = -1;
                            for (int k = 0; k < nk; ++k) {
                                if (p.start(kids[k]) >= bound) continue;
                                if (m < 0 || p.start(kids[k]) < p.start(kids[m])) m = k;
                            }
                            if (m < 0) {
                                active = 0;
                                nk = 0;
                            } else {
                                cur = kids[m];
                                kids[m] = kids[nk - 1];
                                --nk;
                            }
                        }
                    }

                    for (int k = 0; k < nk; ++k) {
                        if (p.start(kids[k]) >= bound) continue;
                        const int s = reserve_slots(&s_top, 1, S_CAP);
                        if (s >= 0 && s < S_CAP) {
                            s_box[s] = kids[k];
                            s_qid[s] = qid;
                        } else if (!push_global(g_out, kids[k], qid) && g_out.accept_overflow) {
                            atomicMin(p.keys + slot, p.overflow_key(st, kids[k]));
                        }
                    }

                    __syncthreads();

                    if (!active) {
                        int t = atomicAdd(&s_top, 0);
                        while (t > 0) {
                            const int prev = atomicCAS(&s_top, t, t - 1);
                            if (prev == t) {
                                const int s = t - 1;
                                const int new_qid = s_qid[s];
                                cur = s_box[s];
                                if (new_qid != qid) {
                                    qid = new_qid;
                                    p.load(qid, st);
                                    slot = p.per_query ? qid : 0;
                                    bound = load_bound(p.keys, slot);
                                }
                                active = 1;
                                break;
                            }
                            t = prev;
                        }
                    }

                    // Every pop above happened before this barrier and no push
                    // can follow it while nothing is active, so the stack's size
                    // read here is the same for every thread.
                    const int n_active = __syncthreads_count(active);
                    if (n_active == 0 && s_top <= 0) break;
                }
            }

            template <class P, int N>
            __global__ __launch_bounds__(N) void seed_kernel(const P p, const Queue<typename P::Box> g_out, const int begin, const int end) {
                const int q = begin + (int)blockIdx.x * N + (int)threadIdx.x;
                typename P::Box cur{};
                int active = 0;
                int qid = -1;
                if (q < end) {
                    typename P::State st;
                    p.load(q, st);
                    cur = p.root(st);
                    qid = q;
                    active = p.start(cur) < load_bound(p.keys, p.per_query ? q : 0);
                }
                body<P, N>(p, g_out, qid, cur, active);
            }

            template <class P, int N>
            __global__ __launch_bounds__(N) void drain_kernel(const P p,
                                                              const Queue<typename P::Box> g_in,
                                                              const Queue<typename P::Box> g_out) {
                typename P::Box cur{};
                int qid = -1;
                const int active = pop_global(g_in, cur, qid) ? 1 : 0;
                body<P, N>(p, g_out, qid, cur, active);
            }

            __global__ inline void init_keys_kernel(unsigned long long* const keys, const int n, const unsigned long long key) {
                const int i = (int)(blockIdx.x * blockDim.x + threadIdx.x);
                if (i < n) keys[i] = key;
            }

            /**
             * \brief Run problem \p p (its keys already initialised) to the end.
             *
             * The host loop of the triangle narrow phase (narrow_phase_dfs in
             * sccd_narrowphase.cu): seed, drain the global queue round by round,
             * and on a deficit grow the queue and rerun, the last round accepting
             * what does not fit. Keys persist across reruns: each is a time some
             * box was accepted at, so a rerun only prunes more.
             */
            template <class P>
            void run(const P& p) {
                using Box = typename P::Box;
                constexpr int N = SCCD_BOX_THREADS_PER_BLOCK;
                if (p.n <= 0) return;

                PersistentQueue<Box>& g = persistent_queue<Box>();
                if (!g.counters) {
                    SCCD_CHECK_CUDA(cudaMalloc(&g.counters, 4 * sizeof(int)));
                    SCCD_CHECK_CUDA(cudaHostAlloc(&g.host_counters, 4 * sizeof(int), cudaHostAllocDefault));
                    cached_memory_allocated();
                }
                int* const cursor[2] = {g.counters, g.counters + 1};
                int* const request = g.counters + 2;

                const size_t bytes_per_cap = 2 * (sizeof(Box) + sizeof(int));
                auto grow = [&](long long want) {
                    if (want <= g.cap) return;
                    size_t free_bytes = 0, total_bytes = 0;
                    if (cudaMemGetInfo(&free_bytes, &total_bytes) == cudaSuccess) {
                        const long long ceiling = (long long)(((free_bytes / 4) * 3) / bytes_per_cap);
                        if (want > ceiling) want = ceiling;
                    }
                    if (want > INT_MAX) want = INT_MAX;
                    if (want <= g.cap) return;
                    Box* nb = nullptr;
                    int* nq = nullptr;
                    const bool ok = cudaMalloc(&nb, 2 * (size_t)want * sizeof(Box)) == cudaSuccess &&
                                    cudaMalloc(&nq, 2 * (size_t)want * sizeof(int)) == cudaSuccess;
                    if (!ok) {
                        free_device(nb);
                        free_device(nq);
                        cudaGetLastError();
                        fprintf(stderr, "sccd: box search could not grow its queue to %lld boxes; staying at %d.\n", want, g.cap);
                        return;
                    }
                    free_device(g.box);
                    free_device(g.qid);
                    g.box = nb;
                    g.qid = nq;
                    g.cap = (int)want;
                };

                auto half = [&](const int h, const int count, const bool last) {
                    const size_t off = (size_t)h * (size_t)g.cap;
                    Queue<Box> b = {g.box ? g.box + off : nullptr,
                                    g.qid ? g.qid + off : nullptr,
                                    cursor[h],
                                    request,
                                    g.cap,
                                    count,
                                    last ? 1 : 0};
                    return b;
                };

                // Reads the three adjacent counters at once (see SCCD_NP_FUSED_COUNTER_READ).
                auto read_counters = [&]() {
                    SCCD_CHECK_CUDA(cudaMemcpy(g.host_counters, g.counters, 3 * sizeof(int), cudaMemcpyDeviceToHost));
                };

                int retry = 0;
                bool stalled = false;
                while (true) {
                    const bool last = stalled || retry + 1 >= SCCD_BOX_MAX_RETRY_ROUNDS;
                    SCCD_CHECK_CUDA(cudaMemsetAsync(g.counters, 0, 3 * sizeof(int)));

                    int w = 0;
                    seed_kernel<P, N><<<(p.n + N - 1) / N, N>>>(p, half(w, 0, last), 0, p.n);
                    SCCD_CUDA_LAST_ERROR();
                    read_counters();
                    int top = g.host_counters[w] < g.cap ? g.host_counters[w] : g.cap;

                    while (top > 0) {
                        const Queue<Box> in = half(w, top, last);
                        w ^= 1;
                        SCCD_CHECK_CUDA(cudaMemsetAsync(cursor[0], 0, 2 * sizeof(int)));
                        drain_kernel<P, N><<<(top + N - 1) / N, N>>>(p, in, half(w, 0, last));
                        SCCD_CUDA_LAST_ERROR();
                        read_counters();
                        top = g.host_counters[w] < g.cap ? g.host_counters[w] : g.cap;
                    }

                    const int deficit = g.host_counters[2];
                    if (deficit <= 0) break;
                    if (last) {
                        fprintf(stderr,
                                "sccd: box search stopped growing its queue after %d rounds (deficit %d, capacity %d); "
                                "boxes that did not fit were accepted, so the result is early, never late.\n",
                                retry + 1,
                                deficit,
                                g.cap);
                        break;
                    }
                    ++retry;
                    // By the deficit, as the triangle narrow phase grows (doubling
                    // measured slower there), with a floor so the first call does
                    // not creep up from nothing.
                    const int before = g.cap;
                    long long want = (long long)g.cap + deficit;
                    if (want < 4096) want = 4096;
                    grow(want);
                    stalled = g.cap == before;
                }
            }

        }  // namespace box_search
    }  // namespace device
}  // namespace sccd

#endif  // SCCD_DEVICE_BOX_SEARCH_CUH
