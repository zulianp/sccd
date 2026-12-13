# CUDA

SCCD runs its whole pipeline on the GPU: swept AABBs, broad phase, narrow phase.
The device API mirrors the host API name for name — every entry point is the
host one under `sccd::device`, with the same argument order and the same
meaning — so porting a working host pipeline is a matter of qualifying the calls
and moving the data.

The guarantee does not change. A time of impact from a device kernel is at or
before the true one, exactly as on the host, and a collision that exists is
reported. That is checked on every scene and every mode in
[`BENCHMARKS.md`](BENCHMARKS.md).

## Build

CUDA is off by default. Turn it on and name the architecture:

```sh
cmake -S . -B build -DSCCD_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=90
cmake --build build -j
```

`90` is Hopper; use `80` for Ampere, `70` for Volta. Nothing else is needed —
the device path has no dependency the host path does not have.

A complete, runnable example builds with it:

```sh
cmake --build build -j --target sccd_minimal_cuda
./build/sccd_minimal_cuda
```

`demo/cuda/sccd_minimal_cuda.exe.cpp` is the file to read. It is
`demo/sccd_minimal.exe.cpp` on the device, deliberately: the same two triangles,
the same stages, the same exact answer of `t = 0.5`. Reading them side by side
isolates what is actually different about CUDA. It exits 0 with a message when
no device is present.

### AMD GPUs

The same device sources build with HIP for AMD GPUs. Keep `SCCD_ENABLE_CUDA`,
which turns the device path on, and add `SCCD_ENABLE_HIP`:

```sh
cmake -S . -B build -DSCCD_ENABLE_CUDA=ON -DSCCD_ENABLE_HIP=ON \
      -DSCCD_HIP_ARCHITECTURES=gfx942 -DSCCD_HIP_WAVEFRONT_SIZE=64
cmake --build build -j
```

`gfx942` is MI300A and MI300X. `SCCD_HIP_WAVEFRONT_SIZE` is the target's lanes
per wavefront — 64 on CDNA (MI200, MI300), 32 on RDNA — and the build stops if it
does not match the architecture. It needs HIP, hipCUB and rocThrust. The entry
points and their arguments are the ones this document describes; `cuda*` calls
in your own code map to `hip*` as usual. The smesh interface needs smesh built
the same way, with `-DSMESH_ENABLE_CUDA=ON -DSMESH_ENABLE_HIP=ON`; configuring
SCCD against an smesh of the other backend stops with an error.

### Intel GPUs (chipStar)

chipStar compiles HIP to SPIR-V for Intel GPUs (Aurora's PVC). It needs CMake 4.3
or later and the platform given explicitly:

```sh
cmake -S . -B build -DSCCD_ENABLE_CUDA=ON -DSCCD_ENABLE_HIP=ON -DCMAKE_HIP_PLATFORM=spirv
```

There is no architecture list, and the warp is 32 lanes, the default of
`SCCD_HIP_WAVEFRONT_SIZE` on this platform. If `hipconfig --platform` or
`HIP_PLATFORM` says `spirv` but `CMAKE_HIP_PLATFORM` is not given, the configure
stops; so does a build directory configured for AMD before (wavefront size 64,
`gfx` architectures in the cache), and the device headers check the warp size.

SCCD keeps device memory between calls (scratch workspaces, the narrow phase's
traversal stacks, the smesh integration's pool of step outputs,
`SCCD_DEVICE_OUTPUT_POOL` in `sccd_device_output_pool.cuh`). It is freed as the
program ends by an exit-time release that the first allocation arms
(`sccd::device::cached_memory_allocated`, `sccd_broadphase.cuh`). The release
also frees the memory of pool blocks that output buffers still hold, so that a
buffer destroyed later, for example a global, has nothing left to free; one
destroyed earlier frees its block itself. Such a buffer must not be read after
the release. The caches have no destructors that free: a static destructor can
run after the runtime's own exit-time teardown, where a free fails or faults.
The release also covers an exit through `std::exit` after an error.

On CUDA and AMD the release is an exit handler registered with `std::atexit`
after the first allocation, which runs before the runtime's teardown.

Under chipStar a free synchronises the device, which reads the calling thread's
per-thread default queue, a `thread_local` of chipStar's; after that thread's
`thread_local` destructors have run (an exit handler or static destructor on the
exiting thread) the free faults. The first allocation on each thread therefore
creates that queue and then a `thread_local` guard of SCCD's, destroyed before
chipStar's. The main thread's guard is the exit-time release, which runs before
every exit handler and static destructor. Another thread's guard only marks that thread's runtime state gone; the main
thread's state is also marked gone, whether or not it allocated, by a
`thread_local` armed as the library is loaded. What is still held at exit (only
other threads called SCCD, `std::exit` was called on another thread, or SCCD
allocated after the release) is freed by the exit handler on a new thread,
whose runtime state is whole. Every free SCCD makes (`sccd_device_free.cuh`)
runs on a new thread too when the calling thread's state is gone or the handler
has started; if no thread can be started it runs where it is and says so.
Unloading the library with `dlclose` is not supported under chipStar: the exit
handler and the `thread_local` guards are functions of the library.

`sccd::device::release_cached_memory()` frees the same memory during a run; the
next call into SCCD allocates again. A pool block that an output buffer still
holds (a CCD's overlaps and times of impact, or a caller's copy) keeps its
contents and is freed when that buffer goes, on every platform. With smesh, an
smesh that has `smesh::at_context_teardown` calls it under chipStar when its
context is destroyed (`SCCD_SMESH_HAS_AT_CONTEXT_TEARDOWN` in `sccd_config.hpp`).

chipStar knows only the memory it allocated. Device arrays passed to SCCD come
from `hipMalloc` (or `hipMallocManaged`): chipStar's copies refuse any other
pointer as device memory. A table of row pointers (a `T**` argument) may live in
host memory or device memory; SCCD reads it with a `hipMemcpyDefault` copy, which
chipStar hands to the Level Zero copy without checking the pointer.

## What an optimised build compiles

A release build compiles device code at the maximum optimisation level, keeps
IEEE arithmetic exactly as the guarantee requires, and carries no assertions
inside kernels. The flags that matter are set for you:

| flag | what it does |
| --- | --- |
| `-O3` | host half of each `.cu` |
| `-Xptxas=-O3` | device back end. nvcc's own `-O` is host-only, so this is stated rather than left to a default |
| `-Xcompiler=-march=native` | host half of each `.cu` builds for this CPU, matching the C++ units |
| `-DNDEBUG` | assertions compiled out of kernels as well as host code |

Fast math is deliberately absent. `--use_fast_math` implies `-ftz=true`,
`-prec-div=false` and `-prec-sqrt=false`, and the narrow phase's guarantee rests
on a certified error bound around exact IEEE arithmetic: flushing subnormals or
approximating a division would let the search reject a box that holds a root.
Do not add it.

`SCCD_ENABLE_NATIVE_ARCH=OFF` drops `-march=native` from both languages if you
need a portable binary.

## Diagnosing a device memory fault

Kernels launch asynchronously, so by default an error is reported at whichever
call next returns a status, which is usually a stage or two after the launch that
caused it. Two options turn that into something you can act on, and they work
best together:

```sh
cmake -S . -B build-diag -DSCCD_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=90 \
      -DSCCD_CUDA_SYNC_CHECKS=ON -DSCCD_CUDA_DEVICE_ASSERTS=ON
```

`SCCD_CUDA_SYNC_CHECKS` puts a device synchronize inside every error check, so
the message names the launch that faulted. `SCCD_CUDA_DEVICE_ASSERTS` keeps the
range and two-pass count checks the kernels already carry, so an invariant that
breaks says which one it was. Between them a fault reports as *this launch broke
this invariant*.

Both stay off in a normal build, for the same reason: a synchronize per launch
roughly doubles the narrow phase's drain loop, and an assertion inside a kernel
holds registers live across a trap path in search kernels that are already close
to spilling. Build a diagnostic tree beside a release one rather than instead of
it — the optimisation level is unchanged, so the two remain comparable.

## The one rule that is easy to get wrong

**A `T**` argument is a device array of device pointers.**

Geometry is structure-of-arrays on both processors: `T** points` is three row
pointers, one per axis. On the device, both levels must live in device memory —
the rows *and* the array holding them.

This compiles and is wrong:

```cpp
T* rows[3] = {d_x, d_y, d_z};   // rows are device pointers, good
sccd::device::narrow_phase_vf<T, I>(n, ..., rows, ...);   // WRONG: rows is a host array
```

The type is right, so nothing complains; the kernel then dereferences a host
address. Upload the table too:

```cpp
T** d_points = nullptr;
cudaMalloc(&d_points, sizeof(T*) * 3);
cudaMemcpy(d_points, rows, sizeof(T*) * 3, cudaMemcpyHostToDevice);
sccd::device::narrow_phase_vf<T, I>(n, ..., d_points, ...);   // right
```

The same applies to element tables (`I** faces`, `I** edges`) and to the
six-row AABB blocks the broad phase reads and writes.

To read one row back out of such a table — the cumulative-maximum step needs
this — use `sccd::device::soa_device_row(table, row)` rather than indexing the
table from host code.

## Entry points

| Stage | Call | Header |
|---|---|---|
| Swept AABBs | `sccd::device::compute_aabbs` | `sccd_vaabb.cuh` |
| Sort axis | `sccd::device::choose_axis`, `sort_along_axis`, `enumerate` | `sccd_broadphase.cuh` |
| Candidate pairs, two lists | `sccd::device::count_overlaps`, `collect_overlaps` | `sccd_broadphase.cuh` |
| Candidate pairs, one list | `sccd::device::count_self_overlaps`, `collect_self_overlaps` | `sccd_broadphase.cuh` |
| Cell-list broad phase | `sccd::device::cell2d_*` | `sccd_cell2d_broadphase.cuh` |
| Narrow phase, triangles | `sccd::device::narrow_phase_vf`, `narrow_phase_ee` | `sccd_narrowphase.cuh` |
| Narrow phase, quads | `sccd::device::narrow_phase_vq` | `sccd_narrowphase_vq.cuh` |
| Face-face, quads | `sccd::device::narrow_phase_ff`, `narrow_phase_ff_static`, `typed_contacts` | `sccd_narrowphase_ff.cuh` |

The broad phase is count-then-fill on both processors: the count pass writes
prefix offsets, so the exact output size is known before a pair is written. Read
the total back from the last offset:

```cpp
std::ptrdiff_t total = 0;
cudaMemcpy(&total, d_offsets + n_elements, sizeof(total), cudaMemcpyDeviceToHost);
```

That is what makes the fill pass a plain parallel write with no atomics, no
compaction and no per-thread growable buffer.

## Output

The time of impact comes back in device memory, so reading it takes a copy.

`sccd::ToiOutput::Earliest` writes a single scalar — allocate one element — and
lets every query prune against the shared running minimum.
`sccd::ToiOutput::PerPair` writes one element per candidate pair and does
correspondingly more work, because there is no shared bound.

The kernels initialise the output themselves, with one exception worth
programming around: **given zero candidate pairs they return immediately and
leave the buffer untouched.** Seed it with `max_toi` so an empty candidate list
reads as "no collision" rather than as whatever was in the allocation.

The return value is a status, not a result: `0` means the call succeeded.

## Choosing a processor

The GPU is not uniformly faster, and which phase wins is not the same on every
scene. Measured over six scenes on a GH200 node ([`BENCHMARKS.md`](BENCHMARKS.md)
has the tables):

- The **broad phase** is count, prefix sum and scatter, with no sequential
  window walk. It runs at 0.56× to 1.83× of Grace — a narrow range around
  parity, faster on armadillo-rollers, puffer-ball and rod-twist and slower on
  the other three.
- The **narrow phase** is where the GPU earns its place, and it spans a far
  wider range: 0.44× to 15.80× of Grace, ahead on cloth-ball, n-body,
  puffer-ball and rod-twist, behind on the two scenes with the smallest
  candidate lists.
- **End to end** the GPU wins four of six by 1.43× to 2.05×, and loses
  armadillo-rollers at 0.75× and cloth-funnel at 0.56×.

The two scenes the host takes are the two smallest in the set by candidate
pairs, 43,661 and 109,214 per step, and the GPU takes every scene above a
million. The margin within that is not ordered by size — cloth-ball at 2.2
million pairs gives 1.43× where rod-twist at 847,250 gives 1.89× — so size
indicates the processor and does not settle it. Measure the scene you have.

One trap when comparing: `Tight` is the host's faster mode and the device's
slower one, so pinning the same `SCCD_NARROWPHASE_MODE` on both sides races the
host's best kernel against the device's worst. Compare each processor at its own
best mode unless you specifically mean otherwise.

## Precision

Root finding computes in **double** whatever the storage type. In single
precision the certified numerical error bound and the tolerances that terminate
the search are too close together for the guarantee to survive.

Storing geometry as `float` is fine and is where single precision earns its
throughput; the search widens to double internally, which is exact, and narrows
the result toward negative infinity on the way out. Rounding a time of impact
*down* is always safe; rounding to nearest could round it up, past the root the
search proved.

## Through smesh

If you are using the optional smesh integration, `CCD<T>::create(mesh,
smesh::EXECUTION_SPACE_DEVICE)` selects the device path and the buffers are
managed for you — the pointer-table rule above is handled inside. The staged
interface is the same on both processors:

```cpp
auto ccd = sccd::CCD<double>::create(mesh, smesh::EXECUTION_SPACE_DEVICE);
ccd->broad_phase_prep(points_t0, points_t1);
ccd->broad_phase_fv_step(v_overlap, f_overlap);
ccd->broad_phase_ee_step(e0_overlap, e1_overlap);
ccd->narrow_phase(max_toi, vf_tois, ee_tois, max_depth, tol);
```

`max_toi` is in/out: it bounds the search on the way in and, for the default
`ToiOutput::Earliest`, comes back holding the earliest time of impact. Take it
by reference in any wrapper you write around this.

Quads are handled on the device as well as triangles; `QUADSHELL4` meshes
dispatch to the vertex-quad kernel automatically, and `find_face_face_impacts`
and `count_face_face_intersections` run there too.

Both run the Tight predicate only, as on the host: TightInclusion's
acceptance (every domain width within its tolerance, or the function box inside
the certified error box) and its bisection.

The vertex-quad and face-face searches run on the triangle narrow phase's
scheme (`sccd_device_box_search.cuh`): a thread per candidate to start, a
query's boxes shared out through a block stack of `SCCD_BOX_SHARED_CAP` boxes
and a global queue that grows from the deficit a launch reports, and each
query's earliest acceptance in one 64-bit key (its time, rounded down by at
most 255 ulp, and the contact class) that every thread working on the query
prunes against. A heavy query is spread over the block instead of holding a
launch up in one thread; on the HEX8 fold this made the face-face search 2.6×
and the vertex-quad search 2.9× faster on GH200. Which acceptance a query ends
on can depend on scheduling, never later than the true contact; the host's
face-face search is best-first and deterministic. On the last retry round a
box that finds the queue full is accepted at its earliest time.
