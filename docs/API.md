# API

SCCD is a library of kernels over plain arrays. It has no container type, no mesh
type and no required dependency — you hand it structure-of-arrays geometry and it
hands back times of impact. Everything below is that, in increasing order of how
much is done for you.

Every entry point reports a time of impact that is **conservative**: at or before
the true one, never after. A returned "no collision" means none exists.

## The kernels

The narrow phase is the library. One call, three arrays of geometry per time
step, and one time of impact per candidate pair.

```cpp
template <typename T, typename I>
int sccd::narrow_phase_vf(size_t n_pairs,
                          const I* vertex_of_pair, const I* face_of_pair,
                          T** v0, T** v1,          // start / end geometry, SoA
                          size_t face_stride, I** faces,
                          T max_toi, T* toi,       // out
                          int max_depth, T tol,
                          ToiOutput toi_output = ToiOutput::Earliest);
```

`T** v0` is three row pointers — x, y and z — not a matrix type. `I** faces` is
one row per vertex slot of the element, indexed by face. That is the whole data
contract, and `std::vector` satisfies it:

```cpp
std::vector<double> x0 = {0.0, 1.0, 0.0, 0.25};
std::vector<double> y0 = {0.0, 0.0, 1.0, 0.25};
std::vector<double> z0 = {0.0, 0.0, 0.0, 1.00};
double* v0[3] = {x0.data(), y0.data(), z0.data()};
```

`toi_output` selects what comes back. `ToiOutput::Earliest` writes a single
earliest time to `toi[0]` and lets every query prune against the running minimum,
so `toi` needs one element. `ToiOutput::PerPair` writes one time of impact per
pair, so `toi` needs `n_pairs` of them, and nothing prunes across queries — it
costs 1.6–4.4× the earliest form on the host and more on the device. Reach for
`Earliest` unless you need to know which pair collided.

`max_toi` bounds the search: no contact at or after it is reported. Pass `1.0`
for a whole step.

| call | header | query |
|---|---|---|
| `sccd::narrow_phase_vf` | `sccd_narrowphase.hpp` | vertex against triangle |
| `sccd::narrow_phase_ee` | `sccd_narrowphase.hpp` | edge against edge |
| `sccd::narrow_phase_vq` | `sccd_narrowphase_quad.hpp` | vertex against quad |
| `sccd::device::narrow_phase_*` | `sccd_narrowphase.cuh`, `sccd_narrowphase_vq.cuh` | the same, on the GPU |

Device entry points take **device** arrays of device pointers, not host arrays.
[`CUDA.md`](CUDA.md) covers the device path in full: build flags, the pointer
rule above and how it goes wrong, output ownership, and when the GPU is the
right processor for a scene.

Which kernel runs is chosen by `SCCD_NARROWPHASE_MODE`: `0` for
`NarrowPhaseMode::Relaxed`, `2` for `NarrowPhaseMode::Tight`. Those are the two modes
there are, and `Tight` is the default. To get the external TightInclusion answer instead, set `SCCD_USE_TI=1`
in a build with `SCCD_ENABLE_TIGHT_INCLUSION=ON`, or call the
`sccd_find_root_tight_inclusion_*` C entry points. See
[`ENVIRONMENT.md`](ENVIRONMENT.md) for the modes and
[`BENCHMARKS.md`](BENCHMARKS.md) for what each costs and how tight it is.

### A complete working example

[`demo/sccd_minimal.exe.cpp`](../demo/sccd_minimal.exe.cpp) is both stages end to
end, with `std::vector` and no other dependency. It builds in the default
configuration and runs as part of `ctest`:

```sh
cmake -S . -B build && cmake --build build -j --target sccd_minimal
./build/sccd_minimal
```

```
broad phase: 1 vertex-face and 3 edge-edge candidate pairs
narrow phase: vertex-face 0.499999999, edge-edge 0.749999993

earliest time of impact  0.499999999
exact answer             0.500000000
early by                 6.859e-10  (the safe direction, as guaranteed)
```

Two disconnected triangles, one descending through the other. The scene is built
so the exact answer is known: all coordinates are exactly representable, the
leading vertex of the moving triangle crosses the plane of the stationary one at
exactly `t = 1/2`, and it does so strictly inside that triangle, so the true time
of impact is the floating-point number `0.5` and not a rounding of it. The demo
runs swept AABBs, `choose_axis`, `sort_along_axis`, the count pass and the fill
pass, then feeds the resulting pairs to `narrow_phase_vf` and `narrow_phase_ee`,
and exits non-zero if the broad phase drops the colliding pair or the reported
time lands after `0.5`. It reports 7e-10 early — the safe direction, and the whole
point of the guarantee.

## The broad phase

To go from a mesh to candidate pairs, compute swept AABBs and run one of the two
broad phases. Both produce identical pair sets; `sccd_broadphase_strategy.hpp`
runs `cell2dmin` on both processors, and `SCCD_BROADPHASE` names another:
`sweep`, `cell2d`, `cell2dmin`, `cell2dminsort` or `cell2dseg`.
The demo above uses the sweep, in full.

Both are count-then-fill: `count_overlaps` writes prefix offsets, so the exact
output size is known before a pair is written and the fill pass needs neither a
reallocation nor a per-thread growable buffer. Pairs sharing a vertex are masked
out by the sweep itself, which is why the connectivity arrays go to both passes.
`count_self_overlaps` / `collect_self_overlaps` are the one-list form, used for
edge against edge.

| | header |
|---|---|
| swept AABBs | `sccd_aabb.hpp` (`sccd::compute_aabbs`) |
| sweep and prune | `sccd_broadphase_sweep.hpp` |
| 2D cell list | `sccd_broadphase_cell2d.hpp` |
| run-time choice | `sccd_broadphase_strategy.hpp` |

## The C ABI

For callers that are not C++. Include `sccd.h` and link `sccd`;
`python/sccd.py` is a `ctypes` binding on the same symbols.

```c
#include "sccd.h"

double t = 1.1, u = 0.0, v = 0.0;   /* t is the search bound on the way in */
const int hit = sccd_find_root_vf_d(69, 1e-8, sv, s1, s2, s3, ev, e1, e2, e3,
                                    &t, &u, &v);
```

It is a thin layer. Each entry point takes one query, runs the branch-and-bound
search on it, and writes back a time of impact and the parameter coordinates of
the contact. There is no broad phase here and no batching.

Two parts of the contract are easy to miss, and both are in the header:

- **The return value is a hit, not a status.** Non-zero means a collision was
  found. The C++ entry points return an `int` that is a status, zero on success.
- **`*t` is read as well as written.** On entry it is the upper bound of the
  search: a box whose `t` lower bound is at or past it is discarded unopened.
  Pass something greater than the latest time you care about — `1.1` for a whole
  step. Passing `0`, or uninitialised memory, searches nothing and returns `0`.
  `*u` and `*v` are read too; initialise them to `0`.

### Entry points

All of them share a shape:

```c
int sccd_find_root_<kind>(int max_iter, <T> tol,
                          const <T> a0[3], const <T> a1[3], const <T> a2[3], const <T> a3[3],
                          const <T> b0[3], const <T> b1[3], const <T> b2[3], const <T> b3[3],
                          <T>* t, <T>* u, <T>* v);
```

The first four points are the configuration at the start of the step and the
next four the configuration at the end. The return value is non-zero when a
collision was found.

| Function | Query | Scalar |
|---|---|---|
| `sccd_find_root_vf_f` | vertex–face | `float` |
| `sccd_find_root_vf_d` | vertex–face | `double` |
| `sccd_find_root_ee_d` | edge–edge | `double` |
| `sccd_find_root_bisection_vf_f` | vertex–face, bisecting splitter | `float` |
| `sccd_find_root_bisection_vf_d` | vertex–face, bisecting splitter | `double` |
| `sccd_find_root_tight_inclusion_vf_d` | vertex–face, TightInclusion | `double` |
| `sccd_find_root_tight_inclusion_ee_d` | edge–edge, TightInclusion | `double` |

The last two exist only when the build has `SCCD_ENABLE_TIGHT_INCLUSION`. They
are for validation, not for use.

For vertex–face the points are the vertex and the face's three corners, and
`(u, v)` are barycentric on the face. For edge–edge they are the two endpoints of
each edge, and `u` and `v` parameterise the first and second edge.

### What the result means

`*t` is a time of impact in `[0, 1]`, and it is **conservative**: it is at or
before the true one, never after. Reporting early costs a shorter step; reporting
late lets a simulation pass through the contact, which is why the whole search is
built to round the other way. A returned "no collision" means no collision
exists — misses are not a tolerance this library trades against speed.

`max_iter` caps the subdivision depth and `tol` sets the codomain tolerance.
Tightening either sharpens `*t` and costs time; neither can make the answer
unsafe, because the rejection test pads by a certified numerical error bound that
these do not touch.


## With smesh

`CCD<T>` wires the phases together over an smesh mesh, so you hand it point
buffers rather than assembling the SoA arrays yourself. It is **optional** —
build with `SCCD_ENABLE_SMESH=ON`.

```cpp
#include "sccd_smesh_ccd.hpp"

sccd::CCD<double> ccd(mesh);

double toi = 1.0;
ccd.find_earliest_impact_time(points_t0, points_t1, toi);       // one value per step
ccd.find_impact_times(points_t0, points_t1, vf_tois, ee_tois);  // one per candidate
```

| call | writes | cost |
|---|---|---|
| `find_earliest_impact_time` | one time of impact for the whole step | every query prunes against the running minimum |
| `find_impact_times` | one per candidate pair | no shared bound; 1.6–4.4× the above on the host, more on the device |

The phases are callable separately, to interleave your own logic:

```cpp
ccd.broad_phase_prep(points_t0, points_t1);
ccd.broad_phase_fv_step(v_overlap, f_overlap);   // or broad_phase_ee_step
ccd.narrow_phase_fv(toi, vf_tois, max_depth, tol, sccd::ToiOutput::Earliest);
```

`narrow_phase_fv` and `narrow_phase_ee` take `max_toi` by reference: it bounds
the search on the way in and, for `ToiOutput::Earliest`, comes back holding the
earliest time of impact.

### Face-face queries on quad meshes

On a `QUADSHELL4` mesh (`has_face_face()`), two more calls find the contacts
vertex-face and edge-edge miss on curved faces:

```cpp
smesh::SharedBuffer<int8_t> kind;                  // ff::ContactKind, -1 for none
smesh::SharedBuffer<smesh::idx_t> first, second;   // the features that meet
smesh::SharedBuffer<double> tois;                  // 1 for none
ccd->find_face_face_impacts(points_t0, points_t1, kind, first, second, tois,
                            max_depth, tol, ms);

ptrdiff_t undecided = 0;
ptrdiff_t crossing = ccd->count_face_face_intersections(points, max_depth, tol, &undecided);
```

| `kind` | `first` | `second` |
|---|---|---|
| `kVertexFace` (0) | node | face |
| `kEdgeEdge` (1) | lower edge | higher edge |
| `kEdgeFace` (2) | edge | face |
| `kFaceFace` (3) | lower face | higher face |

There is one entry per candidate pair of faces sharing no node. Edges are
numbered as `edges()` numbers them, and `face_edges()` gives each face's four.
Several candidates can report one event, for instance a vertex seen from the
faces around it, with the same kind and ids.

The time is never later than the first contact. It is the earliest found at
which the faces are within `ms` of each other, with the point found also
having closed half its own distance at the start of the step, or meet to
within `tol`. A solver keeping contacts at an offset passes a fraction of it
as `ms`: proving faces apart down to a gap g costs about
(curvature × size²) / g boxes, so `ms = 0` (exact roots to `tol`) is affordable
only away from tangential approach. `count_face_face_intersections` reports in
`undecided` the pairs its budget could not settle (faces touching tangentially
within a tiny gap).

Both calls run on the host and on the device. The face-face candidates come
from their own broad phase over the faces' swept boxes.

One caveat worth knowing: **smesh stores coordinates as `float`**
(`typedef float geom_t`). The root finders still compute in double, but the
geometry they are handed has been rounded on the way into the mesh. If you are
comparing against an exact reference, compare against roots computed for the
coordinates the mesh actually holds.

## Python

`python/sccd.py` is a `ctypes` binding over the C ABI above. It needs nothing but
the standard library, and importing it does not load the shared library, so an
import never fails for want of a build.

```python
import sccd

hit = sccd.find_root_vf(max_iter=69, tol=1e-8,
                        sv=(0.25, 0.25,  1.0),                  # vertex, start
                        s1=(0, 0, 0), s2=(1, 0, 0), s3=(0, 1, 0),
                        ev=(0.25, 0.25, -1.0),                  # vertex, end
                        e1=(0, 0, 0), e2=(1, 0, 0), e3=(0, 1, 0))
if hit:
    print(hit.t, hit.u, hit.v)      # 0.499999999 0.25 0.25
```

The result is a `Root(hit, t, u, v)` named tuple that is falsey on a miss.
`dtype="float"` selects the `_f` export where one exists. `available()` reports
which of the seven C exports the loaded library actually has, which is how to
tell whether the build has TightInclusion rather than catching an error from the
call.

Set `SCCD_LIB_PATH` to the build directory or to the library file; failing that,
the module looks beside itself and then asks the system loader.
[`python/README.md`](../python/README.md) covers the binding and the analysis
tools that sit beside it.

## Building against it

```sh
cmake -S . -B build && cmake --build build -j
cmake --install build --prefix /where/you/want
```

The library installs as `libsccd` with its headers under `include/`:

| you are writing | include | also link |
|---|---|---|
| C++ | `sccd_narrowphase.hpp`, `sccd_broadphase_sweep.hpp`, … | `sccd` |
| C | `sccd.h` | `sccd` |
| CUDA | `sccd_narrowphase.cuh`, `sccd_narrowphase_vq.cuh`, `sccd_broadphase.cuh`, `sccd_vaabb.cuh`, `sccd_cell2d_broadphase.cuh` | `sccd`, built with `SCCD_ENABLE_CUDA=ON` |

The include directory has one subdirectory per component (`api`, `core`,
`narrowphase`, `broadphase`, `cuda`), and all of them are on the interface
include path of the exported `SCCD::sccd` target, so `find_package(SCCD)` and a
`target_link_libraries(... SCCD::sccd)` is enough — the includes above are flat.

`python/sccd.py` binds the same C symbols through `ctypes`;
`python/sccd_binding_test.py`, registered as the `sccd_binding_test` ctest,
checks that the binding and the library still agree.
