// find_earliest_impact_time and find_impact_times, the two calls a user of this
// library actually makes, had no test. They were exercised only by a demo with
// no assertions in it, so nothing checked that the number coming out was right --
// or, for find_impact_times, that the buffers it hands back are populated at all.
//
// The edge-edge narrow phase was in the same position: broadphase_test covers
// vertex-face only, so the edge-edge time of impact had no direct coverage
// either. It is checked here, since these calls are how anybody reaches it.
//
// Every case has a time of impact that can be written down. Conservativeness is
// the property under test: reported at or before the true value, never after,
// and never a miss.

#include "sccd_smesh_ccd.hpp"
#include "smesh_mesh.hpp"
#include "smesh_test.hpp"
#if defined(SCCD_ENABLE_CUDA)
#include "smesh_device_buffer.hpp"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iterator>
#include <tuple>
#include <vector>

namespace {

    using T = double;

    // The mesh stores geometry as smesh::geom_t; the CCD works in scalar_t. Both
    // come from the same table so the two views cannot drift apart.
    template <typename S, std::size_t N>
    smesh::SharedBuffer<S*> points_soa(const std::array<std::array<double, N>, 3>& p) {
        auto buffer = smesh::create_host_buffer<S>(3, N);
        for (int d = 0; d < 3; ++d) {
            for (std::size_t i = 0; i < N; ++i) buffer->data()[d][i] = (S)p[d][i];
        }
        return buffer;
    }

    // Two triangles that do not share a vertex, in one mesh.
    //
    //   nodes 0,1,2 -- a triangle in the plane z = 0, corners (0,0) (2,0) (0,2)
    //   nodes 3,4,5 -- a parallel triangle above it, which descends
    //
    // The upper triangle STRADDLES the lower one's hypotenuse: its corner
    // (0.5,0.5) is inside, and (2.5,0.5) and (0.5,2.5) are outside. That matters,
    // and it is the second geometry this test used. The first put the upper
    // triangle strictly inside the lower one, which gives a vertex-face contact
    // and no edge-edge contact at all -- two coplanar triangles, one contained in
    // the other, have no crossing edges. The edge-edge assertion failed and the
    // test was what was wrong. Straddling an edge makes both phases see it.
    std::shared_ptr<smesh::Mesh> two_triangles() {
        auto elements = smesh::create_host_buffer<smesh::idx_t>(3, 2);
        elements->data()[0][0] = 0;
        elements->data()[1][0] = 1;
        elements->data()[2][0] = 2;
        elements->data()[0][1] = 3;
        elements->data()[1][1] = 4;
        elements->data()[2][1] = 5;

        const std::array<std::array<double, 6>, 3> rest = {{
            {{0.0, 2.0, 0.0,  0.5, 2.5, 0.5}},
            {{0.0, 0.0, 2.0,  0.5, 0.5, 2.5}},
            {{0.0, 0.0, 0.0,  1.0, 1.0, 1.0}},
        }};
        return std::make_shared<smesh::Mesh>(smesh::Communicator::self(),
                                             smesh::TRISHELL3,
                                             elements,
                                             points_soa<smesh::geom_t, 6>(rest));
    }

    // The same six nodes; the upper triangle translates down by `drop` over the
    // step, so it reaches z = 0 at t = 1 / drop.
    std::array<std::array<double, 6>, 3> frame(const double z_upper) {
        return {{
            {{0.0, 2.0, 0.0,  0.5, 2.5, 0.5}},
            {{0.0, 0.0, 2.0,  0.5, 0.5, 2.5}},
            {{0.0, 0.0, 0.0,  z_upper, z_upper, z_upper}},
        }};
    }

    int check_toi(const char* what, const double toi, const double expect) {
        // Late is illegal; earlier is safe but should not be wild.
        const double err = toi - expect;
        if (err > 1e-6) {
            std::printf("  FAIL %-38s toi=%.9f is LATER than the true %.6f\n", what, toi, expect);
            return 1;
        }
        if (err < -0.05) {
            std::printf("  FAIL %-38s toi=%.9f is far earlier than %.6f\n", what, toi, expect);
            return 1;
        }
        std::printf("  %-38s toi=%.9f  true=%.4f  err=%+.2e\n", what, toi, expect, err);
        return 0;
    }

    int test_find_earliest_impact_time() {
        auto mesh = two_triangles();
        auto ccd = sccd::CCD<T>::create(mesh, smesh::EXECUTION_SPACE_HOST);

        // Drop from z = 1 to z = -1: the plane is reached halfway.
        auto p0 = points_soa<T, 6>(frame(1.0));
        auto p1 = points_soa<T, 6>(frame(-1.0));

        T toi = 1;
        int err = ccd->find_earliest_impact_time(p0, p1, toi, 40, 1e-8);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        if (check_toi("find_earliest_impact_time, t=1/2", (double)toi, 0.5)) return SMESH_TEST_FAILURE;

        // Drop from z = 1 to z = -3: the plane is reached at a quarter.
        auto q0 = points_soa<T, 6>(frame(1.0));
        auto q1 = points_soa<T, 6>(frame(-3.0));
        auto ccd2 = sccd::CCD<T>::create(two_triangles(), smesh::EXECUTION_SPACE_HOST);
        T toi2 = 1;
        err = ccd2->find_earliest_impact_time(q0, q1, toi2, 40, 1e-8);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        if (check_toi("find_earliest_impact_time, t=1/4", (double)toi2, 0.25)) return SMESH_TEST_FAILURE;

        // No motion at all: nothing may be reported.
        auto s0 = points_soa<T, 6>(frame(1.0));
        auto s1 = points_soa<T, 6>(frame(1.0));
        auto ccd3 = sccd::CCD<T>::create(two_triangles(), smesh::EXECUTION_SPACE_HOST);
        T toi3 = 1;
        err = ccd3->find_earliest_impact_time(s0, s1, toi3, 40, 1e-8);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        if ((double)toi3 < 1.0) {
            std::printf("  FAIL stationary geometry reported a contact at %.9f\n", (double)toi3);
            return SMESH_TEST_FAILURE;
        }
        std::printf("  %-38s toi=%.9f (no contact, as expected)\n", "stationary geometry", (double)toi3);

        return SMESH_TEST_SUCCESS;
    }

    int test_find_impact_times() {
        auto mesh = two_triangles();
        auto ccd = sccd::CCD<T>::create(mesh, smesh::EXECUTION_SPACE_HOST);

        auto p0 = points_soa<T, 6>(frame(1.0));
        auto p1 = points_soa<T, 6>(frame(-1.0));

        smesh::SharedBuffer<smesh::idx_t> v_overlap, f_overlap, e0_overlap, e1_overlap;
        smesh::SharedBuffer<T> vf_tois, ee_tois;

        const int err = ccd->find_impact_times(
            p0, p1, v_overlap, f_overlap, vf_tois, e0_overlap, e1_overlap, ee_tois, 40, 1e-8);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);

        // Every buffer must come back, and the per-pair arrays must agree in
        // length with the pair lists they belong to. A handed-back null here
        // would be exactly the kind of thing a demo without assertions misses.
        SMESH_TEST_ASSERT(bool(v_overlap));
        SMESH_TEST_ASSERT(bool(f_overlap));
        SMESH_TEST_ASSERT(bool(vf_tois));
        SMESH_TEST_ASSERT(bool(e0_overlap));
        SMESH_TEST_ASSERT(bool(e1_overlap));
        SMESH_TEST_ASSERT(bool(ee_tois));
        SMESH_TEST_EQ(v_overlap->size(), f_overlap->size());
        SMESH_TEST_EQ(vf_tois->size(), v_overlap->size());
        SMESH_TEST_EQ(e0_overlap->size(), e1_overlap->size());
        SMESH_TEST_EQ(ee_tois->size(), e0_overlap->size());

        std::printf("  vertex-face pairs: %ld    edge-edge pairs: %ld\n",
                    (long)v_overlap->size(), (long)e0_overlap->size());

        // The geometry was chosen so both phases see the contact, and the
        // earliest time either reports must be the conservative one.
        int bad = 0;
        double earliest_vf = 1.0;
        for (ptrdiff_t i = 0; i < (ptrdiff_t)vf_tois->size(); ++i) {
            earliest_vf = std::min(earliest_vf, (double)vf_tois->data()[i]);
        }
        double earliest_ee = 1.0;
        for (ptrdiff_t i = 0; i < (ptrdiff_t)ee_tois->size(); ++i) {
            earliest_ee = std::min(earliest_ee, (double)ee_tois->data()[i]);
        }

        SMESH_TEST_ASSERT(v_overlap->size() > 0u);
        bad |= check_toi("find_impact_times, earliest vertex-face", earliest_vf, 0.5);

        // Edge-edge: this is the only direct coverage it has.
        SMESH_TEST_ASSERT(e0_overlap->size() > 0u);
        bad |= check_toi("find_impact_times, earliest edge-edge", earliest_ee, 0.5);

        return bad ? SMESH_TEST_FAILURE : SMESH_TEST_SUCCESS;
    }

    // The staged calls must agree with the one-shot call. They are the same work
    // split differently, and a user who stages the phases to interleave their own
    // logic should not get a different answer.
    int test_staged_matches_oneshot() {
        auto p0 = points_soa<T, 6>(frame(1.0));
        auto p1 = points_soa<T, 6>(frame(-1.0));

        auto one = sccd::CCD<T>::create(two_triangles(), smesh::EXECUTION_SPACE_HOST);
        T toi_oneshot = 1;
        SMESH_TEST_EQ(one->find_earliest_impact_time(p0, p1, toi_oneshot, 40, 1e-8), SCCD_SUCCESS);

        auto staged = sccd::CCD<T>::create(two_triangles(), smesh::EXECUTION_SPACE_HOST);
        smesh::SharedBuffer<smesh::idx_t> v_overlap, f_overlap, e0_overlap, e1_overlap;
        SMESH_TEST_EQ(staged->broad_phase_prep(p0, p1), SCCD_SUCCESS);
        SMESH_TEST_EQ(staged->broad_phase_fv_step(v_overlap, f_overlap), SCCD_SUCCESS);
        SMESH_TEST_EQ(staged->broad_phase_ee_step(e0_overlap, e1_overlap), SCCD_SUCCESS);

        T toi_staged = 1;
        smesh::SharedBuffer<T> vf_tois, ee_tois;
        SMESH_TEST_EQ(staged->narrow_phase_vf(toi_staged, vf_tois, 40, 1e-8, sccd::ToiOutput::Earliest), SCCD_SUCCESS);
        SMESH_TEST_EQ(staged->narrow_phase_ee(toi_staged, ee_tois, 40, 1e-8, sccd::ToiOutput::Earliest), SCCD_SUCCESS);

        std::printf("  one-shot toi=%.9f   staged vertex-face toi=%.9f\n",
                    (double)toi_oneshot, (double)toi_staged);
        SMESH_TEST_APPROXEQ((double)toi_oneshot, (double)toi_staged, 1e-9);
        return SMESH_TEST_SUCCESS;
    }

    // The broad-phase auto-tuner races the sweep against the cell list over
    // consecutive steps and keeps the winner, so a long-lived CCD object changes
    // strategy underneath the caller. That is only acceptable if the answer does
    // not change with it -- the two produce identical pair sets, which is the
    // whole premise of racing them.
    //
    // Driving one object over enough steps exercises both strategies and the
    // switch between them. Fixed geometry, so anything that moves is the tuner.
    int test_tuner_does_not_change_the_answer() {
        auto ccd = sccd::CCD<T>::create(two_triangles(), smesh::EXECUTION_SPACE_HOST);
        auto p0 = points_soa<T, 6>(frame(1.0));
        auto p1 = points_soa<T, 6>(frame(-1.0));

        std::size_t first_vf = 0, first_ee = 0;
        double first_toi = 0.0;

        for (int step = 0; step < 10; ++step) {
            smesh::SharedBuffer<smesh::idx_t> v_overlap, f_overlap, e0_overlap, e1_overlap;
            smesh::SharedBuffer<T> vf_tois, ee_tois;
            const int err = ccd->find_impact_times(
                p0, p1, v_overlap, f_overlap, vf_tois, e0_overlap, e1_overlap, ee_tois, 40, 1e-8);
            SMESH_TEST_EQ(err, SCCD_SUCCESS);

            double toi = 1.0;
            for (ptrdiff_t i = 0; i < (ptrdiff_t)vf_tois->size(); ++i) {
                toi = std::min(toi, (double)vf_tois->data()[i]);
            }
            for (ptrdiff_t i = 0; i < (ptrdiff_t)ee_tois->size(); ++i) {
                toi = std::min(toi, (double)ee_tois->data()[i]);
            }

            if (step == 0) {
                first_vf = v_overlap->size();
                first_ee = e0_overlap->size();
                first_toi = toi;
                std::printf("  step 0: vf=%ld ee=%ld toi=%.9f\n",
                            (long)first_vf, (long)first_ee, first_toi);
                continue;
            }

            if (v_overlap->size() != first_vf || e0_overlap->size() != first_ee) {
                std::printf("  FAIL step %d: pair counts moved, vf %ld->%ld ee %ld->%ld\n",
                            step, (long)first_vf, (long)v_overlap->size(),
                            (long)first_ee, (long)e0_overlap->size());
                return SMESH_TEST_FAILURE;
            }
            if (std::fabs(toi - first_toi) > 1e-12) {
                std::printf("  FAIL step %d: toi moved %.12f -> %.12f\n", step, first_toi, toi);
                return SMESH_TEST_FAILURE;
            }
        }
        std::printf("  %-38s 10 steps, pair sets and toi identical throughout\n", "tuner");
        return SMESH_TEST_SUCCESS;
    }

    // The edges of a skin, each once, (lower node, higher node): as many as Euler's formula gives for a
    // closed surface, V - E + F = 2. smesh's edge graph of a quad skin holds every edge in both
    // directions, which would have doubled the edge-edge queries; a triangle skin's is upper
    // triangular.
    int test_skin_edges_each_once() {
        auto hex = smesh::Mesh::create_hex8_cube(smesh::Communicator::self(), 3, 2, 2, 0, 0, 0, 1, 1, 1);
        auto tet = smesh::Mesh::create_tet4_cube(smesh::Communicator::self(), 3, 2, 2, 0, 0, 0, 1, 1, 1);
        for (auto& volume : {hex, tet}) {
            auto skin = smesh::skin(volume);
            auto ccd = sccd::CCD<T>::create(skin, smesh::EXECUTION_SPACE_HOST);
            ccd->initialize();
            const auto& edges = ccd->edges();
            const ptrdiff_t n_edges = edges->extent(1);
            const ptrdiff_t euler = skin->n_nodes() + skin->n_elements() - 2;
            std::printf("  %-10s skin: %ld edges, Euler %ld\n", smesh::type_to_string(skin->element_type(0)),
                        (long)n_edges, (long)euler);
            SMESH_TEST_EQ(n_edges, euler);
            for (ptrdiff_t e = 0; e < n_edges; ++e) SMESH_TEST_ASSERT(edges->data()[0][e] < edges->data()[1][e]);
        }
        return SMESH_TEST_SUCCESS;
    }

    // ---- Face-face on quad skins --------------------------------------------
    //
    // Two quads sharing no node, as a QUADSHELL4 mesh (smesh winds the corners
    // cyclically; the CCD reads them lexicographically). Each scene's contact is
    // known: the face-face query must report it, typed, and the vertex-face and
    // edge-edge queries, for the two curved scenes, must not see it at all --
    // which is why the face-face query exists.

    // Corners of one quad, lexicographic, at both ends of the step: [end][corner][xyz].
    using QuadMotion = std::array<std::array<std::array<double, 3>, 4>, 2>;

    struct QuadScene {
        std::shared_ptr<smesh::Mesh> mesh;
        smesh::SharedBuffer<T*> p0, p1;
    };

    QuadScene two_quads(const QuadMotion& a, const QuadMotion& b) {
        auto elements = smesh::create_host_buffer<smesh::idx_t>(4, 2);
        const int wound[4] = {0, 1, 3, 2};  // cyclic position k holds lexicographic corner wound[k]
        for (int k = 0; k < 4; ++k) {
            elements->data()[k][0] = wound[k];
            elements->data()[k][1] = 4 + wound[k];
        }
        auto rest = smesh::create_host_buffer<smesh::geom_t>(3, 8);
        QuadScene sc;
        sc.p0 = smesh::create_host_buffer<T>(3, 8);
        sc.p1 = smesh::create_host_buffer<T>(3, 8);
        for (int k = 0; k < 4; ++k) {
            for (int d = 0; d < 3; ++d) {
                rest->data()[d][k] = (smesh::geom_t)a[0][k][d];
                rest->data()[d][4 + k] = (smesh::geom_t)b[0][k][d];
                sc.p0->data()[d][k] = a[0][k][d];
                sc.p1->data()[d][k] = a[1][k][d];
                sc.p0->data()[d][4 + k] = b[0][k][d];
                sc.p1->data()[d][4 + k] = b[1][k][d];
            }
        }
        sc.mesh = std::make_shared<smesh::Mesh>(smesh::Communicator::self(), smesh::QUADSHELL4, elements, rest);
        return sc;
    }

    // z = uv + c over (u, v) in [-1, 1]^2 with x, y affine in (u, v).
    QuadMotion saddle(const double xu[2], const double xv[2], const double c0, const double c1) {
        QuadMotion m;
        for (int e = 0; e < 2; ++e) {
            for (int k = 0; k < 4; ++k) {
                const double u = (k & 1) ? 1 : -1, v = (k & 2) ? 1 : -1;
                m[e][k] = {xu[0] * u + xv[0] * v, xu[1] * u + xv[1] * v, u * v + (e ? c1 : c0)};
            }
        }
        return m;
    }

    // The vertex-face and edge-edge queries' earliest time.
    double vf_ee_earliest(const QuadScene& sc) {
        auto ccd = sccd::CCD<T>::create(sc.mesh, smesh::EXECUTION_SPACE_HOST);
        T toi = 1;
        ccd->find_earliest_impact_time(sc.p0, sc.p1, toi, 69, 1e-8);
        return toi;
    }

    int test_face_face_contacts() {
        const double r2 = std::sqrt(2.0), r3 = std::sqrt(3.0);
        const double ms = 1e-2;

        // Face-face: z = 2x^2 - y^2 and z = 0.5x^2 - 3y^2 + c, c from -0.05 to
        // 0.05: interiors meet at the origin at t = 0.5, nothing else comes near.
        {
            const double au[2] = {1 / (2 * r2), -0.5}, av[2] = {1 / (2 * r2), 0.5};
            const double bu[2] = {1 / r2, -1 / (2 * r3)}, bv[2] = {1 / r2, 1 / (2 * r3)};
            const QuadScene sc = two_quads(saddle(au, av, 0, 0), saddle(bu, bv, -0.05, 0.05));
            auto ccd = sccd::CCD<T>::create(sc.mesh, smesh::EXECUTION_SPACE_HOST);
            smesh::SharedBuffer<int8_t> kind;
            smesh::SharedBuffer<smesh::idx_t> first, second;
            smesh::SharedBuffer<T> tois;
            ccd->find_face_face_impacts(sc.p0, sc.p1, kind, first, second, tois, 69, 1e-8, ms);
            SMESH_TEST_EQ((long)kind->size(), 1l);
            std::printf("  face-face saddles: kind %d (%d, %d) toi %.6f; vertex-face/edge-edge toi %.3f\n",
                        kind->data()[0], first->data()[0], second->data()[0], tois->data()[0], vf_ee_earliest(sc));
            SMESH_TEST_EQ((int)kind->data()[0], (int)sccd::ff::kFaceFace);
            SMESH_TEST_EQ(first->data()[0], 0);
            SMESH_TEST_EQ(second->data()[0], 1);
            SMESH_TEST_ASSERT(tois->data()[0] <= 0.5 && tois->data()[0] > 0.39);
            SMESH_TEST_ASSERT(vf_ee_earliest(sc) == 1.0);
            SMESH_TEST_EQ((long)ccd->count_face_face_intersections(sc.p0, sccd::ff::kMaxDepth, 1e-8), 0l);
            ptrdiff_t undecided = -1;
            SMESH_TEST_EQ((long)ccd->count_face_face_intersections(sc.p1, sccd::ff::kMaxDepth, 1e-8, &undecided), 1l);
            SMESH_TEST_EQ((long)undecided, 0l);
        }

        // Edge-face: a vertical quad whose bottom edge (side 0) runs along
        // y = -x over the saddle z = xy, from height 0.5 to -0.5. Its middle
        // meets the saddle at t = 0.5; its ends, over z = -0.81, never do.
        {
            const double xu[2] = {1, 0}, xv[2] = {0, 1};
            QuadMotion a;
            for (int e = 0; e < 2; ++e) {
                for (int k = 0; k < 4; ++k) {
                    const double x = (k & 1) ? 0.9 : -0.9;
                    a[e][k] = {x, -x, (e ? -0.5 : 0.5) + ((k & 2) ? 1.0 : 0.0)};
                }
            }
            const QuadScene sc = two_quads(a, saddle(xu, xv, 0, 0));
            auto ccd = sccd::CCD<T>::create(sc.mesh, smesh::EXECUTION_SPACE_HOST);
            smesh::SharedBuffer<int8_t> kind;
            smesh::SharedBuffer<smesh::idx_t> first, second;
            smesh::SharedBuffer<T> tois;
            ccd->find_face_face_impacts(sc.p0, sc.p1, kind, first, second, tois, 69, 1e-8, 1e-3);
            const smesh::idx_t bottom = ccd->face_edges()->data()[0][0];
            std::printf("  edge-face: kind %d (%d, %d) toi %.6f, bottom edge %d; vertex-face/edge-edge toi %.3f\n",
                        kind->data()[0], first->data()[0], second->data()[0], tois->data()[0], bottom,
                        vf_ee_earliest(sc));
            SMESH_TEST_EQ((int)kind->data()[0], (int)sccd::ff::kEdgeFace);
            SMESH_TEST_EQ(first->data()[0], bottom);
            SMESH_TEST_EQ(second->data()[0], 1);
            const auto& edges = ccd->edges()->data();
            SMESH_TEST_ASSERT(edges[0][bottom] == 0 && edges[1][bottom] == 1);
            SMESH_TEST_ASSERT(tois->data()[0] <= 0.5 && tois->data()[0] > 0.498);
            SMESH_TEST_ASSERT(vf_ee_earliest(sc) == 1.0);
        }

        // Vertex-face: a flat square tilted about its diagonal falls corner
        // first onto a flat square. The face-face query sees it too, and names
        // it as the vertex-face query does: (node 0, face 1).
        {
            QuadMotion a, b;
            for (int e = 0; e < 2; ++e) {
                for (int k = 0; k < 4; ++k) {
                    const double s = (k & 1) ? 1 : 0, t = (k & 2) ? 1 : 0;
                    a[e][k] = {-0.3 + 0.6 * s, -0.3 + 0.6 * t, (e ? -0.5 : 0.5) + 0.2 * (s + t)};
                    b[e][k] = {-1 + 2 * s, -1 + 2 * t, 0.0};
                }
            }
            const QuadScene sc = two_quads(a, b);
            auto ccd = sccd::CCD<T>::create(sc.mesh, smesh::EXECUTION_SPACE_HOST);
            smesh::SharedBuffer<int8_t> kind;
            smesh::SharedBuffer<smesh::idx_t> first, second;
            smesh::SharedBuffer<T> tois;
            ccd->find_face_face_impacts(sc.p0, sc.p1, kind, first, second, tois, 69, 1e-8, 1e-3);
            std::printf("  vertex-face: kind %d (%d, %d) toi %.6f; vertex-face/edge-edge toi %.6f\n", kind->data()[0],
                        first->data()[0], second->data()[0], tois->data()[0], vf_ee_earliest(sc));
            SMESH_TEST_EQ((int)kind->data()[0], (int)sccd::ff::kVertexFace);
            SMESH_TEST_EQ(first->data()[0], 0);
            SMESH_TEST_EQ(second->data()[0], 1);
            SMESH_TEST_ASSERT(tois->data()[0] <= 0.5 && tois->data()[0] > 0.498);
        }
        return SMESH_TEST_SUCCESS;
    }

#if defined(SCCD_ENABLE_CUDA)
    // Two warped sheets of n x n quads: A falls into B while it shears, its
    // nodes jittered (most along z) so its quads twist: all four kinds of
    // contact occur, and the sheets cross at the end.
    struct SheetScene {
        std::shared_ptr<smesh::Mesh> mesh;
        smesh::SharedBuffer<T*> p0, p1;
    };

    SheetScene two_sheets(const int n) {
        const int nn = (n + 1) * (n + 1), nq = n * n;
        auto elements = smesh::create_host_buffer<smesh::idx_t>(4, 2 * nq);
        auto rest = smesh::create_host_buffer<smesh::geom_t>(3, 2 * nn);
        SheetScene sc;
        sc.p0 = smesh::create_host_buffer<T>(3, 2 * nn);
        sc.p1 = smesh::create_host_buffer<T>(3, 2 * nn);
        uint64_t state = 12345;
        auto jitter = [&]() {
            state = state * 6364136223846793005ull + 1442695040888963407ull;
            return (double)(state >> 11) / 9007199254740992.0 - 0.5;
        };
        const double pi = 3.14159265358979323846;
        for (int sheet = 0; sheet < 2; ++sheet) {
            for (int j = 0; j <= n; ++j) {
                for (int i = 0; i <= n; ++i) {
                    const int v = sheet * nn + j * (n + 1) + i;
                    const double x = (double)i / n, y = (double)j / n;
                    double a0[3], a1[3];
                    if (sheet == 0) {
                        const double w = 0.03 * std::sin(2 * pi * x) * std::cos(2 * pi * y);
                        a0[0] = x;
                        a0[1] = y;
                        a0[2] = 0.06 + w;
                        a1[0] = x + 0.08 * y;
                        a1[1] = y;
                        a1[2] = w;
                    } else {
                        const double w = 0.02 * std::cos(3 * pi * x) * std::sin(pi * y);
                        a0[0] = a1[0] = x + 0.5 / n;
                        a0[1] = a1[1] = y + 0.5 / n;
                        a0[2] = w;
                        a1[2] = w + 0.01;
                    }
                    for (int d = 0; d < 3; ++d) {
                        const double jit = (d == 2 ? 1.2 : 0.15) / n * jitter();
                        sc.p0->data()[d][v] = a0[d] + jit;
                        sc.p1->data()[d][v] = a1[d] + jit;
                        rest->data()[d][v] = (smesh::geom_t)sc.p0->data()[d][v];
                    }
                }
            }
            const int wound[4] = {0, 1, 3, 2};
            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < n; ++i) {
                    const int q = sheet * nq + j * n + i, v = sheet * nn + j * (n + 1) + i;
                    const int lex[4] = {v, v + 1, v + n + 1, v + n + 2};
                    for (int k = 0; k < 4; ++k) elements->data()[k][q] = lex[wound[k]];
                }
            }
        }
        sc.mesh = std::make_shared<smesh::Mesh>(smesh::Communicator::self(), smesh::QUADSHELL4, elements, rest);
        return sc;
    }

    using Impact = std::tuple<int, smesh::idx_t, smesh::idx_t, T>;

    std::vector<Impact> face_face_impacts(const SheetScene& sc, const smesh::ExecutionSpace es, const T ms) {
        auto ccd = sccd::CCD<T>::create(sc.mesh, es);
        const bool dev = es == smesh::EXECUTION_SPACE_DEVICE;
        smesh::SharedBuffer<int8_t> kind;
        smesh::SharedBuffer<smesh::idx_t> first, second;
        smesh::SharedBuffer<T> tois;
        ccd->find_face_face_impacts(dev ? smesh::to_device(sc.p0) : sc.p0, dev ? smesh::to_device(sc.p1) : sc.p1, kind,
                                    first, second, tois, 69, 1e-8, ms);
        if (dev) {
            kind = smesh::to_host(kind);
            first = smesh::to_host(first);
            second = smesh::to_host(second);
            tois = smesh::to_host(tois);
        }
        std::vector<Impact> out;
        for (ptrdiff_t i = 0; i < kind->size(); ++i) {
            if (kind->data()[i] >= 0)
                out.emplace_back(kind->data()[i], first->data()[i], second->data()[i], tois->data()[i]);
        }
        std::sort(out.begin(), out.end());
        return out;
    }

    // The device search shares each query's boxes between threads, so which
    // acceptance a query reports can depend on scheduling (never late either
    // way: sccd_narrowphase_cuda_test checks that against planted contacts).
    // Here the device must find the same contacts as the host, up to a few
    // named differently or reported by one side only, and the same crossings.
    int test_face_face_device_agrees_with_host() {
        const SheetScene sc = two_sheets(10);
        const T ms = 1e-3;
        const auto host = face_face_impacts(sc, smesh::EXECUTION_SPACE_HOST, ms);
        const auto device = face_face_impacts(sc, smesh::EXECUTION_SPACE_DEVICE, ms);
        int hk[4] = {0, 0, 0, 0}, dk[4] = {0, 0, 0, 0};
        for (const auto& h : host) hk[std::get<0>(h)]++;
        for (const auto& d : device) dk[std::get<0>(d)]++;
        std::printf("  sheets: host %zu impacts (VF %d, EE %d, EF %d, FF %d), device %zu (VF %d, EE %d, EF %d, FF %d)\n",
                    host.size(), hk[0], hk[1], hk[2], hk[3], device.size(), dk[0], dk[1], dk[2], dk[3]);
        SMESH_TEST_ASSERT(hk[sccd::ff::kFaceFace] > 10 && hk[sccd::ff::kVertexFace] > 10 && hk[sccd::ff::kEdgeEdge] > 10);

        // The two as multisets of (kind, first, second).
        using Key = std::tuple<int, smesh::idx_t, smesh::idx_t>;
        std::vector<Key> hkeys, dkeys, only;
        for (const auto& h : host) hkeys.emplace_back(std::get<0>(h), std::get<1>(h), std::get<2>(h));
        for (const auto& d : device) dkeys.emplace_back(std::get<0>(d), std::get<1>(d), std::get<2>(d));
        std::sort(hkeys.begin(), hkeys.end());
        std::sort(dkeys.begin(), dkeys.end());
        std::set_symmetric_difference(hkeys.begin(), hkeys.end(), dkeys.begin(), dkeys.end(), std::back_inserter(only));
        std::printf("  %zu of the impacts are reported by one side only\n", only.size());
        SMESH_TEST_ASSERT(only.size() * 10 <= host.size());

        auto host_ccd = sccd::CCD<T>::create(sc.mesh, smesh::EXECUTION_SPACE_HOST);
        auto device_ccd = sccd::CCD<T>::create(sc.mesh, smesh::EXECUTION_SPACE_DEVICE);
        ptrdiff_t hu = -1, du = -1;
        const ptrdiff_t hn = host_ccd->count_face_face_intersections(sc.p1, sccd::ff::kMaxDepth, 1e-8, &hu);
        const ptrdiff_t dn = device_ccd->count_face_face_intersections(smesh::to_device(sc.p1), sccd::ff::kMaxDepth, 1e-8, &du);
        std::printf("  intersecting at t = 1: host %td (%td undecided), device %td (%td undecided)\n", hn, hu, dn, du);
        SMESH_TEST_ASSERT(hn > 0);
        SMESH_TEST_EQ((long)dn, (long)hn);
        SMESH_TEST_EQ((long)du, (long)hu);
        return SMESH_TEST_SUCCESS;
    }
#endif

}  // namespace

int main(int argc, char** argv) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    {
        SMESH_RUN_TEST(test_find_earliest_impact_time);
        SMESH_RUN_TEST(test_find_impact_times);
        SMESH_RUN_TEST(test_staged_matches_oneshot);
        SMESH_RUN_TEST(test_tuner_does_not_change_the_answer);
        SMESH_RUN_TEST(test_skin_edges_each_once);
        SMESH_RUN_TEST(test_face_face_contacts);
#if defined(SCCD_ENABLE_CUDA)
        SMESH_RUN_TEST(test_face_face_device_agrees_with_host);
#endif
    }
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
