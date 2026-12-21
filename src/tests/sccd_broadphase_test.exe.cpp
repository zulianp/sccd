#include "sccd_broadphase_sweep.hpp"
#include "sccd_smesh_ccd.hpp"
#include "smesh_mesh.hpp"
#include "smesh_path.hpp"
#include "smesh_test.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

template <typename T, ptrdiff_t N>
static void bind_aabb(T (&storage)[6][N], T* (&ptrs)[6]) {
    for (int d = 0; d < 6; ++d) {
        ptrs[d] = storage[d];
    }
}

template <typename I, int NXE, ptrdiff_t N>
static void bind_elements(I (&storage)[NXE][N], I* (&ptrs)[NXE]) {
    for (int d = 0; d < NXE; ++d) {
        ptrs[d] = storage[d];
    }
}

template <typename T, std::size_t N>
static smesh::SharedBuffer<T*> make_points_soa(const std::array<std::array<double, N>, 3>& points) {
    auto buffer = smesh::create_host_buffer<T>(3, N);
    for (int d = 0; d < 3; ++d) {
        for (std::size_t i = 0; i < N; ++i) {
            buffer->data()[d][i] = static_cast<T>(points[d][i]);
        }
    }
    return buffer;
}

template <typename I>
static std::vector<std::pair<I, I>> sorted_pairs(const I* first, const I* second, const ptrdiff_t n) {
    std::vector<std::pair<I, I>> pairs;
    pairs.reserve(n);
    for (ptrdiff_t i = 0; i < n; ++i) {
        pairs.emplace_back(first[i], second[i]);
    }
    std::sort(pairs.begin(), pairs.end());
    return pairs;
}

template <int FaceNXE>
static int run_face_vertex_case(const std::vector<std::pair<int, int>>& expected_pairs) {
    using T = double;
    using I = int;

    constexpr ptrdiff_t n_faces = 4;
    constexpr ptrdiff_t n_vertices = 5;

    T face_storage[6][n_faces] = {
        {4.0, 0.0, 2.0, 7.0},
        {0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0},
        {5.0, 1.0, 3.0, 8.0},
        {1.0, 1.0, 1.0, 1.0},
        {1.0, 1.0, 1.0, 1.0},
    };
    T vertex_storage[6][n_vertices] = {
        {0.5, 2.5, 4.5, 7.5, 9.0},
        {0.5, 0.5, 0.5, 0.5, 0.5},
        {0.5, 0.5, 0.5, 0.5, 0.5},
        {0.5, 2.5, 4.5, 7.5, 9.0},
        {0.5, 0.5, 0.5, 0.5, 0.5},
        {0.5, 0.5, 0.5, 0.5, 0.5},
    };

    I face_element_storage[FaceNXE][64] = {};
    for (int v = 0; v < FaceNXE; ++v) {
        for (ptrdiff_t f = 0; f < n_faces; ++f) {
            face_element_storage[v][f] = 100 + static_cast<I>(FaceNXE * f + v);
        }
    }
    face_element_storage[1][0] = 2;
    face_element_storage[0][1] = 0;

    T* face_aabb[6];
    T* vertex_aabb[6];
    I* face_elements[FaceNXE];
    bind_aabb(face_storage, face_aabb);
    bind_aabb(vertex_storage, vertex_aabb);
    bind_elements(face_element_storage, face_elements);

    I face_idx[n_faces];
    I vertex_idx[n_vertices];
    constexpr ptrdiff_t scratch_size = n_faces > n_vertices ? n_faces : n_vertices;
    T scratch[scratch_size];
    const int sort_axis = sccd::choose_axis(n_vertices, vertex_aabb);
    SMESH_TEST_EQ(sort_axis, 0);

    sccd::sort_along_axis(n_faces, sort_axis, face_aabb, face_idx, scratch);
    sccd::sort_along_axis(n_vertices, sort_axis, vertex_aabb, vertex_idx, scratch);

    T cumulative_max[n_vertices];
    ptrdiff_t ccdptr[n_faces + 1];
    sccd::cummax(n_vertices, vertex_aabb[3 + sort_axis], cumulative_max);

    const bool has_overlaps = sccd::count_overlaps<FaceNXE, 1, T, I>(sort_axis,
                                                                    n_faces,
                                                                    face_aabb,
                                                                    face_idx,
                                                                    1,
                                                                    face_elements,
                                                                    n_vertices,
                                                                    vertex_aabb,
                                                                    vertex_idx,
                                                                    0,
                                                                    nullptr,
                                                                    ccdptr,
                                                                    cumulative_max);
    SMESH_TEST_ASSERT(has_overlaps);
    SMESH_TEST_EQ(ccdptr[n_faces], static_cast<ptrdiff_t>(expected_pairs.size()));

    I face_overlap[8] = {};
    I vertex_overlap[8] = {};
    sccd::collect_overlaps<FaceNXE, 1, T, I>(sort_axis,
                                             n_faces,
                                             face_aabb,
                                             face_idx,
                                             1,
                                             face_elements,
                                             n_vertices,
                                             vertex_aabb,
                                             vertex_idx,
                                             0,
                                             nullptr,
                                             ccdptr,
                                             cumulative_max,
                                             face_overlap,
                                             vertex_overlap);

    const auto actual_pairs = sorted_pairs(face_overlap, vertex_overlap, ccdptr[n_faces]);
    SMESH_TEST_ASSERT(actual_pairs == expected_pairs);
    return SMESH_TEST_SUCCESS;
}

static int test_broadphase_vertex_triangle() {
    return run_face_vertex_case<3>({{2, 1}, {3, 3}});
}

static int test_broadphase_vertex_quad() {
    if (run_face_vertex_case<4>({{2, 1}, {3, 3}}) != SMESH_TEST_SUCCESS) {
        return SMESH_TEST_FAILURE;
    }

    using T = double;
    using I = int;
    constexpr ptrdiff_t n_edges = 5;

    T edge_storage[6][n_edges] = {
        {2.5, 0.0, 2.0, 7.0, 9.0},
        {0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0},
        {4.5, 2.4, 3.0, 8.0, 10.0},
        {1.0, 1.0, 1.0, 1.0, 1.0},
        {1.0, 1.0, 1.0, 1.0, 1.0},
    };
    I edge_element_storage[2][64] = {
        {40, 10, 20, 30, 50},
        {41, 11, 21, 31, 51},
    };
    edge_element_storage[0][2] = 41;

    T* edge_aabb[6];
    I* edge_elements[2];
    bind_aabb(edge_storage, edge_aabb);
    bind_elements(edge_element_storage, edge_elements);

    I edge_idx[n_edges];
    T scratch[n_edges];
    const int axes_expected[3] = {0, 1, 2};
    int axes[3];
    sccd::largest_variance_axes_sort(n_edges, edge_aabb, axes);
    SMESH_ASSERT_ARRAY_EQ(3, axes_expected, axes);

    sccd::sort_along_axis(n_edges, 0, edge_aabb, edge_idx, scratch);

    ptrdiff_t ccdptr[n_edges + 1];
    const bool has_overlaps =
        sccd::count_self_overlaps<2>(0, n_edges, edge_aabb, edge_idx, 1, edge_elements, ccdptr);
    SMESH_TEST_ASSERT(has_overlaps);
    SMESH_TEST_EQ(ccdptr[n_edges], static_cast<ptrdiff_t>(1));

    I edge0_overlap[2] = {};
    I edge1_overlap[2] = {};
    sccd::collect_self_overlaps<2>(
        0, n_edges, edge_aabb, edge_idx, 1, edge_elements, ccdptr, edge0_overlap, edge1_overlap);

    SMESH_TEST_EQ(edge0_overlap[0], 1);
    SMESH_TEST_EQ(edge1_overlap[0], 2);
    return SMESH_TEST_SUCCESS;
}

// The narrow phase is conservative in every mode: it never reports a time of impact
// after the true one. When a search reaches max_depth it accepts the box it holds and
// reports that box's t lower bound. Tight (the default since 4059942) gets there at
// depth 40 on these queries and reports 0.5 - 2^-14 for the triangle; Relaxed accepts
// earlier and reports 0.5 to within 1e-6. So the check is the conservative bound plus
// one box of slack: a report after 0.5, or more than 2^-13 before it, is a regression.
static bool toi_conservative_near(const double toi, const double exact) {
    return toi <= exact && toi >= exact - std::ldexp(1.0, -13);
}

static int test_smesh_ccd_triangle_surface_types() {
    constexpr std::size_t n_points = 4;
    const std::array<std::array<double, n_points>, 3> points_t0 = {{
        {{0.0, -1.0, 1.0, 0.0}},
        {{0.0, -1.0, -1.0, 1.0}},
        {{1.0, 0.0, 0.0, 0.0}},
    }};
    const std::array<std::array<double, n_points>, 3> points_t1 = {{
        {{0.0, -1.0, 1.0, 0.0}},
        {{0.0, -1.0, -1.0, 1.0}},
        {{-1.0, 0.0, 0.0, 0.0}},
    }};

    for (const smesh::ElemType element_type : {smesh::TRI3, smesh::TRISHELL3}) {
        auto elements = smesh::create_host_buffer<smesh::idx_t>(3, 1);
        elements->data()[0][0] = 1;
        elements->data()[1][0] = 2;
        elements->data()[2][0] = 3;

        auto mesh = std::make_shared<smesh::Mesh>(smesh::Communicator::self(),
                                                  element_type,
                                                  elements,
                                                  make_points_soa<smesh::geom_t, n_points>(points_t0));
        auto ccd = sccd::CCD<double>::create(mesh, smesh::EXECUTION_SPACE_HOST);
        auto p0 = make_points_soa<double, n_points>(points_t0);
        auto p1 = make_points_soa<double, n_points>(points_t1);

        smesh::SharedBuffer<smesh::idx_t> v_overlap;
        smesh::SharedBuffer<smesh::idx_t> f_overlap;
        int err = ccd->broad_phase_fv(p0, p1, v_overlap, f_overlap);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        SMESH_TEST_EQ(v_overlap->size(), std::size_t(1));
        SMESH_TEST_EQ(v_overlap->data()[0], smesh::idx_t(0));
        SMESH_TEST_EQ(f_overlap->data()[0], smesh::idx_t(0));

        double max_toi = 1.0;
        smesh::SharedBuffer<double> vf_tois;
        err = ccd->narrow_phase_vf(max_toi, vf_tois, 40, 1e-8, sccd::ToiOutput::Earliest);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        SMESH_TEST_ASSERT(toi_conservative_near(max_toi, 0.5));
        SMESH_TEST_ASSERT(toi_conservative_near(vf_tois->data()[0], 0.5));
    }
    return SMESH_TEST_SUCCESS;
}

// A vertex falls through the quad z = 0 over [-1, 1]^2, its corners wound around it as smesh stores a
// quad. Through the centre, and through (0.8, -0.6): a point of the quad that the bilinear patch
// through the corners taken in the stored order, a saddle across the diagonal, does not reach.
static int test_smesh_ccd_quad_surface_types() {
    constexpr std::size_t n_points = 5;
    for (const double vx : {0.0, 0.8})
    for (const smesh::ElemType element_type : {smesh::QUAD4, smesh::QUADSHELL4}) {
        const double vy = vx == 0 ? 0.0 : -0.6;
        const std::array<std::array<double, n_points>, 3> points_t0 = {{
            {{vx, -1.0, 1.0, -1.0, 1.0}},
            {{vy, -1.0, -1.0, 1.0, 1.0}},
            {{1.0, 0.0, 0.0, 0.0, 0.0}},
        }};
        const std::array<std::array<double, n_points>, 3> points_t1 = {{
            {{vx, -1.0, 1.0, -1.0, 1.0}},
            {{vy, -1.0, -1.0, 1.0, 1.0}},
            {{-1.0, 0.0, 0.0, 0.0, 0.0}},
        }};

        auto elements = smesh::create_host_buffer<smesh::idx_t>(4, 1);
        elements->data()[0][0] = 1;
        elements->data()[1][0] = 2;
        elements->data()[2][0] = 4;
        elements->data()[3][0] = 3;

        auto mesh = std::make_shared<smesh::Mesh>(smesh::Communicator::self(),
                                                  element_type,
                                                  elements,
                                                  make_points_soa<smesh::geom_t, n_points>(points_t0));
        auto ccd = sccd::CCD<double>::create(mesh, smesh::EXECUTION_SPACE_HOST);
        auto p0 = make_points_soa<double, n_points>(points_t0);
        auto p1 = make_points_soa<double, n_points>(points_t1);

        smesh::SharedBuffer<smesh::idx_t> v_overlap;
        smesh::SharedBuffer<smesh::idx_t> f_overlap;
        int err = ccd->broad_phase_fv(p0, p1, v_overlap, f_overlap);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        SMESH_TEST_EQ(v_overlap->size(), std::size_t(1));
        SMESH_TEST_EQ(v_overlap->data()[0], smesh::idx_t(0));
        SMESH_TEST_EQ(f_overlap->data()[0], smesh::idx_t(0));

        double max_toi = 1.0;
        smesh::SharedBuffer<double> vf_tois;
        err = ccd->narrow_phase_vf(max_toi, vf_tois, 40, 1e-8, sccd::ToiOutput::Earliest);
        SMESH_TEST_EQ(err, SCCD_SUCCESS);
        SMESH_TEST_ASSERT(toi_conservative_near(max_toi, 0.5));
        SMESH_TEST_ASSERT(toi_conservative_near(vf_tois->data()[0], 0.5));
    }
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char** argv) {
    SMESH_UNIT_TEST_INIT(argc, argv);

    {
        SMESH_RUN_TEST(test_broadphase_vertex_triangle);
        SMESH_RUN_TEST(test_broadphase_vertex_quad);
        SMESH_RUN_TEST(test_smesh_ccd_triangle_surface_types);
        SMESH_RUN_TEST(test_smesh_ccd_quad_surface_types);
    }

    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
