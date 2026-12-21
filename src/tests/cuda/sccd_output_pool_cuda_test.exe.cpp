// The device step's pooled outputs (SCCD_DEVICE_OUTPUT_POOL, sccd_smesh_ccd.hpp) have a free point:
// sccd::device::release_cached_memory() drops the pool's blocks. A block no buffer holds is freed
// there; one a caller's buffer still holds keeps its contents and is freed when that buffer goes.
// The pool then serves the next step as before. A block is freed when its DeviceBlock is destroyed,
// which a weak_ptr to it observes. The same on every platform.
// The program ends without a release: the exit-time release frees what is left, including the block
// of a buffer kept in a global past main, whose destructor then frees nothing.

#include "smesh_buffer.hpp"
#include "smesh_context.hpp"
#include "smesh_device_buffer.hpp"
#include "smesh_mesh.hpp"
#include "smesh_test.hpp"

#include "sccd_base.hpp"
#include "sccd_config.hpp"
#include "sccd_smesh_ccd.hpp"
#include "sccd_broadphase.cuh"

#include <algorithm>
#include <cstdio>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

using scalar_t = smesh::geom_t;
using pair_t = std::pair<smesh::idx_t, smesh::idx_t>;

namespace {
#if defined(SCCD_ENABLE_CUDA) && SCCD_DEVICE_OUTPUT_POOL

    constexpr int kSide = 8;  // nodes per side of each sheet

    // Two triangulated unit sheets: one at rest at z = 0, the other, shifted in x and y off the
    // first one's nodes, falling through it from z = 0.5 to z = -0.5. Its vertices cross the rest
    // sheet's faces and its edges the rest sheet's edges, so every output slot is drawn.
    // The same sheets as quads draw the face-face query's slots.
    struct Sheets {
        std::shared_ptr<smesh::Mesh> mesh;
        std::shared_ptr<smesh::Mesh> quads;
        smesh::SharedBuffer<scalar_t*> p0;
        smesh::SharedBuffer<scalar_t*> p1;
    };

    Sheets make_sheets() {
        const ptrdiff_t n_nodes = 2 * kSide * kSide;
        const ptrdiff_t n_tris = 2 * 2 * (kSide - 1) * (kSide - 1);
        const scalar_t h = scalar_t(1) / (kSide - 1);

        auto x0 = smesh::create_host_buffer<scalar_t>(3, n_nodes);
        auto x1 = smesh::create_host_buffer<scalar_t>(3, n_nodes);
        for (int sheet = 0; sheet < 2; ++sheet) {
            for (int j = 0; j < kSide; ++j) {
                for (int i = 0; i < kSide; ++i) {
                    const ptrdiff_t n = sheet * kSide * kSide + j * kSide + i;
                    const scalar_t x = i * h + (sheet ? scalar_t(0.37) * h : scalar_t(0));
                    const scalar_t y = j * h + (sheet ? scalar_t(0.21) * h : scalar_t(0));
                    x0->data()[0][n] = x1->data()[0][n] = x;
                    x0->data()[1][n] = x1->data()[1][n] = y;
                    x0->data()[2][n] = sheet ? scalar_t(0.5) : scalar_t(0);
                    x1->data()[2][n] = sheet ? scalar_t(-0.5) : scalar_t(0);
                }
            }
        }

        auto elements = smesh::create_host_buffer<smesh::idx_t>(3, n_tris);
        ptrdiff_t t = 0;
        for (int sheet = 0; sheet < 2; ++sheet) {
            const smesh::idx_t base = sheet * kSide * kSide;
            for (int j = 0; j + 1 < kSide; ++j) {
                for (int i = 0; i + 1 < kSide; ++i) {
                    const smesh::idx_t a = base + j * kSide + i, b = a + 1, c = a + kSide, d = c + 1;
                    const smesh::idx_t tris[2][3] = {{a, b, d}, {a, d, c}};
                    for (const auto& tri : tris) {
                        for (int v = 0; v < 3; ++v) elements->data()[v][t] = tri[v];
                        ++t;
                    }
                }
            }
        }

        auto quads = smesh::create_host_buffer<smesh::idx_t>(4, n_tris / 2);
        ptrdiff_t q = 0;
        for (int sheet = 0; sheet < 2; ++sheet) {
            const smesh::idx_t base = sheet * kSide * kSide;
            for (int j = 0; j + 1 < kSide; ++j) {
                for (int i = 0; i + 1 < kSide; ++i) {
                    const smesh::idx_t a = base + j * kSide + i, b = a + 1, c = a + kSide, d = c + 1;
                    const smesh::idx_t quad[4] = {a, b, d, c};
                    for (int v = 0; v < 4; ++v) quads->data()[v][q] = quad[v];
                    ++q;
                }
            }
        }

        Sheets s;
        s.mesh = std::make_shared<smesh::Mesh>(smesh::Communicator::self(), smesh::TRI3, elements, x0);
        s.quads = std::make_shared<smesh::Mesh>(smesh::Communicator::self(), smesh::QUADSHELL4, quads, x0);
        s.p0 = smesh::to_device(x0);
        s.p1 = smesh::to_device(x1);
        return s;
    }

    struct Step {
        int err{SCCD_SUCCESS};
        smesh::SharedBuffer<smesh::idx_t> v_overlap, f_overlap, e0_overlap, e1_overlap;
        smesh::SharedBuffer<scalar_t> vf_toi, ee_toi;
        smesh::SharedBuffer<int8_t> ff_kind;
        smesh::SharedBuffer<smesh::idx_t> ff_first, ff_second;
        smesh::SharedBuffer<scalar_t> ff_toi;
    };

    Step run_step(const Sheets& s) {
        Step out;
        auto ccd = sccd::CCD<scalar_t>::create(s.mesh, smesh::EXECUTION_SPACE_DEVICE);
        out.err = ccd->find_impact_times(s.p0,
                                         s.p1,
                                         out.v_overlap,
                                         out.f_overlap,
                                         out.vf_toi,
                                         out.e0_overlap,
                                         out.e1_overlap,
                                         out.ee_toi,
                                         69,
                                         scalar_t(3e-8));
        if (out.err != SCCD_SUCCESS) return out;
        auto ff = sccd::CCD<scalar_t>::create(s.quads, smesh::EXECUTION_SPACE_DEVICE);
        out.err = ff->find_face_face_impacts(
                s.p0, s.p1, out.ff_kind, out.ff_first, out.ff_second, out.ff_toi, 69, scalar_t(3e-8), scalar_t(1e-3));
        return out;  // the CCDs, and their hold on the outputs, go here
    }

    std::vector<pair_t> sorted_pairs(const smesh::SharedBuffer<smesh::idx_t>& first,
                                     const smesh::SharedBuffer<smesh::idx_t>& second) {
        std::vector<pair_t> out;
        if (!first || first->size() == 0) return out;
        auto h_first = smesh::to_host(first);
        auto h_second = smesh::to_host(second);
        out.resize(h_first->size());
        for (size_t i = 0; i < out.size(); ++i) out[i] = {h_first->data()[i], h_second->data()[i]};
        std::sort(out.begin(), out.end());
        return out;
    }

    std::vector<smesh::idx_t> host_values(const smesh::SharedBuffer<smesh::idx_t>& b) {
        auto h = smesh::to_host(b);
        return std::vector<smesh::idx_t>(h->data(), h->data() + h->size());
    }

    // Constructed before the first allocation, destroyed after the exit-time release, which has
    // freed its block's memory.
    smesh::SharedBuffer<smesh::idx_t> held_past_main;

    using sccd::detail::DeviceBlock;
    using sccd::detail::kNumDeviceOutputSlots;
    using sccd::detail::kVOverlap;

    // Whether a block still has its memory.
    bool has_memory(const std::weak_ptr<DeviceBlock>& block) {
        auto b = block.lock();
        return b && b->ptr != nullptr;
    }

    // The pool's blocks now, as weak references; returns how many slots hold one.
    int snapshot(std::weak_ptr<DeviceBlock> (&blocks)[kNumDeviceOutputSlots]) {
        auto& pool = sccd::detail::device_output_pool();
        std::lock_guard<std::mutex> lock(pool.mutex);
        int held = 0;
        for (int s = 0; s < kNumDeviceOutputSlots; ++s) {
            blocks[s] = pool.slots[s];
            held += pool.slots[s] != nullptr;
        }
        return held;
    }

    int test_release_frees_the_pool() {
        const Sheets sheets = make_sheets();

        std::weak_ptr<DeviceBlock> blocks[kNumDeviceOutputSlots];
        smesh::SharedBuffer<smesh::idx_t> kept;  // a caller's buffer, held across the release
        std::vector<smesh::idx_t> kept_before;
        std::vector<pair_t> vf_first, ee_first;
        {
            Step step = run_step(sheets);
            SMESH_TEST_EQ(step.err, SCCD_SUCCESS);
            vf_first = sorted_pairs(step.v_overlap, step.f_overlap);
            ee_first = sorted_pairs(step.e0_overlap, step.e1_overlap);
            std::printf("first step: vertex-face pairs %zu, edge-edge pairs %zu\n", vf_first.size(), ee_first.size());
            SMESH_TEST_ASSERT(!vf_first.empty());
            SMESH_TEST_ASSERT(!ee_first.empty());

            const int held = snapshot(blocks);
            std::printf("output pool: %d of %d slots hold a block after the step\n", held, (int)kNumDeviceOutputSlots);
            SMESH_TEST_EQ(held, (int)kNumDeviceOutputSlots);

            kept = step.v_overlap;
            kept_before = host_values(kept);
        }  // the step's other buffers go here; the pool and `kept` still hold their blocks

        for (int s = 0; s < kNumDeviceOutputSlots; ++s) SMESH_TEST_ASSERT(!blocks[s].expired());

        sccd::device::release_cached_memory();

        int freed = 0;
        for (int s = 0; s < kNumDeviceOutputSlots; ++s) {
            if (s == kVOverlap) continue;
            freed += blocks[s].expired();
        }
        std::printf("release_cached_memory: %d of %d blocks no buffer held were freed\n",
                    freed,
                    (int)kNumDeviceOutputSlots - 1);
        SMESH_TEST_EQ(freed, (int)kNumDeviceOutputSlots - 1);

        std::weak_ptr<DeviceBlock> after[kNumDeviceOutputSlots];
        SMESH_TEST_EQ(snapshot(after), 0);

        // The block a caller still holds outlives the release with its memory.
        SMESH_TEST_ASSERT(!blocks[kVOverlap].expired());
        SMESH_TEST_ASSERT(has_memory(blocks[kVOverlap]));

        // The pool serves the next step as before, on new blocks, and releases again. The next
        // step's allocations do not reuse the kept block's memory, so it keeps its contents through
        // them, and goes with `kept`.
        {
            Step step = run_step(sheets);
            SMESH_TEST_EQ(step.err, SCCD_SUCCESS);
            SMESH_TEST_ASSERT(sorted_pairs(step.v_overlap, step.f_overlap) == vf_first);
            SMESH_TEST_ASSERT(sorted_pairs(step.e0_overlap, step.e1_overlap) == ee_first);
            SMESH_TEST_EQ(snapshot(after), (int)kNumDeviceOutputSlots);
            for (int s = 0; s < kNumDeviceOutputSlots; ++s) SMESH_TEST_ASSERT(after[s].lock()->ptr != kept->data());
        }
        SMESH_TEST_ASSERT(host_values(kept) == kept_before);
        std::printf("release_cached_memory: the block a buffer still holds kept its contents through the next step\n");
        kept.reset();
        SMESH_TEST_ASSERT(blocks[kVOverlap].expired());
        sccd::device::release_cached_memory();
        for (int s = 0; s < kNumDeviceOutputSlots; ++s) SMESH_TEST_ASSERT(after[s].expired());
        return SMESH_TEST_SUCCESS;
    }

    // A buffer kept across a step: the step replaces its block in the slot with a new one, so the
    // pool's slots no longer reach the old block. It keeps its contents through the release.
    int test_release_reaches_replaced_blocks() {
        const Sheets sheets = make_sheets();

        std::weak_ptr<DeviceBlock> first[kNumDeviceOutputSlots], second[kNumDeviceOutputSlots];
        smesh::SharedBuffer<smesh::idx_t> kept;
        std::vector<smesh::idx_t> kept_before;
        {
            Step step = run_step(sheets);
            SMESH_TEST_EQ(step.err, SCCD_SUCCESS);
            SMESH_TEST_EQ(snapshot(first), (int)kNumDeviceOutputSlots);
            kept = step.v_overlap;
            kept_before = host_values(kept);
        }
        {
            Step step = run_step(sheets);
            SMESH_TEST_EQ(step.err, SCCD_SUCCESS);
            SMESH_TEST_EQ(snapshot(second), (int)kNumDeviceOutputSlots);
        }
        // The kept block was replaced in its slot and is held by `kept` alone.
        SMESH_TEST_ASSERT(has_memory(first[kVOverlap]));
        SMESH_TEST_ASSERT(first[kVOverlap].lock() != second[kVOverlap].lock());

        sccd::device::release_cached_memory();
        for (int s = 0; s < kNumDeviceOutputSlots; ++s) SMESH_TEST_ASSERT(second[s].expired());
        SMESH_TEST_ASSERT(!first[kVOverlap].expired());
        SMESH_TEST_ASSERT(has_memory(first[kVOverlap]));
        SMESH_TEST_ASSERT(host_values(kept) == kept_before);
        std::printf("release_cached_memory: the replaced block a buffer still holds kept its contents\n");
        kept.reset();
        SMESH_TEST_ASSERT(first[kVOverlap].expired());

        // A buffer that outlives main, with no release after it: the exit-time release frees it.
        {
            Step step = run_step(sheets);
            SMESH_TEST_EQ(step.err, SCCD_SUCCESS);
            held_past_main = step.v_overlap;
        }
        return SMESH_TEST_SUCCESS;
    }
#endif

}  // namespace

int main(int argc, char** argv) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    setvbuf(stdout, nullptr, _IONBF, 0);

    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || devices == 0) {
        std::printf("no CUDA device available\n");
    } else {
#if defined(SCCD_ENABLE_CUDA) && SCCD_DEVICE_OUTPUT_POOL
        SMESH_RUN_TEST(test_release_frees_the_pool);
        SMESH_RUN_TEST(test_release_reaches_replaced_blocks);
#else
        std::printf("SCCD_DEVICE_OUTPUT_POOL is 0: no pool to release\n");
#endif
    }

    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
