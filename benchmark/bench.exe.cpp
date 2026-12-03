#include "sccd_broadphase_strategy.hpp"
#include "sccd_narrowphase_mode.hpp"
#include "sccd_smesh_ccd.hpp"
#if defined(SCCD_ENABLE_CUDA)
#include "sccd_broadphase.cuh"
#endif
#include "smesh_buffer.hpp"
#include "smesh_context.hpp"
#include "smesh_device_buffer.hpp"
#include "smesh_graph.hpp"
#include "smesh_mesh.hpp"
#include "smesh_path.hpp"
#include "smesh_tracer.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace fs = std::filesystem;

namespace {

    using scalar_t = double;
    using idx_t = smesh::idx_t;

    int narrowphase_max_depth = 69;
    scalar_t narrowphase_tol = scalar_t(3e-8);

    // Set when any case reports a missed pair or a missed collision. The
    // project treats those as illegal rather than as data, so the run fails even
    // though every row is still written and still counted.
    bool g_missed_collision = false;

    struct CaseFile {
        fs::path dir;
        std::string key;
        bool is_vf = false;
    };

    struct MeshPair {
        std::shared_ptr<smesh::Mesh> t0;
        std::shared_ptr<smesh::Mesh> t1;
    };

    struct QueryGeometry {
        std::array<std::vector<scalar_t>, 3> points0;
        std::array<std::vector<scalar_t>, 3> points1;
        std::vector<idx_t> q0;
        std::vector<idx_t> q1;
        std::array<std::vector<idx_t>, 3> faces;
        std::array<std::vector<idx_t>, 2> edges;
    };

    struct BroadphaseResult {
        int err = SCCD_SUCCESS;
        double prep_elapsed_ms = 0.0;
        double elapsed_ms = 0.0;
        // Which expected pairs the broad phase produced, indexed as
        // ExpectedPairs::index_of returns. Not a set of every pair it produced:
        // that set was the single most expensive thing the benchmark did.
        std::vector<std::uint8_t> expected_found;
        std::uint64_t false_positives = 0;
        // Only filled when SCCD_BENCH_DUMP_FP_PAIRS asks for it.
        std::vector<std::int32_t> fp_c0;
        std::vector<std::int32_t> fp_c1;
        smesh::SharedBuffer<idx_t> v_overlap;
        smesh::SharedBuffer<idx_t> f_overlap;
        smesh::SharedBuffer<idx_t> e0_overlap;
        smesh::SharedBuffer<idx_t> e1_overlap;
    };

    struct CCDRun {
        std::shared_ptr<sccd::CCD<scalar_t>> ccd;
        smesh::SharedBuffer<scalar_t*> points0;
        smesh::SharedBuffer<scalar_t*> points1;
    };

    std::uint64_t pair_key(const std::int64_t a, const std::int64_t b) {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
    }

    template <typename T>
    bool read_raw(const fs::path& path, std::vector<T>& values) {
        std::ifstream in(path, std::ios::binary | std::ios::ate);
        if (!in) {
            std::cerr << "error: failed to open " << path << "\n";
            return false;
        }

        const auto bytes = in.tellg();
        if (bytes < 0 || (static_cast<std::uintmax_t>(bytes) % sizeof(T)) != 0) {
            std::cerr << "error: invalid raw size for " << path << "\n";
            return false;
        }

        values.resize(static_cast<std::size_t>(bytes) / sizeof(T));
        in.seekg(0);
        in.read(reinterpret_cast<char*>(values.data()), bytes);
        if (!in) {
            std::cerr << "error: failed to read " << path << "\n";
            return false;
        }
        return true;
    }

    template <typename T>
    bool write_raw(const fs::path& path, const std::vector<T>& values) {
        std::error_code ec;
        fs::create_directories(path.parent_path(), ec);
        if (ec) {
            std::cerr << "error: failed to create " << path.parent_path() << ": " << ec.message() << "\n";
            return false;
        }

        std::ofstream out(path, std::ios::binary | std::ios::trunc);
        if (!out) {
            std::cerr << "error: failed to open " << path << "\n";
            return false;
        }
        out.write(reinterpret_cast<const char*>(values.data()),
                  static_cast<std::streamsize>(values.size() * sizeof(T)));
        return static_cast<bool>(out);
    }

    fs::path missing_pairs_report_path(const fs::path& dataset_dir) {
        if (const char* path = std::getenv("SCCD_MISSING_PAIRS_CSV")) {
            return fs::path(path);
        }
        return dataset_dir / "benchmark" / "missing_pairs.csv";
    }

    bool initialize_missing_pairs_report(const fs::path& dataset_dir) {
        const fs::path path = missing_pairs_report_path(dataset_dir);
        const fs::path parent = path.parent_path();
        if (!parent.empty()) {
            std::error_code ec;
            fs::create_directories(parent, ec);
            if (ec) {
                std::cerr << "error: failed to create " << parent << ": " << ec.message() << "\n";
                return false;
            }
        }

        std::ofstream out(path, std::ios::trunc);
        if (!out) {
            std::cerr << "error: failed to open " << path << "\n";
            return false;
        }
        out << "dataset,case,type,phase,query_id,c0,c1\n";
        return static_cast<bool>(out);
    }

    bool append_missing_pairs_report(const fs::path& dataset_dir,
                                     const std::string& dataset,
                                     const CaseFile& case_file,
                                     const std::vector<std::int32_t>& c0,
                                     const std::vector<std::int32_t>& c1,
                                     const std::vector<std::uint8_t>& fn,
                                     const std::vector<std::uint8_t>& fn_broad) {
        const fs::path path = missing_pairs_report_path(dataset_dir);
        std::ofstream out(path, std::ios::app);
        if (!out) {
            std::cerr << "error: failed to open " << path << "\n";
            return false;
        }

        const char* type = case_file.is_vf ? "vf" : "ee";
        for (std::size_t i = 0; i < c0.size(); ++i) {
            if (fn[i]) {
                out << dataset << ',' << case_file.key << ',' << type << ",narrow," << i << ',' << c0[i] << ',' << c1[i]
                    << '\n';
            }
            if (fn_broad[i]) {
                out << dataset << ',' << case_file.key << ',' << type << ",broad," << i << ',' << c0[i] << ',' << c1[i]
                    << '\n';
            }
        }
        return static_cast<bool>(out);
    }

    std::vector<CaseFile> scan_cases(const fs::path& boxes_dir) {
        std::vector<CaseFile> cases;
        if (!fs::is_directory(boxes_dir)) {
            return cases;
        }

        const fs::path queries_dir = boxes_dir.parent_path() / "queries";
        for (const auto& entry : fs::directory_iterator(boxes_dir)) {
            if (!entry.is_directory()) {
                continue;
            }
            const fs::path dir = entry.path();
            const std::string key = dir.filename().string();
            if ((key.size() < 3) || !fs::exists(dir / "c0.int32") || !fs::exists(dir / "c1.int32")) {
                continue;
            }
            if (!fs::exists(queries_dir / (key + ".csv"))) {
                continue;
            }
            if (key.rfind("vf") == key.size() - 2) {
                cases.push_back({dir, key, true});
            } else if (key.rfind("ee") == key.size() - 2) {
                cases.push_back({dir, key, false});
            }
        }

        std::sort(cases.begin(), cases.end(), [](const CaseFile& a, const CaseFile& b) { return a.key < b.key; });

        // A full dataset is 372 to 1996 cases, which is the right thing when the
        // question is accuracy over the whole trajectory. A variant sweep asks a
        // different question -- is A faster than B -- and has to run every variant
        // on the same cases within one allocation, so it needs a bounded, evenly
        // spread subsample rather than a prefix. SCCD_BENCH_MAX_CASES picks that
        // many cases spread across the trajectory; unset, everything runs.
        //
        // The spread runs over each query type separately, and the subset holds
        // the two in the proportion the dataset does. Striding over the combined
        // list samples the type as well as the trajectory: keys end in "ee" or
        // "vf", so a scene with equal counts of each sorts into interleaved pairs
        // with edge-edge on every even index. Puffer-ball has exactly 240 such
        // cases, so a cap of 60 strides by 4 and returns edge-edge alone, leaving
        // the vertex-face half of a broad-phase comparison unmeasured while the
        // scene still appears in the table.
        int SCCD_BENCH_MAX_CASES = 0;
        SCCD_READ_ENV(SCCD_BENCH_MAX_CASES, atoi);
        if (SCCD_BENCH_MAX_CASES > 0 && (int)cases.size() > SCCD_BENCH_MAX_CASES) {
            std::vector<CaseFile> by_type[2];
            for (const CaseFile& c : cases) {
                by_type[c.is_vf ? 1 : 0].push_back(c);
            }

            // Rounded to nearest so the smaller type is not starved, and clamped
            // so a type the dataset has is always represented and neither share
            // exceeds what that type holds.
            const std::size_t total = cases.size();
            int want[2];
            want[1] = (int)((by_type[1].size() * (std::size_t)SCCD_BENCH_MAX_CASES + total / 2) / total);
            want[0] = SCCD_BENCH_MAX_CASES - want[1];
            for (int t = 0; t < 2; ++t) {
                const int have = (int)by_type[t].size();
                if (want[t] > have) {
                    want[1 - t] += want[t] - have;
                    want[t] = have;
                } else if (want[t] == 0 && have > 0 && want[1 - t] > 1) {
                    want[t] = 1;
                    want[1 - t] -= 1;
                }
            }

            std::vector<CaseFile> subset;
            subset.reserve((std::size_t)SCCD_BENCH_MAX_CASES);
            for (int t = 0; t < 2; ++t) {
                for (int k = 0; k < want[t]; ++k) {
                    subset.push_back(by_type[t][(std::size_t)((double)k * by_type[t].size() / want[t])]);
                }
            }
            std::sort(subset.begin(), subset.end(),
                      [](const CaseFile& a, const CaseFile& b) { return a.key < b.key; });
            cases.swap(subset);
        }

        // A chunk of the case list, so a long sweep can be cut into jobs that fit
        // the 30-minute debug partition and be resumed one chunk at a time.
        // Half-open [begin, end) over the list left by the subsampling above, so
        // the two compose: MAX_CASES still means "this many spread across the
        // trajectory", and the range then slices whatever that produced.
        int SCCD_BENCH_CASE_BEGIN = 0;
        int SCCD_BENCH_CASE_END = 0;
        SCCD_READ_ENV(SCCD_BENCH_CASE_BEGIN, atoi);
        SCCD_READ_ENV(SCCD_BENCH_CASE_END, atoi);
        if (SCCD_BENCH_CASE_BEGIN > 0 || SCCD_BENCH_CASE_END > 0) {
            const int total = static_cast<int>(cases.size());
            const int begin = std::max(0, std::min(SCCD_BENCH_CASE_BEGIN, total));
            const int end =
                (SCCD_BENCH_CASE_END > 0) ? std::max(begin, std::min(SCCD_BENCH_CASE_END, total))
                                          : total;
            cases = std::vector<CaseFile>(cases.begin() + begin, cases.begin() + end);
        }
        return cases;
    }

    int case_step(const std::string& key) {
        const std::size_t suffix =
            (key.size() >= 2 && (key.rfind("vf") == key.size() - 2 || key.rfind("ee") == key.size() - 2)) ? 2 : 0;
        return std::stoi(key.substr(0, key.size() - suffix));
    }

    fs::path frame_path(const fs::path& dataset_dir, const std::string& dataset, const int step) {
        const fs::path frames = dataset_dir / "frames";
        if (dataset == "cloth-ball") {
            return frames / ("cloth_ball" + std::to_string(step) + ".ply");
        }
        if (dataset == "n-body-simulation") {
            return frames / ("balls16_" + std::to_string(step) + ".ply");
        }
        if (dataset == "cloth-funnel") {
            std::string name = std::to_string(step);
            if (name.size() < 3) {
                name.insert(0, 3 - name.size(), '0');
            }
            return frames / (name + ".ply");
        }

        return frames / (std::to_string(step) + ".ply");
    }

    std::string shell_quote(const fs::path& path) {
        std::string quoted = "'";
        for (const char c : path.string()) {
            if (c == '\'') {
                quoted += "'\\''";
            } else {
                quoted += c;
            }
        }
        quoted += "'";
        return quoted;
    }

    bool raw_mesh_is_current(const fs::path& input_mesh, const fs::path& output_dir) {
        std::error_code ec;
        if (!fs::is_directory(output_dir, ec)) {
            return false;
        }

        const fs::file_time_type input_time = fs::last_write_time(input_mesh, ec);
        if (ec) {
            return false;
        }

        // The coordinate files are named for the precision they hold, and smesh
        // reads only the one matching the geom_t it was built with -- it does
        // not fall back to the other. Asking for float32 unconditionally made a
        // float64 build declare every prepared frame stale and shell out to
        // db_to_raw for each one, which is not on PATH inside a scheduler job.
        // dtype_GEOM_T is smesh's own spelling of that suffix.
        const std::string coord_suffix = std::string(".") + dtype_GEOM_T;
        for (const std::string required : {"x" + coord_suffix, "y" + coord_suffix,
                                           "z" + coord_suffix, std::string("i0.int32"),
                                           std::string("i1.int32"), std::string("i2.int32")}) {
            const fs::path raw_file = output_dir / required;
            if (!fs::exists(raw_file, ec)) {
                return false;
            }
            const fs::file_time_type raw_time = fs::last_write_time(raw_file, ec);
            if (ec || raw_time < input_time) {
                return false;
            }
        }
        return true;
    }

    bool convert_mesh_to_raw(const fs::path& input_mesh, const fs::path& output_dir) {
        if (raw_mesh_is_current(input_mesh, output_dir)) {
            return true;
        }

        const char* db_to_raw_env = std::getenv("SCCD_DB_TO_RAW");
        const fs::path db_to_raw =
            (db_to_raw_env && db_to_raw_env[0] != '\0') ? fs::path(db_to_raw_env) : fs::path("db_to_raw");

        std::error_code ec;
        fs::create_directories(output_dir, ec);
        if (ec) {
            std::cerr << "error: failed to create " << output_dir << ": " << ec.message() << "\n";
            return false;
        }

        const std::string command =
            shell_quote(db_to_raw) + " " + shell_quote(input_mesh) + " " + shell_quote(output_dir);
        const int status = std::system(command.c_str());
        if (status != 0) {
            std::cerr << "error: db_to_raw failed for " << input_mesh << "\n";
            return false;
        }
        return true;
    }

    fs::path raw_frame_path(const fs::path& dataset_dir, const fs::path& frame) {
        return dataset_dir / "frames_raw" / frame.stem();
    }

    fs::path query_path(const fs::path& dataset_dir, const std::string& key) {
        return dataset_dir / "queries" / (key + ".csv");
    }

    // The packed form of the same queries, written by benchmark/queries_to_raw.py:
    // one float64 per coordinate, rows in CSV order, no header -- the row count
    // follows from the file size, as it does for toi.float64.
    fs::path raw_query_path(const fs::path& dataset_dir, const std::string& key) {
        return dataset_dir / "queries_raw" / (key + ".f64");
    }

    // Each row is three rationals, written as six integers. They are divided in
    // `double` rather than `long double` because `long double` is not one type:
    // it is `double` on Apple ARM64, 80-bit on x86-64, and software-emulated
    // 128-bit quad on AArch64 Linux, which is where the benchmark's GPU runs.
    // The coordinate is stored as `scalar_t` -- double at widest -- so the extra
    // width bought nothing except a different answer per platform and, on the
    // GH200, an emulated division per coordinate. Fixing the arithmetic to
    // double also makes the packed cache exact rather than merely close: Python
    // divides in double too, so the two paths agree bit for bit.
    bool parse_query_row(const std::string& line, double coords[3]) {
        double values[6];
        const char* cursor = line.c_str();
        for (int i = 0; i < 6; ++i) {
            char* end = nullptr;
            values[i] = std::strtod(cursor, &end);
            if (end == cursor || (i < 5 && *end != ',')) {
                return false;
            }
            cursor = (i < 5) ? end + 1 : end;
        }
        coords[0] = values[0] / values[1];
        coords[1] = values[2] / values[3];
        coords[2] = values[4] / values[5];
        return true;
    }

    void append_query_row(const std::size_t row, const double coords[3],
                          QueryGeometry& query) {
        auto& points = (row % 8 < 4) ? query.points0 : query.points1;
        for (int d = 0; d < 3; ++d) {
            points[d].push_back(static_cast<scalar_t>(coords[d]));
        }
    }

    // Read the packed cache if it is present and no older than the CSV it came
    // from. Returns false when there is no usable cache, which is not an error --
    // the caller falls back to parsing the text.
    bool read_packed_queries(const fs::path& raw_path, const fs::path& csv_path,
                             QueryGeometry& query, std::size_t& row) {
        std::error_code ec;
        if (!fs::exists(raw_path, ec)) {
            return false;
        }
        const auto raw_time = fs::last_write_time(raw_path, ec);
        if (ec) {
            return false;
        }
        const auto csv_time = fs::last_write_time(csv_path, ec);
        if (!ec && csv_time > raw_time) {
            return false;  // stale: the CSV was rewritten after the cache
        }

        const auto bytes = fs::file_size(raw_path, ec);
        if (ec || bytes == 0 || bytes % (3 * sizeof(double)) != 0) {
            return false;
        }

        std::ifstream in(raw_path, std::ios::binary);
        if (!in) {
            return false;
        }

        const std::size_t rows = static_cast<std::size_t>(bytes) / (3 * sizeof(double));
        std::vector<double> buffer(3 * rows);
        in.read(reinterpret_cast<char*>(buffer.data()),
                static_cast<std::streamsize>(bytes));
        if (!in) {
            return false;
        }

        for (int d = 0; d < 3; ++d) {
            query.points0[d].reserve(rows / 2);
            query.points1[d].reserve(rows / 2);
        }
        for (std::size_t r = 0; r < rows; ++r) {
            append_query_row(r, &buffer[3 * r], query);
        }
        row = rows;
        return true;
    }

    bool read_query_geometry(const fs::path& dataset_dir, const std::string& key,
                             const bool is_vf, QueryGeometry& query) {
        const fs::path path = query_path(dataset_dir, key);
        std::size_t row = 0;

        if (!read_packed_queries(raw_query_path(dataset_dir, key), path, query, row)) {
            std::ifstream in(path);
            if (!in) {
                std::cerr << "error: failed to open " << path << "\n";
                return false;
            }

            std::string line;
            while (std::getline(in, line)) {
                if (line.empty()) {
                    continue;
                }

                double coords[3];
                if (!parse_query_row(line, coords)) {
                    std::cerr << "error: invalid query row in " << path << "\n";
                    return false;
                }

                append_query_row(row, coords, query);
                ++row;
            }
        }

        if (row % 8 != 0 || query.points0[0].size() != query.points1[0].size()) {
            std::cerr << "error: invalid query row count in " << path << "\n";
            return false;
        }

        const std::size_t n_queries = row / 8;
        query.q0.resize(n_queries);
        query.q1.resize(n_queries);
        if (is_vf) {
            for (std::size_t i = 0; i < n_queries; ++i) {
                const idx_t base = static_cast<idx_t>(4 * i);
                query.q0[i] = base;
                query.q1[i] = static_cast<idx_t>(i);
                query.faces[0].push_back(base + 1);
                query.faces[1].push_back(base + 2);
                query.faces[2].push_back(base + 3);
            }
        } else {
            for (std::size_t i = 0; i < n_queries; ++i) {
                const idx_t base = static_cast<idx_t>(4 * i);
                query.q0[i] = static_cast<idx_t>(2 * i);
                query.q1[i] = static_cast<idx_t>(2 * i + 1);
                query.edges[0].push_back(base);
                query.edges[1].push_back(base + 1);
                query.edges[0].push_back(base + 2);
                query.edges[1].push_back(base + 3);
            }
        }

        return true;
    }

    bool load_mesh_pair(const std::shared_ptr<smesh::Communicator>& comm,
                        const fs::path& dataset_dir,
                        const std::string& dataset,
                        const std::string& key,
                        MeshPair& meshes) {
        const int step = case_step(key);
        const fs::path t0_path = frame_path(dataset_dir, dataset, step);
        const fs::path t1_path = frame_path(dataset_dir, dataset, step + 1);
        if (!fs::exists(t0_path) || !fs::exists(t1_path)) {
            std::cerr << "error: missing frame pair " << t0_path << " / " << t1_path << "\n";
            return false;
        }

        const fs::path t0_raw = raw_frame_path(dataset_dir, t0_path);
        const fs::path t1_raw = raw_frame_path(dataset_dir, t1_path);
        if (!convert_mesh_to_raw(t0_path, t0_raw) || !convert_mesh_to_raw(t1_path, t1_raw)) {
            return false;
        }

        meshes.t0 = smesh::Mesh::create_from_file(comm, smesh::Path(t0_raw.string()));
        meshes.t1 = smesh::Mesh::create_from_file(comm, smesh::Path(t1_raw.string()));
        return meshes.t0 && meshes.t1;
    }

    bool normalize_pairs(const std::vector<std::int32_t>& c0,
                         const std::vector<std::int32_t>& c1,
                         const bool is_vf,
                         const ptrdiff_t n_nodes,
                         const ptrdiff_t n_edges,
                         std::vector<idx_t>& a,
                         std::vector<idx_t>& b) {
        if (c0.size() != c1.size()) {
            std::cerr << "error: c0/c1 size mismatch\n";
            return false;
        }

        const ptrdiff_t edge_offset = n_nodes;
        const ptrdiff_t face_offset = n_nodes + n_edges;
        a.resize(c0.size());
        b.resize(c1.size());

        for (std::size_t i = 0; i < c0.size(); ++i) {
            const ptrdiff_t x = c0[i];
            const ptrdiff_t y = c1[i];
            if (is_vf) {
                if (x < n_nodes && y >= face_offset) {
                    a[i] = static_cast<idx_t>(x);
                    b[i] = static_cast<idx_t>(y - face_offset);
                } else if (y < n_nodes && x >= face_offset) {
                    a[i] = static_cast<idx_t>(y);
                    b[i] = static_cast<idx_t>(x - face_offset);
                } else {
                    std::cerr << "error: invalid vf pair (" << x << ", " << y << ")\n";
                    return false;
                }
            } else {
                a[i] = static_cast<idx_t>(x - edge_offset);
                b[i] = static_cast<idx_t>(y - edge_offset);
            }
        }
        return true;
    }

    /**
     * \brief The benchmark's own candidate list, as a lookup keyed by pair.
     *
     * This is the *small* side of the comparison -- one entry per curated query,
     * hundreds to thousands -- while the broad phase can produce tens of
     * millions. Everything is therefore arranged to stream the large side once
     * and probe this, rather than to materialise the large side.
     *
     * Both orientations of a pair map to the same slot, so a single probe
     * answers what used to take two set lookups. Duplicate pairs share a slot,
     * which is what we want: if the broad phase found the pair, every query
     * naming it was found.
     */
    struct ExpectedPairs {
        std::unordered_map<std::uint64_t, std::uint32_t> index;
        std::uint32_t slots = 0;

        void build(const std::vector<std::int32_t>& c0, const std::vector<std::int32_t>& c1) {
            index.reserve(c0.size() * 4 + 1);
            for (std::size_t i = 0; i < c0.size(); ++i) {
                const std::uint64_t key = pair_key(c0[i], c1[i]);
                const std::uint64_t reversed = (key << 32) | (key >> 32);
                if (index.find(key) != index.end()) {
                    continue;
                }
                index.emplace(key, slots);
                index.emplace(reversed, slots);
                ++slots;
            }
        }

        // -1 when the pair is not one the benchmark expected.
        std::int64_t index_of(const std::uint64_t pair) const {
            const auto it = index.find(pair);
            return (it == index.end()) ? -1 : static_cast<std::int64_t>(it->second);
        }
    };

    std::array<std::vector<idx_t>, 2> benchmark_ordered_edges(const std::shared_ptr<smesh::Mesh>& mesh) {
        auto faces = mesh->block(0)->elements();
        const ptrdiff_t n_faces = mesh->block(0)->n_elements();
        std::unordered_set<std::uint64_t> seen;
        seen.reserve(static_cast<std::size_t>(3 * n_faces));
        std::vector<std::uint64_t> keys;
        keys.reserve(static_cast<std::size_t>(3 * n_faces));

        for (ptrdiff_t i = 0; i < n_faces; ++i) {
            const idx_t tri[3] = {faces->data()[0][i], faces->data()[1][i], faces->data()[2][i]};
            for (int e = 0; e < 3; ++e) {
                const idx_t a = std::min(tri[e], tri[(e + 1) % 3]);
                const idx_t b = std::max(tri[e], tri[(e + 1) % 3]);
                const std::uint64_t key = pair_key(a, b);
                if (seen.insert(key).second) {
                    keys.push_back(key);
                }
            }
        }

        std::sort(keys.begin(), keys.end(), [](const std::uint64_t a, const std::uint64_t b) {
            const std::uint32_t a0 = static_cast<std::uint32_t>(a >> 32);
            const std::uint32_t a1 = static_cast<std::uint32_t>(a);
            const std::uint32_t b0 = static_cast<std::uint32_t>(b >> 32);
            const std::uint32_t b1 = static_cast<std::uint32_t>(b);
            return a1 < b1 || (a1 == b1 && a0 < b0);
        });

        std::array<std::vector<idx_t>, 2> edges;
        edges[0].reserve(keys.size());
        edges[1].reserve(keys.size());
        for (const std::uint64_t key : keys) {
            edges[0].push_back(static_cast<idx_t>(key >> 32));
            edges[1].push_back(static_cast<idx_t>(key & 0xffffffffu));
        }
        return edges;
    }

    bool make_benchmark_edge_id_map(const std::shared_ptr<smesh::Mesh>& mesh, std::vector<idx_t>& edge_id_map) {
        const auto edges = benchmark_ordered_edges(mesh);
        std::unordered_map<std::uint64_t, idx_t> benchmark_ids;
        benchmark_ids.reserve(edges[0].size() * 2 + 1);
        for (std::size_t i = 0; i < edges[0].size(); ++i) {
            benchmark_ids.emplace(pair_key(edges[0][i], edges[1][i]), static_cast<idx_t>(i));
        }

        auto graph = mesh->edge_graph();
        auto row_idx = smesh::create_host_buffer<idx_t>(graph->nnz());
        smesh::crs_to_coo(mesh->n_nodes(), graph->rowptr()->data(), row_idx->data());

        edge_id_map.resize(static_cast<std::size_t>(graph->nnz()));
        for (ptrdiff_t i = 0; i < graph->nnz(); ++i) {
            const idx_t a = std::min(row_idx->data()[i], graph->colidx()->data()[i]);
            const idx_t b = std::max(row_idx->data()[i], graph->colidx()->data()[i]);
            const auto it = benchmark_ids.find(pair_key(a, b));
            if (it == benchmark_ids.end()) {
                std::cerr << "error: failed to map CCD edge " << i << " (" << a << ", " << b
                          << ") to benchmark edge numbering\n";
                return false;
            }
            edge_id_map[static_cast<std::size_t>(i)] = it->second;
        }
        return true;
    }

    smesh::ExecutionSpace benchmark_execution_space() {
        const char* env = std::getenv("SCCD_BENCH_EXECUTION_SPACE");
        if (!env || env[0] == '\0') {
            env = std::getenv("SCCD_EXECUTION_SPACE");
        }
        if (!env || env[0] == '\0') {
            return smesh::EXECUTION_SPACE_HOST;
        }

        std::string value(env);
        std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });

        if (value == "host" || value == "cpu") {
            return smesh::EXECUTION_SPACE_HOST;
        }
        if (value == "cuda" || value == "gpu" || value == "device") {
#if defined(SCCD_ENABLE_CUDA)
            return smesh::EXECUTION_SPACE_DEVICE;
#else
            // A host run under a device label would merge into the results as
            // another host repeat, so refuse rather than fall back.
            std::cerr << "error: SCCD_BENCH_EXECUTION_SPACE=" << env
                      << " requested but SCCD was built without CUDA\n";
            std::exit(2);
#endif
        }
        std::cerr << "error: SCCD_BENCH_EXECUTION_SPACE=" << env
                  << " is not one of host, cpu, device, gpu, cuda\n";
        std::exit(2);
    }

    // The mode name a row carries has to say which processor produced it, or a
    // sweep that ran both concatenates into a CSV where host and device rows are
    // indistinguishable and get averaged together. ti_oracle already names them
    // this way; this matches it.
    std::string benchmark_mode_name(const smesh::ExecutionSpace execution_space) {
        const std::string base = sccd::narrow_phase_mode_name(sccd::narrow_phase_mode());
        return (execution_space == smesh::EXECUTION_SPACE_DEVICE) ? ("device-" + base)
                                                                  : base;
    }

    CCDRun make_ccd_run(const MeshPair& meshes, const smesh::ExecutionSpace execution_space) {
        CCDRun run;
        run.ccd = sccd::CCD<scalar_t>::create(meshes.t0, execution_space);
        run.ccd->set_box_rounding(sccd::BoxRounding::OutwardUlp);
        run.points0 = smesh::astype<scalar_t>(meshes.t0->points());
        run.points1 = smesh::astype<scalar_t>(meshes.t1->points());
        if (execution_space == smesh::EXECUTION_SPACE_DEVICE) {
            run.points0 = smesh::to_device(run.points0);
            run.points1 = smesh::to_device(run.points1);
        }
        // The edge graph and the working buffers are a function of the mesh, so
        // a simulation pays for them once and every step after the first pays
        // nothing. This driver builds a CCD per case, so without this call they
        // would land inside the first timed prep of every case and the prep
        // column would report a per-mesh cost as a per-step one.
        run.ccd->initialize();
        return run;
    }


    /**
     * \brief Wait for the device before stopping a clock.
     *
     * A device phase ends with a kernel launch, which returns to the host long
     * before the kernel finishes. Stopping the clock there bills the tail of the
     * phase to whichever later call happens to synchronise -- the broad phase
     * looks cheaper than it is and the narrow phase dearer. Scalable CCD's
     * harness synchronises before each of its timers, so a comparison against it
     * has to do the same or it is not measuring the same thing.
     *
     * It is called before a clock starts as well as before it stops. Uploads and
     * the previous phase's kernels are queued device work, and a clock started
     * while they are in flight charges them to whatever it is timing.
     */
    void finish_device_work() {
#if defined(SCCD_ENABLE_CUDA)
        if (benchmark_execution_space() != smesh::EXECUTION_SPACE_HOST) {
            const cudaError_t err = cudaDeviceSynchronize();
            if (err != cudaSuccess) {
                std::cerr << "error: device work failed: " << cudaGetErrorString(err) << "\n";
                sccd::device::release_cached_memory();
                std::exit(3);
            }
        }
#endif
    }

    /**
     * SCCD_BENCH_PREP_WARMUP=1 builds the broad-phase structure once, untimed,
     * before the timed build of every case.
     *
     * This driver creates a CCD per case, so without it the timed prep is the
     * first write to that CCD's buffers and pays a page fault per page of them.
     * A simulation keeps one CCD and pays that once. On 4 KB pages (x86) this
     * was most of the measured prep: puffer-ball on one EPYC 9655 NUMA domain
     * took 6.8-11.7 s with 34-46 million faults, and 4.7 s once the memory was
     * already mapped. Grace runs 64 KB pages and pays a sixteenth of the faults.
     * Off by default so earlier measurements keep their meaning; the article's
     * harness turns it on.
     */
    bool prep_warmup() {
        const char* env = std::getenv("SCCD_BENCH_PREP_WARMUP");
        return env != nullptr && env[0] != '\0' && env[0] != '0';
    }

    BroadphaseResult run_broadphase(const bool is_vf, CCDRun& ccd_run) {
        SMESH_TRACE_SCOPE("benchmark broadphase");

        BroadphaseResult result;
        if (prep_warmup()) {
            result.err = ccd_run.ccd->broad_phase_prep(ccd_run.points0, ccd_run.points1);
            if (result.err != SCCD_SUCCESS) {
                return result;
            }
        }
        finish_device_work();
        auto start = std::chrono::steady_clock::now();
        result.err = ccd_run.ccd->broad_phase_prep(ccd_run.points0, ccd_run.points1);
        finish_device_work();
        auto stop = std::chrono::steady_clock::now();
        result.prep_elapsed_ms = std::chrono::duration<double, std::milli>(stop - start).count();
        if (result.err != SCCD_SUCCESS) {
            return result;
        }

        finish_device_work();
        start = std::chrono::steady_clock::now();
        if (is_vf) {
            result.err = ccd_run.ccd->broad_phase_fv_step(result.v_overlap, result.f_overlap);
        } else {
            result.err = ccd_run.ccd->broad_phase_ee_step(result.e0_overlap, result.e1_overlap);
        }
        finish_device_work();
        stop = std::chrono::steady_clock::now();
        result.elapsed_ms = std::chrono::duration<double, std::milli>(stop - start).count();

        return result;
    }

    bool dump_fp_pairs() {
        const char* env = std::getenv("SCCD_BENCH_DUMP_FP_PAIRS");
        return env != nullptr && env[0] != '\0' && env[0] != '0';
    }

    /**
     * \brief Classify the broad phase's output against the benchmark's.
     *
     * One pass over the pairs, one hash probe each into the small expected set,
     * and nothing retained. It used to build an unordered_set of every pair --
     * 28.9 M nodes for a puffer-ball case -- purely to count how many were not
     * expected and to answer membership for the false-negative check. That set
     * cost roughly twenty seconds a case against 0.9 s of the work the benchmark
     * exists to measure, and it happened outside every timed region, so it never
     * appeared in a column and made the largest scenes impractical to sweep.
     */
    void populate_broadphase_pairs(const MeshPair& meshes,
                                   const bool is_vf,
                                   const ExpectedPairs& expected,
                                   const std::vector<idx_t>& edge_id_map,
                                   BroadphaseResult& result) {
        const ptrdiff_t n_nodes = meshes.t0->n_nodes();
        const ptrdiff_t n_edges =
            edge_id_map.empty() ? meshes.t0->edge_graph()->nnz() : static_cast<ptrdiff_t>(edge_id_map.size());
        const ptrdiff_t face_offset = n_nodes + n_edges;
        const ptrdiff_t edge_offset = n_nodes;

        result.expected_found.assign(expected.slots, 0);
        result.false_positives = 0;
        const bool dump = dump_fp_pairs();

        auto classify = [&](const std::uint64_t pair) {
            const std::int64_t slot = expected.index_of(pair);
            if (slot < 0) {
                ++result.false_positives;
                if (dump) {
                    result.fp_c0.push_back(static_cast<std::int32_t>(pair >> 32));
                    result.fp_c1.push_back(static_cast<std::int32_t>(pair & 0xffffffffu));
                }
            } else {
                result.expected_found[static_cast<std::size_t>(slot)] = 1;
            }
        };

        if (is_vf) {
            auto v_overlap = smesh::to_host(result.v_overlap);
            auto f_overlap = smesh::to_host(result.f_overlap);
            for (std::size_t i = 0; i < v_overlap->size(); ++i) {
                classify(pair_key(v_overlap->data()[i], f_overlap->data()[i] + face_offset));
            }
        } else {
            auto e0_overlap = smesh::to_host(result.e0_overlap);
            auto e1_overlap = smesh::to_host(result.e1_overlap);
            for (std::size_t i = 0; i < e0_overlap->size(); ++i) {
                const idx_t e0 = edge_id_map.empty() ? e0_overlap->data()[i] : edge_id_map[e0_overlap->data()[i]];
                const idx_t e1 = edge_id_map.empty() ? e1_overlap->data()[i] : edge_id_map[e1_overlap->data()[i]];
                classify(pair_key(e0 + edge_offset, e1 + edge_offset));
            }
        }
    }

    /**
     * \brief Time the CCD narrow phase writing one time of impact per candidate.
     *
     * The zero-stride call below reduces to a single earliest time and can prune
     * every query against the running minimum; this one has to finish each
     * candidate, so the pair is what shows what that pruning is worth. Same
     * geometry, same broad-phase output, same kernel -- only the ToiOutput differs.
     */
    double time_narrowphase_per_query(const bool is_vf, CCDRun& ccd_run, int& err) {
        scalar_t toi = scalar_t(1);
        smesh::SharedBuffer<scalar_t> vf_tois;
        smesh::SharedBuffer<scalar_t> ee_tois;

        finish_device_work();
        const auto start = std::chrono::steady_clock::now();
        if (is_vf) {
            err = ccd_run.ccd->narrow_phase_vf(toi, vf_tois, narrowphase_max_depth, narrowphase_tol, sccd::ToiOutput::PerPair);
        } else {
            err = ccd_run.ccd->narrow_phase_ee(toi, ee_tois, narrowphase_max_depth, narrowphase_tol, sccd::ToiOutput::PerPair);
        }
        finish_device_work();
        const auto stop = std::chrono::steady_clock::now();
        static volatile scalar_t toi_sink;
        toi_sink = toi;
        return std::chrono::duration<double, std::milli>(stop - start).count();
    }

    double time_narrowphase_zero_stride(const bool is_vf, CCDRun& ccd_run, int& err, scalar_t* out_toi = nullptr) {
        scalar_t toi = scalar_t(1);
        smesh::SharedBuffer<scalar_t> vf_tois;
        smesh::SharedBuffer<scalar_t> ee_tois;

        finish_device_work();
        const auto start = std::chrono::steady_clock::now();
        if (is_vf) {
            err = ccd_run.ccd->narrow_phase_vf(toi, vf_tois, narrowphase_max_depth, narrowphase_tol, sccd::ToiOutput::Earliest);
        } else {
            err = ccd_run.ccd->narrow_phase_ee(toi, ee_tois, narrowphase_max_depth, narrowphase_tol, sccd::ToiOutput::Earliest);
        }
        finish_device_work();
        const auto stop = std::chrono::steady_clock::now();
        if (out_toi != nullptr) {
            // From the buffer, not the parameter: the two entry points disagreed
            // about whether they write it back, and reading the buffer is true of
            // both regardless.
            auto& buf = is_vf ? vf_tois : ee_tois;
            if (buf && buf->size() > 0) {
                auto host_toi = smesh::to_host(buf);
                *out_toi = host_toi->data()[0];
            } else {
                *out_toi = toi;
            }
        }
        static volatile scalar_t toi_sink;
        toi_sink = toi;
        return std::chrono::duration<double, std::milli>(stop - start).count();
    }

    template <typename T>
    smesh::SharedBuffer<T> vector_buffer(std::vector<T>& values) {
        return smesh::Buffer<T>::wrap(values.size(), values.data(), smesh::MEMORY_SPACE_HOST);
    }

    template <typename T, std::size_t N>
    smesh::SharedBuffer<T*> make_2d_buffer(std::array<std::vector<T>, N>& values,
                                           const smesh::ExecutionSpace execution_space) {
        std::vector<smesh::SharedBuffer<T>> buffers;
        buffers.reserve(N);
        for (std::vector<T>& value : values) {
            buffers.push_back(vector_buffer(value));
        }

        if (execution_space == smesh::EXECUTION_SPACE_DEVICE) {
            buffers = smesh::to_device(buffers);
        }
        return smesh::create_2d(buffers);
    }

    bool compute_query_toi(const bool is_vf,
                           QueryGeometry& query_geometry,
                           const smesh::ExecutionSpace execution_space,
                           std::vector<scalar_t>& sccd_toi,
                           double& query_narrow_ms) {
        sccd_toi.assign(query_geometry.q0.size(), scalar_t(1));
        query_narrow_ms = 0.0;

        if (execution_space == smesh::EXECUTION_SPACE_DEVICE) {
#if defined(SCCD_ENABLE_CUDA)
            smesh::SharedBuffer<idx_t> q0 = smesh::to_device(vector_buffer(query_geometry.q0));
            smesh::SharedBuffer<idx_t> q1 = smesh::to_device(vector_buffer(query_geometry.q1));
            smesh::SharedBuffer<scalar_t*> points0 = make_2d_buffer(query_geometry.points0, execution_space);
            smesh::SharedBuffer<scalar_t*> points1 = make_2d_buffer(query_geometry.points1, execution_space);
            smesh::SharedBuffer<scalar_t> toi = smesh::to_device(vector_buffer(sccd_toi));

            if (is_vf) {
                smesh::SharedBuffer<idx_t*> faces = make_2d_buffer(query_geometry.faces, execution_space);
                finish_device_work();
                const auto start = std::chrono::steady_clock::now();
                sccd::device::narrow_phase_vf(query_geometry.q0.size(),
                                                 q0->data(),
                                                 q1->data(),
                                                 points0->data(),
                                                 points1->data(),
                                                 1,
                                                 faces->data(),
                                                 scalar_t(1),
                                                 toi->data(),
                                                 narrowphase_max_depth,
                                                 narrowphase_tol,
                                                 sccd::ToiOutput::PerPair,
                                                 sccd::ToiMemory::Device);
                finish_device_work();
                const auto stop = std::chrono::steady_clock::now();
                query_narrow_ms = std::chrono::duration<double, std::milli>(stop - start).count();
            } else {
                smesh::SharedBuffer<idx_t*> edges = make_2d_buffer(query_geometry.edges, execution_space);
                finish_device_work();
                const auto start = std::chrono::steady_clock::now();
                sccd::device::narrow_phase_ee(query_geometry.q0.size(),
                                              q0->data(),
                                              q1->data(),
                                              points0->data(),
                                              points1->data(),
                                              1,
                                              edges->data(),
                                              scalar_t(1),
                                              toi->data(),
                                              narrowphase_max_depth,
                                              narrowphase_tol, sccd::ToiOutput::PerPair,
                                              sccd::ToiMemory::Device);
                finish_device_work();
                const auto stop = std::chrono::steady_clock::now();
                query_narrow_ms = std::chrono::duration<double, std::milli>(stop - start).count();
            }

            auto host_toi = smesh::to_host(toi);
            sccd_toi.assign(host_toi->data(), host_toi->data() + host_toi->size());
            return true;
#else
            std::cerr << "error: CUDA query narrowphase requested but SCCD was built without CUDA\n";
            return false;
#endif
        }

        scalar_t* points0[3] = {
            query_geometry.points0[0].data(), query_geometry.points0[1].data(), query_geometry.points0[2].data()};
        scalar_t* points1[3] = {
            query_geometry.points1[0].data(), query_geometry.points1[1].data(), query_geometry.points1[2].data()};
        const auto start = std::chrono::steady_clock::now();
        if (is_vf) {
            idx_t* faces[3] = {
                query_geometry.faces[0].data(), query_geometry.faces[1].data(), query_geometry.faces[2].data()};
            sccd::narrow_phase_vf<scalar_t, idx_t>(query_geometry.q0.size(),
                                                      query_geometry.q0.data(),
                                                      query_geometry.q1.data(),
                                                      points0,
                                                      points1,
                                                      1,
                                                      faces,
                                                      scalar_t(1),
                                                      sccd_toi.data(),
                                                      narrowphase_max_depth,
                                                      narrowphase_tol,
                                                      sccd::ToiOutput::PerPair);
        } else {
            idx_t* edges[2] = {query_geometry.edges[0].data(), query_geometry.edges[1].data()};
            sccd::narrow_phase_ee<scalar_t, idx_t>(query_geometry.q0.size(),
                                                   query_geometry.q0.data(),
                                                   query_geometry.q1.data(),
                                                   points0,
                                                   points1,
                                                   1,
                                                   edges,
                                                   scalar_t(1),
                                                   sccd_toi.data(),
                                                   narrowphase_max_depth,
                                                   narrowphase_tol,
                                                   sccd::ToiOutput::PerPair);
        }
        const auto stop = std::chrono::steady_clock::now();
        query_narrow_ms = std::chrono::duration<double, std::milli>(stop - start).count();
        return true;
    }

    bool write_case_outputs(const fs::path& dataset_dir,
                            const std::string& dataset,
                            const CaseFile& case_file,
                            const MeshPair& meshes,
                            const std::vector<std::int32_t>& c0,
                            const std::vector<std::int32_t>& c1,
                            const std::vector<idx_t>& q0,
                            QueryGeometry& query_geometry,
                            const std::vector<idx_t>& edge_id_map,
                            const ExpectedPairs& broad_expected,
                            const double prep_ms,
                            const double broad_ms,
                            const double narrow_ms,
                            const double narrow_ms_s1,
                            const scalar_t earliest_toi,
                            const smesh::ExecutionSpace execution_space,
                            BroadphaseResult& broadphase,
                            std::vector<double>& timings_ms) {
        const std::size_t narrow_queries =
            case_file.is_vf ? broadphase.v_overlap->size() : broadphase.e0_overlap->size();
        populate_broadphase_pairs(meshes, case_file.is_vf, broad_expected, edge_id_map, broadphase);

        std::vector<std::uint8_t> mma;
        const fs::path mma_path = dataset_dir / "mma_bool" / case_file.key / "mma_bool.uint8";
        if (fs::exists(mma_path) && !read_raw(mma_path, mma)) {
            return false;
        }

        std::vector<scalar_t> root_toi;
        const fs::path roots_dir = dataset_dir / "roots" / case_file.key;
        const fs::path root_path = roots_dir / "toi.float64";
        if (fs::exists(root_path) && !read_raw(root_path, root_toi)) {
            return false;
        }

        std::vector<scalar_t> sccd_toi;
        double query_narrow_ms = 0.0;
        if (!compute_query_toi(case_file.is_vf, query_geometry, execution_space, sccd_toi, query_narrow_ms)) {
            return false;
        }

        std::vector<std::uint8_t> fp(q0.size(), 0);
        std::vector<std::uint8_t> fn(q0.size(), 0);
        std::vector<std::uint8_t> fp_broad;
        std::vector<std::uint8_t> fn_broad(q0.size(), 0);
        std::vector<std::int32_t> fp_broad_c0;
        std::vector<std::int32_t> fp_broad_c1;
        std::vector<std::int32_t> fn_broad_c0;
        std::vector<std::int32_t> fn_broad_c1;


        // Signed error against the exact roots. Unsigned error would hide the
        // only failure that matters: a time of impact *after* the true one lets a
        // solver step through the contact, and is as bad as missing it. Early is
        // the safe direction and is reported separately as accuracy.
        std::uint64_t toi_n = 0;
        std::uint64_t toi_late = 0;
        double toi_max_late = 0.0;
        double toi_max_early = 0.0;
        std::vector<double> toi_early;
        toi_early.reserve(q0.size());

        std::uint64_t fp_count = 0;
        std::uint64_t fn_count = 0;
        for (std::size_t i = 0; i < q0.size(); ++i) {
            bool expected = false;
            if (i < mma.size()) {
                expected = mma[i] != 0;
            } else if (i < root_toi.size()) {
                // Bitwise, not std::isfinite: the roots file encodes "no
                // collision" as NaN, and -ffast-math folds isfinite to true,
                // which would turn every correct miss into a reported fn.
                expected = sccd::is_finite_bits(root_toi[i]);
            }

            const bool found = sccd_toi[i] < scalar_t(1);
            fp[i] = static_cast<std::uint8_t>(found && !expected);
            fn[i] = static_cast<std::uint8_t>(!found && expected);
            fp_count += fp[i];
            fn_count += fn[i];

            if (i < root_toi.size() && sccd::is_finite_bits(root_toi[i]) && found) {
                const double ref = static_cast<double>(root_toi[i]);
                const double got = static_cast<double>(sccd_toi[i]);
                ++toi_n;
                if (got > ref) {
                    ++toi_late;
                    if (got - ref > toi_max_late) toi_max_late = got - ref;
                } else {
                    const double early = ref - got;
                    toi_early.push_back(early);
                    if (early > toi_max_early) toi_max_early = early;
                }
            }

            const std::int64_t slot = broad_expected.index_of(pair_key(c0[i], c1[i]));
            const bool broad_found =
                slot >= 0 && broadphase.expected_found[static_cast<std::size_t>(slot)] != 0;
            if (!broad_found) {
                fn_broad[i] = 1;
                fn_broad_c0.push_back(c0[i]);
                fn_broad_c1.push_back(c1[i]);
            }
        }

        // The individual false-positive pairs are only materialised when asked
        // for: there can be tens of millions of them per case, nothing in the
        // repository reads the files, and writing them dominated the run.
        if (!broadphase.fp_c0.empty()) {
            fp_broad.assign(broadphase.fp_c0.size(), 1);
            fp_broad_c0 = broadphase.fp_c0;
            fp_broad_c1 = broadphase.fp_c1;
        }

        const std::uint64_t broad_fn_count = static_cast<std::uint64_t>(fn_broad_c0.size());
        const bool wrote = write_raw(roots_dir / "sccd_toi.float64", sccd_toi) &&
                           write_raw(roots_dir / "sccd_fp.uint8", fp) && write_raw(roots_dir / "sccd_fn.uint8", fn) &&
                           write_raw(roots_dir / "sccd_fp_broad.uint8", fp_broad) &&
                           write_raw(roots_dir / "sccd_fn_broad.uint8", fn_broad) &&
                           write_raw(roots_dir / "sccd_fp_broad_c0.int32", fp_broad_c0) &&
                           write_raw(roots_dir / "sccd_fp_broad_c1.int32", fp_broad_c1) &&
                           write_raw(roots_dir / "sccd_fn_broad_c0.int32", fn_broad_c0) &&
                           write_raw(roots_dir / "sccd_fn_broad_c1.int32", fn_broad_c1);
        if (fn_count != 0 || broad_fn_count != 0) {
            std::cerr << "error: false negatives in " << dataset << "/" << case_file.key << ": fn=" << fn_count
                      << " broad_fn=" << broad_fn_count << "\n";
            (void)append_missing_pairs_report(dataset_dir, dataset, case_file, c0, c1, fn, fn_broad);
            // The row is still written and the case still enters the timing
            // population. Returning here dropped both, and the cases that miss a
            // contact are the hardest ones, so every median and maximum was taken
            // over a sample biased towards the cases that worked -- invisibly,
            // since an absent row looks like a case the range never selected.
            // A missed collision is illegal rather than a data point, so this
            // also fails the run instead of warning on stderr.
            g_missed_collision = true;
        }

        timings_ms.push_back(narrow_ms);
        // The narrow-phase mode is read from the environment per call, so it is
        // recorded per row: a sweep runs the binary once per mode and the rows
        // stay distinguishable when the results are concatenated.
        // The earliest-impact call returns one number for the whole step, so a
        // miss there is not a per-query false negative -- it is a reported time
        // *after* the true earliest contact. SCCD's broad phase is a superset of
        // the reference's (broad_fn is 0 throughout), and its extra pairs carry no
        // real contact, so the smallest finite exact root is the truth to compare
        // against.
        double gt_earliest = 1.0;
        for (std::size_t i = 0; i < root_toi.size(); ++i) {
            if (sccd::is_finite_bits(root_toi[i])) {
                const double r = static_cast<double>(root_toi[i]);
                if (r < gt_earliest) gt_earliest = r;
            }
        }
        // The same kernel's answer over the curated queries, whose coordinates come
        // from the CSV, against its answer over the mesh, whose coordinates come
        // from the PLY. If those disagree the two paths are not being given the
        // same geometry, and gt_earliest is not a reference for the mesh path.
        double s1_min = 1.0;
        for (std::size_t i = 0; i < sccd_toi.size(); ++i) {
            const double v = static_cast<double>(sccd_toi[i]);
            if (v < s1_min) s1_min = v;
        }

        const int s0_late = (static_cast<double>(earliest_toi) > gt_earliest) ? 1 : 0;
        const double s0_margin = gt_earliest - static_cast<double>(earliest_toi);

        double toi_med_early = 0.0;
        if (!toi_early.empty()) {
            std::nth_element(toi_early.begin(), toi_early.begin() + toi_early.size() / 2, toi_early.end());
            toi_med_early = toi_early[toi_early.size() / 2];
        }

        std::cout << dataset << ',' << benchmark_mode_name(benchmark_execution_space()) << ','
                  // The broad phase is part of what produced the row. Without it
                  // a sweep that varies the strategy cannot be told apart, and
                  // the default is not self-evident.
                  << sccd::broadphase_strategy_name(sccd::broadphase_strategy_resolved()) << ','
                  << case_file.key << ',' << (case_file.is_vf ? "vf" : "ee") << ',' << narrow_queries
                  << ',' << prep_ms << ',' << broad_ms << ',' << narrow_ms << ',' << query_narrow_ms << ','
                  << fp_count << ',' << fn_count << ',' << broadphase.false_positives << ',' << broad_fn_count
                  << ',' << narrow_ms_s1 << ',' << toi_n << ',' << toi_late << ',' << toi_max_late << ','
                  << toi_max_early << ',' << toi_med_early << ',' << s0_late << ',' << s0_margin << ','
                  << static_cast<double>(earliest_toi) << ',' << gt_earliest << ',' << root_toi.size() << ','
                  << s1_min << '\n';
        return wrote;
    }

    /**
     * \brief The broad phase over the sub-steps Newton's detector is given.
     *
     * SCCD_BENCH_SUBSTEP_RADIUS=r splits the step's linear motion into
     * K = ceil(d / (0.425 r)) sub-intervals, d the largest vertex displacement of
     * the step: the count newton_bench.py --substep gives Newton at radius r, by
     * the same formula and the same rounding slack. A radius larger than the
     * motion gives K = 1, the whole step in one call.
     *
     * Each sub-interval gets what one Newton detection does: the structure is
     * built once (broad_phase_prep) and both queries are run on it, face-vertex
     * then edge-edge, whatever the type of the curated case, since Newton's
     * detection answers both at every step. The three are timed apart and the row
     * carries their sums over the K sub-intervals. Interpolating and uploading a
     * sub-interval's positions is not timed, as Newton's position upload is not.
     *
     * The narrow phase then runs on the sub-interval's candidates of both types,
     * as one call to the CCD's narrow_phase with the shared earliest time of
     * impact (NP EToI), and is timed apart as np_ms, summed over the K
     * sub-intervals. All K run, as Newton's K detections do; a solver would stop
     * at the first sub-interval with an impact. The step's time of impact is the
     * first sub-interval's that is below one, mapped to the step, and is checked
     * against the case's earliest exact root when the case ships roots: a later
     * one is reported as late and fails the run, as a missed pair does. After it,
     * the same candidates are answered once more with one time of impact per pair
     * (NP per-pair, no shared bound), timed apart as np_pair_ms.
     *
     * The case's own type is checked: a colliding pair (finite exact root, or
     * mma_bool without roots) counts as returned if any sub-interval returns it;
     * curated pairs that do not collide need not be returned, since a
     * sub-interval's boxes are tighter than the whole step's.
     */
    double substep_radius() {
        const char* env = std::getenv("SCCD_BENCH_SUBSTEP_RADIUS");
        return (env && env[0] != '\0') ? std::atof(env) : 0.0;
    }

    /// One detection on the current positions: prep, then both queries, each timed.
    BroadphaseResult run_broadphase_both(CCDRun& ccd_run, double& prep_ms, double& fv_ms, double& ee_ms) {
        BroadphaseResult result;
        const auto timed = [&](auto&& call, double& ms) {
            finish_device_work();
            const auto start = std::chrono::steady_clock::now();
            result.err = call();
            finish_device_work();
            ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
            return result.err == SCCD_SUCCESS;
        };
        if (prep_warmup() && (result.err = ccd_run.ccd->broad_phase_prep(ccd_run.points0, ccd_run.points1)) != SCCD_SUCCESS) {
            return result;
        }
        timed([&] { return ccd_run.ccd->broad_phase_prep(ccd_run.points0, ccd_run.points1); }, prep_ms) &&
            timed([&] { return ccd_run.ccd->broad_phase_fv_step(result.v_overlap, result.f_overlap); }, fv_ms) &&
            timed([&] { return ccd_run.ccd->broad_phase_ee_step(result.e0_overlap, result.e1_overlap); }, ee_ms);
        return result;
    }

    /// NP EToI over the latest candidates of both types; the earliest time of impact, from the buffers.
    int run_narrowphase_both(CCDRun& ccd_run, double& np_ms, scalar_t& toi) {
        scalar_t max_toi = scalar_t(1);
        smesh::SharedBuffer<scalar_t> vf_tois;
        smesh::SharedBuffer<scalar_t> ee_tois;
        finish_device_work();
        const auto start = std::chrono::steady_clock::now();
        const int err = ccd_run.ccd->narrow_phase(max_toi, vf_tois, ee_tois, narrowphase_max_depth, narrowphase_tol,
                                                  sccd::ToiOutput::Earliest);
        finish_device_work();
        np_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        // From the buffers, as time_narrowphase_zero_stride reads it: not every entry point writes
        // max_toi back.
        toi = std::min(max_toi, scalar_t(1));
        for (const auto* buf : {&vf_tois, &ee_tois}) {
            if (*buf && (*buf)->size() > 0) {
                toi = std::min(toi, smesh::to_host(*buf)->data()[0]);
            }
        }
        return err;
    }

    /// NP per-pair over the latest candidates of both types: one time of impact per candidate.
    int run_narrowphase_per_pair(CCDRun& ccd_run, double& ms) {
        scalar_t max_toi = scalar_t(1);
        smesh::SharedBuffer<scalar_t> vf_tois;
        smesh::SharedBuffer<scalar_t> ee_tois;
        finish_device_work();
        const auto start = std::chrono::steady_clock::now();
        const int err = ccd_run.ccd->narrow_phase(max_toi, vf_tois, ee_tois, narrowphase_max_depth, narrowphase_tol,
                                                  sccd::ToiOutput::PerPair);
        finish_device_work();
        ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        return err;
    }

    bool run_case_substepped(const fs::path& dataset_dir,
                             const std::string& dataset,
                             const CaseFile& case_file,
                             const MeshPair& meshes,
                             const std::vector<std::int32_t>& c0,
                             const std::vector<std::int32_t>& c1,
                             const std::vector<idx_t>& edge_id_map,
                             const ExpectedPairs& expected,
                             const smesh::ExecutionSpace execution_space,
                             CCDRun& ccd_run,
                             const double radius) {
        auto x0 = smesh::astype<scalar_t>(meshes.t0->points());
        auto x1 = smesh::astype<scalar_t>(meshes.t1->points());
        const ptrdiff_t n = meshes.t0->n_nodes();
        double d = 0.0;
        for (ptrdiff_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (int c = 0; c < 3; ++c) {
                const double u = x1->data()[c][i] - x0->data()[c][i];
                s += u * u;
            }
            d = std::max(d, std::sqrt(s));
        }
        const double cap = 0.85 * 0.5;  // VBD's displacement cap per detection, in units of r
        const int K = std::max(1, (int)std::ceil(d / (cap * radius) * (1.0 - 1e-9)));

        std::vector<std::uint8_t> found(expected.slots, 0);
        double prep_ms = 0.0, fv_ms = 0.0, ee_ms = 0.0, np_ms = 0.0, np_pair_ms = 0.0;
        double step_toi = 1.0;  // the step's earliest time of impact, in units of the step
        std::uint64_t returned_fv = 0, returned_ee = 0;
        for (int k = 0; k < K; ++k) {
            const scalar_t a = scalar_t(k) / scalar_t(K), b = scalar_t(k + 1) / scalar_t(K);
            auto p0 = smesh::create_host_buffer<scalar_t>(3, n);
            auto p1 = smesh::create_host_buffer<scalar_t>(3, n);
            for (int c = 0; c < 3; ++c) {
                const scalar_t* u = x0->data()[c];
                const scalar_t* v = x1->data()[c];
                for (ptrdiff_t i = 0; i < n; ++i) {
                    p0->data()[c][i] = u[i] + a * (v[i] - u[i]);
                    p1->data()[c][i] = (k + 1 == K) ? v[i] : u[i] + b * (v[i] - u[i]);
                }
            }
            if (execution_space == smesh::EXECUTION_SPACE_DEVICE) {
                ccd_run.points0 = smesh::to_device(p0);
                ccd_run.points1 = smesh::to_device(p1);
            } else {
                ccd_run.points0 = p0;
                ccd_run.points1 = p1;
            }
            double p = 0.0, f = 0.0, e = 0.0;
            BroadphaseResult r = run_broadphase_both(ccd_run, p, f, e);
            if (r.err != SCCD_SUCCESS) {
                std::cerr << "error: CCD broadphase failed for " << dataset << "/" << case_file.key
                          << " sub-step " << k << "\n";
                return false;
            }
            double q = 0.0;
            scalar_t toi = scalar_t(1);
            if (run_narrowphase_both(ccd_run, q, toi) != SCCD_SUCCESS) {
                std::cerr << "error: CCD narrowphase failed for " << dataset << "/" << case_file.key
                          << " sub-step " << k << "\n";
                return false;
            }
            double qp = 0.0;
            if (run_narrowphase_per_pair(ccd_run, qp) != SCCD_SUCCESS) {
                std::cerr << "error: CCD per-pair narrowphase failed for " << dataset << "/" << case_file.key
                          << " sub-step " << k << "\n";
                return false;
            }
            np_pair_ms += qp;
            if (step_toi >= 1.0 && toi < scalar_t(1)) {
                step_toi = (double(k) + double(toi)) / double(K);
            }
            prep_ms += p;
            fv_ms += f;
            ee_ms += e;
            np_ms += q;
            returned_fv += r.v_overlap->size();
            returned_ee += r.e0_overlap->size();
            populate_broadphase_pairs(meshes, case_file.is_vf, expected, edge_id_map, r);
            for (std::size_t s = 0; s < found.size(); ++s) found[s] |= r.expected_found[s];
        }

        std::vector<std::uint8_t> mma;
        const fs::path mma_path = dataset_dir / "mma_bool" / case_file.key / "mma_bool.uint8";
        if (fs::exists(mma_path) && !read_raw(mma_path, mma)) return false;
        std::vector<scalar_t> root_toi;
        const fs::path root_path = dataset_dir / "roots" / case_file.key / "toi.float64";
        if (fs::exists(root_path) && !read_raw(root_path, root_toi)) return false;

        std::uint64_t colliding = 0, missed = 0;
        double gt_earliest = std::numeric_limits<double>::quiet_NaN();
        for (std::size_t i = 0; i < c0.size(); ++i) {
            const bool collides = (i < root_toi.size()) ? sccd::is_finite_bits(root_toi[i])
                                                        : (i < mma.size() && mma[i] != 0);
            if (!collides) continue;
            ++colliding;
            if (i < root_toi.size() && !(double(root_toi[i]) >= gt_earliest)) {
                gt_earliest = double(root_toi[i]);
            }
            const std::int64_t slot = expected.index_of(pair_key(c0[i], c1[i]));
            if (slot < 0 || !found[(std::size_t)slot]) ++missed;
        }
        if (missed != 0) {
            std::cerr << "error: " << dataset << "/" << case_file.key << ": " << missed << " of " << colliding
                      << " colliding pairs not returned in any sub-step\n";
            g_missed_collision = true;
        }
        // Both query types answer the step, so their earliest bounds this case's earliest root.
        const bool late = std::isfinite(gt_earliest) && step_toi > gt_earliest;
        if (late) {
            std::cerr << "error: " << dataset << "/" << case_file.key << ": time of impact " << step_toi
                      << " after the earliest exact root " << gt_earliest << "\n";
            g_missed_collision = true;
        }
        std::cout << dataset << ',' << benchmark_mode_name(execution_space) << ','
                  << sccd::broadphase_strategy_name(sccd::broadphase_strategy_resolved()) << ',' << case_file.key
                  << ',' << (case_file.is_vf ? "vf" : "ee") << ',' << radius << ',' << d << ',' << K << ','
                  << prep_ms << ',' << fv_ms << ',' << ee_ms << ',' << returned_fv << ',' << returned_ee << ','
                  << colliding << ',' << missed << ',' << np_ms << ',' << std::setprecision(17) << step_toi << ','
                  << gt_earliest << std::setprecision(6) << ',' << (late ? 1 : 0) << ',' << np_pair_ms << '\n';
        return true;
    }

    bool run_case(const std::shared_ptr<smesh::Communicator>& comm,
                  const fs::path& dataset_dir,
                  const std::string& dataset,
                  const CaseFile& case_file,
                  std::vector<double>& timings_ms) {
        std::vector<std::int32_t> c0;
        std::vector<std::int32_t> c1;
        if (!read_raw(case_file.dir / "c0.int32", c0) || !read_raw(case_file.dir / "c1.int32", c1)) {
            return false;
        }

        MeshPair meshes;
        if (!load_mesh_pair(comm, dataset_dir, dataset, case_file.key, meshes)) {
            return false;
        }

        const fs::path trace_file = dataset_dir / "benchmark" / "traces" / (case_file.key + ".csv");
        std::error_code trace_ec;
        fs::create_directories(trace_file.parent_path(), trace_ec);
        if (trace_ec) {
            std::cerr << "error: failed to create " << trace_file.parent_path() << ": " << trace_ec.message() << "\n";
            return false;
        }
        setenv("SMESH_TRACE_FILE", trace_file.string().c_str(), 1);

        const ptrdiff_t n_nodes = meshes.t0->n_nodes();
        const ptrdiff_t n_edges = meshes.t0->edge_graph()->nnz();
        std::vector<idx_t> q0;
        std::vector<idx_t> q1;
        if (!normalize_pairs(c0, c1, case_file.is_vf, n_nodes, n_edges, q0, q1)) {
            return false;
        }

        QueryGeometry query_geometry;
        const fs::path query_file = query_path(dataset_dir, case_file.key);
        if (!read_query_geometry(dataset_dir, case_file.key, case_file.is_vf,
                                 query_geometry)) {
            return false;
        }
        if (query_geometry.q0.size() != q0.size()) {
            std::cerr << "error: query count mismatch for " << query_file << "\n";
            return false;
        }

        std::vector<idx_t> edge_id_map;
        if (!case_file.is_vf && !make_benchmark_edge_id_map(meshes.t0, edge_id_map)) {
            return false;
        }

        const smesh::ExecutionSpace execution_space = benchmark_execution_space();
        CCDRun ccd_run = make_ccd_run(meshes, execution_space);
        ExpectedPairs broad_expected;
        broad_expected.build(c0, c1);
        const bool warmup_first_case = timings_ms.empty();
        if (warmup_first_case && substep_radius() > 0.0) {
            double p, f, e, q;  // both queries and the narrow phase run on every sub-step: all are warmed up
            scalar_t toi;
            if (run_broadphase_both(ccd_run, p, f, e).err != SCCD_SUCCESS) {
                std::cerr << "error: CCD broadphase warmup failed for " << dataset << "/" << case_file.key << "\n";
                return false;
            }
            if (run_narrowphase_both(ccd_run, q, toi) != SCCD_SUCCESS ||
                run_narrowphase_per_pair(ccd_run, q) != SCCD_SUCCESS) {
                std::cerr << "error: CCD narrowphase warmup failed for " << dataset << "/" << case_file.key << "\n";
                return false;
            }
        } else if (warmup_first_case) {
            BroadphaseResult warmup = run_broadphase(case_file.is_vf, ccd_run);
            if (warmup.err != SCCD_SUCCESS) {
                std::cerr << "error: CCD broadphase warmup failed for " << dataset << "/" << case_file.key << "\n";
                return false;
            }
        }
        if (const double radius = substep_radius(); radius > 0.0) {
            timings_ms.push_back(0.0);  // marks the warm-up as done
            return run_case_substepped(dataset_dir, dataset, case_file, meshes, c0, c1, edge_id_map,
                                       broad_expected, execution_space, ccd_run, radius);
        }
        BroadphaseResult broadphase = run_broadphase(case_file.is_vf, ccd_run);
        if (broadphase.err != SCCD_SUCCESS) {
            std::cerr << "error: CCD broadphase failed for " << dataset << "/" << case_file.key << "\n";
            return false;
        }
        const double prep_ms = broadphase.prep_elapsed_ms;
        const double broad_ms = broadphase.elapsed_ms;
        int narrow_err = SCCD_SUCCESS;
        if (warmup_first_case) {
            time_narrowphase_zero_stride(case_file.is_vf, ccd_run, narrow_err);
            if (narrow_err == SCCD_SUCCESS) {
                time_narrowphase_per_query(case_file.is_vf, ccd_run, narrow_err);
            }
            if (narrow_err != SCCD_SUCCESS) {
                std::cerr << "error: CCD narrowphase warmup failed for " << dataset << "/" << case_file.key << "\n";
                return false;
            }
        }
        narrow_err = SCCD_SUCCESS;
        scalar_t earliest_toi = scalar_t(1);
        const double narrow_ms =
            time_narrowphase_zero_stride(case_file.is_vf, ccd_run, narrow_err, &earliest_toi);
        if (narrow_err != SCCD_SUCCESS) {
            std::cerr << "error: CCD narrowphase failed for " << dataset << "/" << case_file.key << "\n";
            return false;
        }

        narrow_err = SCCD_SUCCESS;
        const double narrow_ms_s1 = time_narrowphase_per_query(case_file.is_vf, ccd_run, narrow_err);
        if (narrow_err != SCCD_SUCCESS) {
            std::cerr << "error: CCD per-query narrowphase failed for " << dataset << "/" << case_file.key
                      << "\n";
            return false;
        }

        return write_case_outputs(dataset_dir,
                                  dataset,
                                  case_file,
                                  meshes,
                                  c0,
                                  c1,
                                  q0,
                                  query_geometry,
                                  edge_id_map,
                                  broad_expected,
                                  prep_ms,
                                  broad_ms,
                                  narrow_ms,
                                  narrow_ms_s1,
                                  earliest_toi,
                                  execution_space,
                                  broadphase,
                                  timings_ms);
    }

}  // namespace

// The one definition of the result schema. bench.sh asks for it with --header.
static constexpr const char* kCsvHeader =
    "dataset,mode,broadphase,case,type,queries,prep_ms,broad_ms,narrow_ms,query_narrow_ms,fp,fn,broad_fp,broad_fn,"
    "narrow_ms_s1,toi_n,toi_late,toi_max_late,toi_max_early,toi_med_early,s0_late,s0_margin,"
    "s0_toi,gt_earliest,root_n,s1_min";

int main(int argc, char** argv) {
    auto ctx = smesh::initialize(argc, argv);
#if defined(SCCD_ENABLE_CUDA)
    // The pipeline's cached device memory is freed before the context, as chipStar needs: an
    // smesh without smesh::at_context_teardown does not do it (sccd_broadphase.cuh).
    struct ReleaseCachedMemory {
        ~ReleaseCachedMemory() { sccd::device::release_cached_memory(); }
    } release_cached_memory_before_context;
#endif
    // --header prints the CSV schema and exits. A consumer that has to know the
    // column names should ask for them rather than keep its own copy: this file
    // and benchmark/scripts/bench.sh disagreed for long enough that every toi_*
    // accuracy column was being dropped from the report unnamed.
    if (argc == 2 && std::string(argv[1]) == "--header") {
        std::cout << kCsvHeader << "\n";
        return EXIT_SUCCESS;
    }

    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " <data-dir> <dataset> [<dataset> ...]\n";
        std::cerr << "       " << argv[0] << " --header\n";
        return EXIT_FAILURE;
    }

    int SCCD_MAX_DEPTH = narrowphase_max_depth;
    SCCD_READ_ENV(SCCD_MAX_DEPTH, atoi);
    narrowphase_max_depth = SCCD_MAX_DEPTH;

    scalar_t SCCD_TOL = narrowphase_tol;
    SCCD_READ_ENV(SCCD_TOL, atof);
    narrowphase_tol = SCCD_TOL;

    const fs::path data_dir = argv[1];
    bool ok = true;
    const bool using_global_missing_pairs_report = std::getenv("SCCD_MISSING_PAIRS_CSV") != nullptr;
    if (using_global_missing_pairs_report) {
        ok = initialize_missing_pairs_report(data_dir) && ok;
    }
    if (substep_radius() > 0.0) {
        std::cout << "dataset,mode,broadphase,case,type,radius,max_disp,substeps,prep_ms,fv_ms,ee_ms,"
                     "returned_fv,returned_ee,colliding,missed,np_ms,toi,gt_earliest,late,np_pair_ms\n";
    } else {
        std::cout << kCsvHeader << "\n";
    }
    for (int i = 2; i < argc; ++i) {
        const std::string dataset = argv[i];
        const fs::path dataset_dir = data_dir / dataset;
        std::vector<double> vf_timings;
        std::vector<double> ee_timings;

        if (!using_global_missing_pairs_report) {
            ok = initialize_missing_pairs_report(dataset_dir) && ok;
        }
        for (const CaseFile& case_file : scan_cases(dataset_dir / "boxes")) {
            ok = run_case(
                     ctx->communicator(), dataset_dir, dataset, case_file, case_file.is_vf ? vf_timings : ee_timings) &&
                 ok;
        }

        if (substep_radius() > 0.0) {
            continue;  // the per-step timing files belong to the whole-step run
        }
        const fs::path out_dir = dataset_dir / "benchmark";
        ok = write_raw(out_dir / (dataset + "-vf.float64"), vf_timings) && ok;
        ok = write_raw(out_dir / (dataset + "-ee.float64"), ee_timings) && ok;
    }

    if (g_missed_collision) {
        std::cerr << "error: at least one case reported a missed pair or a missed "
                     "collision; see the warnings above and the missing-pairs report\n";
    }
    return (ok && !g_missed_collision) ? EXIT_SUCCESS : EXIT_FAILURE;
}
