#include "engine.h"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

template <class T>
inline void do_not_optimize(T const& value) {
    asm volatile("" : : "r,m"(value) : "memory");
}

std::vector<uint8_t> read_bytes(const std::string& path) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f) {
        std::fprintf(stderr, "Failed to open fixture: %s\n", path.c_str());
        std::exit(1);
    }
    std::streamsize sz = f.tellg();
    f.seekg(0, std::ios::beg);
    std::vector<uint8_t> buf(static_cast<size_t>(sz));
    if (sz > 0 && !f.read(reinterpret_cast<char*>(buf.data()), sz)) {
        std::fprintf(stderr, "Failed to read fixture: %s\n", path.c_str());
        std::exit(1);
    }
    return buf;
}

std::vector<Point2D> read_points_bin(const std::string& path) {
    auto bytes = read_bytes(path);
    if (bytes.size() < 8) std::exit(1);
    uint64_t count = 0;
    std::memcpy(&count, bytes.data(), 8);
    if (bytes.size() != 8 + count * 16) {
        std::fprintf(stderr, "Corrupt points fixture: %s\n", path.c_str());
        std::exit(1);
    }
    std::vector<Point2D> pts(count);
    std::memcpy(pts.data(), bytes.data() + 8, count * 16);
    return pts;
}

std::vector<Box2D> read_boxes_bin(const std::string& path) {
    auto bytes = read_bytes(path);
    if (bytes.size() < 8) std::exit(1);
    uint64_t count = 0;
    std::memcpy(&count, bytes.data(), 8);
    if (bytes.size() != 8 + count * 32) {
        std::fprintf(stderr, "Corrupt boxes fixture: %s\n", path.c_str());
        std::exit(1);
    }
    std::vector<Box2D> boxes(count);
    std::memcpy(boxes.data(), bytes.data() + 8, count * 32);
    return boxes;
}

struct OwnedWkbList {
    std::vector<std::vector<uint8_t>> storage;
    std::vector<ByteSlice> slices;

    WkbList view() const { return WkbList{slices.data(), slices.size()}; }
};

OwnedWkbList read_wkb_list(const std::string& path) {
    auto bytes = read_bytes(path);
    size_t off = 0;
    if (bytes.size() < 8) std::exit(1);
    uint64_t count = 0;
    std::memcpy(&count, bytes.data() + off, 8);
    off += 8;
    OwnedWkbList out;
    out.storage.reserve(count);
    out.slices.reserve(count);
    for (uint64_t i = 0; i < count; ++i) {
        uint64_t len = 0;
        std::memcpy(&len, bytes.data() + off, 8);
        off += 8;
        out.storage.emplace_back(bytes.begin() + static_cast<ptrdiff_t>(off),
                                 bytes.begin() + static_cast<ptrdiff_t>(off + len));
        off += len;
    }
    for (const auto& v : out.storage) {
        out.slices.push_back(ByteSlice{v.data(), v.size()});
    }
    return out;
}

inline ByteSlice as_slice(const std::vector<uint8_t>& v) { return ByteSlice{v.data(), v.size()}; }

struct OwnedFixtures {
    std::vector<uint8_t> dense_poly_wkt;
    std::vector<uint8_t> dense_poly_wkb;
    std::vector<uint8_t> mc_wkt;
    std::vector<uint8_t> mc_wkb;

    std::vector<Point2D> query_pts_100k;
    std::vector<Point2D> query_pts_400k;

    std::vector<uint8_t> overlay_a_wkb;
    std::vector<uint8_t> overlay_b_wkb;
    std::vector<uint8_t> union_batch_wkb;
    std::vector<uint8_t> dense_line_wkb;
    std::vector<uint8_t> buffer_poly_wkb;

    std::vector<uint8_t> sites_2k_wkb;
    std::vector<uint8_t> sites_10k_wkb;

    std::vector<Box2D> str_items_boxes;
    std::vector<Box2D> str_queries_boxes;

    OwnedWkbList invalid_wkbs;
    OwnedWkbList mixed_valid_wkbs;
    OwnedWkbList mt_buf_wkbs;

    std::vector<uint8_t> dist_a_wkb;
    std::vector<uint8_t> dist_b_wkb;
    std::vector<uint8_t> hausdorff_a_wkb;
    std::vector<uint8_t> hausdorff_b_wkb;
    OwnedWkbList polygonize_wkbs;
    OwnedWkbList pred_poly_wkbs;

    FixturePack pack() const {
        return FixturePack{
            as_slice(dense_poly_wkt),
            as_slice(dense_poly_wkb),
            as_slice(mc_wkt),
            as_slice(mc_wkb),
            query_pts_100k.data(),
            query_pts_100k.size(),
            query_pts_400k.data(),
            query_pts_400k.size(),
            as_slice(overlay_a_wkb),
            as_slice(overlay_b_wkb),
            as_slice(union_batch_wkb),
            as_slice(dense_line_wkb),
            as_slice(buffer_poly_wkb),
            as_slice(sites_2k_wkb),
            as_slice(sites_10k_wkb),
            str_items_boxes.data(),
            str_items_boxes.size(),
            str_queries_boxes.data(),
            str_queries_boxes.size(),
            invalid_wkbs.view(),
            mixed_valid_wkbs.view(),
            mt_buf_wkbs.view(),
            as_slice(dist_a_wkb),
            as_slice(dist_b_wkb),
            as_slice(hausdorff_a_wkb),
            as_slice(hausdorff_b_wkb),
            polygonize_wkbs.view(),
            pred_poly_wkbs.view(),
        };
    }
};

OwnedFixtures load_fixtures(const std::string& dir) {
    auto fpath = [&](const std::string& name) { return dir + "/" + name; };
    OwnedFixtures f;
    f.dense_poly_wkt = read_bytes(fpath("dense_poly.wkt"));
    f.dense_poly_wkb = read_bytes(fpath("dense_poly.wkb"));
    f.mc_wkt = read_bytes(fpath("multi_collection.wkt"));
    f.mc_wkb = read_bytes(fpath("multi_collection.wkb"));

    f.query_pts_100k = read_points_bin(fpath("query_points_100k.bin"));
    f.query_pts_400k = read_points_bin(fpath("query_points_400k.bin"));

    f.overlay_a_wkb = read_bytes(fpath("overlay_poly_a.wkb"));
    f.overlay_b_wkb = read_bytes(fpath("overlay_poly_b.wkb"));
    f.union_batch_wkb = read_bytes(fpath("union_batch.wkb"));
    f.dense_line_wkb = read_bytes(fpath("dense_linestring.wkb"));
    f.buffer_poly_wkb = read_bytes(fpath("buffer_poly.wkb"));

    f.sites_2k_wkb = read_bytes(fpath("sites_2k.wkb"));
    f.sites_10k_wkb = read_bytes(fpath("sites_10k.wkb"));

    f.str_items_boxes = read_boxes_bin(fpath("strtree_items_50k.bin"));
    f.str_queries_boxes = read_boxes_bin(fpath("strtree_queries_50k.bin"));

    f.invalid_wkbs = read_wkb_list(fpath("invalid_polys_batch.wkb_list"));
    f.mixed_valid_wkbs = read_wkb_list(fpath("mixed_valid_batch.wkb_list"));
    f.mt_buf_wkbs = read_wkb_list(fpath("mt_buffer_batch.wkb_list"));

    f.dist_a_wkb = read_bytes(fpath("dist_poly_a.wkb"));
    f.dist_b_wkb = read_bytes(fpath("dist_poly_b.wkb"));
    f.hausdorff_a_wkb = read_bytes(fpath("hausdorff_line_a.wkb"));
    f.hausdorff_b_wkb = read_bytes(fpath("hausdorff_line_b.wkb"));
    f.polygonize_wkbs = read_wkb_list(fpath("polygonize_lines.wkb_list"));
    f.pred_poly_wkbs = read_wkb_list(fpath("pred_poly_batch.wkb_list"));
    return f;
}

class ReusableBarrier {
public:
    explicit ReusableBarrier(size_t count) : total_(count), waiting_(0), generation_(0) {}

    void wait() {
        std::unique_lock<std::mutex> lock(mu_);
        size_t gen = generation_;
        if (++waiting_ == total_) {
            waiting_ = 0;
            ++generation_;
            cv_.notify_all();
        } else {
            cv_.wait(lock, [this, gen]() { return generation_ != gen; });
        }
    }

private:
    size_t total_;
    size_t waiting_;
    size_t generation_;
    std::mutex mu_;
    std::condition_variable cv_;
};

struct alignas(64) ThreadSlot {
    int64_t hits = 0;
    uint64_t weighted = 0;
};

struct Config {
    std::string engine = "cpp";
    std::string fixtures_dir;
    bool smoke = false;
    int warmup_override = -1;
    int samples_override = -1;
    std::string filter;
};

struct WorkloadSpec {
    const char* name;
    const char* category;
    OpId op;
    uint64_t ops_per_call;
    int full_iters;
    int full_samples;
    WorkloadParams params;
    const char* meta;
};

// Single authoritative workload registry shared identically by C++ and Rust engines.
const WorkloadSpec WORKLOADS[] = {
    // 1. I/O (8)
    {"io_wkt_parse_dense_poly", "io", OP_IO_WKT_PARSE_DENSE_POLY, 1, 5, 18, {}, "14k_vert_poly"},
    {"io_wkt_write_dense_poly", "io", OP_IO_WKT_WRITE_DENSE_POLY, 1, 5, 18, {}, "exact_wkt_fnv1a"},
    {"io_wkb_parse_dense_poly", "io", OP_IO_WKB_PARSE_DENSE_POLY, 1, 50, 21, {}, "14k_vert_poly"},
    {"io_wkb_write_dense_poly", "io", OP_IO_WKB_WRITE_DENSE_POLY, 1, 50, 21, {}, "exact_wkb_fnv1a"},
    {"io_wkt_parse_collection", "io", OP_IO_WKT_PARSE_COLLECTION, 1, 5, 18, {}, "700_geoms"},
    {"io_wkt_write_collection", "io", OP_IO_WKT_WRITE_COLLECTION, 1, 5, 18, {}, "exact_wkt_fnv1a"},
    {"io_wkb_parse_collection", "io", OP_IO_WKB_PARSE_COLLECTION, 1, 50, 21, {}, "700_geoms"},
    {"io_wkb_write_collection", "io", OP_IO_WKB_WRITE_COLLECTION, 1, 50, 21, {}, "exact_wkb_fnv1a"},

    // 2. Predicates (8)
    {"pred_prepared_build_dense", "predicates", OP_PRED_PREPARED_BUILD_DENSE, 1, 5, 18, {}, "prepare_plus_pia_index"},
    {"pred_prepared_intersects_100k", "predicates", OP_PRED_PREPARED_INTERSECTS_100K, 100000, 1, 18, {}, "100k_pts_vs_14k_poly"},
    {"pred_prepared_contains_100k", "predicates", OP_PRED_PREPARED_CONTAINS_100K, 100000, 1, 18, {}, "100k_pts_vs_14k_poly"},
    {"pred_prepared_contains_xy_100k", "predicates", OP_PRED_PREPARED_CONTAINS_XY_100K, 100000, 1, 18, {}, "100k_xy_vs_14k_poly"},
    {"pred_unprepared_intersects_500", "predicates", OP_PRED_UNPREPARED_INTERSECTS_500, 500, 1, 15, {0.0, {}, 0, 500}, "500_pts_vs_14k_poly"},
    {"pred_unprepared_contains_500", "predicates", OP_PRED_UNPREPARED_CONTAINS_500, 500, 1, 15, {0.0, {}, 0, 500}, "500_pts_vs_14k_poly"},
    {"pred_relate_poly_poly", "predicates", OP_PRED_RELATE_POLY_POLY, 1, 5, 18, {}, "3.6k_x_3.6k_de9im"},
    {"pred_prepared_poly_intersects_batch", "predicates", OP_PRED_PREPARED_POLY_INTERSECTS_BATCH, 200, 5, 18, {}, "200_polys_vs_14k_poly"},

    // 3. Overlay (4)
    {"overlay_intersection", "overlay", OP_OVERLAY_INTERSECTION, 1, 5, 18, {}, "3.6k_x_3.6k_polys"},
    {"overlay_difference", "overlay", OP_OVERLAY_DIFFERENCE, 1, 5, 18, {}, "3.6k_x_3.6k_polys"},
    {"overlay_unary_union", "overlay", OP_OVERLAY_UNARY_UNION, 1, 1, 15, {}, "200_overlapping_polys"},
    {"overlay_clip_by_rect", "overlay", OP_OVERLAY_CLIP_BY_RECT, 1, 10, 18, {0.0, {200.0, 200.0, 800.0, 800.0}, 0, 0}, "14k_poly_clip_rect"},

    // 4. Buffer (3)
    {"buffer_linestring_pos", "buffer", OP_BUFFER_LINESTRING_POS, 1, 1, 15, {2.5, {}, 8, 0}, "2k_line_w2.5_q8"},
    {"buffer_polygon_pos", "buffer", OP_BUFFER_POLYGON_POS, 1, 5, 18, {3.0, {}, 8, 0}, "1.9k_poly_w+3.0_q8"},
    {"buffer_polygon_neg", "buffer", OP_BUFFER_POLYGON_NEG, 1, 5, 18, {-2.0, {}, 8, 0}, "1.9k_poly_w-2.0_q8"},

    // 5. Distance (3)
    {"dist_polygon_pair", "distance", OP_DIST_POLYGON_PAIR, 1, 5, 18, {}, "2k_x_2k_disjoint_polys"},
    {"dist_indexed_polygon_pair", "distance", OP_DIST_INDEXED_POLYGON_PAIR, 1, 5, 18, {}, "2k_x_2k_indexed_facet"},
    {"dist_hausdorff_linestrings", "distance", OP_DIST_HAUSDORFF_LINESTRINGS, 1, 1, 15, {}, "1k_x_1k_lines"},

    // 6. Simplify (2)
    {"simplify_dp_dense_poly", "simplify", OP_SIMPLIFY_DP_DENSE_POLY, 1, 10, 18, {2.0, {}, 0, 0}, "14k_poly_dp_tol2"},
    {"simplify_tp_dense_poly", "simplify", OP_SIMPLIFY_TP_DENSE_POLY, 1, 5, 18, {2.0, {}, 0, 0}, "14k_poly_tp_tol2"},

    // 7. Construction (3)
    {"hull_convex_10k", "construction", OP_HULL_CONVEX_10K, 10000, 10, 18, {}, "10k_sites_convex"},
    {"hull_concave_2k", "construction", OP_HULL_CONCAVE_2K, 2000, 1, 15, {0.15, {}, 0, 0}, "2k_sites_ratio0.15"},
    {"construct_polygonize_grid", "construction", OP_CONSTRUCT_POLYGONIZE_GRID, 840, 5, 18, {}, "840_segs_400_faces"},

    // 8. Triangulation (4)
    {"tri_delaunay_2k", "triangulation", OP_TRI_DELAUNAY_2K, 2000, 3, 18, {0.0, {}, 0, 0}, "2k_sites_triangles"},
    {"tri_delaunay_10k", "triangulation", OP_TRI_DELAUNAY_10K, 10000, 1, 15, {0.0, {}, 0, 0}, "10k_sites_triangles"},
    {"tri_voronoi_2k", "triangulation", OP_TRI_VORONOI_2K, 2000, 1, 18, {0.0, {}, 0, 0}, "2k_sites_cells"},
    {"tri_voronoi_10k", "triangulation", OP_TRI_VORONOI_10K, 10000, 1, 15, {0.0, {}, 0, 0}, "10k_sites_cells"},

    // 9. Spatial Index (3)
    {"strtree_build_50k", "spatial_index", OP_STRTREE_BUILD_50K, 50000, 1, 18, {0.0, {}, 10, 0}, "50k_items_cap10"},
    {"strtree_query_50k", "spatial_index", OP_STRTREE_QUERY_50K, 50000, 1, 18, {}, "50k_queries_vs_50k_items"},
    {"strtree_nearest_10k", "spatial_index", OP_STRTREE_NEAREST_10K, 10000, 1, 18, {0.0, {}, 0, 10000}, "10k_nn_vs_50k_items"},

    // 10. Validation (3)
    {"valid_is_valid_complex", "validation", OP_VALID_IS_VALID_COMPLEX, 1, 5, 18, {}, "14k_valid_poly"},
    {"valid_is_valid_mixed_batch", "validation", OP_VALID_IS_VALID_MIXED_BATCH, 100, 5, 18, {}, "50_valid_50_invalid_polys"},
    {"valid_make_valid_batch", "validation", OP_VALID_MAKE_VALID_BATCH, 100, 1, 15, {}, "100_invalid_repaired"},
};

void emit_result(
    const char* engine_name,
    const std::string& name,
    const std::string& category,
    uint64_t ops_per_call,
    int iters_per_sample,
    const std::vector<uint64_t>& samples_ns,
    const EngineChecksum& cs,
    const std::string& meta
) {
    std::ostringstream os;
    os << "{\"name\":\"" << name << "\""
       << ",\"category\":\"" << category << "\""
       << ",\"engine\":\"" << engine_name << "\""
       << ",\"ops_per_call\":" << ops_per_call
       << ",\"iters_per_sample\":" << iters_per_sample
       << ",\"samples_ns\":[";
    for (size_t i = 0; i < samples_ns.size(); ++i) {
        if (i) os << ',';
        os << samples_ns[i];
    }
    os << "],\"checksum_i64\":" << cs.i64
       << ",\"checksum_u64\":" << cs.u64
       << ",\"checksum_f64\":" << std::setprecision(15) << cs.f64
       << ",\"meta\":\"" << meta << "\"}\n";
    std::cout << os.str() << std::flush;
}

void run_mt_prepared_contains(
    const Config& cfg,
    const EngineVTable* vt,
    void* state,
    size_t total_pts
) {
    for (int n_threads : {1, 4, 8}) {
        std::string bname = "mt_prepared_contains_" + std::to_string(n_threads) + "t";
        if (!cfg.filter.empty() && bname.find(cfg.filter) == std::string::npos) {
            continue;
        }
        int warmup = cfg.smoke ? 1 : 3;
        int samples = cfg.smoke ? 2 : 15;
        if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
        if (cfg.samples_override >= 0) samples = cfg.samples_override;

        if (n_threads == 1) {
            void* worker = vt->mt_prep_worker_create(state, 0, total_pts);
            int64_t hits = 0;
            uint64_t weighted = 0;
            vt->mt_prep_worker_run(worker, &hits, &weighted);
            EngineChecksum cs{hits, weighted, 0.0};

            for (int w = 0; w < warmup; ++w) {
                vt->mt_prep_worker_run(worker, &hits, &weighted);
                do_not_optimize(hits);
                do_not_optimize(weighted);
            }

            std::vector<uint64_t> times_ns;
            times_ns.reserve(static_cast<size_t>(samples));
            for (int s = 0; s < samples; ++s) {
                auto t0 = Clock::now();
                vt->mt_prep_worker_run(worker, &hits, &weighted);
                do_not_optimize(hits);
                do_not_optimize(weighted);
                auto t1 = Clock::now();
                times_ns.push_back(static_cast<uint64_t>(
                    std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
            }
            vt->mt_prep_worker_destroy(worker);
            emit_result(vt->name, bname, "multithreaded", total_pts, 1, times_ns, cs, "400k_pts_1t");
            continue;
        }

        std::atomic<bool> stop{false};
        ReusableBarrier start_bar(static_cast<size_t>(n_threads) + 1);
        ReusableBarrier end_bar(static_cast<size_t>(n_threads) + 1);
        std::vector<ThreadSlot> slots(static_cast<size_t>(n_threads));

        std::vector<std::thread> workers;
        workers.reserve(static_cast<size_t>(n_threads));
        for (int tid = 0; tid < n_threads; ++tid) {
            workers.emplace_back([&, tid]() {
                const size_t lo = (total_pts * static_cast<size_t>(tid)) / static_cast<size_t>(n_threads);
                const size_t hi = (total_pts * static_cast<size_t>(tid + 1)) / static_cast<size_t>(n_threads);
                void* worker = vt->mt_prep_worker_create(state, lo, hi);
                while (true) {
                    start_bar.wait();
                    if (stop.load(std::memory_order_relaxed)) break;
                    int64_t hits = 0;
                    uint64_t weighted = 0;
                    vt->mt_prep_worker_run(worker, &hits, &weighted);
                    slots[static_cast<size_t>(tid)].hits = hits;
                    slots[static_cast<size_t>(tid)].weighted = weighted;
                    end_bar.wait();
                }
                vt->mt_prep_worker_destroy(worker);
            });
        }

        auto run_once = [&]() -> EngineChecksum {
            start_bar.wait();
            end_bar.wait();
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (int tid = 0; tid < n_threads; ++tid) {
                hits += slots[static_cast<size_t>(tid)].hits;
                weighted += slots[static_cast<size_t>(tid)].weighted;
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return EngineChecksum{hits, weighted, 0.0};
        };

        EngineChecksum cs = run_once();
        for (int w = 0; w < warmup; ++w) (void)run_once();

        std::vector<uint64_t> times_ns;
        times_ns.reserve(static_cast<size_t>(samples));
        for (int s = 0; s < samples; ++s) {
            auto t0 = Clock::now();
            start_bar.wait();
            end_bar.wait();
            auto t1 = Clock::now();
            int64_t sink = 0;
            for (int tid = 0; tid < n_threads; ++tid) sink += slots[static_cast<size_t>(tid)].hits;
            do_not_optimize(sink);
            times_ns.push_back(static_cast<uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
        }

        stop.store(true, std::memory_order_relaxed);
        start_bar.wait();
        for (auto& th : workers) th.join();

        emit_result(vt->name, bname, "multithreaded", total_pts, 1, times_ns, cs,
                    "400k_pts_" + std::to_string(n_threads) + "t");
    }
}

void run_mt_buffer_batch(
    const Config& cfg,
    const EngineVTable* vt,
    void* state,
    size_t n_items
) {
    constexpr double kWidth = 2.0;
    constexpr int32_t kQuadSegs = 8;

    for (int n_threads : {1, 4, 8}) {
        std::string bname = "mt_buffer_batch_" + std::to_string(n_threads) + "t";
        if (!cfg.filter.empty() && bname.find(cfg.filter) == std::string::npos) {
            continue;
        }
        int warmup = cfg.smoke ? 1 : 3;
        int samples = cfg.smoke ? 2 : 15;
        if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
        if (cfg.samples_override >= 0) samples = cfg.samples_override;

        if (n_threads == 1) {
            void* worker = vt->mt_buf_worker_create(state);
            int64_t total_coords = 0;
            double total_area = 0.0;
            for (size_t i = 0; i < n_items; ++i) {
                int64_t c = 0;
                double a = 0.0;
                (void)vt->mt_buf_worker_run_item(worker, i, kWidth, kQuadSegs, 1, &c, &a);
                total_coords += c;
                total_area += a;
            }
            EngineChecksum cs{total_coords, 0, total_area};

            for (int w = 0; w < warmup; ++w) {
                for (size_t i = 0; i < n_items; ++i) {
                    uint64_t sink =
                        vt->mt_buf_worker_run_item(worker, i, kWidth, kQuadSegs, 0, nullptr, nullptr);
                    do_not_optimize(sink);
                }
            }

            std::vector<uint64_t> times_ns;
            times_ns.reserve(static_cast<size_t>(samples));
            for (int s = 0; s < samples; ++s) {
                auto t0 = Clock::now();
                for (size_t i = 0; i < n_items; ++i) {
                    uint64_t sink =
                        vt->mt_buf_worker_run_item(worker, i, kWidth, kQuadSegs, 0, nullptr, nullptr);
                    do_not_optimize(sink);
                }
                auto t1 = Clock::now();
                times_ns.push_back(static_cast<uint64_t>(
                    std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
            }
            vt->mt_buf_worker_destroy(worker);
            emit_result(vt->name, bname, "multithreaded", n_items, 1, times_ns, cs, "64_geoms_1t");
            continue;
        }

        std::atomic<bool> stop{false};
        std::atomic<bool> collect_verify{false};
        std::atomic<size_t> next_idx{0};
        ReusableBarrier start_bar(static_cast<size_t>(n_threads) + 1);
        ReusableBarrier end_bar(static_cast<size_t>(n_threads) + 1);
        std::vector<int64_t> item_coords(n_items, 0);
        std::vector<double> item_areas(n_items, 0.0);

        std::vector<std::thread> workers;
        workers.reserve(static_cast<size_t>(n_threads));
        for (int tid = 0; tid < n_threads; ++tid) {
            workers.emplace_back([&]() {
                void* worker = vt->mt_buf_worker_create(state);
                while (true) {
                    start_bar.wait();
                    if (stop.load(std::memory_order_relaxed)) break;
                    bool verify = collect_verify.load(std::memory_order_relaxed);
                    while (true) {
                        size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                        if (idx >= n_items) break;
                        if (verify) {
                            int64_t c = 0;
                            double a = 0.0;
                            (void)vt->mt_buf_worker_run_item(worker, idx, kWidth, kQuadSegs, 1, &c, &a);
                            item_coords[idx] = c;
                            item_areas[idx] = a;
                        } else {
                            uint64_t sink = vt->mt_buf_worker_run_item(
                                worker, idx, kWidth, kQuadSegs, 0, nullptr, nullptr);
                            do_not_optimize(sink);
                        }
                    }
                    end_bar.wait();
                }
                vt->mt_buf_worker_destroy(worker);
            });
        }

        collect_verify.store(true, std::memory_order_relaxed);
        next_idx.store(0, std::memory_order_relaxed);
        start_bar.wait();
        end_bar.wait();
        int64_t total_coords = 0;
        double total_area = 0.0;
        for (size_t i = 0; i < n_items; ++i) {
            total_coords += item_coords[i];
            total_area += item_areas[i];
        }
        EngineChecksum cs{total_coords, 0, total_area};

        collect_verify.store(false, std::memory_order_relaxed);
        for (int w = 0; w < warmup; ++w) {
            next_idx.store(0, std::memory_order_relaxed);
            start_bar.wait();
            end_bar.wait();
        }

        std::vector<uint64_t> times_ns;
        times_ns.reserve(static_cast<size_t>(samples));
        for (int s = 0; s < samples; ++s) {
            next_idx.store(0, std::memory_order_relaxed);
            auto t0 = Clock::now();
            start_bar.wait();
            end_bar.wait();
            auto t1 = Clock::now();
            times_ns.push_back(static_cast<uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
        }

        stop.store(true, std::memory_order_relaxed);
        start_bar.wait();
        for (auto& th : workers) th.join();

        emit_result(vt->name, bname, "multithreaded", n_items, 1, times_ns, cs,
                    "64_geoms_" + std::to_string(n_threads) + "t");
    }
}

const EngineVTable* select_engine(const std::string& name) {
    if (name == "cpp") return geos_cpp_engine_vtable();
    if (name == "rust") return geos_rust_engine_vtable();
    std::fprintf(stderr, "Unknown engine '%s' (expected 'cpp' or 'rust')\n", name.c_str());
    std::exit(2);
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    bool print_version = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--engine" && i + 1 < argc) {
            cfg.engine = argv[++i];
        } else if (arg == "--fixtures" && i + 1 < argc) {
            cfg.fixtures_dir = argv[++i];
        } else if (arg == "--mode" && i + 1 < argc) {
            cfg.smoke = (std::string(argv[++i]) == "smoke");
        } else if (arg == "--warmup" && i + 1 < argc) {
            cfg.warmup_override = std::atoi(argv[++i]);
        } else if (arg == "--samples" && i + 1 < argc) {
            cfg.samples_override = std::atoi(argv[++i]);
        } else if (arg == "--filter" && i + 1 < argc) {
            cfg.filter = argv[++i];
        } else if (arg == "--version") {
            print_version = true;
        } else {
            std::fprintf(stderr, "Unknown arg: %s\n", arg.c_str());
            return 2;
        }
    }

    const EngineVTable* vt = select_engine(cfg.engine);
    if (print_version) {
        std::cout << vt->version() << "\n";
        return 0;
    }
    if (cfg.fixtures_dir.empty()) {
        std::fprintf(stderr, "Missing --fixtures <dir>\n");
        return 2;
    }

    // Prevent devirtualizing one adapter over the other at the dispatch boundary.
    do_not_optimize(vt);

    OwnedFixtures fixtures = load_fixtures(cfg.fixtures_dir);
    FixturePack pack = fixtures.pack();
    void* state = vt->create(&pack);

    for (const auto& w : WORKLOADS) {
        if (!cfg.filter.empty() && std::string(w.name).find(cfg.filter) == std::string::npos) {
            continue;
        }
        int warmup = cfg.smoke ? 1 : 3;
        int samples = cfg.smoke ? 2 : w.full_samples;
        int iters = cfg.smoke ? 1 : w.full_iters;
        if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
        if (cfg.samples_override >= 0) samples = cfg.samples_override;

        EngineChecksum cs{0, 0, 0.0};
        uint64_t verify_sink = vt->run_op(state, w.op, &w.params, 1, &cs);
        do_not_optimize(verify_sink);

        for (int r = 0; r < warmup; ++r) {
            for (int it = 0; it < iters; ++it) {
                uint64_t sink = vt->run_op(state, w.op, &w.params, 0, nullptr);
                do_not_optimize(sink);
            }
        }

        std::vector<uint64_t> times_ns;
        times_ns.reserve(static_cast<size_t>(samples));
        for (int s = 0; s < samples; ++s) {
            auto t0 = Clock::now();
            for (int it = 0; it < iters; ++it) {
                uint64_t sink = vt->run_op(state, w.op, &w.params, 0, nullptr);
                do_not_optimize(sink);
            }
            auto t1 = Clock::now();
            times_ns.push_back(static_cast<uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
        }

        emit_result(vt->name, w.name, w.category, w.ops_per_call, iters, times_ns, cs, w.meta);
    }

    run_mt_prepared_contains(cfg, vt, state, fixtures.query_pts_400k.size());
    run_mt_buffer_batch(cfg, vt, state, fixtures.mt_buf_wkbs.storage.size());

    vt->destroy(state);
    return 0;
}
