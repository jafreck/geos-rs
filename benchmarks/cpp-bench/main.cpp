#include <geos_c.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

template <class T>
inline void do_not_optimize(T const& value) {
    asm volatile("" : : "r,m"(value) : "memory");
}

void quiet_notice_handler(const char* /*msg*/, void* /*userdata*/) {}

void error_handler(const char* msg, void* /*userdata*/) {
    std::fprintf(stderr, "[cpp-bench GEOS error] %s\n", msg ? msg : "(null)");
}

GEOSContextHandle_t make_context() {
    GEOSContextHandle_t ctx = GEOS_init_r();
    if (!ctx) {
        std::fprintf(stderr, "GEOS_init_r failed\n");
        std::exit(1);
    }
    GEOSContext_setNoticeMessageHandler_r(ctx, quiet_notice_handler, nullptr);
    GEOSContext_setErrorMessageHandler_r(ctx, error_handler, nullptr);
    return ctx;
}

uint64_t fnv1a_64(const uint8_t* data, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; ++i) {
        h ^= static_cast<uint64_t>(data[i]);
        h *= 1099511628211ULL;
    }
    return h;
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

std::string read_text(const std::string& path) {
    auto bytes = read_bytes(path);
    return std::string(bytes.begin(), bytes.end());
}

struct Point2D {
    double x;
    double y;
};

struct Box2D {
    double minx;
    double miny;
    double maxx;
    double maxy;
};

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

std::vector<std::vector<uint8_t>> read_wkb_list(const std::string& path) {
    auto bytes = read_bytes(path);
    size_t off = 0;
    if (bytes.size() < 8) std::exit(1);
    uint64_t count = 0;
    std::memcpy(&count, bytes.data() + off, 8);
    off += 8;
    std::vector<std::vector<uint8_t>> out;
    out.reserve(count);
    for (uint64_t i = 0; i < count; ++i) {
        uint64_t len = 0;
        std::memcpy(&len, bytes.data() + off, 8);
        off += 8;
        out.emplace_back(bytes.begin() + static_cast<ptrdiff_t>(off),
                         bytes.begin() + static_cast<ptrdiff_t>(off + len));
        off += len;
    }
    return out;
}

GEOSGeometry* parse_wkb(GEOSContextHandle_t ctx, const std::vector<uint8_t>& wkb) {
    GEOSWKBReader* r = GEOSWKBReader_create_r(ctx);
    GEOSGeometry* g = GEOSWKBReader_read_r(ctx, r, wkb.data(), wkb.size());
    GEOSWKBReader_destroy_r(ctx, r);
    if (!g) {
        std::fprintf(stderr, "WKB parse failed\n");
        std::exit(1);
    }
    return g;
}

double geom_area(GEOSContextHandle_t ctx, const GEOSGeometry* g) {
    double a = 0.0;
    if (GEOSArea_r(ctx, g, &a) != 1) {
        std::fprintf(stderr, "GEOSArea_r failed\n");
        std::exit(1);
    }
    return a;
}

int64_t geom_coords(GEOSContextHandle_t ctx, const GEOSGeometry* g) {
    int n = GEOSGetNumCoordinates_r(ctx, g);
    if (n < 0) {
        std::fprintf(stderr, "GEOSGetNumCoordinates_r failed\n");
        std::exit(1);
    }
    return static_cast<int64_t>(n);
}

int64_t geom_num_geoms(GEOSContextHandle_t ctx, const GEOSGeometry* g) {
    int n = GEOSGetNumGeometries_r(ctx, g);
    if (n < 0) {
        std::fprintf(stderr, "GEOSGetNumGeometries_r failed\n");
        std::exit(1);
    }
    return static_cast<int64_t>(n);
}

struct Checksum {
    int64_t i64 = 0;
    uint64_t u64 = 0;
    double f64 = 0.0;
    std::string meta;
};

struct Config {
    std::string fixtures_dir;
    bool smoke = false;
    int warmup_override = -1;
    int samples_override = -1;
    std::string filter;
};

void emit_result(
    const std::string& name,
    const std::string& category,
    uint64_t ops_per_call,
    int iters_per_sample,
    const std::vector<uint64_t>& samples_ns,
    const Checksum& cs
) {
    std::ostringstream os;
    os << "{\"name\":\"" << name << "\""
       << ",\"category\":\"" << category << "\""
       << ",\"engine\":\"cpp\""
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
       << ",\"meta\":\"" << cs.meta << "\"}\n";
    std::cout << os.str() << std::flush;
}

template <typename Fn, typename VerifyFn>
void run_bench(
    const Config& cfg,
    const std::string& name,
    const std::string& category,
    uint64_t ops_per_call,
    int full_iters,
    int full_samples,
    Fn&& timed_fn,
    VerifyFn&& verify_fn
) {
    if (!cfg.filter.empty() && name.find(cfg.filter) == std::string::npos) {
        return;
    }
    int warmup = cfg.smoke ? 1 : 3;
    int samples = cfg.smoke ? 2 : full_samples;
    int iters = cfg.smoke ? 1 : full_iters;
    if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
    if (cfg.samples_override >= 0) samples = cfg.samples_override;

    Checksum cs = verify_fn();

    for (int w = 0; w < warmup; ++w) {
        for (int i = 0; i < iters; ++i) {
            timed_fn();
        }
    }

    std::vector<uint64_t> times_ns;
    times_ns.reserve(static_cast<size_t>(samples));
    for (int s = 0; s < samples; ++s) {
        auto t0 = Clock::now();
        for (int i = 0; i < iters; ++i) {
            timed_fn();
        }
        auto t1 = Clock::now();
        uint64_t ns = static_cast<uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count());
        times_ns.push_back(ns);
    }

    emit_result(name, category, ops_per_call, iters, times_ns, cs);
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

struct StrQueryAcc {
    uint64_t q_idx;
    int64_t hits;
    uint64_t hash;
};

void strtree_query_cb(void* item, void* userdata) {
    auto* acc = static_cast<StrQueryAcc*>(userdata);
    uint64_t item_idx = reinterpret_cast<uintptr_t>(item);
    acc->hits += 1;
    acc->hash += (acc->q_idx + 1ULL) * (item_idx + 1ULL);
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--fixtures" && i + 1 < argc) {
            cfg.fixtures_dir = argv[++i];
        } else if (arg == "--mode" && i + 1 < argc) {
            std::string m = argv[++i];
            cfg.smoke = (m == "smoke");
        } else if (arg == "--warmup" && i + 1 < argc) {
            cfg.warmup_override = std::atoi(argv[++i]);
        } else if (arg == "--samples" && i + 1 < argc) {
            cfg.samples_override = std::atoi(argv[++i]);
        } else if (arg == "--filter" && i + 1 < argc) {
            cfg.filter = argv[++i];
        } else if (arg == "--version") {
            std::cout << GEOSversion() << "\n";
            return 0;
        } else {
            std::fprintf(stderr, "Unknown arg: %s\n", arg.c_str());
            return 2;
        }
    }
    if (cfg.fixtures_dir.empty()) {
        std::fprintf(stderr, "Missing --fixtures <dir>\n");
        return 2;
    }

    auto fpath = [&](const std::string& name) { return cfg.fixtures_dir + "/" + name; };
    GEOSContextHandle_t ctx = make_context();

    // Load all raw fixtures outside timed loops.
    const std::string dense_poly_wkt = read_text(fpath("dense_poly.wkt"));
    const auto dense_poly_wkb = read_bytes(fpath("dense_poly.wkb"));
    const std::string mc_wkt = read_text(fpath("multi_collection.wkt"));
    const auto mc_wkb = read_bytes(fpath("multi_collection.wkb"));

    const auto query_pts_100k = read_points_bin(fpath("query_points_100k.bin"));
    const auto query_pts_400k = read_points_bin(fpath("query_points_400k.bin"));

    const auto overlay_a_wkb = read_bytes(fpath("overlay_poly_a.wkb"));
    const auto overlay_b_wkb = read_bytes(fpath("overlay_poly_b.wkb"));
    const auto union_batch_wkb = read_bytes(fpath("union_batch.wkb"));
    const auto dense_line_wkb = read_bytes(fpath("dense_linestring.wkb"));
    const auto buffer_poly_wkb = read_bytes(fpath("buffer_poly.wkb"));

    const auto sites_2k_wkb = read_bytes(fpath("sites_2k.wkb"));
    const auto sites_10k_wkb = read_bytes(fpath("sites_10k.wkb"));

    const auto str_items_boxes = read_boxes_bin(fpath("strtree_items_50k.bin"));
    const auto str_queries_boxes = read_boxes_bin(fpath("strtree_queries_50k.bin"));

    const auto invalid_wkbs = read_wkb_list(fpath("invalid_polys_batch.wkb_list"));
    const auto mt_buf_wkbs = read_wkb_list(fpath("mt_buffer_batch.wkb_list"));

    // Pre-parse shared geometries outside timed loops.
    GEOSGeometry* dense_poly = parse_wkb(ctx, dense_poly_wkb);
    GEOSGeometry* mc_geom = parse_wkb(ctx, mc_wkb);
    GEOSGeometry* overlay_a = parse_wkb(ctx, overlay_a_wkb);
    GEOSGeometry* overlay_b = parse_wkb(ctx, overlay_b_wkb);
    GEOSGeometry* union_batch = parse_wkb(ctx, union_batch_wkb);
    GEOSGeometry* dense_line = parse_wkb(ctx, dense_line_wkb);
    GEOSGeometry* buffer_poly = parse_wkb(ctx, buffer_poly_wkb);
    GEOSGeometry* sites_2k = parse_wkb(ctx, sites_2k_wkb);
    GEOSGeometry* sites_10k = parse_wkb(ctx, sites_10k_wkb);

    std::vector<GEOSGeometry*> invalid_polys;
    invalid_polys.reserve(invalid_wkbs.size());
    for (const auto& w : invalid_wkbs) invalid_polys.push_back(parse_wkb(ctx, w));

    // =========================================================================
    // 1. I/O Benchmarks
    // =========================================================================
    {
        GEOSWKTReader* wkt_r = GEOSWKTReader_create_r(ctx);
        GEOSWKTWriter* wkt_w = GEOSWKTWriter_create_r(ctx);
        GEOSWKTWriter_setTrim_r(ctx, wkt_w, 1);
        GEOSWKTWriter_setRoundingPrecision_r(ctx, wkt_w, -1);

        GEOSWKBReader* wkb_r = GEOSWKBReader_create_r(ctx);
        GEOSWKBWriter* wkb_w = GEOSWKBWriter_create_r(ctx);
        GEOSWKBWriter_setOutputDimension_r(ctx, wkb_w, 2);
        GEOSWKBWriter_setByteOrder_r(ctx, wkb_w, GEOS_WKB_NDR);
        GEOSWKBWriter_setIncludeSRID_r(ctx, wkb_w, 0);

        run_bench(
            cfg, "io_wkt_parse_dense_poly", "io", 1, 5, 21,
            [&]() {
                GEOSGeometry* g = GEOSWKTReader_read_r(ctx, wkt_r, dense_poly_wkt.c_str());
                do_not_optimize(g);
                GEOSGeom_destroy_r(ctx, g);
            },
            [&]() {
                GEOSGeometry* g = GEOSWKTReader_read_r(ctx, wkt_r, dense_poly_wkt.c_str());
                Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "14k_vert_poly"};
                GEOSGeom_destroy_r(ctx, g);
                return cs;
            });

        run_bench(
            cfg, "io_wkt_write_dense_poly", "io", 1, 5, 21,
            [&]() {
                char* s = GEOSWKTWriter_write_r(ctx, wkt_w, dense_poly);
                size_t len = std::strlen(s);
                do_not_optimize(len);
                do_not_optimize(s[0]);
                GEOSFree_r(ctx, s);
            },
            [&]() {
                char* s = GEOSWKTWriter_write_r(ctx, wkt_w, dense_poly);
                size_t len = std::strlen(s);
                // Re-parse check ensures semantic equivalence even if float formatting differs by 1 char.
                GEOSGeometry* back = GEOSWKTReader_read_r(ctx, wkt_r, s);
                Checksum cs{geom_coords(ctx, back), static_cast<uint64_t>(len), geom_area(ctx, back),
                            "wkt_len_in_u64"};
                GEOSGeom_destroy_r(ctx, back);
                GEOSFree_r(ctx, s);
                return cs;
            });

        run_bench(
            cfg, "io_wkb_parse_dense_poly", "io", 1, 50, 25,
            [&]() {
                GEOSGeometry* g =
                    GEOSWKBReader_read_r(ctx, wkb_r, dense_poly_wkb.data(), dense_poly_wkb.size());
                do_not_optimize(g);
                GEOSGeom_destroy_r(ctx, g);
            },
            [&]() {
                GEOSGeometry* g =
                    GEOSWKBReader_read_r(ctx, wkb_r, dense_poly_wkb.data(), dense_poly_wkb.size());
                Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "14k_vert_poly"};
                GEOSGeom_destroy_r(ctx, g);
                return cs;
            });

        run_bench(
            cfg, "io_wkb_write_dense_poly", "io", 1, 50, 25,
            [&]() {
                size_t sz = 0;
                unsigned char* buf = GEOSWKBWriter_write_r(ctx, wkb_w, dense_poly, &sz);
                do_not_optimize(sz);
                do_not_optimize(buf[0]);
                GEOSFree_r(ctx, buf);
            },
            [&]() {
                size_t sz = 0;
                unsigned char* buf = GEOSWKBWriter_write_r(ctx, wkb_w, dense_poly, &sz);
                Checksum cs{static_cast<int64_t>(sz), fnv1a_64(buf, sz), 0.0, "exact_wkb_fnv1a"};
                GEOSFree_r(ctx, buf);
                return cs;
            });

        run_bench(
            cfg, "io_wkt_parse_collection", "io", 1, 5, 21,
            [&]() {
                GEOSGeometry* g = GEOSWKTReader_read_r(ctx, wkt_r, mc_wkt.c_str());
                do_not_optimize(g);
                GEOSGeom_destroy_r(ctx, g);
            },
            [&]() {
                GEOSGeometry* g = GEOSWKTReader_read_r(ctx, wkt_r, mc_wkt.c_str());
                Checksum cs{geom_coords(ctx, g), static_cast<uint64_t>(geom_num_geoms(ctx, g)),
                            geom_area(ctx, g), "700_geoms"};
                GEOSGeom_destroy_r(ctx, g);
                return cs;
            });

        run_bench(
            cfg, "io_wkt_write_collection", "io", 1, 5, 21,
            [&]() {
                char* s = GEOSWKTWriter_write_r(ctx, wkt_w, mc_geom);
                size_t len = std::strlen(s);
                do_not_optimize(len);
                do_not_optimize(s[0]);
                GEOSFree_r(ctx, s);
            },
            [&]() {
                char* s = GEOSWKTWriter_write_r(ctx, wkt_w, mc_geom);
                size_t len = std::strlen(s);
                GEOSGeometry* back = GEOSWKTReader_read_r(ctx, wkt_r, s);
                Checksum cs{geom_coords(ctx, back), static_cast<uint64_t>(len), geom_area(ctx, back),
                            "wkt_len_in_u64"};
                GEOSGeom_destroy_r(ctx, back);
                GEOSFree_r(ctx, s);
                return cs;
            });

        run_bench(
            cfg, "io_wkb_parse_collection", "io", 1, 50, 25,
            [&]() {
                GEOSGeometry* g = GEOSWKBReader_read_r(ctx, wkb_r, mc_wkb.data(), mc_wkb.size());
                do_not_optimize(g);
                GEOSGeom_destroy_r(ctx, g);
            },
            [&]() {
                GEOSGeometry* g = GEOSWKBReader_read_r(ctx, wkb_r, mc_wkb.data(), mc_wkb.size());
                Checksum cs{geom_coords(ctx, g), static_cast<uint64_t>(geom_num_geoms(ctx, g)),
                            geom_area(ctx, g), "700_geoms"};
                GEOSGeom_destroy_r(ctx, g);
                return cs;
            });

        run_bench(
            cfg, "io_wkb_write_collection", "io", 1, 50, 25,
            [&]() {
                size_t sz = 0;
                unsigned char* buf = GEOSWKBWriter_write_r(ctx, wkb_w, mc_geom, &sz);
                do_not_optimize(sz);
                do_not_optimize(buf[0]);
                GEOSFree_r(ctx, buf);
            },
            [&]() {
                size_t sz = 0;
                unsigned char* buf = GEOSWKBWriter_write_r(ctx, wkb_w, mc_geom, &sz);
                Checksum cs{static_cast<int64_t>(sz), fnv1a_64(buf, sz), 0.0, "exact_wkb_fnv1a"};
                GEOSFree_r(ctx, buf);
                return cs;
            });

        GEOSWKTReader_destroy_r(ctx, wkt_r);
        GEOSWKTWriter_destroy_r(ctx, wkt_w);
        GEOSWKBReader_destroy_r(ctx, wkb_r);
        GEOSWKBWriter_destroy_r(ctx, wkb_w);
    }

    // =========================================================================
    // 2. Predicates Benchmarks
    // =========================================================================
    {
        std::vector<GEOSGeometry*> pt_geoms_100k;
        pt_geoms_100k.reserve(query_pts_100k.size());
        for (const auto& p : query_pts_100k) {
            pt_geoms_100k.push_back(GEOSGeom_createPointFromXY_r(ctx, p.x, p.y));
        }

        const GEOSPreparedGeometry* prep = GEOSPrepare_r(ctx, dense_poly);
        // Pre-warm lazy point-in-area & segment index identically before timed samples.
        for (int k = 0; k < 4; ++k) {
            (void)GEOSPreparedIntersects_r(ctx, prep, pt_geoms_100k[k]);
            (void)GEOSPreparedContains_r(ctx, prep, pt_geoms_100k[k]);
        }

        auto run_prep_intersects = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < pt_geoms_100k.size(); ++i) {
                char r = GEOSPreparedIntersects_r(ctx, prep, pt_geoms_100k[i]);
                if (r == 2) std::exit(1);
                if (r == 1) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "100k_pts_vs_14k_poly"};
        };

        auto run_prep_contains = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < pt_geoms_100k.size(); ++i) {
                char r = GEOSPreparedContains_r(ctx, prep, pt_geoms_100k[i]);
                if (r == 2) std::exit(1);
                if (r == 1) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "100k_pts_vs_14k_poly"};
        };

        auto run_prep_contains_xy = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < query_pts_100k.size(); ++i) {
                char r = GEOSPreparedContainsXY_r(ctx, prep, query_pts_100k[i].x, query_pts_100k[i].y);
                if (r == 2) std::exit(1);
                if (r == 1) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "100k_xy_vs_14k_poly"};
        };

        const size_t unprep_n = 500;
        auto run_unprep_intersects = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < unprep_n; ++i) {
                char r = GEOSIntersects_r(ctx, dense_poly, pt_geoms_100k[i]);
                if (r == 2) std::exit(1);
                if (r == 1) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "500_pts_vs_14k_poly"};
        };

        auto run_unprep_contains = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < unprep_n; ++i) {
                char r = GEOSContains_r(ctx, dense_poly, pt_geoms_100k[i]);
                if (r == 2) std::exit(1);
                if (r == 1) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "500_pts_vs_14k_poly"};
        };

        run_bench(cfg, "pred_prepared_intersects_100k", "predicates", 100000, 1, 21,
                  [&]() { (void)run_prep_intersects(); }, run_prep_intersects);
        run_bench(cfg, "pred_prepared_contains_100k", "predicates", 100000, 1, 21,
                  [&]() { (void)run_prep_contains(); }, run_prep_contains);
        run_bench(cfg, "pred_prepared_contains_xy_100k", "predicates", 100000, 1, 21,
                  [&]() { (void)run_prep_contains_xy(); }, run_prep_contains_xy);
        run_bench(cfg, "pred_unprepared_intersects_500", "predicates", unprep_n, 1, 15,
                  [&]() { (void)run_unprep_intersects(); }, run_unprep_intersects);
        run_bench(cfg, "pred_unprepared_contains_500", "predicates", unprep_n, 1, 15,
                  [&]() { (void)run_unprep_contains(); }, run_unprep_contains);

        GEOSPreparedGeom_destroy_r(ctx, prep);
        for (auto* g : pt_geoms_100k) GEOSGeom_destroy_r(ctx, g);
    }

    // =========================================================================
    // 3. Overlay Benchmarks
    // =========================================================================
    run_bench(
        cfg, "overlay_intersection", "overlay", 1, 5, 19,
        [&]() {
            GEOSGeometry* g = GEOSIntersection_r(ctx, overlay_a, overlay_b);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSIntersection_r(ctx, overlay_a, overlay_b);
            Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "3.6k_x_3.6k_polys"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "overlay_difference", "overlay", 1, 5, 19,
        [&]() {
            GEOSGeometry* g = GEOSDifference_r(ctx, overlay_a, overlay_b);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSDifference_r(ctx, overlay_a, overlay_b);
            Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "3.6k_x_3.6k_polys"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "overlay_unary_union", "overlay", 1, 1, 17,
        [&]() {
            GEOSGeometry* g = GEOSUnaryUnion_r(ctx, union_batch);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSUnaryUnion_r(ctx, union_batch);
            Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "200_overlapping_polys"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    // =========================================================================
    // 4. Buffer Benchmarks
    // =========================================================================
    run_bench(
        cfg, "buffer_linestring_pos", "buffer", 1, 1, 15,
        [&]() {
            GEOSGeometry* g = GEOSBuffer_r(ctx, dense_line, 2.5, 8);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSBuffer_r(ctx, dense_line, 2.5, 8);
            Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "2k_line_w2.5_q8"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "buffer_polygon_pos", "buffer", 1, 5, 19,
        [&]() {
            GEOSGeometry* g = GEOSBuffer_r(ctx, buffer_poly, 3.0, 8);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSBuffer_r(ctx, buffer_poly, 3.0, 8);
            Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "1.9k_poly_w+3.0_q8"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "buffer_polygon_neg", "buffer", 1, 5, 19,
        [&]() {
            GEOSGeometry* g = GEOSBuffer_r(ctx, buffer_poly, -2.0, 8);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSBuffer_r(ctx, buffer_poly, -2.0, 8);
            Checksum cs{geom_coords(ctx, g), 0, geom_area(ctx, g), "1.9k_poly_w-2.0_q8"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    // =========================================================================
    // 5. Triangulation Benchmarks
    // =========================================================================
    run_bench(
        cfg, "tri_delaunay_2k", "triangulation", 2000, 3, 19,
        [&]() {
            GEOSGeometry* g = GEOSDelaunayTriangulation_r(ctx, sites_2k, 0.0, 0);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSDelaunayTriangulation_r(ctx, sites_2k, 0.0, 0);
            Checksum cs{geom_num_geoms(ctx, g), 0, geom_area(ctx, g), "2k_sites_triangles"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "tri_delaunay_10k", "triangulation", 10000, 1, 15,
        [&]() {
            GEOSGeometry* g = GEOSDelaunayTriangulation_r(ctx, sites_10k, 0.0, 0);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSDelaunayTriangulation_r(ctx, sites_10k, 0.0, 0);
            Checksum cs{geom_num_geoms(ctx, g), 0, geom_area(ctx, g), "10k_sites_triangles"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "tri_voronoi_2k", "triangulation", 2000, 1, 19,
        [&]() {
            GEOSGeometry* g = GEOSVoronoiDiagram_r(ctx, sites_2k, nullptr, 0.0, 0);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSVoronoiDiagram_r(ctx, sites_2k, nullptr, 0.0, 0);
            Checksum cs{geom_num_geoms(ctx, g), 0, geom_area(ctx, g), "2k_sites_cells"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    run_bench(
        cfg, "tri_voronoi_10k", "triangulation", 10000, 1, 15,
        [&]() {
            GEOSGeometry* g = GEOSVoronoiDiagram_r(ctx, sites_10k, nullptr, 0.0, 0);
            do_not_optimize(g);
            GEOSGeom_destroy_r(ctx, g);
        },
        [&]() {
            GEOSGeometry* g = GEOSVoronoiDiagram_r(ctx, sites_10k, nullptr, 0.0, 0);
            Checksum cs{geom_num_geoms(ctx, g), 0, geom_area(ctx, g), "10k_sites_cells"};
            GEOSGeom_destroy_r(ctx, g);
            return cs;
        });

    // =========================================================================
    // 6. Spatial Index (STRtree) Benchmarks
    // =========================================================================
    {
        std::vector<GEOSGeometry*> item_geoms;
        item_geoms.reserve(str_items_boxes.size());
        for (const auto& b : str_items_boxes) {
            item_geoms.push_back(GEOSGeom_createRectangle_r(ctx, b.minx, b.miny, b.maxx, b.maxy));
        }
        std::vector<GEOSGeometry*> query_geoms;
        query_geoms.reserve(str_queries_boxes.size());
        for (const auto& b : str_queries_boxes) {
            query_geoms.push_back(GEOSGeom_createRectangle_r(ctx, b.minx, b.miny, b.maxx, b.maxy));
        }

        auto run_str_build = [&]() -> Checksum {
            GEOSSTRtree* tree = GEOSSTRtree_create_r(ctx, 10);
            for (size_t i = 0; i < item_geoms.size(); ++i) {
                GEOSSTRtree_insert_r(ctx, tree, item_geoms[i],
                                     reinterpret_cast<void*>(static_cast<uintptr_t>(i)));
            }
            if (GEOSSTRtree_build_r(ctx, tree) != 1) std::exit(1);
            StrQueryAcc probe{0, 0, 0};
            GEOSSTRtree_query_r(ctx, tree, query_geoms[0], strtree_query_cb, &probe);
            do_not_optimize(probe.hits);
            do_not_optimize(probe.hash);
            GEOSSTRtree_destroy_r(ctx, tree);
            return Checksum{probe.hits, probe.hash, 0.0, "50k_items_cap10"};
        };

        run_bench(cfg, "strtree_build_50k", "spatial_index", 50000, 1, 19,
                  [&]() { (void)run_str_build(); }, run_str_build);

        GEOSSTRtree* prebuilt = GEOSSTRtree_create_r(ctx, 10);
        for (size_t i = 0; i < item_geoms.size(); ++i) {
            GEOSSTRtree_insert_r(ctx, prebuilt, item_geoms[i],
                                 reinterpret_cast<void*>(static_cast<uintptr_t>(i)));
        }
        if (GEOSSTRtree_build_r(ctx, prebuilt) != 1) std::exit(1);

        auto run_str_query = [&]() -> Checksum {
            StrQueryAcc acc{0, 0, 0};
            for (size_t q = 0; q < query_geoms.size(); ++q) {
                acc.q_idx = q;
                GEOSSTRtree_query_r(ctx, prebuilt, query_geoms[q], strtree_query_cb, &acc);
            }
            do_not_optimize(acc.hits);
            do_not_optimize(acc.hash);
            return Checksum{acc.hits, acc.hash, 0.0, "50k_queries_vs_50k_items"};
        };

        run_bench(cfg, "strtree_query_50k", "spatial_index", 50000, 1, 19,
                  [&]() { (void)run_str_query(); }, run_str_query);

        GEOSSTRtree_destroy_r(ctx, prebuilt);
        for (auto* g : item_geoms) GEOSGeom_destroy_r(ctx, g);
        for (auto* g : query_geoms) GEOSGeom_destroy_r(ctx, g);
    }

    // =========================================================================
    // 7. Validation Benchmarks
    // =========================================================================
    run_bench(
        cfg, "valid_is_valid_complex", "validation", 1, 5, 21,
        [&]() {
            char v = GEOSisValid_r(ctx, dense_poly);
            if (v == 2) std::exit(1);
            do_not_optimize(v);
        },
        [&]() {
            char v = GEOSisValid_r(ctx, dense_poly);
            return Checksum{static_cast<int64_t>(v), 0, 0.0, "14k_valid_poly"};
        });

    auto run_is_valid_batch = [&]() -> Checksum {
        int64_t valid_cnt = 0;
        uint64_t weighted = 0;
        for (size_t i = 0; i < invalid_polys.size(); ++i) {
            char v = GEOSisValid_r(ctx, invalid_polys[i]);
            if (v == 2) std::exit(1);
            if (v == 1) {
                valid_cnt += 1;
                weighted += (i + 1ULL);
            }
        }
        do_not_optimize(valid_cnt);
        return Checksum{valid_cnt, weighted, 0.0, "100_invalid_polys"};
    };

    run_bench(cfg, "valid_is_valid_invalid_batch", "validation", invalid_polys.size(), 5, 21,
              [&]() { (void)run_is_valid_batch(); }, run_is_valid_batch);

    run_bench(
        cfg, "valid_make_valid_batch", "validation", invalid_polys.size(), 1, 15,
        [&]() {
            for (const auto* g : invalid_polys) {
                GEOSGeometry* r = GEOSMakeValid_r(ctx, g);
                do_not_optimize(r);
                GEOSGeom_destroy_r(ctx, r);
            }
        },
        [&]() {
            int64_t total_coords = 0;
            uint64_t valid_repaired = 0;
            double total_area = 0.0;
            for (const auto* g : invalid_polys) {
                GEOSGeometry* r = GEOSMakeValid_r(ctx, g);
                total_coords += geom_coords(ctx, r);
                total_area += geom_area(ctx, r);
                if (GEOSisValid_r(ctx, r) == 1) valid_repaired += 1;
                GEOSGeom_destroy_r(ctx, r);
            }
            return Checksum{total_coords, valid_repaired, total_area, "100_invalid_repaired"};
        });

    // =========================================================================
    // 8. Multithreaded Scaling Benchmarks (1 vs 4 vs 8 threads)
    // =========================================================================
    // Workload A: Prepared Contains on 400k points (each thread gets its own
    // reentrant GEOSContextHandle_t and pre-warmed GEOSPreparedGeometry).
    {
        std::vector<GEOSGeometry*> pt_geoms_400k;
        pt_geoms_400k.reserve(query_pts_400k.size());
        for (const auto& p : query_pts_400k) {
            pt_geoms_400k.push_back(GEOSGeom_createPointFromXY_r(ctx, p.x, p.y));
        }

        for (int n_threads : {1, 4, 8}) {
            std::string bname = "mt_prepared_contains_" + std::to_string(n_threads) + "t";
            if (!cfg.filter.empty() && bname.find(cfg.filter) == std::string::npos) {
                continue;
            }
            if (n_threads == 1) {
                const GEOSPreparedGeometry* prep = GEOSPrepare_r(ctx, dense_poly);
                for (int k = 0; k < 4; ++k) (void)GEOSPreparedContains_r(ctx, prep, pt_geoms_400k[k]);
                auto fn = [&]() -> Checksum {
                    int64_t hits = 0;
                    uint64_t weighted = 0;
                    for (size_t i = 0; i < pt_geoms_400k.size(); ++i) {
                        char r = GEOSPreparedContains_r(ctx, prep, pt_geoms_400k[i]);
                        if (r == 2) std::exit(1);
                        if (r == 1) {
                            hits += 1;
                            weighted += (i + 1ULL);
                        }
                    }
                    do_not_optimize(hits);
                    do_not_optimize(weighted);
                    return Checksum{hits, weighted, 0.0, "400k_pts_1t"};
                };
                run_bench(cfg, bname, "multithreaded", 400000, 1, 15, [&]() { (void)fn(); }, fn);
                GEOSPreparedGeom_destroy_r(ctx, prep);
            } else {
                int warmup = cfg.smoke ? 1 : 3;
                int samples = cfg.smoke ? 2 : 15;
                if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
                if (cfg.samples_override >= 0) samples = cfg.samples_override;

                std::atomic<bool> stop{false};
                ReusableBarrier start_bar(static_cast<size_t>(n_threads) + 1);
                ReusableBarrier end_bar(static_cast<size_t>(n_threads) + 1);
                std::vector<int64_t> t_hits(static_cast<size_t>(n_threads), 0);
                std::vector<uint64_t> t_weighted(static_cast<size_t>(n_threads), 0);

                std::vector<std::thread> workers;
                workers.reserve(static_cast<size_t>(n_threads));
                const size_t total = pt_geoms_400k.size();
                for (int tid = 0; tid < n_threads; ++tid) {
                    workers.emplace_back([&, tid]() {
                        GEOSContextHandle_t tctx = make_context();
                        GEOSGeometry* tpoly = parse_wkb(tctx, dense_poly_wkb);
                        const GEOSPreparedGeometry* tprep = GEOSPrepare_r(tctx, tpoly);
                        for (int k = 0; k < 4; ++k) {
                            (void)GEOSPreparedContains_r(tctx, tprep, pt_geoms_400k[k]);
                        }
                        const size_t lo = (total * static_cast<size_t>(tid)) / static_cast<size_t>(n_threads);
                        const size_t hi =
                            (total * static_cast<size_t>(tid + 1)) / static_cast<size_t>(n_threads);
                        while (true) {
                            start_bar.wait();
                            if (stop.load(std::memory_order_relaxed)) break;
                            int64_t hits = 0;
                            uint64_t weighted = 0;
                            for (size_t i = lo; i < hi; ++i) {
                                char r = GEOSPreparedContains_r(tctx, tprep, pt_geoms_400k[i]);
                                if (r == 2) std::exit(1);
                                if (r == 1) {
                                    hits += 1;
                                    weighted += (i + 1ULL);
                                }
                            }
                            t_hits[static_cast<size_t>(tid)] = hits;
                            t_weighted[static_cast<size_t>(tid)] = weighted;
                            end_bar.wait();
                        }
                        GEOSPreparedGeom_destroy_r(tctx, tprep);
                        GEOSGeom_destroy_r(tctx, tpoly);
                        GEOS_finish_r(tctx);
                    });
                }

                auto run_once = [&]() -> Checksum {
                    start_bar.wait();
                    end_bar.wait();
                    int64_t hits = 0;
                    uint64_t weighted = 0;
                    for (int tid = 0; tid < n_threads; ++tid) {
                        hits += t_hits[static_cast<size_t>(tid)];
                        weighted += t_weighted[static_cast<size_t>(tid)];
                    }
                    do_not_optimize(hits);
                    do_not_optimize(weighted);
                    return Checksum{hits, weighted, 0.0,
                                    "400k_pts_" + std::to_string(n_threads) + "t"};
                };

                Checksum cs = run_once();
                for (int w = 0; w < warmup; ++w) (void)run_once();

                std::vector<uint64_t> times_ns;
                times_ns.reserve(static_cast<size_t>(samples));
                for (int s = 0; s < samples; ++s) {
                    auto t0 = Clock::now();
                    start_bar.wait();
                    end_bar.wait();
                    auto t1 = Clock::now();
                    int64_t sink = 0;
                    for (int tid = 0; tid < n_threads; ++tid) sink += t_hits[static_cast<size_t>(tid)];
                    do_not_optimize(sink);
                    times_ns.push_back(static_cast<uint64_t>(
                        std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
                }

                stop.store(true, std::memory_order_relaxed);
                start_bar.wait();
                for (auto& th : workers) th.join();

                emit_result(bname, "multithreaded", 400000, 1, times_ns, cs);
            }
        }

        for (auto* g : pt_geoms_400k) GEOSGeom_destroy_r(ctx, g);
    }

    // Workload B: Parallel Buffer Batch (64 complex geometries across 1, 4, 8 threads)
    {
        std::vector<GEOSGeometry*> buf_geoms;
        buf_geoms.reserve(mt_buf_wkbs.size());
        for (const auto& w : mt_buf_wkbs) buf_geoms.push_back(parse_wkb(ctx, w));
        const size_t n_items = buf_geoms.size();

        for (int n_threads : {1, 4, 8}) {
            std::string bname = "mt_buffer_batch_" + std::to_string(n_threads) + "t";
            if (!cfg.filter.empty() && bname.find(cfg.filter) == std::string::npos) {
                continue;
            }
            if (n_threads == 1) {
                run_bench(
                    cfg, bname, "multithreaded", n_items, 1, 15,
                    [&]() {
                        for (size_t i = 0; i < n_items; ++i) {
                            GEOSGeometry* r = GEOSBuffer_r(ctx, buf_geoms[i], 2.0, 8);
                            do_not_optimize(r);
                            GEOSGeom_destroy_r(ctx, r);
                        }
                    },
                    [&]() {
                        int64_t total_coords = 0;
                        double total_area = 0.0;
                        for (size_t i = 0; i < n_items; ++i) {
                            GEOSGeometry* r = GEOSBuffer_r(ctx, buf_geoms[i], 2.0, 8);
                            total_coords += geom_coords(ctx, r);
                            total_area += geom_area(ctx, r);
                            GEOSGeom_destroy_r(ctx, r);
                        }
                        return Checksum{total_coords, 0, total_area, "64_geoms_1t"};
                    });
            } else {
                int warmup = cfg.smoke ? 1 : 3;
                int samples = cfg.smoke ? 2 : 15;
                if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
                if (cfg.samples_override >= 0) samples = cfg.samples_override;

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
                        GEOSContextHandle_t tctx = make_context();
                        while (true) {
                            start_bar.wait();
                            if (stop.load(std::memory_order_relaxed)) break;
                            bool verify = collect_verify.load(std::memory_order_relaxed);
                            while (true) {
                                size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                                if (idx >= n_items) break;
                                GEOSGeometry* r = GEOSBuffer_r(tctx, buf_geoms[idx], 2.0, 8);
                                if (verify) {
                                    item_coords[idx] = geom_coords(tctx, r);
                                    item_areas[idx] = geom_area(tctx, r);
                                } else {
                                    do_not_optimize(r);
                                }
                                GEOSGeom_destroy_r(tctx, r);
                            }
                            end_bar.wait();
                        }
                        GEOS_finish_r(tctx);
                    });
                }

                // Verification pass (deterministic index-ordered reduction)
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
                Checksum cs{total_coords, 0, total_area,
                            "64_geoms_" + std::to_string(n_threads) + "t"};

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

                emit_result(bname, "multithreaded", n_items, 1, times_ns, cs);
            }
        }

        for (auto* g : buf_geoms) GEOSGeom_destroy_r(ctx, g);
    }

    // Cleanup
    for (auto* g : invalid_polys) GEOSGeom_destroy_r(ctx, g);
    GEOSGeom_destroy_r(ctx, sites_10k);
    GEOSGeom_destroy_r(ctx, sites_2k);
    GEOSGeom_destroy_r(ctx, buffer_poly);
    GEOSGeom_destroy_r(ctx, dense_line);
    GEOSGeom_destroy_r(ctx, union_batch);
    GEOSGeom_destroy_r(ctx, overlay_b);
    GEOSGeom_destroy_r(ctx, overlay_a);
    GEOSGeom_destroy_r(ctx, mc_geom);
    GEOSGeom_destroy_r(ctx, dense_poly);
    GEOS_finish_r(ctx);
    return 0;
}
