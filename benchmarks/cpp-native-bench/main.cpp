#define USE_UNSTABLE_GEOS_CPP_API

#include <geos/algorithm/ConvexHull.h>
#include <geos/algorithm/distance/DiscreteHausdorffDistance.h>
#include <geos/algorithm/hull/ConcaveHull.h>
#include <geos/geom/Coordinate.h>
#include <geos/geom/Envelope.h>
#include <geos/geom/Geometry.h>
#include <geos/geom/GeometryCollection.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/geom/IntersectionMatrix.h>
#include <geos/geom/Point.h>
#include <geos/geom/prep/PreparedGeometry.h>
#include <geos/geom/prep/PreparedGeometryFactory.h>
#include <geos/index/strtree/TemplateSTRtree.h>
#include <geos/io/WKBConstants.h>
#include <geos/io/WKBReader.h>
#include <geos/io/WKBWriter.h>
#include <geos/io/WKTReader.h>
#include <geos/io/WKTWriter.h>
#include <geos/operation/distance/IndexedFacetDistance.h>
#include <geos/operation/intersection/Rectangle.h>
#include <geos/operation/intersection/RectangleIntersection.h>
#include <geos/operation/polygonize/Polygonizer.h>
#include <geos/operation/union/UnaryUnionOp.h>
#include <geos/operation/valid/IsValidOp.h>
#include <geos/operation/valid/MakeValid.h>
#include <geos/simplify/DouglasPeuckerSimplifier.h>
#include <geos/simplify/TopologyPreservingSimplifier.h>
#include <geos/triangulate/DelaunayTriangulationBuilder.h>
#include <geos/triangulate/VoronoiDiagramBuilder.h>
#include <geos/version.h>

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
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using geos::geom::CoordinateXY;
using geos::geom::Envelope;
using geos::geom::Geometry;
using geos::geom::GeometryFactory;
using geos::geom::Point;
using geos::geom::prep::PreparedGeometry;
using geos::geom::prep::PreparedGeometryFactory;

template <class T>
inline void do_not_optimize(T const& value) {
    asm volatile("" : : "r,m"(value) : "memory");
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

inline double box_distance(const Box2D& a, const Box2D& b) {
    double dx = 0.0;
    if (a.maxx < b.minx)
        dx = b.minx - a.maxx;
    else if (b.maxx < a.minx)
        dx = a.minx - b.maxx;
    double dy = 0.0;
    if (a.maxy < b.miny)
        dy = b.miny - a.maxy;
    else if (b.maxy < a.miny)
        dy = a.miny - b.maxy;
    return std::sqrt(dx * dx + dy * dy);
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

std::unique_ptr<Geometry> parse_wkb(const GeometryFactory& gf, const std::vector<uint8_t>& wkb) {
    geos::io::WKBReader reader(gf);
    auto g = reader.read(wkb.data(), wkb.size());
    if (!g) {
        std::fprintf(stderr, "Native WKB parse failed\n");
        std::exit(1);
    }
    return g;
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
       << ",\"engine\":\"cpp_native\""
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

struct alignas(64) ThreadSlot {
    int64_t hits = 0;
    uint64_t weighted = 0;
};

struct BoxItemDistance {
    double operator()(const Box2D* a, const Box2D* b) const { return box_distance(*a, *b); }
};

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
            std::cout << GEOS_VERSION << " (C++ native API)\n";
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
    auto gf_ptr = GeometryFactory::create();
    const GeometryFactory& gf = *gf_ptr;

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
    const auto mixed_valid_wkbs = read_wkb_list(fpath("mixed_valid_batch.wkb_list"));
    const auto mt_buf_wkbs = read_wkb_list(fpath("mt_buffer_batch.wkb_list"));

    const auto dist_a_wkb = read_bytes(fpath("dist_poly_a.wkb"));
    const auto dist_b_wkb = read_bytes(fpath("dist_poly_b.wkb"));
    const auto hausdorff_a_wkb = read_bytes(fpath("hausdorff_line_a.wkb"));
    const auto hausdorff_b_wkb = read_bytes(fpath("hausdorff_line_b.wkb"));
    const auto polygonize_wkbs = read_wkb_list(fpath("polygonize_lines.wkb_list"));
    const auto pred_poly_wkbs = read_wkb_list(fpath("pred_poly_batch.wkb_list"));

    // Pre-parse shared geometries outside timed loops.
    auto dense_poly = parse_wkb(gf, dense_poly_wkb);
    auto mc_geom = parse_wkb(gf, mc_wkb);
    auto overlay_a = parse_wkb(gf, overlay_a_wkb);
    auto overlay_b = parse_wkb(gf, overlay_b_wkb);
    auto union_batch = parse_wkb(gf, union_batch_wkb);
    auto dense_line = parse_wkb(gf, dense_line_wkb);
    auto buffer_poly = parse_wkb(gf, buffer_poly_wkb);
    auto sites_2k = parse_wkb(gf, sites_2k_wkb);
    auto sites_10k = parse_wkb(gf, sites_10k_wkb);
    auto dist_poly_a = parse_wkb(gf, dist_a_wkb);
    auto dist_poly_b = parse_wkb(gf, dist_b_wkb);
    auto hausdorff_a = parse_wkb(gf, hausdorff_a_wkb);
    auto hausdorff_b = parse_wkb(gf, hausdorff_b_wkb);

    std::vector<std::unique_ptr<Geometry>> invalid_polys;
    invalid_polys.reserve(invalid_wkbs.size());
    for (const auto& w : invalid_wkbs) invalid_polys.push_back(parse_wkb(gf, w));

    std::vector<std::unique_ptr<Geometry>> mixed_valid_polys;
    mixed_valid_polys.reserve(mixed_valid_wkbs.size());
    for (const auto& w : mixed_valid_wkbs) mixed_valid_polys.push_back(parse_wkb(gf, w));

    std::vector<std::unique_ptr<Geometry>> polygonize_lines;
    polygonize_lines.reserve(polygonize_wkbs.size());
    for (const auto& w : polygonize_wkbs) polygonize_lines.push_back(parse_wkb(gf, w));

    std::vector<std::unique_ptr<Geometry>> pred_poly_batch;
    pred_poly_batch.reserve(pred_poly_wkbs.size());
    for (const auto& w : pred_poly_wkbs) pred_poly_batch.push_back(parse_wkb(gf, w));

    // =========================================================================
    // 1. I/O Benchmarks (Direct C++ API: zero C-API malloc/strdup/ostringstream copy)
    // =========================================================================
    {
        geos::io::WKTReader wkt_r(gf);
        geos::io::WKTWriter wkt_w;
        wkt_w.setTrim(true);
        wkt_w.setRoundingPrecision(-1);

        geos::io::WKBReader wkb_r(gf);
        geos::io::WKBWriter wkb_w(2, geos::io::WKBConstants::wkbNDR, false);

        run_bench(
            cfg, "io_wkt_parse_dense_poly", "io", 1, 5, 18,
            [&]() {
                auto g = wkt_r.read(dense_poly_wkt);
                do_not_optimize(g.get());
            },
            [&]() {
                auto g = wkt_r.read(dense_poly_wkt);
                return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                                "14k_vert_poly"};
            });

        run_bench(
            cfg, "io_wkt_write_dense_poly", "io", 1, 5, 18,
            [&]() {
                std::string s = wkt_w.write(dense_poly.get());
                do_not_optimize(s.size());
                do_not_optimize(s[0]);
            },
            [&]() {
                std::string s = wkt_w.write(dense_poly.get());
                uint64_t h = fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size());
                auto back = wkt_r.read(s);
                return Checksum{static_cast<int64_t>(s.size()), h, back->getArea(),
                                "exact_wkt_fnv1a"};
            });

        run_bench(
            cfg, "io_wkb_parse_dense_poly", "io", 1, 50, 21,
            [&]() {
                auto g = wkb_r.read(dense_poly_wkb.data(), dense_poly_wkb.size());
                do_not_optimize(g.get());
            },
            [&]() {
                auto g = wkb_r.read(dense_poly_wkb.data(), dense_poly_wkb.size());
                return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                                "14k_vert_poly"};
            });

        run_bench(
            cfg, "io_wkb_write_dense_poly", "io", 1, 50, 21,
            [&]() {
                std::ostringstream os(std::ios_base::binary);
                wkb_w.write(*dense_poly, os);
                std::string out = os.str();
                do_not_optimize(out.size());
                do_not_optimize(out[0]);
            },
            [&]() {
                std::ostringstream os(std::ios_base::binary);
                wkb_w.write(*dense_poly, os);
                std::string out = os.str();
                return Checksum{static_cast<int64_t>(out.size()),
                                fnv1a_64(reinterpret_cast<const uint8_t*>(out.data()), out.size()),
                                0.0, "exact_wkb_fnv1a"};
            });

        run_bench(
            cfg, "io_wkt_parse_collection", "io", 1, 5, 18,
            [&]() {
                auto g = wkt_r.read(mc_wkt);
                do_not_optimize(g.get());
            },
            [&]() {
                auto g = wkt_r.read(mc_wkt);
                return Checksum{static_cast<int64_t>(g->getNumPoints()),
                                static_cast<uint64_t>(g->getNumGeometries()), g->getArea(),
                                "700_geoms"};
            });

        run_bench(
            cfg, "io_wkt_write_collection", "io", 1, 5, 18,
            [&]() {
                std::string s = wkt_w.write(mc_geom.get());
                do_not_optimize(s.size());
                do_not_optimize(s[0]);
            },
            [&]() {
                std::string s = wkt_w.write(mc_geom.get());
                uint64_t h = fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size());
                auto back = wkt_r.read(s);
                return Checksum{static_cast<int64_t>(s.size()), h, back->getArea(),
                                "exact_wkt_fnv1a"};
            });

        run_bench(
            cfg, "io_wkb_parse_collection", "io", 1, 50, 21,
            [&]() {
                auto g = wkb_r.read(mc_wkb.data(), mc_wkb.size());
                do_not_optimize(g.get());
            },
            [&]() {
                auto g = wkb_r.read(mc_wkb.data(), mc_wkb.size());
                return Checksum{static_cast<int64_t>(g->getNumPoints()),
                                static_cast<uint64_t>(g->getNumGeometries()), g->getArea(),
                                "700_geoms"};
            });

        run_bench(
            cfg, "io_wkb_write_collection", "io", 1, 50, 21,
            [&]() {
                std::ostringstream os(std::ios_base::binary);
                wkb_w.write(*mc_geom, os);
                std::string out = os.str();
                do_not_optimize(out.size());
                do_not_optimize(out[0]);
            },
            [&]() {
                std::ostringstream os(std::ios_base::binary);
                wkb_w.write(*mc_geom, os);
                std::string out = os.str();
                return Checksum{static_cast<int64_t>(out.size()),
                                fnv1a_64(reinterpret_cast<const uint8_t*>(out.data()), out.size()),
                                0.0, "exact_wkb_fnv1a"};
            });
    }

    // =========================================================================
    // 2. Predicates Benchmarks (Direct C++ API: zero C-API try/catch per call)
    // =========================================================================
    {
        std::vector<std::unique_ptr<Point>> pt_geoms_100k;
        pt_geoms_100k.reserve(query_pts_100k.size());
        for (const auto& p : query_pts_100k) {
            pt_geoms_100k.push_back(gf.createPoint(CoordinateXY(p.x, p.y)));
        }

        auto warm_pt0 = gf.createPoint(CoordinateXY(500.0, 500.0));
        auto warm_pt1 = gf.createPoint(CoordinateXY(510.0, 510.0));

        run_bench(
            cfg, "pred_prepared_build_dense", "predicates", 1, 5, 18,
            [&]() {
                auto p = PreparedGeometryFactory::prepare(dense_poly.get());
                bool r0 = p->contains(warm_pt0.get());
                bool r1 = p->contains(warm_pt1.get());
                do_not_optimize(r0);
                do_not_optimize(r1);
            },
            [&]() {
                auto p = PreparedGeometryFactory::prepare(dense_poly.get());
                int64_t r = (p->contains(warm_pt0.get()) ? 1 : 0) +
                            (p->contains(warm_pt1.get()) ? 1 : 0);
                return Checksum{r, 0, 0.0, "prepare_plus_pia_index"};
            });

        auto prep = PreparedGeometryFactory::prepare(dense_poly.get());
        (void)prep->contains(warm_pt0.get());
        (void)prep->contains(warm_pt1.get());
        (void)prep->intersects(pred_poly_batch[0].get());

        auto run_prep_intersects = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < pt_geoms_100k.size(); ++i) {
                if (prep->intersects(pt_geoms_100k[i].get())) {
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
                if (prep->contains(pt_geoms_100k[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "100k_pts_vs_14k_poly"};
        };

        // Mirrors GEOSPreparedContainsXY_r: reuse a single mutable Point without C-API execute().
        auto reusable_pt = gf.createPoint(CoordinateXY(0.0, 0.0));
        auto run_prep_contains_xy = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < query_pts_100k.size(); ++i) {
                reusable_pt->setXY(query_pts_100k[i].x, query_pts_100k[i].y);
                if (prep->contains(reusable_pt.get())) {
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
                if (dense_poly->intersects(pt_geoms_100k[i].get())) {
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
                if (dense_poly->contains(pt_geoms_100k[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "500_pts_vs_14k_poly"};
        };

        auto run_prep_poly_intersects = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < pred_poly_batch.size(); ++i) {
                if (prep->intersects(pred_poly_batch[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            do_not_optimize(hits);
            do_not_optimize(weighted);
            return Checksum{hits, weighted, 0.0, "200_polys_vs_14k_poly"};
        };

        run_bench(cfg, "pred_prepared_intersects_100k", "predicates", 100000, 1, 18,
                  [&]() { (void)run_prep_intersects(); }, run_prep_intersects);
        run_bench(cfg, "pred_prepared_contains_100k", "predicates", 100000, 1, 18,
                  [&]() { (void)run_prep_contains(); }, run_prep_contains);
        run_bench(cfg, "pred_prepared_contains_xy_100k", "predicates", 100000, 1, 18,
                  [&]() { (void)run_prep_contains_xy(); }, run_prep_contains_xy);
        run_bench(cfg, "pred_unprepared_intersects_500", "predicates", unprep_n, 1, 15,
                  [&]() { (void)run_unprep_intersects(); }, run_unprep_intersects);
        run_bench(cfg, "pred_unprepared_contains_500", "predicates", unprep_n, 1, 15,
                  [&]() { (void)run_unprep_contains(); }, run_unprep_contains);

        run_bench(
            cfg, "pred_relate_poly_poly", "predicates", 1, 5, 18,
            [&]() {
                auto im = overlay_a->relate(overlay_b.get());
                std::string s = im->toString();
                do_not_optimize(s.size());
                do_not_optimize(s[0]);
            },
            [&]() {
                auto im = overlay_a->relate(overlay_b.get());
                std::string s = im->toString();
                uint64_t h = fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size());
                return Checksum{static_cast<int64_t>(s.size()), h, 0.0, "3.6k_x_3.6k_de9im"};
            });

        run_bench(cfg, "pred_prepared_poly_intersects_batch", "predicates", pred_poly_batch.size(), 5, 18,
                  [&]() { (void)run_prep_poly_intersects(); }, run_prep_poly_intersects);
    }

    // =========================================================================
    // 3. Overlay Benchmarks
    // =========================================================================
    run_bench(
        cfg, "overlay_intersection", "overlay", 1, 5, 18,
        [&]() {
            auto g = overlay_a->intersection(overlay_b.get());
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = overlay_a->intersection(overlay_b.get());
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "3.6k_x_3.6k_polys"};
        });

    run_bench(
        cfg, "overlay_difference", "overlay", 1, 5, 18,
        [&]() {
            auto g = overlay_a->difference(overlay_b.get());
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = overlay_a->difference(overlay_b.get());
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "3.6k_x_3.6k_polys"};
        });

    run_bench(
        cfg, "overlay_unary_union", "overlay", 1, 1, 15,
        [&]() {
            auto g = geos::operation::geounion::UnaryUnionOp::Union(*union_batch);
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = geos::operation::geounion::UnaryUnionOp::Union(*union_batch);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "200_overlapping_polys"};
        });

    run_bench(
        cfg, "overlay_clip_by_rect", "overlay", 1, 10, 18,
        [&]() {
            geos::operation::intersection::Rectangle rect(200.0, 200.0, 800.0, 800.0);
            auto g = geos::operation::intersection::RectangleIntersection::clip(*dense_poly, rect);
            do_not_optimize(g.get());
        },
        [&]() {
            geos::operation::intersection::Rectangle rect(200.0, 200.0, 800.0, 800.0);
            auto g = geos::operation::intersection::RectangleIntersection::clip(*dense_poly, rect);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "14k_poly_clip_rect"};
        });

    // =========================================================================
    // 4. Buffer Benchmarks
    // =========================================================================
    run_bench(
        cfg, "buffer_linestring_pos", "buffer", 1, 1, 15,
        [&]() {
            auto g = dense_line->buffer(2.5, 8);
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = dense_line->buffer(2.5, 8);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "2k_line_w2.5_q8"};
        });

    run_bench(
        cfg, "buffer_polygon_pos", "buffer", 1, 5, 18,
        [&]() {
            auto g = buffer_poly->buffer(3.0, 8);
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = buffer_poly->buffer(3.0, 8);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "1.9k_poly_w+3.0_q8"};
        });

    run_bench(
        cfg, "buffer_polygon_neg", "buffer", 1, 5, 18,
        [&]() {
            auto g = buffer_poly->buffer(-2.0, 8);
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = buffer_poly->buffer(-2.0, 8);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "1.9k_poly_w-2.0_q8"};
        });

    // =========================================================================
    // 5. Distance Benchmarks
    // =========================================================================
    run_bench(
        cfg, "dist_polygon_pair", "distance", 1, 5, 18,
        [&]() {
            double d = dist_poly_a->distance(dist_poly_b.get());
            do_not_optimize(d);
        },
        [&]() {
            double d = dist_poly_a->distance(dist_poly_b.get());
            return Checksum{0, 0, d, "2k_x_2k_disjoint_polys"};
        });

    run_bench(
        cfg, "dist_indexed_polygon_pair", "distance", 1, 5, 18,
        [&]() {
            double d = geos::operation::distance::IndexedFacetDistance::distance(
                dist_poly_a.get(), dist_poly_b.get());
            do_not_optimize(d);
        },
        [&]() {
            double d = geos::operation::distance::IndexedFacetDistance::distance(
                dist_poly_a.get(), dist_poly_b.get());
            return Checksum{0, 0, d, "2k_x_2k_indexed_facet"};
        });

    run_bench(
        cfg, "dist_hausdorff_linestrings", "distance", 1, 1, 15,
        [&]() {
            double d = geos::algorithm::distance::DiscreteHausdorffDistance::distance(
                *hausdorff_a, *hausdorff_b);
            do_not_optimize(d);
        },
        [&]() {
            double d = geos::algorithm::distance::DiscreteHausdorffDistance::distance(
                *hausdorff_a, *hausdorff_b);
            return Checksum{0, 0, d, "1k_x_1k_lines"};
        });

    // =========================================================================
    // 6. Simplify Benchmarks
    // =========================================================================
    run_bench(
        cfg, "simplify_dp_dense_poly", "simplify", 1, 10, 18,
        [&]() {
            auto g = geos::simplify::DouglasPeuckerSimplifier::simplify(dense_poly.get(), 2.0);
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = geos::simplify::DouglasPeuckerSimplifier::simplify(dense_poly.get(), 2.0);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "14k_poly_dp_tol2"};
        });

    run_bench(
        cfg, "simplify_tp_dense_poly", "simplify", 1, 5, 18,
        [&]() {
            auto g = geos::simplify::TopologyPreservingSimplifier::simplify(dense_poly.get(), 2.0);
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = geos::simplify::TopologyPreservingSimplifier::simplify(dense_poly.get(), 2.0);
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "14k_poly_tp_tol2"};
        });

    // =========================================================================
    // 7. Construction (Hulls & Polygonize) Benchmarks
    // =========================================================================
    run_bench(
        cfg, "hull_convex_10k", "construction", 10000, 10, 18,
        [&]() {
            auto g = sites_10k->convexHull();
            do_not_optimize(g.get());
        },
        [&]() {
            auto g = sites_10k->convexHull();
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "10k_sites_convex"};
        });

    run_bench(
        cfg, "hull_concave_2k", "construction", 2000, 1, 15,
        [&]() {
            geos::algorithm::hull::ConcaveHull hull(sites_2k.get());
            hull.setMaximumEdgeLengthRatio(0.15);
            hull.setHolesAllowed(false);
            auto g = hull.getHull();
            do_not_optimize(g.get());
        },
        [&]() {
            geos::algorithm::hull::ConcaveHull hull(sites_2k.get());
            hull.setMaximumEdgeLengthRatio(0.15);
            hull.setHolesAllowed(false);
            auto g = hull.getHull();
            return Checksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea(),
                            "2k_sites_ratio0.15"};
        });

    run_bench(
        cfg, "construct_polygonize_grid", "construction", polygonize_lines.size(), 5, 18,
        [&]() {
            geos::operation::polygonize::Polygonizer plgnzr;
            for (const auto& l : polygonize_lines) plgnzr.add(l.get());
            auto polys = plgnzr.getSurfaces();
            auto out = gf.createGeometryCollection(std::move(polys));
            do_not_optimize(out.get());
        },
        [&]() {
            geos::operation::polygonize::Polygonizer plgnzr;
            for (const auto& l : polygonize_lines) plgnzr.add(l.get());
            auto polys = plgnzr.getSurfaces();
            auto out = gf.createGeometryCollection(std::move(polys));
            return Checksum{static_cast<int64_t>(out->getNumGeometries()),
                            static_cast<uint64_t>(out->getNumPoints()), out->getArea(),
                            "840_segs_400_faces"};
        });

    // =========================================================================
    // 8. Triangulation Benchmarks
    // =========================================================================
    run_bench(
        cfg, "tri_delaunay_2k", "triangulation", 2000, 3, 18,
        [&]() {
            geos::triangulate::DelaunayTriangulationBuilder builder;
            builder.setTolerance(0.0);
            builder.setSites(*sites_2k);
            auto g = builder.getTriangles(gf);
            do_not_optimize(g.get());
        },
        [&]() {
            geos::triangulate::DelaunayTriangulationBuilder builder;
            builder.setTolerance(0.0);
            builder.setSites(*sites_2k);
            auto g = builder.getTriangles(gf);
            return Checksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea(),
                            "2k_sites_triangles"};
        });

    run_bench(
        cfg, "tri_delaunay_10k", "triangulation", 10000, 1, 15,
        [&]() {
            geos::triangulate::DelaunayTriangulationBuilder builder;
            builder.setTolerance(0.0);
            builder.setSites(*sites_10k);
            auto g = builder.getTriangles(gf);
            do_not_optimize(g.get());
        },
        [&]() {
            geos::triangulate::DelaunayTriangulationBuilder builder;
            builder.setTolerance(0.0);
            builder.setSites(*sites_10k);
            auto g = builder.getTriangles(gf);
            return Checksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea(),
                            "10k_sites_triangles"};
        });

    run_bench(
        cfg, "tri_voronoi_2k", "triangulation", 2000, 1, 18,
        [&]() {
            geos::triangulate::VoronoiDiagramBuilder builder;
            builder.setSites(*sites_2k);
            builder.setTolerance(0.0);
            builder.setOrdered(false);
            auto g = builder.getDiagram(gf);
            do_not_optimize(g.get());
        },
        [&]() {
            geos::triangulate::VoronoiDiagramBuilder builder;
            builder.setSites(*sites_2k);
            builder.setTolerance(0.0);
            builder.setOrdered(false);
            auto g = builder.getDiagram(gf);
            return Checksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea(),
                            "2k_sites_cells"};
        });

    run_bench(
        cfg, "tri_voronoi_10k", "triangulation", 10000, 1, 15,
        [&]() {
            geos::triangulate::VoronoiDiagramBuilder builder;
            builder.setSites(*sites_10k);
            builder.setTolerance(0.0);
            builder.setOrdered(false);
            auto g = builder.getDiagram(gf);
            do_not_optimize(g.get());
        },
        [&]() {
            geos::triangulate::VoronoiDiagramBuilder builder;
            builder.setSites(*sites_10k);
            builder.setTolerance(0.0);
            builder.setOrdered(false);
            auto g = builder.getDiagram(gf);
            return Checksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea(),
                            "10k_sites_cells"};
        });

    // =========================================================================
    // 9. Spatial Index (TemplateSTRtree<size_t> with inlined lambda/functor)
    // =========================================================================
    {
        std::vector<std::unique_ptr<Geometry>> item_geoms;
        item_geoms.reserve(str_items_boxes.size());
        for (const auto& b : str_items_boxes) {
            Envelope env(b.minx, b.maxx, b.miny, b.maxy);
            item_geoms.push_back(gf.toGeometry(&env));
        }
        std::vector<std::unique_ptr<Geometry>> query_geoms;
        query_geoms.reserve(str_queries_boxes.size());
        for (const auto& b : str_queries_boxes) {
            Envelope env(b.minx, b.maxx, b.miny, b.maxy);
            query_geoms.push_back(gf.toGeometry(&env));
        }

        std::vector<Box2D> all_boxes;
        all_boxes.reserve(str_items_boxes.size() + str_queries_boxes.size());
        all_boxes.insert(all_boxes.end(), str_items_boxes.begin(), str_items_boxes.end());
        all_boxes.insert(all_boxes.end(), str_queries_boxes.begin(), str_queries_boxes.end());
        const size_t n_items = str_items_boxes.size();

        const Box2D* base_ptr = all_boxes.data();

        auto run_str_build = [&]() -> Checksum {
            geos::index::strtree::TemplateSTRtree<const Box2D*> tree(10);
            for (size_t i = 0; i < item_geoms.size(); ++i) {
                tree.insert(*item_geoms[i]->getEnvelopeInternal(), &all_boxes[i]);
            }
            tree.build();
            int64_t hits = 0;
            uint64_t hash = 0;
            tree.query(*query_geoms[0]->getEnvelopeInternal(), [&](const Box2D* item_ptr) {
                size_t item_idx = static_cast<size_t>(item_ptr - base_ptr);
                hits += 1;
                hash += (item_idx + 1ULL);
            });
            do_not_optimize(hits);
            do_not_optimize(hash);
            return Checksum{hits, hash, 0.0, "50k_items_cap10"};
        };

        run_bench(cfg, "strtree_build_50k", "spatial_index", 50000, 1, 18,
                  [&]() { (void)run_str_build(); }, run_str_build);

        geos::index::strtree::TemplateSTRtree<const Box2D*> prebuilt(10);
        for (size_t i = 0; i < item_geoms.size(); ++i) {
            prebuilt.insert(*item_geoms[i]->getEnvelopeInternal(), &all_boxes[i]);
        }
        prebuilt.build();

        auto run_str_query = [&]() -> Checksum {
            int64_t hits = 0;
            uint64_t hash = 0;
            for (size_t q = 0; q < query_geoms.size(); ++q) {
                const uint64_t q1 = q + 1ULL;
                prebuilt.query(*query_geoms[q]->getEnvelopeInternal(), [&](const Box2D* item_ptr) {
                    size_t item_idx = static_cast<size_t>(item_ptr - base_ptr);
                    hits += 1;
                    hash += q1 * (item_idx + 1ULL);
                });
            }
            do_not_optimize(hits);
            do_not_optimize(hash);
            return Checksum{hits, hash, 0.0, "50k_queries_vs_50k_items"};
        };

        run_bench(cfg, "strtree_query_50k", "spatial_index", 50000, 1, 18,
                  [&]() { (void)run_str_query(); }, run_str_query);

        const size_t nn_queries = 10000;
        BoxItemDistance dist_fn{};
        auto run_str_nearest = [&]() -> Checksum {
            int64_t zero_hits = 0;
            double total_dist = 0.0;
            for (size_t q = 0; q < nn_queries; ++q) {
                const Box2D* q_ptr = &all_boxes[n_items + q];
                const Box2D* nearest = prebuilt.nearestNeighbour(
                    *query_geoms[q]->getEnvelopeInternal(), q_ptr, dist_fn);
                if (!nearest) std::exit(1);
                double d = box_distance(*nearest, *q_ptr);
                if (d == 0.0) zero_hits += 1;
                total_dist += d;
            }
            do_not_optimize(zero_hits);
            do_not_optimize(total_dist);
            return Checksum{zero_hits, 0, total_dist, "10k_nn_vs_50k_items"};
        };

        run_bench(cfg, "strtree_nearest_10k", "spatial_index", nn_queries, 1, 18,
                  [&]() { (void)run_str_nearest(); }, run_str_nearest);
    }

    // =========================================================================
    // 10. Validation Benchmarks
    // =========================================================================
    run_bench(
        cfg, "valid_is_valid_complex", "validation", 1, 5, 18,
        [&]() {
            geos::operation::valid::IsValidOp op(dense_poly.get());
            bool v = op.isValid();
            do_not_optimize(v);
        },
        [&]() {
            geos::operation::valid::IsValidOp op(dense_poly.get());
            bool v = op.isValid();
            return Checksum{v ? 1 : 0, 0, 0.0, "14k_valid_poly"};
        });

    auto run_is_valid_mixed = [&]() -> Checksum {
        int64_t valid_cnt = 0;
        uint64_t weighted = 0;
        for (size_t i = 0; i < mixed_valid_polys.size(); ++i) {
            geos::operation::valid::IsValidOp op(mixed_valid_polys[i].get());
            if (op.isValid()) {
                valid_cnt += 1;
                weighted += (i + 1ULL);
            }
        }
        do_not_optimize(valid_cnt);
        do_not_optimize(weighted);
        return Checksum{valid_cnt, weighted, 0.0, "50_valid_50_invalid_polys"};
    };

    run_bench(cfg, "valid_is_valid_mixed_batch", "validation", mixed_valid_polys.size(), 5, 18,
              [&]() { (void)run_is_valid_mixed(); }, run_is_valid_mixed);

    run_bench(
        cfg, "valid_make_valid_batch", "validation", invalid_polys.size(), 1, 15,
        [&]() {
            for (const auto& g : invalid_polys) {
                geos::operation::valid::MakeValid mv;
                auto r = mv.build(g.get());
                do_not_optimize(r.get());
            }
        },
        [&]() {
            int64_t total_coords = 0;
            uint64_t valid_repaired = 0;
            double total_area = 0.0;
            for (const auto& g : invalid_polys) {
                geos::operation::valid::MakeValid mv;
                auto r = mv.build(g.get());
                total_coords += static_cast<int64_t>(r->getNumPoints());
                total_area += r->getArea();
                geos::operation::valid::IsValidOp vop(r.get());
                if (vop.isValid()) valid_repaired += 1;
            }
            return Checksum{total_coords, valid_repaired, total_area, "100_invalid_repaired"};
        });

    // =========================================================================
    // 11. Multithreaded Scaling Benchmarks (1 vs 4 vs 8 threads)
    // =========================================================================
    {
        for (int n_threads : {1, 4, 8}) {
            std::string bname = "mt_prepared_contains_" + std::to_string(n_threads) + "t";
            if (!cfg.filter.empty() && bname.find(cfg.filter) == std::string::npos) {
                continue;
            }
            if (n_threads == 1) {
                std::vector<std::unique_ptr<Point>> pt_geoms_400k;
                pt_geoms_400k.reserve(query_pts_400k.size());
                for (const auto& p : query_pts_400k) {
                    pt_geoms_400k.push_back(gf.createPoint(CoordinateXY(p.x, p.y)));
                }
                auto prep = PreparedGeometryFactory::prepare(dense_poly.get());
                auto w0 = gf.createPoint(CoordinateXY(500.0, 500.0));
                auto w1 = gf.createPoint(CoordinateXY(510.0, 510.0));
                (void)prep->contains(w0.get());
                (void)prep->contains(w1.get());
                auto fn = [&]() -> Checksum {
                    int64_t hits = 0;
                    uint64_t weighted = 0;
                    for (size_t i = 0; i < pt_geoms_400k.size(); ++i) {
                        if (prep->contains(pt_geoms_400k[i].get())) {
                            hits += 1;
                            weighted += (i + 1ULL);
                        }
                    }
                    do_not_optimize(hits);
                    do_not_optimize(weighted);
                    return Checksum{hits, weighted, 0.0, "400k_pts_1t"};
                };
                run_bench(cfg, bname, "multithreaded", 400000, 1, 15, [&]() { (void)fn(); }, fn);
            } else {
                int warmup = cfg.smoke ? 1 : 3;
                int samples = cfg.smoke ? 2 : 15;
                if (cfg.warmup_override >= 0) warmup = cfg.warmup_override;
                if (cfg.samples_override >= 0) samples = cfg.samples_override;

                std::atomic<bool> stop{false};
                ReusableBarrier start_bar(static_cast<size_t>(n_threads) + 1);
                ReusableBarrier end_bar(static_cast<size_t>(n_threads) + 1);
                std::vector<ThreadSlot> slots(static_cast<size_t>(n_threads));

                std::vector<std::thread> workers;
                workers.reserve(static_cast<size_t>(n_threads));
                const size_t total = query_pts_400k.size();
                for (int tid = 0; tid < n_threads; ++tid) {
                    workers.emplace_back([&, tid]() {
                        auto tgf_ptr = GeometryFactory::create();
                        const GeometryFactory& tgf = *tgf_ptr;
                        auto tpoly = parse_wkb(tgf, dense_poly_wkb);
                        auto tprep = PreparedGeometryFactory::prepare(tpoly.get());
                        auto w0 = tgf.createPoint(CoordinateXY(500.0, 500.0));
                        auto w1 = tgf.createPoint(CoordinateXY(510.0, 510.0));
                        (void)tprep->contains(w0.get());
                        (void)tprep->contains(w1.get());

                        const size_t lo = (total * static_cast<size_t>(tid)) / static_cast<size_t>(n_threads);
                        const size_t hi =
                            (total * static_cast<size_t>(tid + 1)) / static_cast<size_t>(n_threads);
                        std::vector<std::unique_ptr<Point>> local_pts;
                        local_pts.reserve(hi - lo);
                        for (size_t i = lo; i < hi; ++i) {
                            local_pts.push_back(
                                tgf.createPoint(CoordinateXY(query_pts_400k[i].x, query_pts_400k[i].y)));
                        }

                        while (true) {
                            start_bar.wait();
                            if (stop.load(std::memory_order_relaxed)) break;
                            int64_t hits = 0;
                            uint64_t weighted = 0;
                            for (size_t j = 0; j < local_pts.size(); ++j) {
                                if (tprep->contains(local_pts[j].get())) {
                                    hits += 1;
                                    weighted += (lo + j + 1ULL);
                                }
                            }
                            slots[static_cast<size_t>(tid)].hits = hits;
                            slots[static_cast<size_t>(tid)].weighted = weighted;
                            end_bar.wait();
                        }
                    });
                }

                auto run_once = [&]() -> Checksum {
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
                    for (int tid = 0; tid < n_threads; ++tid)
                        sink += slots[static_cast<size_t>(tid)].hits;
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
    }

    {
        const size_t n_items = mt_buf_wkbs.size();
        for (int n_threads : {1, 4, 8}) {
            std::string bname = "mt_buffer_batch_" + std::to_string(n_threads) + "t";
            if (!cfg.filter.empty() && bname.find(cfg.filter) == std::string::npos) {
                continue;
            }
            if (n_threads == 1) {
                std::vector<std::unique_ptr<Geometry>> buf_geoms;
                buf_geoms.reserve(n_items);
                for (const auto& w : mt_buf_wkbs) buf_geoms.push_back(parse_wkb(gf, w));
                run_bench(
                    cfg, bname, "multithreaded", n_items, 1, 15,
                    [&]() {
                        for (size_t i = 0; i < n_items; ++i) {
                            auto r = buf_geoms[i]->buffer(2.0, 8);
                            do_not_optimize(r.get());
                        }
                    },
                    [&]() {
                        int64_t total_coords = 0;
                        double total_area = 0.0;
                        for (size_t i = 0; i < n_items; ++i) {
                            auto r = buf_geoms[i]->buffer(2.0, 8);
                            total_coords += static_cast<int64_t>(r->getNumPoints());
                            total_area += r->getArea();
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
                        auto tgf_ptr = GeometryFactory::create();
                        const GeometryFactory& tgf = *tgf_ptr;
                        std::vector<std::unique_ptr<Geometry>> local_geoms;
                        local_geoms.reserve(n_items);
                        for (const auto& w : mt_buf_wkbs) local_geoms.push_back(parse_wkb(tgf, w));

                        while (true) {
                            start_bar.wait();
                            if (stop.load(std::memory_order_relaxed)) break;
                            bool verify = collect_verify.load(std::memory_order_relaxed);
                            while (true) {
                                size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                                if (idx >= n_items) break;
                                auto r = local_geoms[idx]->buffer(2.0, 8);
                                if (verify) {
                                    item_coords[idx] = static_cast<int64_t>(r->getNumPoints());
                                    item_areas[idx] = r->getArea();
                                } else {
                                    do_not_optimize(r.get());
                                }
                            }
                            end_bar.wait();
                        }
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
    }

    return 0;
}
