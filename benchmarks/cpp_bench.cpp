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
#if defined(_MSC_VER)
    volatile T sink = value;
    (void)sink;
#else
    asm volatile("" : : "r,m"(value) : "memory");
#endif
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

struct Checksum {
    int64_t i64 = 0;
    uint64_t u64 = 0;
    double f64 = 0.0;
};

struct Workload {
    std::string name;
    std::string category;
    std::string op;
    uint64_t ops_per_call = 1;
    int iters = 1;
    int threads = 1;
    double param_f64 = 0.0;
    int32_t param_i32 = 0;
    uint64_t count = 0;
    double rect[4] = {0.0, 0.0, 0.0, 0.0};
    std::string meta;
};

struct WkbSpan {
    size_t offset;
    size_t len;
};

struct WkbList {
    std::vector<uint8_t> raw;
    std::vector<WkbSpan> spans;

    size_t size() const { return spans.size(); }
    const uint8_t* data(size_t i) const { return raw.data() + spans[i].offset; }
    size_t len(size_t i) const { return spans[i].len; }
};

inline uint64_t fnv1a_64(const uint8_t* data, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; ++i) {
        h ^= static_cast<uint64_t>(data[i]);
        h *= 1099511628211ULL;
    }
    return h;
}

inline double box_distance(const Box2D& a, const Box2D& b) {
    double dx = a.maxx < b.minx ? b.minx - a.maxx : (b.maxx < a.minx ? a.minx - b.maxx : 0.0);
    double dy = a.maxy < b.miny ? b.miny - a.maxy : (b.maxy < a.miny ? a.miny - b.maxy : 0.0);
    return std::sqrt(dx * dx + dy * dy);
}

struct BoxItemDistance {
    double operator()(const Box2D* a, const Box2D* b) const { return box_distance(*a, *b); }
};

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
    auto b = read_bytes(path);
    return std::string(reinterpret_cast<const char*>(b.data()), b.size());
}

template <typename T>
std::vector<T> read_pod_array(const std::string& path) {
    auto bytes = read_bytes(path);
    if (bytes.size() < 8) std::exit(1);
    uint64_t count = 0;
    std::memcpy(&count, bytes.data(), 8);
    if (bytes.size() != 8 + count * sizeof(T)) {
        std::fprintf(stderr, "Corrupt binary fixture: %s\n", path.c_str());
        std::exit(1);
    }
    std::vector<T> out(count);
    std::memcpy(out.data(), bytes.data() + 8, count * sizeof(T));
    return out;
}

WkbList read_wkb_list(const std::string& path) {
    WkbList out;
    out.raw = read_bytes(path);
    if (out.raw.size() < 8) std::exit(1);
    uint64_t count = 0;
    std::memcpy(&count, out.raw.data(), 8);
    out.spans.reserve(count);
    size_t off = 8;
    for (uint64_t i = 0; i < count; ++i) {
        uint64_t len = 0;
        std::memcpy(&len, out.raw.data() + off, 8);
        off += 8;
        out.spans.push_back(WkbSpan{off, static_cast<size_t>(len)});
        off += static_cast<size_t>(len);
    }
    return out;
}

std::unique_ptr<Geometry> parse_wkb(const GeometryFactory& gf, const uint8_t* data, size_t len) {
    geos::io::WKBReader reader(gf);
    auto g = reader.read(data, len);
    if (!g) {
        std::fprintf(stderr, "C++ WKB parse failed\n");
        std::exit(1);
    }
    return g;
}

std::vector<std::unique_ptr<Geometry>> parse_wkb_list(const GeometryFactory& gf, const WkbList& list) {
    std::vector<std::unique_ptr<Geometry>> out;
    out.reserve(list.size());
    for (size_t i = 0; i < list.size(); ++i) {
        out.push_back(parse_wkb(gf, list.data(i), list.len(i)));
    }
    return out;
}

std::vector<Workload> load_spec(const std::string& path) {
    std::ifstream f(path);
    if (!f) {
        std::fprintf(stderr, "Failed to open workload spec: %s\n", path.c_str());
        std::exit(1);
    }
    std::vector<Workload> out;
    std::string line;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> cols;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, '\t')) cols.push_back(cell);
        if (cols.size() != 11) {
            std::fprintf(stderr, "Malformed spec line (%zu cols): %s\n", cols.size(), line.c_str());
            std::exit(1);
        }
        Workload w;
        w.name = cols[0];
        w.category = cols[1];
        w.op = cols[2];
        w.ops_per_call = std::stoull(cols[3]);
        w.iters = std::stoi(cols[4]);
        w.threads = std::stoi(cols[5]);
        w.param_f64 = std::stod(cols[6]);
        w.param_i32 = static_cast<int32_t>(std::stoi(cols[7]));
        w.count = std::stoull(cols[8]);
        if (cols[9] != "-") {
            std::stringstream rs(cols[9]);
            for (int k = 0; k < 4; ++k) {
                std::string num;
                std::getline(rs, num, ',');
                w.rect[k] = std::stod(num);
            }
        }
        w.meta = cols[10];
        out.push_back(std::move(w));
    }
    return out;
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

struct State {
    GeometryFactory::Ptr gf_ptr;
    const GeometryFactory& gf;

    std::string dense_poly_wkt;
    std::vector<uint8_t> dense_poly_wkb;
    std::string mc_wkt;
    std::vector<uint8_t> mc_wkb;
    std::vector<Point2D> query_pts_100k;
    std::vector<Point2D> query_pts_400k;
    WkbList mt_buf_wkbs;

    std::unique_ptr<Geometry> dense_poly;
    std::unique_ptr<Geometry> mc_geom;
    std::unique_ptr<Geometry> overlay_a;
    std::unique_ptr<Geometry> overlay_b;
    std::unique_ptr<Geometry> union_batch;
    std::unique_ptr<Geometry> dense_line;
    std::unique_ptr<Geometry> buffer_poly;
    std::unique_ptr<Geometry> sites_2k;
    std::unique_ptr<Geometry> sites_10k;
    std::unique_ptr<Geometry> dist_poly_a;
    std::unique_ptr<Geometry> dist_poly_b;
    std::unique_ptr<Geometry> hausdorff_a;
    std::unique_ptr<Geometry> hausdorff_b;

    std::vector<std::unique_ptr<Geometry>> invalid_polys;
    std::vector<std::unique_ptr<Geometry>> mixed_valid_polys;
    std::vector<std::unique_ptr<Geometry>> polygonize_lines;
    std::vector<std::unique_ptr<Geometry>> pred_poly_batch;

    std::vector<std::unique_ptr<Point>> pt_geoms_100k;
    std::unique_ptr<Point> warm_pt0;
    std::unique_ptr<Point> warm_pt1;
    std::unique_ptr<Point> reusable_pt;
    std::unique_ptr<PreparedGeometry> prep_dense;

    geos::io::WKTReader wkt_r;
    geos::io::WKTWriter wkt_w;
    geos::io::WKBReader wkb_r;
    geos::io::WKBWriter wkb_w;

    std::vector<std::unique_ptr<Geometry>> str_item_geoms;
    std::vector<std::unique_ptr<Geometry>> str_query_geoms;
    std::vector<Box2D> all_boxes;
    size_t n_str_items = 0;
    geos::index::strtree::TemplateSTRtree<const Box2D*> prebuilt_tree;

    explicit State(const std::string& dir)
        : gf_ptr(GeometryFactory::create()),
          gf(*gf_ptr),
          wkt_r(gf),
          wkb_r(gf),
          wkb_w(2, geos::io::WKBConstants::wkbNDR, false),
          prebuilt_tree(10) {
        auto f = [&](const char* name) { return dir + "/" + name; };
        auto load_wkb = [&](const char* name) {
            auto b = read_bytes(f(name));
            return parse_wkb(gf, b.data(), b.size());
        };

        wkt_w.setTrim(true);
        wkt_w.setRoundingPrecision(-1);

        dense_poly_wkt = read_text(f("dense_poly.wkt"));
        dense_poly_wkb = read_bytes(f("dense_poly.wkb"));
        mc_wkt = read_text(f("multi_collection.wkt"));
        mc_wkb = read_bytes(f("multi_collection.wkb"));
        query_pts_100k = read_pod_array<Point2D>(f("query_points_100k.bin"));
        query_pts_400k = read_pod_array<Point2D>(f("query_points_400k.bin"));
        mt_buf_wkbs = read_wkb_list(f("mt_buffer_batch.wkb_list"));

        dense_poly = parse_wkb(gf, dense_poly_wkb.data(), dense_poly_wkb.size());
        mc_geom = parse_wkb(gf, mc_wkb.data(), mc_wkb.size());
        overlay_a = load_wkb("overlay_poly_a.wkb");
        overlay_b = load_wkb("overlay_poly_b.wkb");
        union_batch = load_wkb("union_batch.wkb");
        dense_line = load_wkb("dense_linestring.wkb");
        buffer_poly = load_wkb("buffer_poly.wkb");
        sites_2k = load_wkb("sites_2k.wkb");
        sites_10k = load_wkb("sites_10k.wkb");
        dist_poly_a = load_wkb("dist_poly_a.wkb");
        dist_poly_b = load_wkb("dist_poly_b.wkb");
        hausdorff_a = load_wkb("hausdorff_line_a.wkb");
        hausdorff_b = load_wkb("hausdorff_line_b.wkb");

        invalid_polys = parse_wkb_list(gf, read_wkb_list(f("invalid_polys_batch.wkb_list")));
        mixed_valid_polys = parse_wkb_list(gf, read_wkb_list(f("mixed_valid_batch.wkb_list")));
        polygonize_lines = parse_wkb_list(gf, read_wkb_list(f("polygonize_lines.wkb_list")));
        pred_poly_batch = parse_wkb_list(gf, read_wkb_list(f("pred_poly_batch.wkb_list")));

        pt_geoms_100k.reserve(query_pts_100k.size());
        for (const auto& p : query_pts_100k) {
            pt_geoms_100k.push_back(gf.createPoint(CoordinateXY(p.x, p.y)));
        }
        warm_pt0 = gf.createPoint(CoordinateXY(500.0, 500.0));
        warm_pt1 = gf.createPoint(CoordinateXY(510.0, 510.0));
        reusable_pt = gf.createPoint(CoordinateXY(0.0, 0.0));

        prep_dense = PreparedGeometryFactory::prepare(dense_poly.get());
        (void)prep_dense->contains(warm_pt0.get());
        (void)prep_dense->contains(warm_pt1.get());
        (void)prep_dense->intersects(pred_poly_batch[0].get());

        auto item_boxes = read_pod_array<Box2D>(f("strtree_items_50k.bin"));
        auto query_boxes = read_pod_array<Box2D>(f("strtree_queries_50k.bin"));
        n_str_items = item_boxes.size();
        str_item_geoms.reserve(item_boxes.size());
        for (const auto& b : item_boxes) {
            Envelope env(b.minx, b.maxx, b.miny, b.maxy);
            str_item_geoms.push_back(gf.toGeometry(&env));
        }
        str_query_geoms.reserve(query_boxes.size());
        for (const auto& b : query_boxes) {
            Envelope env(b.minx, b.maxx, b.miny, b.maxy);
            str_query_geoms.push_back(gf.toGeometry(&env));
        }
        all_boxes.reserve(item_boxes.size() + query_boxes.size());
        all_boxes.insert(all_boxes.end(), item_boxes.begin(), item_boxes.end());
        all_boxes.insert(all_boxes.end(), query_boxes.begin(), query_boxes.end());
        for (size_t i = 0; i < str_item_geoms.size(); ++i) {
            prebuilt_tree.insert(*str_item_geoms[i]->getEnvelopeInternal(), &all_boxes[i]);
        }
        prebuilt_tree.build();
    }
};

template <typename Pred>
uint64_t count_weighted(size_t n, Pred&& pred, bool verify, Checksum* out) {
    int64_t hits = 0;
    uint64_t weighted = 0;
    for (size_t i = 0; i < n; ++i) {
        if (pred(i)) {
            hits += 1;
            weighted += (i + 1ULL);
        }
    }
    if (verify && out) *out = Checksum{hits, weighted, 0.0};
    return static_cast<uint64_t>(hits) ^ weighted;
}

inline uint64_t geom_sink(const Geometry& g, bool verify, Checksum* out, bool with_geoms = false) {
    if (verify && out) {
        *out = Checksum{
            static_cast<int64_t>(g.getNumPoints()),
            with_geoms ? static_cast<uint64_t>(g.getNumGeometries()) : 0ULL,
            g.getArea(),
        };
    }
    return static_cast<uint64_t>(g.getGeometryTypeId());
}

inline uint64_t wkt_write_sink(State& st, const Geometry& g, bool verify, Checksum* out) {
    std::string s = st.wkt_w.write(&g);
    if (verify && out) {
        uint64_t h = fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size());
        auto back = st.wkt_r.read(s);
        *out = Checksum{static_cast<int64_t>(s.size()), h, back->getArea()};
    }
    return s.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(s[0]));
}

inline uint64_t wkb_write_sink(State& st, const Geometry& g, bool verify, Checksum* out) {
    std::ostringstream os(std::ios_base::binary);
    st.wkb_w.write(g, os);
    std::string buf = os.str();
    if (verify && out) {
        *out = Checksum{
            static_cast<int64_t>(buf.size()),
            fnv1a_64(reinterpret_cast<const uint8_t*>(buf.data()), buf.size()),
            0.0,
        };
    }
    return buf.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(buf[0]));
}

inline uint64_t dist_sink(double d, bool verify, Checksum* out) {
    if (verify && out) *out = Checksum{0, 0, d};
    uint64_t bits = 0;
    std::memcpy(&bits, &d, sizeof(bits));
    return bits;
}

uint64_t run_single_op(State& st, const Workload& w, bool verify, Checksum* out) {
    const std::string& op = w.op;
    if (op == "io_wkt_parse_dense_poly") return geom_sink(*st.wkt_r.read(st.dense_poly_wkt), verify, out);
    if (op == "io_wkt_write_dense_poly") return wkt_write_sink(st, *st.dense_poly, verify, out);
    if (op == "io_wkb_parse_dense_poly") {
        return geom_sink(*st.wkb_r.read(st.dense_poly_wkb.data(), st.dense_poly_wkb.size()), verify, out);
    }
    if (op == "io_wkb_write_dense_poly") return wkb_write_sink(st, *st.dense_poly, verify, out);
    if (op == "io_wkt_parse_collection") return geom_sink(*st.wkt_r.read(st.mc_wkt), verify, out, true);
    if (op == "io_wkt_write_collection") return wkt_write_sink(st, *st.mc_geom, verify, out);
    if (op == "io_wkb_parse_collection") {
        return geom_sink(*st.wkb_r.read(st.mc_wkb.data(), st.mc_wkb.size()), verify, out, true);
    }
    if (op == "io_wkb_write_collection") return wkb_write_sink(st, *st.mc_geom, verify, out);

    if (op == "pred_prepared_build_dense") {
        auto p = PreparedGeometryFactory::prepare(st.dense_poly.get());
        int64_t r = (p->contains(st.warm_pt0.get()) ? 1 : 0) + (p->contains(st.warm_pt1.get()) ? 1 : 0);
        if (verify && out) *out = Checksum{r, 0, 0.0};
        return static_cast<uint64_t>(r);
    }
    if (op == "pred_prepared_intersects_100k") {
        return count_weighted(st.pt_geoms_100k.size(),
                              [&](size_t i) { return st.prep_dense->intersects(st.pt_geoms_100k[i].get()); },
                              verify, out);
    }
    if (op == "pred_prepared_contains_100k") {
        return count_weighted(st.pt_geoms_100k.size(),
                              [&](size_t i) { return st.prep_dense->contains(st.pt_geoms_100k[i].get()); },
                              verify, out);
    }
    if (op == "pred_prepared_contains_xy_100k") {
        return count_weighted(st.query_pts_100k.size(),
                              [&](size_t i) {
                                  st.reusable_pt->setXY(st.query_pts_100k[i].x, st.query_pts_100k[i].y);
                                  return st.prep_dense->contains(st.reusable_pt.get());
                              },
                              verify, out);
    }
    if (op == "pred_unprepared_intersects_500") {
        return count_weighted(static_cast<size_t>(w.count),
                              [&](size_t i) { return st.dense_poly->intersects(st.pt_geoms_100k[i].get()); },
                              verify, out);
    }
    if (op == "pred_unprepared_contains_500") {
        return count_weighted(static_cast<size_t>(w.count),
                              [&](size_t i) { return st.dense_poly->contains(st.pt_geoms_100k[i].get()); },
                              verify, out);
    }
    if (op == "pred_relate_poly_poly") {
        std::string s = st.overlay_a->relate(st.overlay_b.get())->toString();
        if (verify && out) {
            *out = Checksum{static_cast<int64_t>(s.size()),
                            fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size()), 0.0};
        }
        return s.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(s[0]));
    }
    if (op == "pred_prepared_poly_intersects_batch") {
        return count_weighted(st.pred_poly_batch.size(),
                              [&](size_t i) { return st.prep_dense->intersects(st.pred_poly_batch[i].get()); },
                              verify, out);
    }

    if (op == "overlay_intersection") return geom_sink(*st.overlay_a->intersection(st.overlay_b.get()), verify, out);
    if (op == "overlay_difference") return geom_sink(*st.overlay_a->difference(st.overlay_b.get()), verify, out);
    if (op == "overlay_unary_union") {
        return geom_sink(*geos::operation::geounion::UnaryUnionOp::Union(*st.union_batch), verify, out);
    }
    if (op == "overlay_clip_by_rect") {
        geos::operation::intersection::Rectangle rect(w.rect[0], w.rect[1], w.rect[2], w.rect[3]);
        return geom_sink(*geos::operation::intersection::RectangleIntersection::clip(*st.dense_poly, rect),
                         verify, out);
    }

    if (op == "buffer_linestring_pos") return geom_sink(*st.dense_line->buffer(w.param_f64, w.param_i32), verify, out);
    if (op == "buffer_polygon") return geom_sink(*st.buffer_poly->buffer(w.param_f64, w.param_i32), verify, out);

    if (op == "dist_polygon_pair") return dist_sink(st.dist_poly_a->distance(st.dist_poly_b.get()), verify, out);
    if (op == "dist_indexed_polygon_pair") {
        return dist_sink(geos::operation::distance::IndexedFacetDistance::distance(
                             st.dist_poly_a.get(), st.dist_poly_b.get()),
                         verify, out);
    }
    if (op == "dist_hausdorff_linestrings") {
        return dist_sink(geos::algorithm::distance::DiscreteHausdorffDistance::distance(
                             *st.hausdorff_a, *st.hausdorff_b),
                         verify, out);
    }

    if (op == "simplify_dp_dense_poly") {
        return geom_sink(*geos::simplify::DouglasPeuckerSimplifier::simplify(st.dense_poly.get(), w.param_f64),
                         verify, out);
    }
    if (op == "simplify_tp_dense_poly") {
        return geom_sink(*geos::simplify::TopologyPreservingSimplifier::simplify(st.dense_poly.get(), w.param_f64),
                         verify, out);
    }

    if (op == "hull_convex_10k") return geom_sink(*st.sites_10k->convexHull(), verify, out);
    if (op == "hull_concave_2k") {
        geos::algorithm::hull::ConcaveHull hull(st.sites_2k.get());
        hull.setMaximumEdgeLengthRatio(w.param_f64);
        hull.setHolesAllowed(w.param_i32 != 0);
        return geom_sink(*hull.getHull(), verify, out);
    }
    if (op == "construct_polygonize_grid") {
        geos::operation::polygonize::Polygonizer plgnzr;
        for (const auto& l : st.polygonize_lines) plgnzr.add(l.get());
        auto g = st.gf.createGeometryCollection(plgnzr.getSurfaces());
        if (verify && out) {
            *out = Checksum{static_cast<int64_t>(g->getNumGeometries()),
                            static_cast<uint64_t>(g->getNumPoints()), g->getArea()};
        }
        return static_cast<uint64_t>(g->getGeometryTypeId());
    }

    if (op == "tri_delaunay_2k" || op == "tri_delaunay_10k") {
        const Geometry& sites = (op == "tri_delaunay_2k") ? *st.sites_2k : *st.sites_10k;
        geos::triangulate::DelaunayTriangulationBuilder builder;
        builder.setTolerance(w.param_f64);
        builder.setSites(sites);
        auto g = builder.getTriangles(st.gf);
        if (verify && out) *out = Checksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea()};
        return static_cast<uint64_t>(g->getGeometryTypeId());
    }
    if (op == "tri_voronoi_2k" || op == "tri_voronoi_10k") {
        const Geometry& sites = (op == "tri_voronoi_2k") ? *st.sites_2k : *st.sites_10k;
        geos::triangulate::VoronoiDiagramBuilder builder;
        builder.setSites(sites);
        builder.setTolerance(w.param_f64);
        builder.setOrdered(false);
        auto g = builder.getDiagram(st.gf);
        if (verify && out) *out = Checksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea()};
        return static_cast<uint64_t>(g->getGeometryTypeId());
    }

    if (op == "strtree_build_50k") {
        geos::index::strtree::TemplateSTRtree<const Box2D*> tree(static_cast<size_t>(w.param_i32));
        for (size_t i = 0; i < st.str_item_geoms.size(); ++i) {
            tree.insert(*st.str_item_geoms[i]->getEnvelopeInternal(), &st.all_boxes[i]);
        }
        tree.build();
        const Box2D* base_ptr = st.all_boxes.data();
        int64_t hits = 0;
        uint64_t hash = 0;
        tree.query(*st.str_query_geoms[0]->getEnvelopeInternal(), [&](const Box2D* p) {
            hits += 1;
            hash += static_cast<size_t>(p - base_ptr) + 1ULL;
        });
        if (verify && out) *out = Checksum{hits, hash, 0.0};
        return static_cast<uint64_t>(hits) ^ hash;
    }
    if (op == "strtree_query_50k") {
        const Box2D* base_ptr = st.all_boxes.data();
        int64_t hits = 0;
        uint64_t hash = 0;
        for (size_t q = 0; q < st.str_query_geoms.size(); ++q) {
            const uint64_t q1 = q + 1ULL;
            st.prebuilt_tree.query(*st.str_query_geoms[q]->getEnvelopeInternal(), [&](const Box2D* p) {
                hits += 1;
                hash += q1 * (static_cast<size_t>(p - base_ptr) + 1ULL);
            });
        }
        if (verify && out) *out = Checksum{hits, hash, 0.0};
        return static_cast<uint64_t>(hits) ^ hash;
    }
    if (op == "strtree_nearest_10k") {
        BoxItemDistance dist_fn{};
        int64_t zero_hits = 0;
        double total_dist = 0.0;
        for (size_t q = 0; q < static_cast<size_t>(w.count); ++q) {
            const Box2D* q_ptr = &st.all_boxes[st.n_str_items + q];
            const Box2D* nearest = st.prebuilt_tree.nearestNeighbour(
                *st.str_query_geoms[q]->getEnvelopeInternal(), q_ptr, dist_fn);
            if (!nearest) std::exit(1);
            double d = box_distance(*nearest, *q_ptr);
            if (d == 0.0) zero_hits += 1;
            total_dist += d;
        }
        if (verify && out) *out = Checksum{zero_hits, 0, total_dist};
        return static_cast<uint64_t>(zero_hits);
    }

    if (op == "valid_is_valid_complex") {
        bool v = geos::operation::valid::IsValidOp(st.dense_poly.get()).isValid();
        if (verify && out) *out = Checksum{v ? 1 : 0, 0, 0.0};
        return v ? 1ULL : 0ULL;
    }
    if (op == "valid_is_valid_mixed_batch") {
        return count_weighted(st.mixed_valid_polys.size(),
                              [&](size_t i) {
                                  return geos::operation::valid::IsValidOp(st.mixed_valid_polys[i].get()).isValid();
                              },
                              verify, out);
    }
    if (op == "valid_make_valid_batch") {
        int64_t total_coords = 0;
        uint64_t valid_repaired = 0;
        double total_area = 0.0;
        uint64_t sink = 0;
        for (const auto& g : st.invalid_polys) {
            geos::operation::valid::MakeValid mv;
            auto r = mv.build(g.get());
            if (verify) {
                total_coords += static_cast<int64_t>(r->getNumPoints());
                total_area += r->getArea();
                if (geos::operation::valid::IsValidOp(r.get()).isValid()) valid_repaired += 1;
            } else {
                sink ^= static_cast<uint64_t>(r->getGeometryTypeId());
            }
        }
        if (verify && out) *out = Checksum{total_coords, valid_repaired, total_area};
        return sink;
    }

    std::fprintf(stderr, "Unknown op: %s\n", op.c_str());
    std::exit(1);
}

// Unified barrier-synchronized multithreaded runner used for 1t/4t/8t workloads.
template <typename WorkerInit, typename BeforeRound, typename WorkerRun, typename CollectCs>
std::pair<std::vector<uint64_t>, Checksum> run_mt(
    int n_threads,
    int warmup,
    int samples,
    WorkerInit&& init_worker,
    BeforeRound&& before_round,
    WorkerRun&& run_worker,
    CollectCs&& collect_cs
) {
    std::vector<uint64_t> times_ns;
    times_ns.reserve(static_cast<size_t>(samples));

    if (n_threads == 1) {
        auto worker = init_worker(0);
        before_round(true);
        uint64_t sink = run_worker(0, worker, true);
        do_not_optimize(sink);
        Checksum cs = collect_cs();

        for (int w = 0; w < warmup; ++w) {
            before_round(false);
            sink = run_worker(0, worker, false);
            do_not_optimize(sink);
        }
        for (int s = 0; s < samples; ++s) {
            before_round(false);
            auto t0 = Clock::now();
            sink = run_worker(0, worker, false);
            do_not_optimize(sink);
            auto t1 = Clock::now();
            times_ns.push_back(static_cast<uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
        }
        return {times_ns, cs};
    }

    std::atomic<bool> stop{false};
    std::atomic<bool> verify_flag{false};
    ReusableBarrier start_bar(static_cast<size_t>(n_threads) + 1);
    ReusableBarrier end_bar(static_cast<size_t>(n_threads) + 1);
    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(n_threads));

    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            auto worker = init_worker(tid);
            while (true) {
                start_bar.wait();
                if (stop.load(std::memory_order_relaxed)) break;
                uint64_t sink = run_worker(tid, worker, verify_flag.load(std::memory_order_relaxed));
                do_not_optimize(sink);
                end_bar.wait();
            }
        });
    }

    auto dispatch = [&](bool verify) {
        verify_flag.store(verify, std::memory_order_relaxed);
        before_round(verify);
        start_bar.wait();
        end_bar.wait();
    };

    dispatch(true);
    Checksum cs = collect_cs();
    for (int w = 0; w < warmup; ++w) dispatch(false);
    for (int s = 0; s < samples; ++s) {
        verify_flag.store(false, std::memory_order_relaxed);
        before_round(false);
        auto t0 = Clock::now();
        start_bar.wait();
        end_bar.wait();
        auto t1 = Clock::now();
        times_ns.push_back(static_cast<uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
    }

    stop.store(true, std::memory_order_relaxed);
    start_bar.wait();
    for (auto& th : threads) th.join();
    return {times_ns, cs};
}

struct alignas(64) PrepSlot {
    int64_t hits = 0;
    uint64_t weighted = 0;
};

struct PrepWorker {
    GeometryFactory::Ptr gf_ptr;
    std::unique_ptr<Geometry> poly;
    std::unique_ptr<PreparedGeometry> prep;
    std::vector<std::unique_ptr<Point>> pts;
    size_t lo = 0;
};

std::pair<std::vector<uint64_t>, Checksum> run_mt_prepared_contains(
    const State& st,
    int n_threads,
    int warmup,
    int samples
) {
    const size_t total = st.query_pts_400k.size();
    std::vector<PrepSlot> slots(static_cast<size_t>(n_threads));
    return run_mt(
        n_threads, warmup, samples,
        [&](int tid) {
            PrepWorker w;
            w.gf_ptr = GeometryFactory::create();
            const GeometryFactory& tgf = *w.gf_ptr;
            w.poly = parse_wkb(tgf, st.dense_poly_wkb.data(), st.dense_poly_wkb.size());
            w.prep = PreparedGeometryFactory::prepare(w.poly.get());
            auto w0 = tgf.createPoint(CoordinateXY(500.0, 500.0));
            auto w1 = tgf.createPoint(CoordinateXY(510.0, 510.0));
            (void)w.prep->contains(w0.get());
            (void)w.prep->contains(w1.get());
            w.lo = (total * static_cast<size_t>(tid)) / static_cast<size_t>(n_threads);
            const size_t hi = (total * static_cast<size_t>(tid + 1)) / static_cast<size_t>(n_threads);
            w.pts.reserve(hi - w.lo);
            for (size_t i = w.lo; i < hi; ++i) {
                w.pts.push_back(tgf.createPoint(CoordinateXY(st.query_pts_400k[i].x, st.query_pts_400k[i].y)));
            }
            return w;
        },
        [](bool) {},
        [&](int tid, PrepWorker& w, bool verify) -> uint64_t {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t j = 0; j < w.pts.size(); ++j) {
                if (w.prep->contains(w.pts[j].get())) {
                    hits += 1;
                    weighted += (w.lo + j + 1ULL);
                }
            }
            if (verify) slots[static_cast<size_t>(tid)] = PrepSlot{hits, weighted};
            return static_cast<uint64_t>(hits) ^ weighted;
        },
        [&]() {
            Checksum cs{};
            for (const auto& s : slots) {
                cs.i64 += s.hits;
                cs.u64 += s.weighted;
            }
            return cs;
        });
}

struct BufWorker {
    GeometryFactory::Ptr gf_ptr;
    std::vector<std::unique_ptr<Geometry>> geoms;
};

std::pair<std::vector<uint64_t>, Checksum> run_mt_buffer_batch(
    const State& st,
    const Workload& wl,
    int warmup,
    int samples
) {
    const size_t n_items = st.mt_buf_wkbs.size();
    std::atomic<size_t> next_idx{0};
    std::vector<int64_t> item_coords(n_items, 0);
    std::vector<double> item_areas(n_items, 0.0);

    return run_mt(
        wl.threads, warmup, samples,
        [&](int) {
            BufWorker w;
            w.gf_ptr = GeometryFactory::create();
            w.geoms = parse_wkb_list(*w.gf_ptr, st.mt_buf_wkbs);
            return w;
        },
        [&](bool) { next_idx.store(0, std::memory_order_relaxed); },
        [&](int, BufWorker& w, bool verify) -> uint64_t {
            uint64_t sink = 0;
            while (true) {
                size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= n_items) break;
                auto r = w.geoms[idx]->buffer(wl.param_f64, wl.param_i32);
                if (verify) {
                    item_coords[idx] = static_cast<int64_t>(r->getNumPoints());
                    item_areas[idx] = r->getArea();
                }
                sink ^= static_cast<uint64_t>(r->getGeometryTypeId());
            }
            return sink;
        },
        [&]() {
            Checksum cs{};
            for (size_t i = 0; i < n_items; ++i) {
                cs.i64 += item_coords[i];
                cs.f64 += item_areas[i];
            }
            return cs;
        });
}

void emit_result(
    const Workload& w,
    int iters,
    const std::vector<uint64_t>& samples_ns,
    const Checksum& cs
) {
    std::ostringstream os;
    os << "{\"name\":\"" << w.name << "\""
       << ",\"category\":\"" << w.category << "\""
       << ",\"engine\":\"cpp\""
       << ",\"ops_per_call\":" << w.ops_per_call
       << ",\"iters_per_sample\":" << iters
       << ",\"samples_ns\":[";
    for (size_t i = 0; i < samples_ns.size(); ++i) {
        if (i) os << ',';
        os << samples_ns[i];
    }
    os << "],\"checksum_i64\":" << cs.i64
       << ",\"checksum_u64\":" << cs.u64
       << ",\"checksum_f64\":" << std::setprecision(15) << cs.f64
       << ",\"meta\":\"" << w.meta << "\"}\n";
    std::cout << os.str() << std::flush;
}

}  // namespace

int main(int argc, char** argv) {
    std::string fixtures_dir;
    std::string spec_path;
    bool smoke = false;
    int warmup_override = -1;
    int samples_override = -1;
    std::string filter;
    bool print_version = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--fixtures" && i + 1 < argc) fixtures_dir = argv[++i];
        else if (arg == "--spec" && i + 1 < argc) spec_path = argv[++i];
        else if (arg == "--mode" && i + 1 < argc) smoke = (std::string(argv[++i]) == "smoke");
        else if (arg == "--warmup" && i + 1 < argc) warmup_override = std::atoi(argv[++i]);
        else if (arg == "--samples" && i + 1 < argc) samples_override = std::atoi(argv[++i]);
        else if (arg == "--filter" && i + 1 < argc) filter = argv[++i];
        else if (arg == "--version") print_version = true;
        else {
            std::fprintf(stderr, "Unknown arg: %s\n", arg.c_str());
            return 2;
        }
    }

    if (print_version) {
        std::cout << GEOS_VERSION << " (C++ native API)\n";
        return 0;
    }
    if (fixtures_dir.empty() || spec_path.empty()) {
        std::fprintf(stderr, "Missing --fixtures <dir> or --spec <workloads.tsv>\n");
        return 2;
    }

    auto workloads = load_spec(spec_path);
    State st(fixtures_dir);

    for (const auto& w : workloads) {
        if (!filter.empty() && w.name.find(filter) == std::string::npos) continue;
        int warmup = warmup_override >= 0 ? warmup_override : (smoke ? 1 : 3);
        int samples = samples_override >= 0 ? samples_override : (smoke ? 2 : 20);
        int iters = smoke ? 1 : w.iters;

        if (w.op == "mt_prepared_contains") {
            auto [times, cs] = run_mt_prepared_contains(st, w.threads, warmup, samples);
            emit_result(w, 1, times, cs);
            continue;
        }
        if (w.op == "mt_buffer_batch") {
            auto [times, cs] = run_mt_buffer_batch(st, w, warmup, samples);
            emit_result(w, 1, times, cs);
            continue;
        }

        Checksum cs{};
        do_not_optimize(run_single_op(st, w, true, &cs));
        for (int r = 0; r < warmup; ++r) {
            for (int it = 0; it < iters; ++it) do_not_optimize(run_single_op(st, w, false, nullptr));
        }

        std::vector<uint64_t> times_ns;
        times_ns.reserve(static_cast<size_t>(samples));
        for (int s = 0; s < samples; ++s) {
            auto t0 = Clock::now();
            for (int it = 0; it < iters; ++it) do_not_optimize(run_single_op(st, w, false, nullptr));
            auto t1 = Clock::now();
            times_ns.push_back(static_cast<uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()));
        }
        emit_result(w, iters, times_ns, cs);
    }
    return 0;
}
