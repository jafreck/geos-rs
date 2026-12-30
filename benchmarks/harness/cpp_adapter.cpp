#define USE_UNSTABLE_GEOS_CPP_API

#include "engine.h"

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

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

using geos::geom::CoordinateXY;
using geos::geom::Envelope;
using geos::geom::Geometry;
using geos::geom::GeometryFactory;
using geos::geom::Point;
using geos::geom::prep::PreparedGeometry;
using geos::geom::prep::PreparedGeometryFactory;

inline uint64_t fnv1a_64(const uint8_t* data, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; ++i) {
        h ^= static_cast<uint64_t>(data[i]);
        h *= 1099511628211ULL;
    }
    return h;
}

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

struct BoxItemDistance {
    double operator()(const Box2D* a, const Box2D* b) const { return box_distance(*a, *b); }
};

std::unique_ptr<Geometry> parse_wkb(const GeometryFactory& gf, ByteSlice wkb) {
    geos::io::WKBReader reader(gf);
    auto g = reader.read(wkb.data, wkb.len);
    if (!g) {
        std::fprintf(stderr, "C++ WKB parse failed\n");
        std::exit(1);
    }
    return g;
}

struct CppState {
    const FixturePack* fixtures;
    GeometryFactory::Ptr gf_ptr;
    const GeometryFactory& gf;

    std::string dense_poly_wkt;
    std::string mc_wkt;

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
    size_t n_str_items;
    geos::index::strtree::TemplateSTRtree<const Box2D*> prebuilt_tree;

    explicit CppState(const FixturePack* fx)
        : fixtures(fx),
          gf_ptr(GeometryFactory::create()),
          gf(*gf_ptr),
          dense_poly_wkt(reinterpret_cast<const char*>(fx->dense_poly_wkt.data), fx->dense_poly_wkt.len),
          mc_wkt(reinterpret_cast<const char*>(fx->mc_wkt.data), fx->mc_wkt.len),
          wkt_r(gf),
          wkb_r(gf),
          wkb_w(2, geos::io::WKBConstants::wkbNDR, false),
          n_str_items(fx->str_items_len),
          prebuilt_tree(10) {
        wkt_w.setTrim(true);
        wkt_w.setRoundingPrecision(-1);

        dense_poly = parse_wkb(gf, fx->dense_poly_wkb);
        mc_geom = parse_wkb(gf, fx->mc_wkb);
        overlay_a = parse_wkb(gf, fx->overlay_a_wkb);
        overlay_b = parse_wkb(gf, fx->overlay_b_wkb);
        union_batch = parse_wkb(gf, fx->union_batch_wkb);
        dense_line = parse_wkb(gf, fx->dense_line_wkb);
        buffer_poly = parse_wkb(gf, fx->buffer_poly_wkb);
        sites_2k = parse_wkb(gf, fx->sites_2k_wkb);
        sites_10k = parse_wkb(gf, fx->sites_10k_wkb);
        dist_poly_a = parse_wkb(gf, fx->dist_a_wkb);
        dist_poly_b = parse_wkb(gf, fx->dist_b_wkb);
        hausdorff_a = parse_wkb(gf, fx->hausdorff_a_wkb);
        hausdorff_b = parse_wkb(gf, fx->hausdorff_b_wkb);

        invalid_polys.reserve(fx->invalid_wkbs.count);
        for (size_t i = 0; i < fx->invalid_wkbs.count; ++i)
            invalid_polys.push_back(parse_wkb(gf, fx->invalid_wkbs.items[i]));

        mixed_valid_polys.reserve(fx->mixed_valid_wkbs.count);
        for (size_t i = 0; i < fx->mixed_valid_wkbs.count; ++i)
            mixed_valid_polys.push_back(parse_wkb(gf, fx->mixed_valid_wkbs.items[i]));

        polygonize_lines.reserve(fx->polygonize_wkbs.count);
        for (size_t i = 0; i < fx->polygonize_wkbs.count; ++i)
            polygonize_lines.push_back(parse_wkb(gf, fx->polygonize_wkbs.items[i]));

        pred_poly_batch.reserve(fx->pred_poly_wkbs.count);
        for (size_t i = 0; i < fx->pred_poly_wkbs.count; ++i)
            pred_poly_batch.push_back(parse_wkb(gf, fx->pred_poly_wkbs.items[i]));

        pt_geoms_100k.reserve(fx->query_pts_100k_len);
        for (size_t i = 0; i < fx->query_pts_100k_len; ++i) {
            pt_geoms_100k.push_back(
                gf.createPoint(CoordinateXY(fx->query_pts_100k[i].x, fx->query_pts_100k[i].y)));
        }

        warm_pt0 = gf.createPoint(CoordinateXY(500.0, 500.0));
        warm_pt1 = gf.createPoint(CoordinateXY(510.0, 510.0));
        reusable_pt = gf.createPoint(CoordinateXY(0.0, 0.0));

        prep_dense = PreparedGeometryFactory::prepare(dense_poly.get());
        (void)prep_dense->contains(warm_pt0.get());
        (void)prep_dense->contains(warm_pt1.get());
        (void)prep_dense->intersects(pred_poly_batch[0].get());

        str_item_geoms.reserve(fx->str_items_len);
        for (size_t i = 0; i < fx->str_items_len; ++i) {
            const auto& b = fx->str_items_boxes[i];
            Envelope env(b.minx, b.maxx, b.miny, b.maxy);
            str_item_geoms.push_back(gf.toGeometry(&env));
        }
        str_query_geoms.reserve(fx->str_queries_len);
        for (size_t i = 0; i < fx->str_queries_len; ++i) {
            const auto& b = fx->str_queries_boxes[i];
            Envelope env(b.minx, b.maxx, b.miny, b.maxy);
            str_query_geoms.push_back(gf.toGeometry(&env));
        }
        all_boxes.reserve(fx->str_items_len + fx->str_queries_len);
        all_boxes.insert(all_boxes.end(), fx->str_items_boxes, fx->str_items_boxes + fx->str_items_len);
        all_boxes.insert(all_boxes.end(), fx->str_queries_boxes,
                         fx->str_queries_boxes + fx->str_queries_len);

        for (size_t i = 0; i < str_item_geoms.size(); ++i) {
            prebuilt_tree.insert(*str_item_geoms[i]->getEnvelopeInternal(), &all_boxes[i]);
        }
        prebuilt_tree.build();
    }
};

struct CppPrepWorker {
    GeometryFactory::Ptr gf_ptr;
    std::unique_ptr<Geometry> poly;
    std::unique_ptr<PreparedGeometry> prep;
    std::vector<std::unique_ptr<Point>> local_pts;
    size_t lo;
};

struct CppBufWorker {
    GeometryFactory::Ptr gf_ptr;
    std::vector<std::unique_ptr<Geometry>> local_geoms;
};

const char* cpp_version() { return GEOS_VERSION " (C++ native API)"; }

void* cpp_create(const FixturePack* fixtures) { return new CppState(fixtures); }

void cpp_destroy(void* state) { delete static_cast<CppState*>(state); }

uint64_t cpp_run_op(
    void* raw_state,
    OpId op,
    const WorkloadParams* params,
    int verify,
    EngineChecksum* out
) {
    auto& st = *static_cast<CppState*>(raw_state);
    auto set_cs = [&](int64_t i64, uint64_t u64, double f64) -> uint64_t {
        if (verify && out) *out = EngineChecksum{i64, u64, f64};
        return static_cast<uint64_t>(i64) ^ u64;
    };
    auto geom_sink = [&](const std::unique_ptr<Geometry>& g) -> uint64_t {
        if (verify && out) {
            *out = EngineChecksum{static_cast<int64_t>(g->getNumPoints()), 0, g->getArea()};
        }
        return static_cast<uint64_t>(g->getGeometryTypeId());
    };

    switch (op) {
        case OP_IO_WKT_PARSE_DENSE_POLY: {
            auto g = st.wkt_r.read(st.dense_poly_wkt);
            return geom_sink(g);
        }
        case OP_IO_WKT_WRITE_DENSE_POLY: {
            std::string s = st.wkt_w.write(st.dense_poly.get());
            if (verify && out) {
                uint64_t h = fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size());
                auto back = st.wkt_r.read(s);
                *out = EngineChecksum{static_cast<int64_t>(s.size()), h, back->getArea()};
            }
            return s.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(s[0]));
        }
        case OP_IO_WKB_PARSE_DENSE_POLY: {
            auto g = st.wkb_r.read(st.fixtures->dense_poly_wkb.data, st.fixtures->dense_poly_wkb.len);
            return geom_sink(g);
        }
        case OP_IO_WKB_WRITE_DENSE_POLY: {
            std::ostringstream os(std::ios_base::binary);
            st.wkb_w.write(*st.dense_poly, os);
            std::string buf = os.str();
            if (verify && out) {
                *out = EngineChecksum{
                    static_cast<int64_t>(buf.size()),
                    fnv1a_64(reinterpret_cast<const uint8_t*>(buf.data()), buf.size()),
                    0.0,
                };
            }
            return buf.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(buf[0]));
        }
        case OP_IO_WKT_PARSE_COLLECTION: {
            auto g = st.wkt_r.read(st.mc_wkt);
            if (verify && out) {
                *out = EngineChecksum{static_cast<int64_t>(g->getNumPoints()),
                                      static_cast<uint64_t>(g->getNumGeometries()), g->getArea()};
            }
            return static_cast<uint64_t>(g->getGeometryTypeId());
        }
        case OP_IO_WKT_WRITE_COLLECTION: {
            std::string s = st.wkt_w.write(st.mc_geom.get());
            if (verify && out) {
                uint64_t h = fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size());
                auto back = st.wkt_r.read(s);
                *out = EngineChecksum{static_cast<int64_t>(s.size()), h, back->getArea()};
            }
            return s.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(s[0]));
        }
        case OP_IO_WKB_PARSE_COLLECTION: {
            auto g = st.wkb_r.read(st.fixtures->mc_wkb.data, st.fixtures->mc_wkb.len);
            if (verify && out) {
                *out = EngineChecksum{static_cast<int64_t>(g->getNumPoints()),
                                      static_cast<uint64_t>(g->getNumGeometries()), g->getArea()};
            }
            return static_cast<uint64_t>(g->getGeometryTypeId());
        }
        case OP_IO_WKB_WRITE_COLLECTION: {
            std::ostringstream os(std::ios_base::binary);
            st.wkb_w.write(*st.mc_geom, os);
            std::string buf = os.str();
            if (verify && out) {
                *out = EngineChecksum{
                    static_cast<int64_t>(buf.size()),
                    fnv1a_64(reinterpret_cast<const uint8_t*>(buf.data()), buf.size()),
                    0.0,
                };
            }
            return buf.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(buf[0]));
        }
        case OP_PRED_PREPARED_BUILD_DENSE: {
            auto p = PreparedGeometryFactory::prepare(st.dense_poly.get());
            int64_t r = (p->contains(st.warm_pt0.get()) ? 1 : 0) +
                        (p->contains(st.warm_pt1.get()) ? 1 : 0);
            return set_cs(r, 0, 0.0);
        }
        case OP_PRED_PREPARED_INTERSECTS_100K: {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < st.pt_geoms_100k.size(); ++i) {
                if (st.prep_dense->intersects(st.pt_geoms_100k[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(hits, weighted, 0.0);
        }
        case OP_PRED_PREPARED_CONTAINS_100K: {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < st.pt_geoms_100k.size(); ++i) {
                if (st.prep_dense->contains(st.pt_geoms_100k[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(hits, weighted, 0.0);
        }
        case OP_PRED_PREPARED_CONTAINS_XY_100K: {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < st.fixtures->query_pts_100k_len; ++i) {
                st.reusable_pt->setXY(st.fixtures->query_pts_100k[i].x,
                                      st.fixtures->query_pts_100k[i].y);
                if (st.prep_dense->contains(st.reusable_pt.get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(hits, weighted, 0.0);
        }
        case OP_PRED_UNPREPARED_INTERSECTS_500: {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < static_cast<size_t>(params->count); ++i) {
                if (st.dense_poly->intersects(st.pt_geoms_100k[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(hits, weighted, 0.0);
        }
        case OP_PRED_UNPREPARED_CONTAINS_500: {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < static_cast<size_t>(params->count); ++i) {
                if (st.dense_poly->contains(st.pt_geoms_100k[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(hits, weighted, 0.0);
        }
        case OP_PRED_RELATE_POLY_POLY: {
            auto im = st.overlay_a->relate(st.overlay_b.get());
            std::string s = im->toString();
            if (verify && out) {
                *out = EngineChecksum{
                    static_cast<int64_t>(s.size()),
                    fnv1a_64(reinterpret_cast<const uint8_t*>(s.data()), s.size()),
                    0.0,
                };
            }
            return s.size() ^ static_cast<uint64_t>(static_cast<uint8_t>(s[0]));
        }
        case OP_PRED_PREPARED_POLY_INTERSECTS_BATCH: {
            int64_t hits = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < st.pred_poly_batch.size(); ++i) {
                if (st.prep_dense->intersects(st.pred_poly_batch[i].get())) {
                    hits += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(hits, weighted, 0.0);
        }
        case OP_OVERLAY_INTERSECTION: {
            auto g = st.overlay_a->intersection(st.overlay_b.get());
            return geom_sink(g);
        }
        case OP_OVERLAY_DIFFERENCE: {
            auto g = st.overlay_a->difference(st.overlay_b.get());
            return geom_sink(g);
        }
        case OP_OVERLAY_UNARY_UNION: {
            auto g = geos::operation::geounion::UnaryUnionOp::Union(*st.union_batch);
            return geom_sink(g);
        }
        case OP_OVERLAY_CLIP_BY_RECT: {
            geos::operation::intersection::Rectangle rect(
                params->rect[0], params->rect[1], params->rect[2], params->rect[3]);
            auto g = geos::operation::intersection::RectangleIntersection::clip(*st.dense_poly, rect);
            return geom_sink(g);
        }
        case OP_BUFFER_LINESTRING_POS: {
            auto g = st.dense_line->buffer(params->param_f64, params->param_i32);
            return geom_sink(g);
        }
        case OP_BUFFER_POLYGON_POS:
        case OP_BUFFER_POLYGON_NEG: {
            auto g = st.buffer_poly->buffer(params->param_f64, params->param_i32);
            return geom_sink(g);
        }
        case OP_DIST_POLYGON_PAIR: {
            double d = st.dist_poly_a->distance(st.dist_poly_b.get());
            if (verify && out) *out = EngineChecksum{0, 0, d};
            uint64_t bits = 0;
            std::memcpy(&bits, &d, sizeof(bits));
            return bits;
        }
        case OP_DIST_INDEXED_POLYGON_PAIR: {
            double d = geos::operation::distance::IndexedFacetDistance::distance(
                st.dist_poly_a.get(), st.dist_poly_b.get());
            if (verify && out) *out = EngineChecksum{0, 0, d};
            uint64_t bits = 0;
            std::memcpy(&bits, &d, sizeof(bits));
            return bits;
        }
        case OP_DIST_HAUSDORFF_LINESTRINGS: {
            double d = geos::algorithm::distance::DiscreteHausdorffDistance::distance(
                *st.hausdorff_a, *st.hausdorff_b);
            if (verify && out) *out = EngineChecksum{0, 0, d};
            uint64_t bits = 0;
            std::memcpy(&bits, &d, sizeof(bits));
            return bits;
        }
        case OP_SIMPLIFY_DP_DENSE_POLY: {
            auto g = geos::simplify::DouglasPeuckerSimplifier::simplify(
                st.dense_poly.get(), params->param_f64);
            return geom_sink(g);
        }
        case OP_SIMPLIFY_TP_DENSE_POLY: {
            auto g = geos::simplify::TopologyPreservingSimplifier::simplify(
                st.dense_poly.get(), params->param_f64);
            return geom_sink(g);
        }
        case OP_HULL_CONVEX_10K: {
            auto g = st.sites_10k->convexHull();
            return geom_sink(g);
        }
        case OP_HULL_CONCAVE_2K: {
            geos::algorithm::hull::ConcaveHull hull(st.sites_2k.get());
            hull.setMaximumEdgeLengthRatio(params->param_f64);
            hull.setHolesAllowed(params->param_i32 != 0);
            auto g = hull.getHull();
            return geom_sink(g);
        }
        case OP_CONSTRUCT_POLYGONIZE_GRID: {
            geos::operation::polygonize::Polygonizer plgnzr;
            for (const auto& l : st.polygonize_lines) plgnzr.add(l.get());
            auto polys = plgnzr.getSurfaces();
            auto g = st.gf.createGeometryCollection(std::move(polys));
            if (verify && out) {
                *out = EngineChecksum{static_cast<int64_t>(g->getNumGeometries()),
                                      static_cast<uint64_t>(g->getNumPoints()), g->getArea()};
            }
            return static_cast<uint64_t>(g->getGeometryTypeId());
        }
        case OP_TRI_DELAUNAY_2K:
        case OP_TRI_DELAUNAY_10K: {
            const Geometry& sites = (op == OP_TRI_DELAUNAY_2K) ? *st.sites_2k : *st.sites_10k;
            geos::triangulate::DelaunayTriangulationBuilder builder;
            builder.setTolerance(params->param_f64);
            builder.setSites(sites);
            auto g = builder.getTriangles(st.gf);
            if (verify && out) {
                *out = EngineChecksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea()};
            }
            return static_cast<uint64_t>(g->getGeometryTypeId());
        }
        case OP_TRI_VORONOI_2K:
        case OP_TRI_VORONOI_10K: {
            const Geometry& sites = (op == OP_TRI_VORONOI_2K) ? *st.sites_2k : *st.sites_10k;
            geos::triangulate::VoronoiDiagramBuilder builder;
            builder.setSites(sites);
            builder.setTolerance(params->param_f64);
            builder.setOrdered(false);
            auto g = builder.getDiagram(st.gf);
            if (verify && out) {
                *out = EngineChecksum{static_cast<int64_t>(g->getNumGeometries()), 0, g->getArea()};
            }
            return static_cast<uint64_t>(g->getGeometryTypeId());
        }
        case OP_STRTREE_BUILD_50K: {
            geos::index::strtree::TemplateSTRtree<const Box2D*> tree(
                static_cast<size_t>(params->param_i32));
            for (size_t i = 0; i < st.str_item_geoms.size(); ++i) {
                tree.insert(*st.str_item_geoms[i]->getEnvelopeInternal(), &st.all_boxes[i]);
            }
            tree.build();
            const Box2D* base_ptr = st.all_boxes.data();
            int64_t hits = 0;
            uint64_t hash = 0;
            tree.query(*st.str_query_geoms[0]->getEnvelopeInternal(), [&](const Box2D* item_ptr) {
                size_t item_idx = static_cast<size_t>(item_ptr - base_ptr);
                hits += 1;
                hash += (item_idx + 1ULL);
            });
            return set_cs(hits, hash, 0.0);
        }
        case OP_STRTREE_QUERY_50K: {
            const Box2D* base_ptr = st.all_boxes.data();
            int64_t hits = 0;
            uint64_t hash = 0;
            for (size_t q = 0; q < st.str_query_geoms.size(); ++q) {
                const uint64_t q1 = q + 1ULL;
                st.prebuilt_tree.query(*st.str_query_geoms[q]->getEnvelopeInternal(),
                                       [&](const Box2D* item_ptr) {
                                           size_t item_idx = static_cast<size_t>(item_ptr - base_ptr);
                                           hits += 1;
                                           hash += q1 * (item_idx + 1ULL);
                                       });
            }
            return set_cs(hits, hash, 0.0);
        }
        case OP_STRTREE_NEAREST_10K: {
            BoxItemDistance dist_fn{};
            int64_t zero_hits = 0;
            double total_dist = 0.0;
            for (size_t q = 0; q < static_cast<size_t>(params->count); ++q) {
                const Box2D* q_ptr = &st.all_boxes[st.n_str_items + q];
                const Box2D* nearest = st.prebuilt_tree.nearestNeighbour(
                    *st.str_query_geoms[q]->getEnvelopeInternal(), q_ptr, dist_fn);
                if (!nearest) std::exit(1);
                double d = box_distance(*nearest, *q_ptr);
                if (d == 0.0) zero_hits += 1;
                total_dist += d;
            }
            return set_cs(zero_hits, 0, total_dist);
        }
        case OP_VALID_IS_VALID_COMPLEX: {
            geos::operation::valid::IsValidOp vop(st.dense_poly.get());
            bool v = vop.isValid();
            return set_cs(v ? 1 : 0, 0, 0.0);
        }
        case OP_VALID_IS_VALID_MIXED_BATCH: {
            int64_t valid_cnt = 0;
            uint64_t weighted = 0;
            for (size_t i = 0; i < st.mixed_valid_polys.size(); ++i) {
                geos::operation::valid::IsValidOp vop(st.mixed_valid_polys[i].get());
                if (vop.isValid()) {
                    valid_cnt += 1;
                    weighted += (i + 1ULL);
                }
            }
            return set_cs(valid_cnt, weighted, 0.0);
        }
        case OP_VALID_MAKE_VALID_BATCH: {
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
                    geos::operation::valid::IsValidOp vop(r.get());
                    if (vop.isValid()) valid_repaired += 1;
                } else {
                    sink ^= static_cast<uint64_t>(r->getGeometryTypeId());
                }
            }
            if (verify && out) *out = EngineChecksum{total_coords, valid_repaired, total_area};
            return sink;
        }
    }
    std::fprintf(stderr, "Unhandled OpId %d\n", static_cast<int>(op));
    std::exit(1);
}

void* cpp_mt_prep_worker_create(void* raw_state, size_t lo, size_t hi) {
    const auto& st = *static_cast<const CppState*>(raw_state);
    auto* w = new CppPrepWorker();
    w->gf_ptr = GeometryFactory::create();
    const GeometryFactory& tgf = *w->gf_ptr;
    w->poly = parse_wkb(tgf, st.fixtures->dense_poly_wkb);
    w->prep = PreparedGeometryFactory::prepare(w->poly.get());
    auto w0 = tgf.createPoint(CoordinateXY(500.0, 500.0));
    auto w1 = tgf.createPoint(CoordinateXY(510.0, 510.0));
    (void)w->prep->contains(w0.get());
    (void)w->prep->contains(w1.get());
    w->lo = lo;
    w->local_pts.reserve(hi - lo);
    for (size_t i = lo; i < hi; ++i) {
        w->local_pts.push_back(
            tgf.createPoint(CoordinateXY(st.fixtures->query_pts_400k[i].x,
                                         st.fixtures->query_pts_400k[i].y)));
    }
    return w;
}

void cpp_mt_prep_worker_run(void* raw_worker, int64_t* out_hits, uint64_t* out_weighted) {
    auto& w = *static_cast<CppPrepWorker*>(raw_worker);
    int64_t hits = 0;
    uint64_t weighted = 0;
    for (size_t j = 0; j < w.local_pts.size(); ++j) {
        if (w.prep->contains(w.local_pts[j].get())) {
            hits += 1;
            weighted += (w.lo + j + 1ULL);
        }
    }
    *out_hits = hits;
    *out_weighted = weighted;
}

void cpp_mt_prep_worker_destroy(void* raw_worker) {
    delete static_cast<CppPrepWorker*>(raw_worker);
}

void* cpp_mt_buf_worker_create(void* raw_state) {
    const auto& st = *static_cast<const CppState*>(raw_state);
    auto* w = new CppBufWorker();
    w->gf_ptr = GeometryFactory::create();
    const GeometryFactory& tgf = *w->gf_ptr;
    const auto& list = st.fixtures->mt_buf_wkbs;
    w->local_geoms.reserve(list.count);
    for (size_t i = 0; i < list.count; ++i) {
        w->local_geoms.push_back(parse_wkb(tgf, list.items[i]));
    }
    return w;
}

uint64_t cpp_mt_buf_worker_run_item(
    void* raw_worker,
    size_t idx,
    double width,
    int32_t quad_segs,
    int verify,
    int64_t* out_coords,
    double* out_area
) {
    auto& w = *static_cast<CppBufWorker*>(raw_worker);
    auto r = w.local_geoms[idx]->buffer(width, quad_segs);
    if (verify) {
        *out_coords = static_cast<int64_t>(r->getNumPoints());
        *out_area = r->getArea();
    }
    return static_cast<uint64_t>(r->getGeometryTypeId());
}

void cpp_mt_buf_worker_destroy(void* raw_worker) {
    delete static_cast<CppBufWorker*>(raw_worker);
}

const EngineVTable kCppVTable = {
    "cpp",
    cpp_version,
    cpp_create,
    cpp_destroy,
    cpp_run_op,
    cpp_mt_prep_worker_create,
    cpp_mt_prep_worker_run,
    cpp_mt_prep_worker_destroy,
    cpp_mt_buf_worker_create,
    cpp_mt_buf_worker_run_item,
    cpp_mt_buf_worker_destroy,
};

}  // namespace

extern "C" const EngineVTable* geos_cpp_engine_vtable(void) { return &kCppVTable; }
