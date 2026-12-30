#pragma once

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    const uint8_t* data;
    size_t len;
} ByteSlice;

typedef struct {
    double x;
    double y;
} Point2D;

typedef struct {
    double minx;
    double miny;
    double maxx;
    double maxy;
} Box2D;

typedef struct {
    const ByteSlice* items;
    size_t count;
} WkbList;

typedef struct {
    ByteSlice dense_poly_wkt;
    ByteSlice dense_poly_wkb;
    ByteSlice mc_wkt;
    ByteSlice mc_wkb;

    const Point2D* query_pts_100k;
    size_t query_pts_100k_len;
    const Point2D* query_pts_400k;
    size_t query_pts_400k_len;

    ByteSlice overlay_a_wkb;
    ByteSlice overlay_b_wkb;
    ByteSlice union_batch_wkb;
    ByteSlice dense_line_wkb;
    ByteSlice buffer_poly_wkb;

    ByteSlice sites_2k_wkb;
    ByteSlice sites_10k_wkb;

    const Box2D* str_items_boxes;
    size_t str_items_len;
    const Box2D* str_queries_boxes;
    size_t str_queries_len;

    WkbList invalid_wkbs;
    WkbList mixed_valid_wkbs;
    WkbList mt_buf_wkbs;

    ByteSlice dist_a_wkb;
    ByteSlice dist_b_wkb;
    ByteSlice hausdorff_a_wkb;
    ByteSlice hausdorff_b_wkb;
    WkbList polygonize_wkbs;
    WkbList pred_poly_wkbs;
} FixturePack;

typedef struct {
    int64_t i64;
    uint64_t u64;
    double f64;
} EngineChecksum;

typedef struct {
    double param_f64;
    double rect[4];
    int32_t param_i32;
    uint64_t count;
} WorkloadParams;

typedef enum {
    OP_IO_WKT_PARSE_DENSE_POLY = 0,
    OP_IO_WKT_WRITE_DENSE_POLY,
    OP_IO_WKB_PARSE_DENSE_POLY,
    OP_IO_WKB_WRITE_DENSE_POLY,
    OP_IO_WKT_PARSE_COLLECTION,
    OP_IO_WKT_WRITE_COLLECTION,
    OP_IO_WKB_PARSE_COLLECTION,
    OP_IO_WKB_WRITE_COLLECTION,

    OP_PRED_PREPARED_BUILD_DENSE,
    OP_PRED_PREPARED_INTERSECTS_100K,
    OP_PRED_PREPARED_CONTAINS_100K,
    OP_PRED_PREPARED_CONTAINS_XY_100K,
    OP_PRED_UNPREPARED_INTERSECTS_500,
    OP_PRED_UNPREPARED_CONTAINS_500,
    OP_PRED_RELATE_POLY_POLY,
    OP_PRED_PREPARED_POLY_INTERSECTS_BATCH,

    OP_OVERLAY_INTERSECTION,
    OP_OVERLAY_DIFFERENCE,
    OP_OVERLAY_UNARY_UNION,
    OP_OVERLAY_CLIP_BY_RECT,

    OP_BUFFER_LINESTRING_POS,
    OP_BUFFER_POLYGON_POS,
    OP_BUFFER_POLYGON_NEG,

    OP_DIST_POLYGON_PAIR,
    OP_DIST_INDEXED_POLYGON_PAIR,
    OP_DIST_HAUSDORFF_LINESTRINGS,

    OP_SIMPLIFY_DP_DENSE_POLY,
    OP_SIMPLIFY_TP_DENSE_POLY,

    OP_HULL_CONVEX_10K,
    OP_HULL_CONCAVE_2K,
    OP_CONSTRUCT_POLYGONIZE_GRID,

    OP_TRI_DELAUNAY_2K,
    OP_TRI_DELAUNAY_10K,
    OP_TRI_VORONOI_2K,
    OP_TRI_VORONOI_10K,

    OP_STRTREE_BUILD_50K,
    OP_STRTREE_QUERY_50K,
    OP_STRTREE_NEAREST_10K,

    OP_VALID_IS_VALID_COMPLEX,
    OP_VALID_IS_VALID_MIXED_BATCH,
    OP_VALID_MAKE_VALID_BATCH,
} OpId;

typedef struct {
    const char* name;
    const char* (*version)(void);
    void* (*create)(const FixturePack* fixtures);
    void (*destroy)(void* state);

    // Executes a single-threaded or batch workload. When verify != 0, writes exact checksum to *out.
    // Returns a sink value to prevent dead-code elimination.
    uint64_t (*run_op)(
        void* state,
        OpId op,
        const WorkloadParams* params,
        int verify,
        EngineChecksum* out
    );

    // Multithreaded Workload A: Prepared Contains on a slice [lo, hi) of query_pts_400k.
    void* (*mt_prep_worker_create)(void* state, size_t lo, size_t hi);
    void (*mt_prep_worker_run)(void* worker, int64_t* out_hits, uint64_t* out_weighted);
    void (*mt_prep_worker_destroy)(void* worker);

    // Multithreaded Workload B: Buffer Batch items in mt_buf_wkbs.
    void* (*mt_buf_worker_create)(void* state);
    uint64_t (*mt_buf_worker_run_item)(
        void* worker,
        size_t idx,
        double width,
        int32_t quad_segs,
        int verify,
        int64_t* out_coords,
        double* out_area
    );
    void (*mt_buf_worker_destroy)(void* worker);
} EngineVTable;

const EngineVTable* geos_cpp_engine_vtable(void);
const EngineVTable* geos_rust_engine_vtable(void);

#ifdef __cplusplus
}
#endif
