#!/usr/bin/env python3
"""Deterministic geometry fixture generator for geos-rs vs C++ GEOS 3.15.1 benchmarks.

Generates exact IEEE-754 binary WKB, WKT, point arrays, and envelope arrays with a
SHA-256 manifest so C++ and Rust benchmark binaries operate on bit-identical inputs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import struct
from pathlib import Path
from typing import Iterable, List, Sequence, Tuple

WKB_NDR = 1
WKB_POINT = 1
WKB_LINESTRING = 2
WKB_POLYGON = 3
WKB_MULTIPOINT = 4
WKB_MULTILINESTRING = 5
WKB_MULTIPOLYGON = 6
WKB_GEOMETRYCOLLECTION = 7


class SplitMix64:
    """Deterministic 64-bit PRNG (portable across Python versions and platforms)."""

    def __init__(self, seed: int) -> None:
        self.state = seed & 0xFFFFFFFFFFFFFFFF

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def next_f64(self) -> float:
        return (self.next_u64() >> 11) * (1.0 / (1 << 53))

    def uniform(self, lo: float, hi: float) -> float:
        return lo + (hi - lo) * self.next_f64()


def pack_point_wkb(x: float, y: float) -> bytes:
    return struct.pack("<BIdd", WKB_NDR, WKB_POINT, x, y)


def pack_linestring_wkb(coords: Sequence[Tuple[float, float]]) -> bytes:
    buf = bytearray(struct.pack("<BII", WKB_NDR, WKB_LINESTRING, len(coords)))
    for x, y in coords:
        buf += struct.pack("<dd", x, y)
    return bytes(buf)


def pack_polygon_wkb(rings: Sequence[Sequence[Tuple[float, float]]]) -> bytes:
    buf = bytearray(struct.pack("<BII", WKB_NDR, WKB_POLYGON, len(rings)))
    for ring in rings:
        buf += struct.pack("<I", len(ring))
        for x, y in ring:
            buf += struct.pack("<dd", x, y)
    return bytes(buf)


def pack_multipoint_wkb(points: Sequence[Tuple[float, float]]) -> bytes:
    buf = bytearray(struct.pack("<BII", WKB_NDR, WKB_MULTIPOINT, len(points)))
    for x, y in points:
        buf += pack_point_wkb(x, y)
    return bytes(buf)


def pack_multipolygon_wkb(polys: Sequence[Sequence[Sequence[Tuple[float, float]]]]) -> bytes:
    buf = bytearray(struct.pack("<BII", WKB_NDR, WKB_MULTIPOLYGON, len(polys)))
    for rings in polys:
        buf += pack_polygon_wkb(rings)
    return bytes(buf)


def pack_collection_wkb(geoms_wkb: Sequence[bytes]) -> bytes:
    buf = bytearray(struct.pack("<BII", WKB_NDR, WKB_GEOMETRYCOLLECTION, len(geoms_wkb)))
    for g in geoms_wkb:
        buf += g
    return bytes(buf)


def fmt_coord(x: float, y: float) -> str:
    return f"{x:.8f} {y:.8f}"


def ring_to_wkt(ring: Sequence[Tuple[float, float]]) -> str:
    return "(" + ", ".join(fmt_coord(x, y) for x, y in ring) + ")"


def polygon_to_wkt(rings: Sequence[Sequence[Tuple[float, float]]]) -> str:
    return "POLYGON (" + ", ".join(ring_to_wkt(r) for r in rings) + ")"


def linestring_to_wkt(coords: Sequence[Tuple[float, float]]) -> str:
    return "LINESTRING " + ring_to_wkt(coords)


def point_to_wkt(x: float, y: float) -> str:
    return f"POINT ({fmt_coord(x, y)})"


def star_ring(
    cx: float,
    cy: float,
    n_verts: int,
    base_r: float,
    harmonics: Sequence[Tuple[int, float, float]],
    ccw: bool = True,
) -> List[Tuple[float, float]]:
    """Generate a guaranteed-simple star-shaped closed linear ring."""
    pts: List[Tuple[float, float]] = []
    for i in range(n_verts):
        t = (2.0 * math.pi * i) / n_verts
        if not ccw:
            t = -t
        r = base_r
        for freq, amp, phase in harmonics:
            r += amp * math.sin(freq * t + phase)
        x = round(cx + r * math.cos(t), 8)
        y = round(cy + r * math.sin(t), 8)
        pts.append((x, y))
    pts.append(pts[0])
    return pts


def make_dense_poly() -> List[List[Tuple[float, float]]]:
    """10,000-vertex exterior + 16 holes x 250 vertices = 14,017 vertices (valid)."""
    ext = star_ring(
        500.0,
        500.0,
        10_000,
        500.0,
        [
            (7, 110.0, 0.2),
            (19, 55.0, 1.1),
            (53, 25.0, 2.3),
            (127, 10.0, 0.7),
        ],
        ccw=True,
    )
    rings = [ext]
    for ix in range(4):
        for iy in range(4):
            hx = 500.0 + (ix - 1.5) * 70.0
            hy = 500.0 + (iy - 1.5) * 70.0
            phase = 0.4 * ix + 0.9 * iy
            hole = star_ring(
                hx,
                hy,
                250,
                20.0,
                [
                    (5, 3.5, phase),
                    (13, 1.8, phase + 1.0),
                ],
                ccw=False,
            )
            rings.append(hole)
    return rings


def make_multi_collection() -> Tuple[bytes, str]:
    """GeometryCollection: 100 polygons (50v) + 100 linestrings (50v) + 500 points."""
    rng = SplitMix64(0x1122334455667788)
    wkb_parts: List[bytes] = []
    wkt_parts: List[str] = []

    for i in range(100):
        cx = (i % 10) * 100.0 + 50.0 + rng.uniform(-10.0, 10.0)
        cy = (i // 10) * 100.0 + 50.0 + rng.uniform(-10.0, 10.0)
        r = star_ring(
            cx,
            cy,
            50,
            25.0,
            [
                (3, 5.0, rng.uniform(0.0, 6.28)),
                (7, 2.5, rng.uniform(0.0, 6.28)),
            ],
            ccw=True,
        )
        wkb_parts.append(pack_polygon_wkb([r]))
        wkt_parts.append(polygon_to_wkt([r]))

    for i in range(100):
        x0 = rng.uniform(0.0, 900.0)
        y0 = rng.uniform(0.0, 900.0)
        ang = rng.uniform(0.0, 2.0 * math.pi)
        pts: List[Tuple[float, float]] = []
        for k in range(50):
            s = k * 3.0
            wiggle = 8.0 * math.sin(0.35 * k + i * 0.1)
            x = round(x0 + s * math.cos(ang) - wiggle * math.sin(ang), 8)
            y = round(y0 + s * math.sin(ang) + wiggle * math.cos(ang), 8)
            pts.append((x, y))
        wkb_parts.append(pack_linestring_wkb(pts))
        wkt_parts.append(linestring_to_wkt(pts))

    for _ in range(500):
        x = round(rng.uniform(0.0, 1000.0), 8)
        y = round(rng.uniform(0.0, 1000.0), 8)
        wkb_parts.append(pack_point_wkb(x, y))
        wkt_parts.append(point_to_wkt(x, y))

    wkb = pack_collection_wkb(wkb_parts)
    wkt = "GEOMETRYCOLLECTION (" + ", ".join(wkt_parts) + ")"
    return wkb, wkt


def make_overlay_polys() -> Tuple[bytes, bytes]:
    """Two heavily overlapping valid multi-ring polygons (~3,590 vertices each)."""
    ext_a = star_ring(
        500.0,
        500.0,
        2_500,
        350.0,
        [
            (9, 85.0, 0.3),
            (23, 42.0, 1.4),
            (61, 18.0, 2.1),
        ],
        ccw=True,
    )
    rings_a = [ext_a]
    for ix in range(3):
        for iy in range(3):
            hx = 500.0 + (ix - 1) * 90.0
            hy = 500.0 + (iy - 1) * 90.0
            rings_a.append(
                star_ring(hx, hy, 120, 24.0, [(5, 4.0, ix + iy * 0.7)], ccw=False)
            )

    ext_b = star_ring(
        610.0,
        555.0,
        2_500,
        340.0,
        [
            (11, 80.0, 1.2),
            (29, 38.0, 0.5),
            (59, 16.0, 2.7),
        ],
        ccw=True,
    )
    rings_b = [ext_b]
    for ix in range(3):
        for iy in range(3):
            hx = 610.0 + (ix - 1) * 85.0
            hy = 555.0 + (iy - 1) * 85.0
            rings_b.append(
                star_ring(hx, hy, 120, 22.0, [(7, 3.5, ix * 0.8 + iy)], ccw=False)
            )

    return pack_polygon_wkb(rings_a), pack_polygon_wkb(rings_b)


def make_union_batch() -> bytes:
    """MultiPolygon of 200 overlapping valid polygons (48 verts each)."""
    rng = SplitMix64(0xCAFEBABE12345678)
    polys: List[List[List[Tuple[float, float]]]] = []
    for gy in range(10):
        for gx in range(20):
            cx = gx * 28.0 + rng.uniform(-6.0, 6.0)
            cy = gy * 28.0 + rng.uniform(-6.0, 6.0)
            base_r = rng.uniform(18.0, 26.0)
            ring = star_ring(
                cx,
                cy,
                48,
                base_r,
                [
                    (4, base_r * 0.18, rng.uniform(0.0, 6.28)),
                    (9, base_r * 0.08, rng.uniform(0.0, 6.28)),
                ],
                ccw=True,
            )
            polys.append([ring])
    return pack_multipolygon_wkb(polys)


def make_dense_linestring() -> bytes:
    """2,000-vertex meandering, looping linestring."""
    pts: List[Tuple[float, float]] = []
    n = 2_000
    for i in range(n):
        t = (10.0 * math.pi * i) / (n - 1)
        x = round(500.0 + 220.0 * math.cos(t) + 75.0 * math.cos(3.3 * t) + 22.0 * math.sin(9.7 * t), 8)
        y = round(500.0 + 220.0 * math.sin(t) + 75.0 * math.sin(2.7 * t) + 22.0 * math.cos(11.3 * t), 8)
        pts.append((x, y))
    return pack_linestring_wkb(pts)


def make_buffer_poly() -> bytes:
    """1,500-vertex exterior + 4 holes x 100 vertices (valid, supports +/- buffer)."""
    ext = star_ring(
        500.0,
        500.0,
        1_500,
        220.0,
        [
            (7, 36.0, 0.4),
            (17, 16.0, 1.5),
            (37, 7.0, 2.2),
        ],
        ccw=True,
    )
    rings = [ext]
    for dx in (-68.0, 68.0):
        for dy in (-68.0, 68.0):
            rings.append(
                star_ring(500.0 + dx, 500.0 + dy, 100, 26.0, [(5, 3.0, dx + dy)], ccw=False)
            )
    return pack_polygon_wkb(rings)


def make_sites(n: int, seed: int) -> bytes:
    rng = SplitMix64(seed)
    seen = set()
    pts: List[Tuple[float, float]] = []
    while len(pts) < n:
        x = round(rng.uniform(0.0, 1000.0), 6)
        y = round(rng.uniform(0.0, 1000.0), 6)
        if (x, y) not in seen:
            seen.add((x, y))
            pts.append((x, y))
    return pack_multipoint_wkb(pts)


def make_points_bin(n: int, seed: int) -> bytes:
    rng = SplitMix64(seed)
    buf = bytearray(struct.pack("<Q", n))
    for _ in range(n):
        x = round(rng.uniform(-150.0, 1150.0), 8)
        y = round(rng.uniform(-150.0, 1150.0), 8)
        buf += struct.pack("<dd", x, y)
    return bytes(buf)


def make_boxes_bin(n: int, min_span: float, max_span: float, seed: int) -> bytes:
    rng = SplitMix64(seed)
    buf = bytearray(struct.pack("<Q", n))
    for _ in range(n):
        x = round(rng.uniform(0.0, 1000.0), 6)
        y = round(rng.uniform(0.0, 1000.0), 6)
        w = round(rng.uniform(min_span, max_span), 6)
        h = round(rng.uniform(min_span, max_span), 6)
        buf += struct.pack("<dddd", x, y, x + w, y + h)
    return bytes(buf)


def pack_wkb_list(items: Sequence[bytes]) -> bytes:
    buf = bytearray(struct.pack("<Q", len(items)))
    for item in items:
        buf += struct.pack("<Q", len(item))
        buf += item
    return bytes(buf)


def make_invalid_polys_batch() -> bytes:
    """100 invalid polygons: 40 figure-8 bowties, 30 overlapping-hole polygons, 30 self-crossing stars."""
    rng = SplitMix64(0xBAD0C0DEFACE1234)
    items: List[bytes] = []

    # 40 multi-lobe figure-8 / Lissajous self-intersecting rings (~160 verts each)
    for i in range(40):
        n = 160
        cx = 100.0 + (i % 8) * 100.0
        cy = 100.0 + (i // 8) * 100.0
        a = 2 + (i % 3)
        b = 1 + (i % 2)
        phase = rng.uniform(0.0, 3.14)
        ring: List[Tuple[float, float]] = []
        for k in range(n):
            t = (2.0 * math.pi * k) / n
            x = round(cx + 55.0 * math.sin(b * t + phase) + 12.0 * math.cos(5 * t), 8)
            y = round(cy + 55.0 * math.sin(a * t) + 12.0 * math.sin(4 * t + phase), 8)
            ring.append((x, y))
        ring.append(ring[0])
        items.append(pack_polygon_wkb([ring]))

    # 30 polygons with mutually overlapping holes (~240 verts each)
    for i in range(30):
        cx = 500.0 + rng.uniform(-50.0, 50.0)
        cy = 500.0 + rng.uniform(-50.0, 50.0)
        ext = star_ring(cx, cy, 120, 100.0, [(5, 10.0, i * 0.2)], ccw=True)
        h1 = star_ring(cx - 12.0, cy, 60, 28.0, [(3, 4.0, i * 0.3)], ccw=False)
        h2 = star_ring(cx + 12.0, cy, 60, 28.0, [(4, 4.0, i * 0.5)], ccw=False)
        items.append(pack_polygon_wkb([ext, h1, h2]))

    # 30 self-crossing star polygons (step k -> (k * 3) % n around modulated circle, ~180 verts)
    for i in range(30):
        n = 181  # prime/coprime with 3 so single closed self-crossing cycle
        cx = 300.0 + rng.uniform(-40.0, 40.0)
        cy = 300.0 + rng.uniform(-40.0, 40.0)
        phase = rng.uniform(0.0, 6.28)
        ring = []
        for step in range(n):
            idx = (step * 3) % n
            t = (2.0 * math.pi * idx) / n
            r = 70.0 + 18.0 * math.sin(7 * t + phase)
            x = round(cx + r * math.cos(t), 8)
            y = round(cy + r * math.sin(t), 8)
            ring.append((x, y))
        ring.append(ring[0])
        items.append(pack_polygon_wkb([ring]))

    return pack_wkb_list(items)


def make_mt_buffer_batch() -> bytes:
    """64 distinct complex geometries (32 multi-hole polygons + 32 meandering lines), interleaved."""
    rng = SplitMix64(0x9876543210FEDCBA)
    polys: List[bytes] = []
    lines: List[bytes] = []

    for i in range(32):
        cx = 500.0 + rng.uniform(-100.0, 100.0)
        cy = 500.0 + rng.uniform(-100.0, 100.0)
        ext = star_ring(
            cx,
            cy,
            360,
            120.0 + (i % 5) * 8.0,
            [
                (5 + (i % 4), 22.0, rng.uniform(0.0, 6.28)),
                (13 + (i % 5), 9.0, rng.uniform(0.0, 6.28)),
            ],
            ccw=True,
        )
        h1 = star_ring(cx - 32.0, cy, 70, 18.0, [(5, 2.5, i * 0.4)], ccw=False)
        h2 = star_ring(cx + 32.0, cy, 70, 18.0, [(5, 2.5, i * 0.7)], ccw=False)
        polys.append(pack_polygon_wkb([ext, h1, h2]))

    for i in range(32):
        n = 420
        cx = 500.0 + rng.uniform(-100.0, 100.0)
        cy = 500.0 + rng.uniform(-100.0, 100.0)
        f1 = 2.5 + (i % 5) * 0.35
        f2 = 7.0 + (i % 4) * 0.7
        phase = rng.uniform(0.0, 6.28)
        pts: List[Tuple[float, float]] = []
        for k in range(n):
            t = (6.0 * math.pi * k) / (n - 1)
            x = round(cx + 120.0 * math.cos(t) + 35.0 * math.cos(f1 * t + phase) + 10.0 * math.sin(f2 * t), 8)
            y = round(cy + 120.0 * math.sin(t) + 35.0 * math.sin((f1 + 0.4) * t) + 10.0 * math.cos(f2 * t + phase), 8)
            pts.append((x, y))
        lines.append(pack_linestring_wkb(pts))

    # Interleave polygons and linestrings to avoid tail load imbalance across worker threads.
    items: List[bytes] = []
    for i in range(32):
        items.append(polys[i])
        items.append(lines[i])

    return pack_wkb_list(items)


def make_mixed_valid_batch() -> bytes:
    """100 polygons: 50 valid multi-hole polygons interleaved with 50 invalid polygons."""
    rng = SplitMix64(0x5A11D00DBAD0F00D)
    valids: List[bytes] = []
    invalids: List[bytes] = []

    for i in range(50):
        cx = 200.0 + (i % 10) * 80.0
        cy = 200.0 + (i // 10) * 80.0
        ext = star_ring(
            cx,
            cy,
            180,
            60.0,
            [
                (5 + (i % 4), 10.0, rng.uniform(0.0, 6.28)),
                (11 + (i % 5), 4.0, rng.uniform(0.0, 6.28)),
            ],
            ccw=True,
        )
        h1 = star_ring(cx - 16.0, cy, 40, 9.0, [(4, 1.2, i * 0.3)], ccw=False)
        h2 = star_ring(cx + 16.0, cy, 40, 9.0, [(5, 1.2, i * 0.6)], ccw=False)
        valids.append(pack_polygon_wkb([ext, h1, h2]))

    for i in range(50):
        cx = 200.0 + (i % 10) * 80.0
        cy = 200.0 + (i // 10) * 80.0
        if i % 2 == 0:
            # Self-intersecting Lissajous bowtie (~160 verts)
            n = 160
            phase = rng.uniform(0.0, 3.14)
            ring: List[Tuple[float, float]] = []
            for k in range(n):
                t = (2.0 * math.pi * k) / n
                x = round(cx + 50.0 * math.sin(t + phase) + 10.0 * math.cos(5 * t), 8)
                y = round(cy + 50.0 * math.sin(2 * t) + 10.0 * math.sin(4 * t + phase), 8)
                ring.append((x, y))
            ring.append(ring[0])
            invalids.append(pack_polygon_wkb([ring]))
        else:
            # Overlapping holes (~240 verts)
            ext = star_ring(cx, cy, 120, 90.0, [(5, 9.0, i * 0.2)], ccw=True)
            h1 = star_ring(cx - 10.0, cy, 60, 24.0, [(3, 3.0, i * 0.3)], ccw=False)
            h2 = star_ring(cx + 10.0, cy, 60, 24.0, [(4, 3.0, i * 0.5)], ccw=False)
            invalids.append(pack_polygon_wkb([ext, h1, h2]))

    items: List[bytes] = []
    for i in range(50):
        items.append(valids[i])
        items.append(invalids[i])
    return pack_wkb_list(items)


def make_dist_polys() -> Tuple[bytes, bytes]:
    """Two disjoint complex multi-hole polygons (~2,000 verts each) for distance benchmarks."""
    ext_a = star_ring(
        250.0,
        500.0,
        1_600,
        180.0,
        [(7, 32.0, 0.3), (19, 14.0, 1.2), (47, 6.0, 2.1)],
        ccw=True,
    )
    rings_a = [ext_a]
    for dx in (-45.0, 45.0):
        for dy in (-45.0, 45.0):
            rings_a.append(
                star_ring(250.0 + dx, 500.0 + dy, 100, 18.0, [(5, 2.5, dx + dy)], ccw=False)
            )

    ext_b = star_ring(
        680.0,
        520.0,
        1_600,
        180.0,
        [(9, 30.0, 1.1), (23, 13.0, 0.6), (53, 5.5, 2.5)],
        ccw=True,
    )
    rings_b = [ext_b]
    for dx in (-45.0, 45.0):
        for dy in (-45.0, 45.0):
            rings_b.append(
                star_ring(680.0 + dx, 520.0 + dy, 100, 18.0, [(6, 2.5, dx - dy)], ccw=False)
            )

    return pack_polygon_wkb(rings_a), pack_polygon_wkb(rings_b)


def make_hausdorff_lines() -> Tuple[bytes, bytes]:
    """Two 1,000-vertex meandering linestrings for discrete Hausdorff distance."""
    n = 1_000
    pts_a: List[Tuple[float, float]] = []
    pts_b: List[Tuple[float, float]] = []
    for i in range(n):
        t = (8.0 * math.pi * i) / (n - 1)
        xa = round(100.0 + 0.8 * i + 30.0 * math.sin(1.3 * t) + 8.0 * math.cos(4.7 * t), 8)
        ya = round(300.0 + 90.0 * math.sin(0.6 * t) + 22.0 * math.cos(2.9 * t), 8)
        xb = round(105.0 + 0.8 * i + 28.0 * math.sin(1.3 * t + 0.25) + 9.0 * math.cos(5.1 * t), 8)
        yb = round(318.0 + 92.0 * math.sin(0.6 * t + 0.15) + 25.0 * math.cos(3.1 * t), 8)
        pts_a.append((xa, ya))
        pts_b.append((xb, yb))
    return pack_linestring_wkb(pts_a), pack_linestring_wkb(pts_b)


def make_polygonize_lines() -> bytes:
    """Noded 20x20 jittered grid (840 two-point segments forming 400 closed faces)."""
    rng = SplitMix64(0xB01760412E000001)
    nx, ny = 20, 20
    grid: List[List[Tuple[float, float]]] = []
    for j in range(ny + 1):
        row: List[Tuple[float, float]] = []
        for i in range(nx + 1):
            jx = rng.uniform(-3.0, 3.0) if 0 < i < nx else 0.0
            jy = rng.uniform(-3.0, 3.0) if 0 < j < ny else 0.0
            row.append((round(i * 20.0 + jx, 6), round(j * 20.0 + jy, 6)))
        grid.append(row)

    segs: List[bytes] = []
    for j in range(ny + 1):
        for i in range(nx):
            segs.append(pack_linestring_wkb([grid[j][i], grid[j][i + 1]]))
    for j in range(ny):
        for i in range(nx + 1):
            segs.append(pack_linestring_wkb([grid[j][i], grid[j + 1][i]]))
    return pack_wkb_list(segs)


def make_pred_poly_batch() -> bytes:
    """200 valid 64-vertex polygons distributed across [-150, 1150]^2 for prepared poly-poly tests."""
    rng = SplitMix64(0x9A17E00123456789)
    items: List[bytes] = []
    for i in range(200):
        cx = rng.uniform(-100.0, 1100.0)
        cy = rng.uniform(-100.0, 1100.0)
        base_r = rng.uniform(15.0, 45.0)
        ring = star_ring(
            cx,
            cy,
            64,
            base_r,
            [
                (5, base_r * 0.16, rng.uniform(0.0, 6.28)),
                (11, base_r * 0.07, rng.uniform(0.0, 6.28)),
            ],
            ccw=True,
        )
        items.append(pack_polygon_wkb([ring]))
    return pack_wkb_list(items)


def write_file(path: Path, data: bytes) -> dict:
    path.write_bytes(data)
    digest = hashlib.sha256(data).hexdigest()
    return {"file": path.name, "bytes": len(data), "sha256": digest}


def generate_all(out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest_files = {}

    dense_poly_rings = make_dense_poly()
    dense_poly_wkb = pack_polygon_wkb(dense_poly_rings)
    dense_poly_wkt = polygon_to_wkt(dense_poly_rings).encode("ascii")
    manifest_files["dense_poly.wkb"] = write_file(out_dir / "dense_poly.wkb", dense_poly_wkb)
    manifest_files["dense_poly.wkt"] = write_file(out_dir / "dense_poly.wkt", dense_poly_wkt)

    mc_wkb, mc_wkt = make_multi_collection()
    manifest_files["multi_collection.wkb"] = write_file(out_dir / "multi_collection.wkb", mc_wkb)
    manifest_files["multi_collection.wkt"] = write_file(
        out_dir / "multi_collection.wkt", mc_wkt.encode("ascii")
    )

    manifest_files["query_points_100k.bin"] = write_file(
        out_dir / "query_points_100k.bin", make_points_bin(100_000, 0x0A1B2C3D4E5F6071)
    )
    manifest_files["query_points_400k.bin"] = write_file(
        out_dir / "query_points_400k.bin", make_points_bin(400_000, 0x71605F4E3D2C1B0A)
    )

    ov_a, ov_b = make_overlay_polys()
    manifest_files["overlay_poly_a.wkb"] = write_file(out_dir / "overlay_poly_a.wkb", ov_a)
    manifest_files["overlay_poly_b.wkb"] = write_file(out_dir / "overlay_poly_b.wkb", ov_b)

    manifest_files["union_batch.wkb"] = write_file(out_dir / "union_batch.wkb", make_union_batch())
    manifest_files["dense_linestring.wkb"] = write_file(
        out_dir / "dense_linestring.wkb", make_dense_linestring()
    )
    manifest_files["buffer_poly.wkb"] = write_file(out_dir / "buffer_poly.wkb", make_buffer_poly())

    manifest_files["sites_2k.wkb"] = write_file(
        out_dir / "sites_2k.wkb", make_sites(2_000, 0x2000_DEDA_CAFE_0001)
    )
    manifest_files["sites_10k.wkb"] = write_file(
        out_dir / "sites_10k.wkb", make_sites(10_000, 0x10000_DEDA_CAFE_0002)
    )

    manifest_files["strtree_items_50k.bin"] = write_file(
        out_dir / "strtree_items_50k.bin", make_boxes_bin(50_000, 0.5, 10.0, 0x57A7_17E5_0001)
    )
    manifest_files["strtree_queries_50k.bin"] = write_file(
        out_dir / "strtree_queries_50k.bin", make_boxes_bin(50_000, 1.0, 15.0, 0x57A7_00E5_0002)
    )

    manifest_files["invalid_polys_batch.wkb_list"] = write_file(
        out_dir / "invalid_polys_batch.wkb_list", make_invalid_polys_batch()
    )
    manifest_files["mixed_valid_batch.wkb_list"] = write_file(
        out_dir / "mixed_valid_batch.wkb_list", make_mixed_valid_batch()
    )
    manifest_files["mt_buffer_batch.wkb_list"] = write_file(
        out_dir / "mt_buffer_batch.wkb_list", make_mt_buffer_batch()
    )

    dist_a, dist_b = make_dist_polys()
    manifest_files["dist_poly_a.wkb"] = write_file(out_dir / "dist_poly_a.wkb", dist_a)
    manifest_files["dist_poly_b.wkb"] = write_file(out_dir / "dist_poly_b.wkb", dist_b)

    hl_a, hl_b = make_hausdorff_lines()
    manifest_files["hausdorff_line_a.wkb"] = write_file(out_dir / "hausdorff_line_a.wkb", hl_a)
    manifest_files["hausdorff_line_b.wkb"] = write_file(out_dir / "hausdorff_line_b.wkb", hl_b)

    manifest_files["polygonize_lines.wkb_list"] = write_file(
        out_dir / "polygonize_lines.wkb_list", make_polygonize_lines()
    )
    manifest_files["pred_poly_batch.wkb_list"] = write_file(
        out_dir / "pred_poly_batch.wkb_list", make_pred_poly_batch()
    )

    gen_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    manifest = {
        "generator": "benchmarks/gen_fixtures.py",
        "generator_sha256": gen_sha256,
        "version": 2,
        "files": manifest_files,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate deterministic GEOS benchmark fixtures.")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "fixtures",
        help="Output directory for generated fixtures",
    )
    args = parser.parse_args()
    manifest = generate_all(args.out)
    total_bytes = sum(v["bytes"] for v in manifest["files"].values())
    print(f"Generated {len(manifest['files'])} fixture files ({total_bytes / (1024 * 1024):.2f} MiB) in {args.out}")


if __name__ == "__main__":
    main()
