# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# [tool.orcaslicer.plugin]
# name = "Orca Mechanical Parts Studio"
# description = "100% offline parametric mechanical & functional parts studio for OrcaSlicer 2.5+: Printable Springs (Wave & Helical), Hose/Vacuum Adapters & Funnels, Washers/Spacers/Bushings (Batch 1-16x), Cable Strain Relief & P-Clips, Reinforced L-Brackets, and Print-in-Place Hinges."
# author = "sevenlabs3d"
# version = "1.0.0"
# ///
"""
Orca Mechanical Parts Studio — v1.0.0 (by sevenlabs3d)

100% Offline Parametric Mechanical & Functional Parts Studio for OrcaSlicer 2.5+.
Pure Python + NumPy watertight .3MF & binary .STL engine.
Zero external dependencies beyond NumPy, zero network calls, zero external processes, strictly Low risk.
"""
import base64
import io
import json
import math
import os
import re
import struct
import tempfile
import time
import zipfile
from typing import Any, Dict, List, Optional, Sequence, Tuple

try:
    import orca
except ImportError:
    orca = None

try:
    import numpy as np
except ImportError:
    np = None

PLUGIN_VERSION = "1.0.0"
PLUGIN_NAME = "Orca Mechanical Parts Studio"
PLUGIN_AUTHOR = "sevenlabs3d"

Pt2 = Tuple[float, float]


# =============================================================================
# 1. Pure Python 2D Polygon Triangulation (With Holes) & Vectorized MeshBuilder
# =============================================================================
def _poly_signed_area(pts: Sequence[Pt2]) -> float:
    n = len(pts)
    if n < 3:
        return 0.0
    a = 0.0
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        a += x1 * y2 - x2 * y1
    return 0.5 * a


def _clean_ring(pts: Sequence[Pt2], eps: float = 1e-4) -> List[Pt2]:
    out: List[Pt2] = []
    for x, y in pts:
        fx, fy = float(x), float(y)
        if not out or math.hypot(fx - out[-1][0], fy - out[-1][1]) > eps:
            out.append((fx, fy))
    while len(out) > 1 and math.hypot(out[0][0] - out[-1][0], out[0][1] - out[-1][1]) <= eps:
        out.pop()
    return out


def _ensure_ccw(pts: Sequence[Pt2]) -> List[Pt2]:
    r = _clean_ring(pts)
    if len(r) >= 3 and _poly_signed_area(r) < 0.0:
        r.reverse()
    return r


def _ensure_cw(pts: Sequence[Pt2]) -> List[Pt2]:
    r = _clean_ring(pts)
    if len(r) >= 3 and _poly_signed_area(r) > 0.0:
        r.reverse()
    return r


def _point_in_tri_2d(p: Pt2, a: Pt2, b: Pt2, c: Pt2) -> bool:
    px, py = p
    ax, ay = a
    bx, by = b
    cx, cy = c
    v0x, v0y = cx - ax, cy - ay
    v1x, v1y = bx - ax, by - ay
    v2x, v2y = px - ax, py - ay
    d00 = v0x * v0x + v0y * v0y
    d01 = v0x * v1x + v0y * v1y
    d02 = v0x * v2x + v0y * v2y
    d11 = v1x * v1x + v1y * v1y
    d12 = v1x * v2x + v1y * v2y
    den = d00 * d11 - d01 * d01
    if abs(den) < 1e-12:
        return False
    inv = 1.0 / den
    u = (d11 * d02 - d01 * d12) * inv
    v = (d00 * d12 - d01 * d02) * inv
    return (u >= -1e-7) and (v >= -1e-7) and (u + v <= 1.0 + 1e-7)


def _merge_holes(outer_ccw: List[Pt2], holes_cw: List[List[Pt2]]) -> List[Pt2]:
    poly = list(outer_ccw)
    valid = [_ensure_cw(h) for h in holes_cw if len(h) >= 3 and abs(_poly_signed_area(h)) > 1e-5]
    valid.sort(key=lambda h: max(p[0] for p in h), reverse=True)
    for hole in valid:
        h_idx = max(range(len(hole)), key=lambda i: (hole[i][0], -hole[i][1]))
        hx, hy = hole[h_idx]
        best_o = 0
        best_d = float("inf")
        for i, (ox, oy) in enumerate(poly):
            if ox >= hx - 1e-5:
                d = math.hypot(ox - hx, oy - hy)
                if d < best_d:
                    best_d = d
                    best_o = i
        if best_d == float("inf"):
            best_o = min(range(len(poly)), key=lambda i: math.hypot(poly[i][0] - hx, poly[i][1] - hy))
        rot = hole[h_idx:] + hole[:h_idx]
        poly = poly[: best_o + 1] + rot + [rot[0], poly[best_o]] + poly[best_o + 1 :]
    return poly


def triangulate_2d(outer: Sequence[Pt2], holes: Optional[Sequence[Sequence[Pt2]]] = None) -> List[Tuple[Pt2, Pt2, Pt2]]:
    occw = _ensure_ccw(outer)
    if len(occw) < 3:
        return []
    poly = _merge_holes(occw, [list(h) for h in (holes or [])])
    n = len(poly)
    if n < 3:
        return []
    idx = list(range(n))
    tris: List[Tuple[Pt2, Pt2, Pt2]] = []
    guard = n * n * 2 + 64
    i = 0
    while len(idx) > 3 and guard > 0:
        guard -= 1
        m = len(idx)
        i %= m
        ip, ic, inx = idx[(i - 1) % m], idx[i], idx[(i + 1) % m]
        a, b, c = poly[ip], poly[ic], poly[inx]
        if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) > 1e-8:
            ear = True
            for j in idx:
                if j in (ip, ic, inx):
                    continue
                p = poly[j]
                if any(abs(p[0] - q[0]) < 1e-7 and abs(p[1] - q[1]) < 1e-7 for q in (a, b, c)):
                    continue
                if _point_in_tri_2d(p, a, b, c):
                    ear = False
                    break
            if ear:
                tris.append((a, b, c))
                idx.pop(i)
                continue
        i += 1
    if len(idx) == 3:
        a, b, c = poly[idx[0]], poly[idx[1]], poly[idx[2]]
        if abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) > 1e-9:
            tris.append((a, b, c))
    return tris


def circle_ring(cx: float, cy: float, r: float, segs: int = 36) -> List[Pt2]:
    return [(cx + r * math.cos(2.0 * math.pi * k / segs), cy + r * math.sin(2.0 * math.pi * k / segs)) for k in range(segs)]


def rounded_rect_ring(x0: float, y0: float, x1: float, y1: float, r: float = 0.0, segs: int = 4) -> List[Pt2]:
    w, h = x1 - x0, y1 - y0
    rr = max(0.0, min(float(r), w * 0.45, h * 0.45))
    if rr < 0.05:
        return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    pts: List[Pt2] = []
    for cx, cy, a0, a1 in [
        (x1 - rr, y0 + rr, -math.pi * 0.5, 0.0),
        (x1 - rr, y1 - rr, 0.0, math.pi * 0.5),
        (x0 + rr, y1 - rr, math.pi * 0.5, math.pi),
        (x0 + rr, y0 + rr, math.pi, 1.5 * math.pi),
    ]:
        for k in range(segs + 1):
            a = a0 + (a1 - a0) * (k / segs)
            pts.append((cx + rr * math.cos(a), cy + rr * math.sin(a)))
    return _ensure_ccw(pts)


class MeshBuilder:
    def __init__(self) -> None:
        self._chunks: List[Any] = []

    def add_triangles(self, tris: Any) -> None:
        arr = np.asarray(tris, dtype=np.float32)
        if arr.size == 0:
            return
        if arr.ndim == 2 and arr.shape[1] == 3:
            arr = arr.reshape(-1, 3, 3)
        self._chunks.append(arr)

    def add_box(self, x0: float, y0: float, z0: float, x1: float, y1: float, z1: float) -> None:
        if x1 <= x0 + 1e-5 or y1 <= y0 + 1e-5 or z1 <= z0 + 1e-5:
            return
        v = [
            (x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
            (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1),
        ]
        self.add_triangles([
            (v[0], v[2], v[1]), (v[0], v[3], v[2]),
            (v[4], v[5], v[6]), (v[4], v[6], v[7]),
            (v[0], v[1], v[5]), (v[0], v[5], v[4]),
            (v[1], v[2], v[6]), (v[1], v[6], v[5]),
            (v[2], v[3], v[7]), (v[2], v[7], v[6]),
            (v[3], v[0], v[4]), (v[3], v[4], v[7]),
        ])

    def add_polygon_prism(
        self,
        outer: Sequence[Pt2],
        z0: float,
        z1: float,
        holes: Optional[Sequence[Sequence[Pt2]]] = None,
    ) -> None:
        if z1 <= z0 + 1e-5:
            return
        occw = _ensure_ccw(outer)
        if len(occw) < 3:
            return
        choles = [_ensure_cw(h) for h in (holes or []) if len(h) >= 3 and abs(_poly_signed_area(h)) > 1e-5]
        caps = triangulate_2d(occw, choles)
        if not caps:
            return
        tris = []
        for a, b, c in caps:
            tris.append(((a[0], a[1], z0), (c[0], c[1], z0), (b[0], b[1], z0)))
            tris.append(((a[0], a[1], z1), (b[0], b[1], z1), (c[0], c[1], z1)))
        for ring in [occw] + choles:
            n = len(ring)
            for i in range(n):
                p0, p1 = ring[i], ring[(i + 1) % n]
                b0, b1 = (p0[0], p0[1], z0), (p1[0], p1[1], z0)
                t0, t1 = (p0[0], p0[1], z1), (p1[0], p1[1], z1)
                tris.append((b0, b1, t1))
                tris.append((b0, t1, t0))
        self.add_triangles(tris)

    def add_revolved_hollow_profile(
        self,
        profile_rz: Sequence[Tuple[float, float, float]],
        segs: int = 48,
        cx: float = 0.0,
        cy: float = 0.0,
    ) -> None:
        """
        Watertight revolved hollow solid from a list of (r_inner, r_outer, z) stations.
        Ideal for hose/vacuum adapters, funnels, chamfered washers, and strain-relief boots!
        Guarantees 0 open edges mathematically.
        """
        if len(profile_rz) < 2:
            return
        angs = [2.0 * math.pi * k / segs for k in range(segs)]
        cos_a = [math.cos(a) for a in angs]
        sin_a = [math.sin(a) for a in angs]
        tris = []

        # Outer wall & Inner wall between consecutive stations
        for s in range(len(profile_rz) - 1):
            ri0, ro0, z0 = profile_rz[s]
            ri1, ro1, z1 = profile_rz[s + 1]
            for k in range(segs):
                kn = (k + 1) % segs
                c0, s0 = cos_a[k], sin_a[k]
                c1, s1 = cos_a[kn], sin_a[kn]
                # Outer surface (outward normal)
                o00 = (cx + ro0 * c0, cy + ro0 * s0, z0)
                o10 = (cx + ro0 * c1, cy + ro0 * s1, z0)
                o11 = (cx + ro1 * c1, cy + ro1 * s1, z1)
                o01 = (cx + ro1 * c0, cy + ro1 * s0, z1)
                tris.append((o00, o10, o11))
                tris.append((o00, o11, o01))
                # Inner surface (inward normal)
                i00 = (cx + ri0 * c0, cy + ri0 * s0, z0)
                i10 = (cx + ri0 * c1, cy + ri0 * s1, z0)
                i11 = (cx + ri1 * c1, cy + ri1 * s1, z1)
                i01 = (cx + ri1 * c0, cy + ri1 * s0, z1)
                tris.append((i00, i11, i10))
                tris.append((i00, i01, i11))

        # Bottom annular cap (station 0, downward normal)
        ri_b, ro_b, z_b = profile_rz[0]
        # Top annular cap (last station, upward normal)
        ri_t, ro_t, z_t = profile_rz[-1]
        for k in range(segs):
            kn = (k + 1) % segs
            c0, s0 = cos_a[k], sin_a[k]
            c1, s1 = cos_a[kn], sin_a[kn]
            # Bottom ring
            ob0 = (cx + ro_b * c0, cy + ro_b * s0, z_b)
            ob1 = (cx + ro_b * c1, cy + ro_b * s1, z_b)
            ib0 = (cx + ri_b * c0, cy + ri_b * s0, z_b)
            ib1 = (cx + ri_b * c1, cy + ri_b * s1, z_b)
            tris.append((ob0, ib1, ob1))
            tris.append((ob0, ib0, ib1))
            # Top ring
            ot0 = (cx + ro_t * c0, cy + ro_t * s0, z_t)
            ot1 = (cx + ro_t * c1, cy + ro_t * s1, z_t)
            it0 = (cx + ri_t * c0, cy + ri_t * s0, z_t)
            it1 = (cx + ri_t * c1, cy + ri_t * s1, z_t)
            tris.append((ot0, ot1, it1))
            tris.append((ot0, it1, it0))
        self.add_triangles(tris)

    def add_extruded_xz_along_y(self, profile_xz: Sequence[Pt2], y0: float, y1: float) -> None:
        """Extrude a 2D (x, z) profile cleanly along Y from y0 to y1 (ideal for L-brackets, gussets & knuckles!)."""
        if y1 <= y0 + 1e-5:
            return
        ring = _ensure_ccw(profile_xz)
        caps = triangulate_2d(ring)
        if not caps:
            return
        tris = []
        for a, b, c in caps:
            tris.append(((a[0], y0, a[1]), (b[0], y0, b[1]), (c[0], y0, c[1])))
            tris.append(((a[0], y1, a[1]), (c[0], y1, c[1]), (b[0], y1, b[1])))
        n = len(ring)
        for i in range(n):
            p0, p1 = ring[i], ring[(i + 1) % n]
            a0, a1 = (p0[0], y0, p0[1]), (p1[0], y0, p1[1])
            b0, b1 = (p0[0], y1, p0[1]), (p1[0], y1, p1[1])
            tris.append((a0, b1, a1))
            tris.append((a0, b0, b1))
        self.add_triangles(tris)

    def add_extruded_yz_along_x(self, profile_yz: Sequence[Pt2], x0: float, x1: float) -> None:
        if x1 <= x0 + 1e-5:
            return
        ring = _ensure_ccw(profile_yz)
        caps = triangulate_2d(ring)
        if not caps:
            return
        tris = []
        for a, b, c in caps:
            tris.append(((x0, a[0], a[1]), (x0, c[0], c[1]), (x0, b[0], b[1])))
            tris.append(((x1, a[0], a[1]), (x1, b[0], b[1]), (x1, c[0], c[1])))
        n = len(ring)
        for i in range(n):
            p0, p1 = ring[i], ring[(i + 1) % n]
            a0, a1 = (x0, p0[0], p0[1]), (x0, p1[0], p1[1])
            b0, b1 = (x1, p0[0], p0[1]), (x1, p1[0], p1[1])
            tris.append((a0, a1, b1))
            tris.append((a0, b1, b0))
        self.add_triangles(tris)

    def add_cylinder_y(self, cx: float, cz: float, r: float, y0: float, y1: float, segs: int = 28) -> None:
        ring = circle_ring(cx, cz, r, segs)
        self.add_extruded_xz_along_y(ring, y0, y1)

    def add_swept_tube(self, centers_3d: Sequence[Tuple[float, float, float]], hw: float, hh: float) -> None:
        """Watertight swept rectangular-cross-section 3D tube (for helical coil springs)."""
        n = len(centers_3d)
        if n < 2:
            return
        rings: List[List[Tuple[float, float, float]]] = []
        for i in range(n):
            cx, cy, cz = centers_3d[i]
            rad = math.hypot(cx, cy) or 1.0
            rx, ry = cx / rad, cy / rad
            # Cross-section in radial (r) x vertical (z) plane
            rings.append([
                (cx - rx * hw, cy - ry * hw, cz - hh),
                (cx + rx * hw, cy + ry * hw, cz - hh),
                (cx + rx * hw, cy + ry * hw, cz + hh),
                (cx - rx * hw, cy - ry * hw, cz + hh),
            ])
        tris = []
        for i in range(n - 1):
            r0, r1 = rings[i], rings[i + 1]
            for k in range(4):
                kn = (k + 1) % 4
                tris.append((r0[k], r0[kn], r1[kn]))
                tris.append((r0[k], r1[kn], r1[k]))
        # Start cap & end cap
        s0 = rings[0]
        tris.append((s0[0], s0[2], s0[1]))
        tris.append((s0[0], s0[3], s0[2]))
        e0 = rings[-1]
        tris.append((e0[0], e0[1], e0[2]))
        tris.append((e0[0], e0[2], e0[3]))
        self.add_triangles(tris)

    def build_array(self) -> Any:
        if not self._chunks:
            return np.zeros((0, 3, 3), dtype=np.float32)
        return np.concatenate(self._chunks, axis=0)

    def metrics(self) -> Dict[str, Any]:
        tris = self.build_array()
        n = int(len(tris))
        if n == 0:
            return {"triangles": 0, "size_x": 0.0, "size_y": 0.0, "size_z": 0.0, "volume_cm3": 0.0}
        pts = tris.reshape(-1, 3)
        mn, mx = pts.min(axis=0), pts.max(axis=0)
        sz = mx - mn
        v0 = tris[:, 0, :].astype(np.float64)
        v1 = tris[:, 1, :].astype(np.float64)
        v2 = tris[:, 2, :].astype(np.float64)
        vol = float(abs(np.sum(np.einsum("ij,ij->i", v0, np.cross(v1, v2))) / 6.0))
        return {
            "triangles": n,
            "size_x": round(float(sz[0]), 2),
            "size_y": round(float(sz[1]), 2),
            "size_z": round(float(sz[2]), 2),
            "volume_cm3": round(vol / 1000.0, 2),
        }

    def to_binary_stl_bytes(self, header_label: str = "Orca Mechanical Parts Studio v1.0.0") -> bytes:
        tris = self.build_array()
        n = int(len(tris))
        hdr = header_label.encode("ascii", errors="ignore")[:80].ljust(80, b"\x00")
        if n == 0:
            return hdr + struct.pack("<I", 0)
        v0, v1, v2 = tris[:, 0, :], tris[:, 1, :], tris[:, 2, :]
        norms = np.cross(v1 - v0, v2 - v0)
        mag = np.linalg.norm(norms, axis=1, keepdims=True)
        norms = np.where(mag > 1e-8, norms / np.where(mag > 1e-8, mag, 1.0), 0.0).astype(np.float32)
        dt = np.dtype([("n", "<f4", (3,)), ("v0", "<f4", (3,)), ("v1", "<f4", (3,)), ("v2", "<f4", (3,)), ("a", "<u2")])
        arr = np.empty(n, dtype=dt)
        arr["n"], arr["v0"], arr["v1"], arr["v2"], arr["a"] = norms, v0, v1, v2, 0
        return hdr + struct.pack("<I", n) + arr.tobytes()


def export_3mf_bytes(named_meshes: Sequence[Tuple[str, MeshBuilder, Tuple[float, float, float]]]) -> bytes:
    """Standards-compliant geometry-only .3MF (no project_settings.config so user printer G-code is never touched)."""
    obj_xml: List[str] = []
    items_xml: List[str] = []
    for oid, (name, mb, (ox, oy, oz)) in enumerate(named_meshes, start=1):
        tris = mb.build_array()
        if len(tris) == 0:
            continue
        pts = tris.reshape(-1, 3).astype(np.float64)
        mn = pts.min(axis=0)
        pts[:, 0] -= mn[0]
        pts[:, 1] -= mn[1]
        pts[:, 2] -= mn[2]
        uv, inv = np.unique(np.round(pts, 4), axis=0, return_inverse=True)
        ti = inv.reshape(-1, 3)
        vs = "".join(f'<vertex x="{v[0]:.4f}" y="{v[1]:.4f}" z="{v[2]:.4f}"/>' for v in uv)
        ts = "".join(f'<triangle v1="{int(t[0])}" v2="{int(t[1])}" v3="{int(t[2])}"/>' for t in ti)
        sn = re.sub(r'[<>&"\']', "", str(name or f"part_{oid}"))[:64]
        obj_xml.append(f'<object id="{oid}" name="{sn}" type="model"><mesh><vertices>{vs}</vertices><triangles>{ts}</triangles></mesh></object>')
        items_xml.append(f'<item objectid="{oid}" transform="1 0 0 0 1 0 0 0 1 {ox:.4f} {oy:.4f} {oz:.4f}"/>')
    if not obj_xml:
        return b""
    model_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">\n'
        f'  <metadata name="Application">{PLUGIN_NAME} v{PLUGIN_VERSION}</metadata>\n'
        f'  <resources>{"".join(obj_xml)}</resources>\n'
        f'  <build>{"".join(items_xml)}</build>\n'
        '</model>'
    )
    ct_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>'
        '</Types>'
    )
    rels_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>'
        '</Relationships>'
    )
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", ct_xml)
        zf.writestr("_rels/.rels", rels_xml)
        zf.writestr("3D/3dmodel.model", model_xml)
    return buf.getvalue()


# =============================================================================
# 2. All 6 Watertight Mechanical Parts Generators
# =============================================================================
class MechanicalPartsEngine:
    # -------------------------------------------------------------------------
    # 1. Printable Springs (Flat Wave / Zig-Zag Leaf Spring OR Helical Coil)
    # -------------------------------------------------------------------------
    @staticmethod
    def build_spring(
        mode: str = "wave",  # wave | helical
        width_mm: float = 28.0,
        height_mm: float = 42.0,
        depth_mm: float = 12.0,
        wall_mm: float = 1.8,
        waves: int = 5,
    ) -> Tuple[List[Tuple[str, MeshBuilder, Tuple[float, float, float]]], Dict[str, Any]]:
        mb = MeshBuilder()
        w = max(12.0, min(120.0, float(width_mm)))
        h = max(15.0, min(180.0, float(height_mm)))
        d = max(5.0, min(60.0, float(depth_mm)))
        t = max(0.8, min(4.5, float(wall_mm)))
        n_w = max(2, min(14, int(waves)))

        if mode == "helical":
            outer_r = max(6.0, w * 0.5)
            mean_r = max(3.5, outer_r - t * 0.5)
            # Bottom & top flat seating rings + continuous helical coil
            ring_h = max(1.6, t)
            prof_b = [(max(1.5, mean_r - t * 0.55), mean_r + t * 0.55, 0.0), (max(1.5, mean_r - t * 0.55), mean_r + t * 0.55, ring_h)]
            mb.add_revolved_hollow_profile(prof_b, segs=36)
            prof_t = [(max(1.5, mean_r - t * 0.55), mean_r + t * 0.55, h - ring_h), (max(1.5, mean_r - t * 0.55), mean_r + t * 0.55, h)]
            mb.add_revolved_hollow_profile(prof_t, segs=36)
            steps = n_w * 28
            z_span = max(4.0, h - ring_h * 1.4)
            z_start = ring_h * 0.7
            pts = []
            for i in range(steps + 1):
                u = i / steps
                ang = 2.0 * math.pi * n_w * u
                pts.append((mean_r * math.cos(ang), mean_r * math.sin(ang), z_start + z_span * u))
            mb.add_swept_tube(pts, t * 0.52, t * 0.52)
        else:
            # Print-in-place flat wave / zig-zag leaf spring (prints flat on bed, zero supports!)
            pad_h = max(2.6, t * 1.5)
            mb.add_box(0.0, 0.0, 0.0, w, pad_h, d)
            mb.add_box(0.0, h - pad_h, 0.0, w, h, d)
            # Smooth zig-zag flexure ribbon from y=pad_h to y=h-pad_h
            inner_h = max(6.0, h - 2.0 * pad_h)
            step_y = inner_h / n_w
            x_left = t * 0.5
            x_right = w - t * 0.5
            pts_c: List[Pt2] = [(w * 0.5, pad_h - 0.3)]
            for i in range(n_w):
                ym = pad_h + (i + 0.5) * step_y
                pts_c.append((x_left if i % 2 == 0 else x_right, ym))
            pts_c.append((w * 0.5, h - pad_h + 0.3))
            # Extrude thick polyline segments cleanly
            hw = t * 0.5
            for i in range(len(pts_c) - 1):
                x0, y0 = pts_c[i]
                x1, y1 = pts_c[i + 1]
                dx, dy = x1 - x0, y1 - y0
                ln = math.hypot(dx, dy) or 1.0
                nx, ny = -dy / ln * hw, dx / ln * hw
                ex, ey = dx / ln * (hw * 0.55), dy / ln * (hw * 0.55)
                quad = [(x0 - ex - nx, y0 - ey - ny), (x1 + ex - nx, y1 + ey - ny), (x1 + ex + nx, y1 + ey + ny), (x0 - ex + nx, y0 - ey + ny)]
                mb.add_polygon_prism(quad, 0.0, d)

        m = mb.metrics()
        return [(f"Spring_{mode}_{int(w)}x{int(h)}mm", mb, (0.0, 0.0, 0.0))], m

    # -------------------------------------------------------------------------
    # 2. Hose / Vacuum Pipe Adapter & Parametric Funnel
    # -------------------------------------------------------------------------
    @staticmethod
    def build_hose_funnel(
        mode: str = "adapter",  # adapter | funnel
        dia_a_mm: float = 35.0,
        dia_b_mm: float = 27.0,
        len_a_mm: float = 26.0,
        len_mid_mm: float = 22.0,
        len_b_mm: float = 26.0,
        wall_mm: float = 2.4,
        grip_rings: bool = True,
    ) -> Tuple[List[Tuple[str, MeshBuilder, Tuple[float, float, float]]], Dict[str, Any]]:
        mb = MeshBuilder()
        da = max(10.0, min(180.0, float(dia_a_mm)))
        db = max(6.0, min(160.0, float(dia_b_mm)))
        la = max(8.0, min(100.0, float(len_a_mm)))
        lm = max(8.0, min(120.0, float(len_mid_mm)))
        lb = max(8.0, min(100.0, float(len_b_mm)))
        t = max(1.2, min(6.0, float(wall_mm)))

        if mode == "funnel":
            # Wide mouth at bottom (z=0, prints upside-down with ZERO supports!) tapering up to spout
            mouth_d = max(da, db + 14.0, 45.0)
            spout_d = max(6.0, min(db, mouth_d - 12.0))
            ra_o, ra_i = mouth_d * 0.5, max(2.0, mouth_d * 0.5 - t)
            rb_o, rb_i = spout_d * 0.5, max(1.5, spout_d * 0.5 - t)
            prof = [
                (ra_i, ra_o + 1.8, 0.0),
                (ra_i, ra_o + 1.8, 3.0),
                (ra_i, ra_o, 3.5),
                (rb_i, rb_o, lm),
                (rb_i, rb_o, lm + lb),
            ]
            mb.add_revolved_hollow_profile(prof, segs=56)
            # Side grip tab at base rim (zero supports!)
            mb.add_polygon_prism(
                rounded_rect_ring(ra_o - 1.5, -7.0, ra_o + 16.0, 7.0, 3.5, 4),
                0.0, 3.2,
                holes=[circle_ring(ra_o + 9.0, 0.0, 3.2, 16)],
            )
        else:
            # Vacuum / Dust / Hose Reducer Adapter (dia_a_mm -> dia_b_mm)
            ra_i, ra_o = max(3.0, da * 0.5 - t), da * 0.5
            rb_i, rb_o = max(2.5, db * 0.5 - t), db * 0.5
            z0 = 0.0
            z1 = la
            z2 = la + lm
            z3 = la + lm + lb
            prof = [(ra_i, ra_o, z0)]
            if grip_rings and la >= 14.0:
                prof.extend([
                    (ra_i, ra_o, la * 0.35),
                    (ra_i, ra_o + 0.9, la * 0.42),
                    (ra_i, ra_o, la * 0.50),
                ])
            prof.append((ra_i, ra_o, z1))
            prof.append((rb_i, rb_o, z2))
            if grip_rings and lb >= 14.0:
                prof.extend([
                    (rb_i, rb_o, z2 + lb * 0.45),
                    (rb_i, rb_o + 0.9, z2 + lb * 0.53),
                    (rb_i, rb_o, z2 + lb * 0.62),
                ])
            prof.append((rb_i, rb_o, z3))
            mb.add_revolved_hollow_profile(prof, segs=56)

        m = mb.metrics()
        return [(f"{mode.capitalize()}_{int(da)}to{int(db)}mm", mb, (0.0, 0.0, 0.0))], m

    # -------------------------------------------------------------------------
    # 3. Washers, Spacers & Flanged Bushings (Batch 1..16x)
    # -------------------------------------------------------------------------
    @staticmethod
    def build_washer_spacer(
        inner_dia_mm: float = 5.3,
        outer_dia_mm: float = 12.0,
        height_mm: float = 6.0,
        chamfer_mm: float = 0.5,
        flanged: bool = False,
        flange_dia_mm: float = 16.0,
        flange_h_mm: float = 2.0,
        count: int = 4,
    ) -> Tuple[List[Tuple[str, MeshBuilder, Tuple[float, float, float]]], Dict[str, Any]]:
        id_m = max(1.5, min(100.0, float(inner_dia_mm)))
        od_m = max(id_m + 2.4, min(160.0, float(outer_dia_mm)))
        h = max(0.8, min(120.0, float(height_mm)))
        ch = max(0.0, min(float(chamfer_mm), (od_m - id_m) * 0.2, h * 0.25))
        cnt = max(1, min(16, int(count)))

        ri, ro = id_m * 0.5, od_m * 0.5
        rf = max(ro + 1.5, float(flange_dia_mm) * 0.5) if flanged else ro
        fh = max(1.0, min(h * 0.6, float(flange_h_mm))) if flanged else 0.0

        def _make_one() -> MeshBuilder:
            m1 = MeshBuilder()
            if flanged:
                prof = [
                    (ri, rf - ch, 0.0),
                    (ri, rf, ch) if ch > 0.05 else (ri, rf, 0.05),
                    (ri, rf, fh),
                    (ri, ro, fh + 0.05),
                    (ri, ro, max(fh + 0.2, h - ch)),
                    (ri, ro - ch, h),
                ]
            else:
                if ch > 0.05 and h > 2.0 * ch + 0.2:
                    prof = [
                        (ri, ro - ch, 0.0),
                        (ri, ro, ch),
                        (ri, ro, h - ch),
                        (ri, ro - ch, h),
                    ]
                else:
                    prof = [(ri, ro, 0.0), (ri, ro, h)]
            m1.add_revolved_hollow_profile(prof, segs=40)
            return m1

        cols = min(4, cnt)
        step = max(od_m, rf * 2.0) + 4.5
        parts: List[Tuple[str, MeshBuilder, Tuple[float, float, float]]] = []
        tot_tris = 0
        tot_vol = 0.0
        for i in range(cnt):
            r, c = divmod(i, cols)
            m_one = _make_one()
            mt = m_one.metrics()
            tot_tris += mt["triangles"]
            tot_vol += mt["volume_cm3"]
            parts.append((f"Spacer_{i+1}", m_one, (c * step, r * step, 0.0)))

        rows = math.ceil(cnt / cols)
        meta = {
            "count": cnt,
            "triangles": tot_tris,
            "volume_cm3": round(tot_vol, 2),
            "size_x": round(cols * step - 4.5, 1),
            "size_y": round(rows * step - 4.5, 1),
            "size_z": round(h, 2),
        }
        return parts, meta

    # -------------------------------------------------------------------------
    # 4. Cable Strain Relief & P-Clip / Saddle Clamp
    # -------------------------------------------------------------------------
    @staticmethod
    def build_cable_relief(
        mode: str = "strain_relief",  # strain_relief | p_clip
        cable_dia_mm: float = 6.5,
        length_mm: float = 34.0,
        wall_mm: float = 2.4,
        screw_dia_mm: float = 4.2,
    ) -> Tuple[List[Tuple[str, MeshBuilder, Tuple[float, float, float]]], Dict[str, Any]]:
        mb = MeshBuilder()
        cd = max(2.5, min(35.0, float(cable_dia_mm)))
        ln = max(14.0, min(90.0, float(length_mm)))
        t = max(1.4, min(5.0, float(wall_mm)))
        sd = max(2.2, min(10.0, float(screw_dia_mm)))

        if mode == "p_clip":
            # Precision P-Clip / Cable Clamp with side mounting tab & screw hole (prints flat on side, zero supports!)
            ri = cd * 0.5 + 0.2
            ro = ri + t
            w_clip = max(10.0, min(30.0, ln * 0.45))
            # C-ring arc (310 degrees) + mounting tab
            tab_len = max(11.0, sd * 2.6)
            ring_outer = circle_ring(0.0, 0.0, ro, 36)
            ring_inner = circle_ring(0.0, 0.0, ri, 32)
            mb.add_polygon_prism(ring_outer, 0.0, w_clip, holes=[ring_inner])
            # Mounting foot tangentially attached at bottom (+X)
            foot_outer = rounded_rect_ring(0.0, -ro, ro + tab_len, -ro + t * 1.4, 1.5, 3)
            # Screw hole along Y axis? Print flat with screw hole along Z on a perpendicular ear!
            ear_outer = rounded_rect_ring(ro - 1.5, -t * 1.2, ro + tab_len, t * 1.2, 2.0, 3)
            mb.add_polygon_prism(ear_outer, 0.0, w_clip)
            # Perpendicular mounting flange with Z-axis screw hole
            flange = rounded_rect_ring(ro - 1.0, -sd * 1.4, ro + tab_len + 2.0, sd * 1.4, 2.5, 3)
            mb.add_polygon_prism(flange, 0.0, max(3.0, t * 1.4), holes=[circle_ring(ro + tab_len * 0.55, 0.0, sd * 0.5, 20)])
        else:
            # Flexible Tapered Cable Strain Relief Boot with mounting collar + segmented flex rings
            ri = cd * 0.5 + 0.25
            ro_base = ri + t + 1.8
            ro_tip = ri + max(1.4, t * 0.75)
            collar_h = 4.0
            # Mounting collar at bottom
            prof = [
                (ri, ro_base + 3.2, 0.0),
                (ri, ro_base + 3.2, collar_h),
                (ri, ro_base, collar_h + 0.3),
                (ri, ro_tip, ln),
            ]
            mb.add_revolved_hollow_profile(prof, segs=40)
            # External flex-rib rings along the boot for tactile grip & bend relief
            n_ribs = max(3, min(8, int((ln - collar_h) // 5.0)))
            for k in range(n_ribs):
                zk = collar_h + 2.5 + k * ((ln - collar_h - 4.0) / max(1, n_ribs - 1))
                u = (zk - collar_h) / max(1.0, ln - collar_h)
                rk = ro_base * (1.0 - u) + ro_tip * u
                mb.add_revolved_hollow_profile([(rk - 0.3, rk + 1.1, zk - 0.9), (rk - 0.3, rk + 1.1, zk + 0.9)], segs=36)

        m = mb.metrics()
        return [(f"Cable_{mode}_{int(cd)}mm", mb, (0.0, 0.0, 0.0))], m

    # -------------------------------------------------------------------------
    # 5. Reinforced L-Bracket & Corner Gussets
    # -------------------------------------------------------------------------
    @staticmethod
    def build_l_bracket(
        leg_a_mm: float = 45.0,
        leg_b_mm: float = 45.0,
        width_mm: float = 24.0,
        thick_mm: float = 4.5,
        screw_dia_mm: float = 4.4,
        gussets: bool = True,
    ) -> Tuple[List[Tuple[str, MeshBuilder, Tuple[float, float, float]]], Dict[str, Any]]:
        """Watertight reinforced L-bracket printed on its side (strongest layer orientation, zero supports!)."""
        mb = MeshBuilder()
        la = max(18.0, min(180.0, float(leg_a_mm)))
        lb = max(18.0, min(180.0, float(leg_b_mm)))
        w = max(10.0, min(100.0, float(width_mm)))
        t = max(2.4, min(12.0, float(thick_mm)))
        sd = max(2.4, min(12.0, float(screw_dia_mm)))

        # Build horizontal leg (X: 0..la, Y: 0..w, Z: 0..t) with 1 or 2 Z-holes
        h_a_x = t + (la - t) * 0.55
        holes_a = [circle_ring(h_a_x, w * 0.5, sd * 0.5, 20)] if (la - t) < 42.0 else [
            circle_ring(t + (la - t) * 0.35, w * 0.5, sd * 0.5, 20),
            circle_ring(t + (la - t) * 0.75, w * 0.5, sd * 0.5, 20),
        ]
        # Build leg A cleanly without multi-hole Earcut crossing by splitting into segments if 2 holes
        if len(holes_a) == 1:
            mb.add_polygon_prism([(0.0, 0.0), (la, 0.0), (la, w), (0.0, w)], 0.0, t, holes=holes_a)
        else:
            mid_x = t + (la - t) * 0.55
            mb.add_polygon_prism([(0.0, 0.0), (mid_x, 0.0), (mid_x, w), (0.0, w)], 0.0, t, holes=[holes_a[0]])
            mb.add_polygon_prism([(mid_x, 0.0), (la, 0.0), (la, w), (mid_x, w)], 0.0, t, holes=[holes_a[1]])

        # Vertical leg B (X: 0..t, Y: 0..w, Z: t..lb) with 1 hole along X axis (extruded YZ along X!)
        hz_b = t + (lb - t) * 0.55
        leg_b_yz = [(0.0, t), (w, t), (w, lb), (0.0, lb)]
        # Build with clean square hole or circular hole via add_extruded_yz_along_x
        hole_b = circle_ring(w * 0.5, hz_b, sd * 0.5, 20)
        # Extrude vertical leg B with hole along X using triangulate_2d
        occw = _ensure_ccw(leg_b_yz)
        hcw = _ensure_cw(hole_b)
        caps = triangulate_2d(occw, [hcw])
        tris = []
        for a, b, c in caps:
            tris.append(((0.0, a[0], a[1]), (0.0, c[0], c[1]), (0.0, b[0], b[1])))
            tris.append(((t, a[0], a[1]), (t, b[0], b[1]), (t, c[0], c[1])))
        for ring in [occw, hcw]:
            nr = len(ring)
            for i in range(nr):
                p0, p1 = ring[i], ring[(i + 1) % nr]
                tris.append(((0.0, p0[0], p0[1]), (0.0, p1[0], p1[1]), (t, p1[0], p1[1])))
                tris.append(((0.0, p0[0], p0[1]), (t, p1[0], p1[1]), (t, p0[0], p0[1])))
        mb.add_triangles(tris)

        # Dual outer edge triangular reinforcement gussets (keeps center clear for screws!)
        if gussets:
            gt = max(2.2, min(4.0, w * 0.16))
            gx = min(la - 2.0, max(t + 8.0, la * 0.72))
            gz = min(lb - 2.0, max(t + 8.0, lb * 0.72))
            g_prof = [(t, t), (gx, t), (t, gz)]
            mb.add_extruded_xz_along_y(g_prof, 0.0, gt)
            mb.add_extruded_xz_along_y(g_prof, w - gt, w)

        m = mb.metrics()
        return [(f"L_Bracket_{int(la)}x{int(lb)}x{int(w)}mm", mb, (0.0, 0.0, 0.0))], m

    # -------------------------------------------------------------------------
    # 6. Print-in-Place Articulated Hinge
    # -------------------------------------------------------------------------
    @staticmethod
    def build_pip_hinge(
        length_mm: float = 54.0,
        leaf_w_mm: float = 20.0,
        thick_mm: float = 4.2,
        knuckles: int = 5,
        clearance_mm: float = 0.35,
        screw_dia_mm: float = 4.0,
    ) -> Tuple[List[Tuple[str, MeshBuilder, Tuple[float, float, float]]], Dict[str, Any]]:
        """
        True Print-in-Place articulated leaf hinge (prints flat, zero supports, flexes right off the bed!).
        Interleaved knuckles around a continuous central pin with calibrated radial & axial clearance.
        """
        mb = MeshBuilder()
        ln = max(24.0, min(160.0, float(length_mm)))
        lw = max(12.0, min(60.0, float(leaf_w_mm)))
        t = max(3.0, min(10.0, float(thick_mm)))
        nk = max(3, min(9, int(knuckles)))
        if nk % 2 == 0:
            nk += 1
        clr = max(0.20, min(0.65, float(clearance_mm)))
        sd = max(2.2, min(8.0, float(screw_dia_mm)))

        r_kn = t * 0.68
        r_pin = max(1.3, r_kn * 0.48)
        cz = r_kn
        gap_x = r_kn + clr * 0.8

        # Left leaf (-X) & Right leaf (+X) with 2 mounting holes each (split cleanly into 2 halves so 1 hole per prism!)
        hy1, hy2 = ln * 0.25, ln * 0.75
        mid_y = ln * 0.5
        for side in (-1, 1):
            x0 = (-gap_x - lw) if side < 0 else gap_x
            x1 = -gap_x if side < 0 else (gap_x + lw)
            hx = (x0 + x1) * 0.5
            mb.add_polygon_prism([(x0, 0.0), (x1, 0.0), (x1, mid_y), (x0, mid_y)], 0.0, t, holes=[circle_ring(hx, hy1, sd * 0.5, 18)])
            mb.add_polygon_prism([(x0, mid_y), (x1, mid_y), (x1, ln), (x0, ln)], 0.0, t, holes=[circle_ring(hx, hy2, sd * 0.5, 18)])

        # Continuous central pin attached to even knuckles (0, 2, 4...)
        mb.add_cylinder_y(0.0, cz, r_pin, 0.0, ln, segs=24)

        # Interleaved knuckles + bridge webs to alternating leaves
        seg_y = ln / nk
        for k in range(nk):
            y0 = k * seg_y + (clr if k > 0 else 0.0)
            y1 = (k + 1) * seg_y - (clr if k < nk - 1 else 0.0)
            if y1 <= y0 + 0.8:
                continue
            is_left = (k % 2 == 0)
            if is_left:
                # Solid knuckle fused to central pin + bridge to Left Leaf
                mb.add_cylinder_y(0.0, cz, r_kn, y0, y1, segs=24)
                mb.add_box(-gap_x - 0.5, y0, 0.0, 0.0, y1, t)
            else:
                # Hollow barrel knuckle rotating freely around central pin (with radial clearance `clr`!) + bridge to Right Leaf
                outer_k = circle_ring(0.0, cz, r_kn, 24)
                inner_k = circle_ring(0.0, cz, r_pin + clr, 20)
                # Extrude hollow barrel along Y cleanly
                occw = _ensure_ccw(outer_k)
                hcw = _ensure_cw(inner_k)
                caps = triangulate_2d(occw, [hcw])
                tris = []
                for a, b, c in caps:
                    tris.append(((a[0], y0, a[1]), (b[0], y0, b[1]), (c[0], y0, c[1])))
                    tris.append(((a[0], y1, a[1]), (c[0], y1, c[1]), (b[0], y1, b[1])))
                for ring in [occw, hcw]:
                    nr = len(ring)
                    for i in range(nr):
                        p0, p1 = ring[i], ring[(i + 1) % nr]
                        tris.append(((p0[0], y0, p0[1]), (p1[0], y1, p1[1]), (p1[0], y0, p1[1])))
                        tris.append(((p0[0], y0, p0[1]), (p0[0], y1, p0[1]), (p1[0], y1, p1[1])))
                mb.add_triangles(tris)
                mb.add_box(r_pin + clr + 0.3, y0, 0.0, gap_x + 0.5, y1, t)

        m = mb.metrics()
        return [(f"PIP_Hinge_{int(ln)}mm_{nk}k", mb, (0.0, 0.0, 0.0))], m


# =============================================================================
# 3. OrcaSlicer Host Integration, Config Store & Cross-Platform Export
# =============================================================================
def detect_host_info() -> Dict[str, Any]:
    info = {"app_lang": "", "printer_name": "Orca Printer"}
    if not orca or not hasattr(orca, "host"):
        return info
    try:
        if hasattr(orca.host, "app_language"):
            info["app_lang"] = str(orca.host.app_language() or "").strip()
    except Exception:
        pass
    return info


def _import_bytes_to_plate(raw_bytes: bytes, filename: str) -> Tuple[bool, str]:
    safe_fn = re.sub(r"[^A-Za-z0-9._-]", "_", str(filename or "mechanical_part.3mf"))
    out_dir = os.path.join(tempfile.gettempdir(), "orca_mechanical_parts_studio")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{int(time.time() * 1000)}_{safe_fn}")
    with open(out_path, "wb") as f:
        f.write(raw_bytes)
    if orca and hasattr(orca, "host"):
        targets = []
        try:
            plater = orca.host.plater() if callable(getattr(orca.host, "plater", None)) else getattr(orca.host, "plater", None)
            if plater is not None:
                targets.append(plater)
        except Exception:
            pass
        targets.append(orca.host)
        for tgt in targets:
            for meth in ("load_files", "add_models", "import_files", "import_model"):
                fn = getattr(tgt, meth, None)
                if callable(fn):
                    try:
                        fn([out_path])
                        return True, f"Loaded via {meth}()"
                    except Exception:
                        pass
    return False, out_path


class MechConfigStore:
    _cache: Dict[str, Any] = {
        "ui_language": "auto",
        "theme": "auto",
        "auto_open_dock": True,
    }

    @classmethod
    def load(cls, cap: Any = None) -> Dict[str, Any]:
        if cap is not None:
            for meth in ("get_config", "load_config"):
                fn = getattr(cap, meth, None)
                if callable(fn):
                    try:
                        d = fn()
                        if isinstance(d, dict):
                            cls._cache.update({k: v for k, v in d.items() if k in cls._cache})
                    except Exception:
                        pass
                    break
        return dict(cls._cache)

    @classmethod
    def save(cls, updates: Dict[str, Any], cap: Any = None) -> Dict[str, Any]:
        for k, v in (updates or {}).items():
            if k in cls._cache:
                cls._cache[k] = v
        if cap is not None:
            for meth in ("save_config", "set_config"):
                fn = getattr(cap, meth, None)
                if callable(fn):
                    try:
                        fn(dict(cls._cache))
                    except Exception:
                        pass
                    break
        return dict(cls._cache)


# =============================================================================
# 4. Configuration UI & 7-Language Dark/Light Blueprint Studio UI
# =============================================================================
CONFIG_UI_HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Orca Mechanical Parts Studio — Settings</title>
<style>
:root{--bg:#fff;--fg:#0f172a;--muted:#475569;--card:#f8fafc;--border:#cbd5e1;--accent:#0284c7}
body.dark{--bg:#161920;--fg:#f1f5f9;--muted:#94a3b8;--card:#1f242e;--border:#334155;--accent:#38bdf8}
*{box-sizing:border-box}
body{margin:0;padding:16px;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;background:var(--bg);color:var(--fg);font-size:13px}
.card{background:var(--card);border:1px solid var(--border);border-radius:10px;padding:12px}
label{display:block;font-weight:600;margin-bottom:4px;font-size:12px}
select{width:100%;padding:7px 9px;border-radius:7px;border:1px solid var(--border);background:var(--bg);color:var(--fg);margin-bottom:10px}
button{background:var(--accent);color:#fff;border:0;border-radius:8px;padding:8px 14px;font-weight:600;cursor:pointer}
</style>
</head>
<body>
<h2 style="margin:0 0 12px;font-size:16px">⚙️ Orca Mechanical Parts Studio v__PLUGIN_VERSION__</h2>
<div class="card">
  <label>UI Language</label>
  <select id="ui_language">
    <option value="auto">Auto (OrcaSlicer)</option><option value="en">English</option><option value="pt">Português (BR)</option>
    <option value="es">Español</option><option value="de">Deutsch</option><option value="fr">Français</option>
    <option value="zh">简体中文</option><option value="ja">日本語</option>
  </select>
  <label>Theme</label>
  <select id="theme"><option value="auto">Auto</option><option value="light">Light</option><option value="dark">Dark</option></select>
  <button id="saveBtn">Save Settings</button>
  <div id="status" style="font-size:11px;color:var(--muted);margin-top:8px"></div>
</div>
<script>
const INIT = __INITIAL_CFG_JSON__;
if (INIT.theme === "dark" || (INIT.theme === "auto" && window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches)) document.body.classList.add("dark");
document.getElementById("ui_language").value = INIT.ui_language || "auto";
document.getElementById("theme").value = INIT.theme || "auto";
document.getElementById("saveBtn").onclick = () => {
  const payload = { action: "save_config", ui_language: document.getElementById("ui_language").value, theme: document.getElementById("theme").value };
  if (window.orca && window.orca.postMessage) window.orca.postMessage(JSON.stringify(payload));
  document.getElementById("status").textContent = "Saved!";
};
</script>
</body>
</html>"""


MAIN_UI_HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Orca Mechanical Parts Studio</title>
<style>
:root{--bg:#f8fafc;--surface:#ffffff;--surface2:#f1f5f9;--fg:#0f172a;--muted:#475569;--border:#cbd5e1;--accent:#0284c7;--accent-h:#0369a1;--ok:#059669;--warn:#d97706;--bp-bg:#0f172a}
body.dark{--bg:#12151c;--surface:#1b202b;--surface2:#242b38;--fg:#f1f5f9;--muted:#94a3b8;--border:#334155;--accent:#0ea5e9;--accent-h:#38bdf8;--ok:#10b981;--warn:#f59e0b;--bp-bg:#0b1120}
*{box-sizing:border-box}
body{margin:0;padding:10px;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;background:var(--bg);color:var(--fg);font-size:12.5px}
.topbar{display:flex;align-items:center;justify-content:space-between;gap:6px;margin-bottom:8px}
.brand{font-weight:700;font-size:13.5px;display:flex;align-items:center;gap:6px}
.badge{font-size:10px;padding:2px 6px;border-radius:999px;background:var(--surface2);border:1px solid var(--border);color:var(--muted)}
.top-ctrl{display:flex;gap:5px}
.top-ctrl select,.top-ctrl button{padding:4px 7px;border-radius:6px;border:1px solid var(--border);background:var(--surface);color:var(--fg);font-size:11px;cursor:pointer}
.tabs{display:grid;grid-template-columns:repeat(3,1fr);gap:4px;margin-bottom:8px}
.tab-btn{padding:6px 4px;border-radius:8px;border:1px solid var(--border);background:var(--surface);color:var(--muted);font-weight:600;font-size:11px;cursor:pointer;text-align:center}
.tab-btn.active{background:var(--accent);color:#fff;border-color:var(--accent)}
.bp-wrap{background:var(--bp-bg);border:1px solid var(--border);border-radius:10px;padding:6px;margin-bottom:8px}
#bpCanvas{width:100%;height:175px;display:block;border-radius:6px}
.bp-meta{display:flex;justify-content:space-between;font-size:11px;color:#94a3b8;margin-top:4px;padding:0 2px}
.card{background:var(--surface);border:1px solid var(--border);border-radius:10px;padding:10px;margin-bottom:8px}
.sec{display:none}.sec.active{display:block}
.g2{display:grid;grid-template-columns:1fr 1fr;gap:8px}
.g3{display:grid;grid-template-columns:1fr 1fr 1fr;gap:6px}
label.lbl{display:block;font-size:11px;font-weight:600;color:var(--muted);margin-bottom:3px}
input[type="number"],select{width:100%;padding:6px 8px;border-radius:7px;border:1px solid var(--border);background:var(--surface2);color:var(--fg);font-size:12px}
.chk{display:flex;align-items:center;gap:6px;font-size:12px;margin:6px 0 2px;cursor:pointer}
.chk input{width:auto;margin:0}
.hidden{display:none !important}
.actions{display:grid;grid-template-columns:2fr 1fr;gap:6px;margin-top:8px}
.btn-p{background:var(--accent);color:#fff;border:0;border-radius:8px;padding:9px;font-weight:700;font-size:12.5px;cursor:pointer}
.btn-p:hover{background:var(--accent-h)}
.btn-s{background:var(--surface2);color:var(--fg);border:1px solid var(--border);border-radius:8px;padding:9px;font-weight:600;font-size:12px;cursor:pointer}
.status{margin-top:8px;padding:7px 10px;border-radius:8px;font-size:11.5px;background:var(--surface2);border:1px solid var(--border);min-height:32px}
.status.ok{border-color:var(--ok);color:var(--ok)}.status.warn{border-color:var(--warn);color:var(--warn)}
</style>
</head>
<body>
<div class="topbar">
  <div class="brand">⚙️ Mechanical Parts <span class="badge">v__PLUGIN_VERSION__</span></div>
  <div class="top-ctrl">
    <select id="langSel"><option value="en">EN</option><option value="pt">PT</option><option value="es">ES</option><option value="de">DE</option><option value="fr">FR</option><option value="zh">中文</option><option value="ja">日本語</option></select>
    <button id="themeBtn" title="Dark/Light">🌓</button>
  </div>
</div>

<div class="tabs">
  <button class="tab-btn active" data-tab="spring" data-i18n="t_spring">🌀 Springs</button>
  <button class="tab-btn" data-tab="hose" data-i18n="t_hose">🔌 Hose/Funnel</button>
  <button class="tab-btn" data-tab="washer" data-i18n="t_washer">🔩 Spacers</button>
  <button class="tab-btn" data-tab="cable" data-i18n="t_cable">🪢 Cable Clip</button>
  <button class="tab-btn" data-tab="bracket" data-i18n="t_bracket">📐 L-Bracket</button>
  <button class="tab-btn" data-tab="hinge" data-i18n="t_hinge">🚪 PIP Hinge</button>
</div>

<div class="bp-wrap">
  <canvas id="bpCanvas" width="380" height="175"></canvas>
  <div class="bp-meta"><span id="bpTitle">Blueprint</span><span id="bpDim">—</span></div>
</div>

<!-- 1. SPRINGS -->
<div id="sec-spring" class="sec active"><div class="card">
  <label class="lbl" data-i18n="l_sp_mode">Spring Type</label>
  <select id="sp_mode" style="margin-bottom:6px"><option value="wave">Flat Wave / Leaf Spring (Zero Supports)</option><option value="helical">Cylindrical Helical Coil Spring</option></select>
  <div class="g3">
    <div><label class="lbl" data-i18n="l_w">Width / OD (mm)</label><input type="number" id="sp_w" value="28" min="12" max="120"></div>
    <div><label class="lbl" data-i18n="l_h">Height (mm)</label><input type="number" id="sp_h" value="44" min="15" max="180"></div>
    <div><label class="lbl" data-i18n="l_d">Depth (mm)</label><input type="number" id="sp_d" value="12" min="5" max="60"></div>
  </div>
  <div class="g2" style="margin-top:6px">
    <div><label class="lbl" data-i18n="l_wall">Blade / Wire (mm)</label><input type="number" id="sp_wall" value="1.8" min="0.8" max="4.5" step="0.2"></div>
    <div><label class="lbl" data-i18n="l_waves">Waves / Turns</label><input type="number" id="sp_waves" value="5" min="2" max="14"></div>
  </div>
</div></div>

<!-- 2. HOSE ADAPTER & FUNNEL -->
<div id="sec-hose" class="sec"><div class="card">
  <label class="lbl" data-i18n="l_hs_mode">Type</label>
  <select id="hs_mode" style="margin-bottom:6px"><option value="adapter">Vacuum / Hose Reducer Adapter</option><option value="funnel">Parametric Funnel (Zero Supports)</option></select>
  <div class="g3">
    <div><label class="lbl" data-i18n="l_da">Ø Side A / Mouth</label><input type="number" id="hs_da" value="35" min="10" max="180"></div>
    <div><label class="lbl" data-i18n="l_db">Ø Side B / Spout</label><input type="number" id="hs_db" value="27" min="6" max="160"></div>
    <div><label class="lbl" data-i18n="l_wall2">Wall (mm)</label><input type="number" id="hs_wall" value="2.4" min="1.2" max="6.0" step="0.2"></div>
  </div>
  <div class="g3" style="margin-top:6px">
    <div id="hs_la_wrap"><label class="lbl" data-i18n="l_col_a">Collar A (mm)</label><input type="number" id="hs_la" value="26" min="8" max="100"></div>
    <div><label class="lbl" data-i18n="l_taper">Taper / Cone</label><input type="number" id="hs_lm" value="24" min="8" max="120"></div>
    <div><label class="lbl" data-i18n="l_col_b">Collar B / Spout</label><input type="number" id="hs_lb" value="26" min="8" max="100"></div>
  </div>
  <label class="chk" id="hs_grip_wrap"><input type="checkbox" id="hs_grip" checked> <span data-i18n="c_grip">Add Raised Hose Grip Rings</span></label>
</div></div>

<!-- 3. WASHERS, SPACERS & BUSHINGS -->
<div id="sec-washer" class="sec"><div class="card">
  <div class="g3">
    <div><label class="lbl" data-i18n="l_id">Inner Ø (mm)</label><input type="number" id="ws_id" value="5.3" min="1.5" max="100" step="0.1"></div>
    <div><label class="lbl" data-i18n="l_od">Outer Ø (mm)</label><input type="number" id="ws_od" value="12.0" min="4" max="160" step="0.5"></div>
    <div><label class="lbl" data-i18n="l_h2">Height (mm)</label><input type="number" id="ws_h" value="6.0" min="0.8" max="120" step="0.5"></div>
  </div>
  <div class="g2" style="margin-top:6px">
    <div><label class="lbl" data-i18n="l_ch">Chamfer (mm)</label><input type="number" id="ws_ch" value="0.5" min="0" max="3" step="0.1"></div>
    <div><label class="lbl" data-i18n="l_cnt">Batch Count (1–16)</label><input type="number" id="ws_cnt" value="4" min="1" max="16"></div>
  </div>
  <label class="chk"><input type="checkbox" id="ws_flg"> <span data-i18n="c_flg">Flanged / Stepped Bushing</span></label>
  <div id="ws_flg_row" class="g2 hidden" style="margin-top:4px">
    <div><label class="lbl" data-i18n="l_fd">Flange Ø (mm)</label><input type="number" id="ws_fd" value="16" min="6" max="180" step="0.5"></div>
    <div><label class="lbl" data-i18n="l_fh">Flange H (mm)</label><input type="number" id="ws_fh" value="2.0" min="1" max="20" step="0.2"></div>
  </div>
</div></div>

<!-- 4. CABLE STRAIN RELIEF & P-CLIP -->
<div id="sec-cable" class="sec"><div class="card">
  <label class="lbl" data-i18n="l_cb_mode">Type</label>
  <select id="cb_mode" style="margin-bottom:6px"><option value="strain_relief">Tapered Cable Strain Relief Boot</option><option value="p_clip">P-Clip / Cable Mounting Clamp</option></select>
  <div class="g2">
    <div><label class="lbl" data-i18n="l_cd">Cable Ø (mm)</label><input type="number" id="cb_d" value="6.5" min="2.5" max="35" step="0.5"></div>
    <div><label class="lbl" data-i18n="l_len">Length / Width</label><input type="number" id="cb_l" value="34" min="14" max="90"></div>
  </div>
  <div class="g2" style="margin-top:6px">
    <div><label class="lbl" data-i18n="l_wall2">Wall (mm)</label><input type="number" id="cb_w" value="2.4" min="1.4" max="5.0" step="0.2"></div>
    <div id="cb_sc_wrap" class="hidden"><label class="lbl" data-i18n="l_sc">Screw Ø (mm)</label><input type="number" id="cb_sd" value="4.2" min="2.2" max="10" step="0.2"></div>
  </div>
</div></div>

<!-- 5. REINFORCED L-BRACKET -->
<div id="sec-bracket" class="sec"><div class="card">
  <div class="g3">
    <div><label class="lbl" data-i18n="l_lega">Leg A (mm)</label><input type="number" id="br_a" value="45" min="18" max="180"></div>
    <div><label class="lbl" data-i18n="l_legb">Leg B (mm)</label><input type="number" id="br_b" value="45" min="18" max="180"></div>
    <div><label class="lbl" data-i18n="l_bw">Width (mm)</label><input type="number" id="br_w" value="24" min="10" max="100"></div>
  </div>
  <div class="g2" style="margin-top:6px">
    <div><label class="lbl" data-i18n="l_thk">Thickness (mm)</label><input type="number" id="br_t" value="4.5" min="2.4" max="12" step="0.5"></div>
    <div><label class="lbl" data-i18n="l_sc">Screw Ø (mm)</label><input type="number" id="br_sd" value="4.4" min="2.4" max="12" step="0.2"></div>
  </div>
  <label class="chk"><input type="checkbox" id="br_gus" checked> <span data-i18n="c_gus">Dual Side Reinforcement Gussets</span></label>
</div></div>

<!-- 6. PRINT-IN-PLACE HINGE -->
<div id="sec-hinge" class="sec"><div class="card">
  <div class="g3">
    <div><label class="lbl" data-i18n="l_hl">Length (mm)</label><input type="number" id="hg_l" value="54" min="24" max="160"></div>
    <div><label class="lbl" data-i18n="l_lw">Leaf W (mm)</label><input type="number" id="hg_w" value="20" min="12" max="60"></div>
    <div><label class="lbl" data-i18n="l_thk">Thick (mm)</label><input type="number" id="hg_t" value="4.2" min="3.0" max="10" step="0.2"></div>
  </div>
  <div class="g3" style="margin-top:6px">
    <div><label class="lbl" data-i18n="l_knk">Knuckles</label><select id="hg_k"><option value="3">3</option><option value="5" selected>5</option><option value="7">7</option></select></div>
    <div><label class="lbl" data-i18n="l_clr">Clearance (mm)</label><input type="number" id="hg_c" value="0.35" min="0.2" max="0.65" step="0.05"></div>
    <div><label class="lbl" data-i18n="l_sc">Screw Ø (mm)</label><input type="number" id="hg_sd" value="4.0" min="2.2" max="8.0" step="0.2"></div>
  </div>
</div></div>

<div class="actions">
  <button class="btn-p" id="btn3mf" data-i18n="b_3mf">🚀 Export .3MF</button>
  <button class="btn-s" id="btnStl">STL</button>
</div>
<div id="statusBar" class="status">Ready · 100% offline pure Python + NumPy engine.</div>

<script>
const INIT_STATE = __INIT_STATE_JSON__;
const I18N = {
  en:{t_spring:"🌀 Springs",t_hose:"🔌 Hose/Funnel",t_washer:"🔩 Spacers",t_cable:"🪢 Cable Clip",t_bracket:"📐 L-Bracket",t_hinge:"🚪 PIP Hinge",l_sp_mode:"Spring Type",l_w:"Width / OD (mm)",l_h:"Height (mm)",l_d:"Depth (mm)",l_wall:"Blade / Wire (mm)",l_waves:"Waves / Turns",l_hs_mode:"Type",l_da:"Ø Side A / Mouth",l_db:"Ø Side B / Spout",l_wall2:"Wall (mm)",c_grip:"Add Raised Hose Grip Rings",l_id:"Inner Ø (mm)",l_od:"Outer Ø (mm)",l_h2:"Height (mm)",l_ch:"Chamfer (mm)",l_cnt:"Batch Count (1–16)",c_flg:"Flanged / Stepped Bushing",l_cb_mode:"Type",l_cd:"Cable Ø (mm)",l_len:"Length / Width",c_gus:"Dual Side Reinforcement Gussets",b_3mf:"🚀 Export .3MF",l_col_a:"Collar A (mm)",l_taper:"Taper / Cone",l_col_b:"Collar B / Spout",l_fd:"Flange Ø (mm)",l_fh:"Flange H (mm)",l_sc:"Screw Ø (mm)",l_lega:"Leg A (mm)",l_legb:"Leg B (mm)",l_bw:"Width (mm)",l_thk:"Thickness (mm)",l_hl:"Length (mm)",l_lw:"Leaf W (mm)",l_knk:"Knuckles",l_clr:"Clearance (mm)"},
  pt:{t_spring:"🌀 Molas",t_hose:"🔌 Mangueira/Funil",t_washer:"🔩 Arruelas/Buchas",t_cable:"🪢 Cabos/P-Clip",t_bracket:"📐 Cantoneira L",t_hinge:"🚪 Dobradiça PIP",l_sp_mode:"Tipo de Mola",l_w:"Largura / Ø Ext",l_h:"Altura (mm)",l_d:"Profund. (mm)",l_wall:"Lâmina / Fio (mm)",l_waves:"Ondas / Espiras",l_hs_mode:"Tipo",l_da:"Ø Lado A / Boca",l_db:"Ø Lado B / Bico",l_wall2:"Parede (mm)",c_grip:"Anéis de Trava p/ Mangueira",l_id:"Ø Interno (mm)",l_od:"Ø Externo (mm)",l_h2:"Altura (mm)",l_ch:"Chanfro (mm)",l_cnt:"Qtd. Lote (1–16)",c_flg:"Bucha com Flange (Escalonada)",l_cb_mode:"Tipo",l_cd:"Ø Cabo (mm)",l_len:"Compr. / Larg.",c_gus:"Nervuras Laterais de Reforço",b_3mf:"🚀 Exportar .3MF",l_col_a:"Encaixe A (mm)",l_taper:"Transição / Cone",l_col_b:"Encaixe B / Bico",l_fd:"Ø Flange (mm)",l_fh:"Alt. Flange (mm)",l_sc:"Ø Parafuso (mm)",l_lega:"Aba A (mm)",l_legb:"Aba B (mm)",l_bw:"Largura (mm)",l_thk:"Espessura (mm)",l_hl:"Comprimento (mm)",l_lw:"Larg. Aba (mm)",l_knk:"Nós (Artic.)",l_clr:"Folga (mm)"},
  es:{t_spring:"🌀 Resortes",t_hose:"🔌 Tubo/Embudo",t_washer:"🔩 Arandelas",t_cable:"🪢 Cables/Clip",t_bracket:"📐 Escuadra L",t_hinge:"🚪 Bisagra PIP",l_sp_mode:"Tipo Resorte",l_w:"Ancho / Ø Ext",l_h:"Alto (mm)",l_d:"Fondo (mm)",l_wall:"Grosor (mm)",l_waves:"Ondas / Vueltas",l_hs_mode:"Tipo",l_da:"Ø Lado A / Boca",l_db:"Ø Lado B / Pico",l_wall2:"Pared (mm)",c_grip:"Anillos de Agarre",l_id:"Ø Interno (mm)",l_od:"Ø Externo (mm)",l_h2:"Alto (mm)",l_ch:"Bisel (mm)",l_cnt:"Lote (1–16)",c_flg:"Buje con Brida",l_cb_mode:"Tipo",l_cd:"Ø Cable (mm)",l_len:"Largo / Ancho",c_gus:"Refuerzos Laterales",b_3mf:"🚀 Exportar .3MF",l_col_a:"Cuello A (mm)",l_taper:"Cono / Trans.",l_col_b:"Cuello B / Pico",l_fd:"Ø Brida (mm)",l_fh:"Alto Brida (mm)",l_sc:"Ø Tornillo (mm)",l_lega:"Lado A (mm)",l_legb:"Lado B (mm)",l_bw:"Ancho (mm)",l_thk:"Grosor (mm)",l_hl:"Largo (mm)",l_lw:"Ancho Ala (mm)",l_knk:"Nudillos",l_clr:"Holgura (mm)"},
  de:{t_spring:"🌀 Federn",t_hose:"🔌 Adapter/Trichter",t_washer:"🔩 Scheiben",t_cable:"🪢 Kabelschutz",t_bracket:"📐 L-Winkel",t_hinge:"🚪 Scharnier",l_sp_mode:"Federtyp",l_w:"Breite / Ø",l_h:"Höhe (mm)",l_d:"Tiefe (mm)",l_wall:"Stärke (mm)",l_waves:"Wellen / Wind.",l_hs_mode:"Typ",l_da:"Ø Seite A",l_db:"Ø Seite B",l_wall2:"Wand (mm)",c_grip:"Griffringe hinzufügen",l_id:"Innen-Ø (mm)",l_od:"Außen-Ø (mm)",l_h2:"Höhe (mm)",l_ch:"Fase (mm)",l_cnt:"Anzahl (1–16)",c_flg:"Flanschbuchse",l_cb_mode:"Typ",l_cd:"Kabel-Ø (mm)",l_len:"Länge / Breite",c_gus:"Seitliche Verstärkungen",b_3mf:"🚀 .3MF Export",l_col_a:"Muffe A (mm)",l_taper:"Konus (mm)",l_col_b:"Muffe B (mm)",l_fd:"Flansch-Ø (mm)",l_fh:"Flansch-H (mm)",l_sc:"Schraube-Ø",l_lega:"Schenkel A",l_legb:"Schenkel B",l_bw:"Breite (mm)",l_thk:"Dicke (mm)",l_hl:"Länge (mm)",l_lw:"Flügel B",l_knk:"Gelenke",l_clr:"Spiel (mm)"},
  fr:{t_spring:"🌀 Ressorts",t_hose:"🔌 Tuyau/Entonnoir",t_washer:"🔩 Rondelles",t_cable:"🪢 Passe-Câble",t_bracket:"📐 Équerre L",t_hinge:"🚪 Charnière",l_sp_mode:"Type Ressort",l_w:"Largeur / Ø",l_h:"Hauteur (mm)",l_d:"Prof. (mm)",l_wall:"Épaisseur (mm)",l_waves:"Ondes / Spires",l_hs_mode:"Type",l_da:"Ø Côté A",l_db:"Ø Côté B",l_wall2:"Paroi (mm)",c_grip:"Anneaux de Maintien",l_id:"Ø Int. (mm)",l_od:"Ø Ext. (mm)",l_h2:"Hauteur (mm)",l_ch:"Chanfrein",l_cnt:"Lot (1–16)",c_flg:"Douille à Collerette",l_cb_mode:"Type",l_cd:"Ø Câble (mm)",l_len:"Long. / Larg.",c_gus:"Goussets de Renfort",b_3mf:"🚀 Exporter .3MF",l_col_a:"Collier A (mm)",l_taper:"Cône / Trans.",l_col_b:"Collier B (mm)",l_fd:"Ø Collerette",l_fh:"H. Collerette",l_sc:"Ø Vis (mm)",l_lega:"Branche A",l_legb:"Branche B",l_bw:"Largeur (mm)",l_thk:"Épaisseur (mm)",l_hl:"Longueur (mm)",l_lw:"Larg. Aile",l_knk:"Nœuds",l_clr:"Jeu (mm)"},
  zh:{t_spring:"🌀 打印弹簧",t_hose:"🔌 变径管/漏斗",t_washer:"🔩 垫片/轴套",t_cable:"🪢 护线套/线夹",t_bracket:"📐 L型角码",t_hinge:"🚪 一体铰链",l_sp_mode:"弹簧类型",l_w:"宽 / 外径 (mm)",l_h:"高度 (mm)",l_d:"深度 (mm)",l_wall:"厚度 (mm)",l_waves:"波数 / 圈数",l_hs_mode:"类型",l_da:"A端 / 漏斗口径",l_db:"B端 / 出料口径",l_wall2:"壁厚 (mm)",c_grip:"添加防滑卡环",l_id:"内径 (mm)",l_od:"外径 (mm)",l_h2:"高度 (mm)",l_ch:"倒角 (mm)",l_cnt:"批量数量 (1–16)",c_flg:"带法兰阶梯轴套",l_cb_mode:"类型",l_cd:"线缆直径 (mm)",l_len:"长度 / 宽度",c_gus:"两侧加强筋",b_3mf:"🚀 导出 .3MF",l_col_a:"A端接口 (mm)",l_taper:"过渡锥长",l_col_b:"B端/出料口",l_fd:"法兰外径 (mm)",l_fh:"法兰高度 (mm)",l_sc:"螺丝孔径 (mm)",l_lega:"A边长 (mm)",l_legb:"B边长 (mm)",l_bw:"宽度 (mm)",l_thk:"厚度 (mm)",l_hl:"总长 (mm)",l_lw:"页片宽 (mm)",l_knk:"节数",l_clr:"间隙 (mm)"},
  ja:{t_spring:"🌀 スプリング",t_hose:"🔌 アダプタ/漏斗",t_washer:"🔩 スペーサー",t_cable:"🪢 ケーブル保護",t_bracket:"📐 L字ブラケット",t_hinge:"🚪 一体ヒンジ",l_sp_mode:"バネ種別",l_w:"幅 / 外径 (mm)",l_h:"高さ (mm)",l_d:"奥行 (mm)",l_wall:"厚み (mm)",l_waves:"波数 / 巻数",l_hs_mode:"種別",l_da:"A側 / 口径",l_db:"B側 / 先端径",l_wall2:"壁厚 (mm)",c_grip:"グリップリング追加",l_id:"内径 (mm)",l_od:"外径 (mm)",l_h2:"高さ (mm)",l_ch:"面取り (mm)",l_cnt:"一括数量 (1–16)",c_flg:"フランジ付ブッシュ",l_cb_mode:"種別",l_cd:"ケーブル径 (mm)",l_len:"長さ / 幅",c_gus:"両側補強リブ",b_3mf:"🚀 .3MF 出力",l_col_a:"A側長 (mm)",l_taper:"テーパー長",l_col_b:"B側長 (mm)",l_fd:"フランジ径",l_fh:"フランジ厚",l_sc:"ネジ径 (mm)",l_lega:"辺A (mm)",l_legb:"辺B (mm)",l_bw:"幅 (mm)",l_thk:"厚み (mm)",l_hl:"全長 (mm)",l_lw:"羽根幅 (mm)",l_knk:"ナックル数",l_clr:"クリアランス"}
};

let activeTab = "spring";

function resolveLang(raw) { const s = String(raw || "en").toLowerCase().slice(0, 2); return I18N[s] ? s : "en"; }
function applyLang(l) {
  const d = I18N[resolveLang(l)] || I18N.en;
  document.querySelectorAll("[data-i18n]").forEach(el => { const k = el.getAttribute("data-i18n"); if (d[k]) el.textContent = d[k]; });
}
function setStatus(msg, cls) { const el = document.getElementById("statusBar"); el.textContent = msg; el.className = "status" + (cls ? " " + cls : ""); }
function postHost(obj) {
  const raw = JSON.stringify(obj);
  if (window.orca && typeof window.orca.postMessage === "function") { window.orca.postMessage(raw); return true; }
  return false;
}
function triggerDownload(filename, b64Data, mime) {
  try {
    const bin = atob(b64Data), arr = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) arr[i] = bin.charCodeAt(i);
    const url = URL.createObjectURL(new Blob([arr], { type: mime || "application/octet-stream" }));
    const a = document.createElement("a"); a.href = url; a.download = filename;
    document.body.appendChild(a); a.click();
    setTimeout(() => { document.body.removeChild(a); URL.revokeObjectURL(url); }, 1000);
  } catch (e) {}
}

function drawBlueprint() {
  const cv = document.getElementById("bpCanvas"), ctx = cv.getContext("2d");
  const W = cv.width, H = cv.height;
  ctx.clearRect(0, 0, W, H);
  // Subtle blueprint grid
  ctx.strokeStyle = "rgba(56,189,248,0.09)"; ctx.lineWidth = 1;
  for (let x = 0; x < W; x += 20) { ctx.beginPath(); ctx.moveTo(x, 0); ctx.lineTo(x, H); ctx.stroke(); }
  for (let y = 0; y < H; y += 20) { ctx.beginPath(); ctx.moveTo(0, y); ctx.lineTo(W, y); ctx.stroke(); }
  ctx.strokeStyle = "#38bdf8"; ctx.fillStyle = "rgba(56,189,248,0.18)"; ctx.lineWidth = 2;

  if (activeTab === "spring") {
    const m = document.getElementById("sp_mode").value, w = Number(document.getElementById("sp_w").value || 28), h = Number(document.getElementById("sp_h").value || 44), n = Number(document.getElementById("sp_waves").value || 5);
    const sc = Math.min((W - 80) / Math.max(10, w), (H - 34) / Math.max(10, h));
    const rw = w * sc, rh = h * sc, rx = (W - rw) / 2, ry = (H - rh) / 2;
    if (m === "helical") {
      // Side-view cylindrical helical coil spring with back/front diagonals + ground seating rings
      ctx.fillRect(rx, ry, rw, 6); ctx.strokeRect(rx, ry, rw, 6);
      ctx.fillRect(rx, ry + rh - 6, rw, 6); ctx.strokeRect(rx, ry + rh - 6, rw, 6);
      const innerH = rh - 12, pitch = innerH / n;
      // Back coil strokes (fainter)
      ctx.strokeStyle = "rgba(56,189,248,0.4)"; ctx.lineWidth = 3;
      for (let i = 0; i < n; i++) {
        const y0 = ry + 6 + i * pitch, y1 = y0 + pitch * 0.5;
        ctx.beginPath(); ctx.moveTo(rx + rw - 2, y0); ctx.lineTo(rx + 2, y1); ctx.stroke();
      }
      // Front coil strokes (bright + yellow highlight)
      ctx.strokeStyle = "#38bdf8"; ctx.lineWidth = 4;
      for (let i = 0; i < n; i++) {
        const y0 = ry + 6 + i * pitch + pitch * 0.5, y1 = ry + 6 + (i + 1) * pitch;
        ctx.beginPath(); ctx.moveTo(rx + 2, y0); ctx.lineTo(rx + rw - 2, y1); ctx.stroke();
      }
      document.getElementById("bpTitle").textContent = "Cylindrical Helical Coil Spring";
      document.getElementById("bpDim").textContent = "Ø" + w + " × H" + h + " mm · " + n + " turns";
    } else {
      ctx.fillRect(rx, ry, rw, 7); ctx.strokeRect(rx, ry, rw, 7);
      ctx.fillRect(rx, ry + rh - 7, rw, 7); ctx.strokeRect(rx, ry + rh - 7, rw, 7);
      ctx.beginPath(); ctx.moveTo(W / 2, ry + 7);
      for (let i = 0; i < n; i++) ctx.lineTo(i % 2 === 0 ? rx + 4 : rx + rw - 4, ry + 7 + ((rh - 14) * (i + 0.5)) / n);
      ctx.lineTo(W / 2, ry + rh - 7); ctx.stroke();
      document.getElementById("bpTitle").textContent = "Flat Wave Spring (Zero Supports)";
      document.getElementById("bpDim").textContent = w + "×" + h + " mm · " + n + " waves";
    }
  } else if (activeTab === "hose") {
    const m = document.getElementById("hs_mode").value, da = Number(document.getElementById("hs_da").value || 35), db = Number(document.getElementById("hs_db").value || 27);
    const la = Number(document.getElementById("hs_la").value || 26), lm = Number(document.getElementById("hs_lm").value || 24), lb = Number(document.getElementById("hs_lb").value || 26);
    const totH = (m === "funnel" ? (lm + lb) : (la + lm + lb));
    const sc = Math.min((W - 80) / Math.max(da, db), (H - 30) / Math.max(20, totH));
    const yB = (H + totH * sc) / 2, yT = yB - totH * sc;
    ctx.beginPath();
    if (m === "funnel") {
      const ra = (da * sc) / 2, rb = (db * sc) / 2, ym = yB - lm * sc;
      ctx.moveTo(W/2 - ra, yB); ctx.lineTo(W/2 + ra, yB); ctx.lineTo(W/2 + rb, ym); ctx.lineTo(W/2 + rb, yT); ctx.lineTo(W/2 - rb, yT); ctx.lineTo(W/2 - rb, ym);
    } else {
      const ra = (da * sc) / 2, rb = (db * sc) / 2, y1 = yB - la * sc, y2 = y1 - lm * sc;
      ctx.moveTo(W/2 - ra, yB); ctx.lineTo(W/2 + ra, yB); ctx.lineTo(W/2 + ra, y1); ctx.lineTo(W/2 + rb, y2); ctx.lineTo(W/2 + rb, yT);
      ctx.lineTo(W/2 - rb, yT); ctx.lineTo(W/2 - rb, y2); ctx.lineTo(W/2 - ra, y1);
    }
    ctx.closePath(); ctx.fill(); ctx.stroke();
    document.getElementById("bpTitle").textContent = m === "funnel" ? "Parametric Funnel" : "Hose / Vacuum Adapter";
    document.getElementById("bpDim").textContent = "Ø" + da + " → Ø" + db + " mm · H=" + totH + " mm";
  } else if (activeTab === "washer") {
    const id = Number(document.getElementById("ws_id").value || 5.3), od = Number(document.getElementById("ws_od").value || 12), cnt = Number(document.getElementById("ws_cnt").value || 4);
    const flg = document.getElementById("ws_flg").checked, fd = Math.max(od + 2, Number(document.getElementById("ws_fd").value || 16));
    const maxD = flg ? fd : od;
    const cols = Math.min(4, Math.max(1, cnt)), rows = Math.ceil(cnt / cols);
    const rMax = Math.min(28, (W - 60) / (cols * 2.5), (H - 36) / (rows * 2.5));
    const rBody = Math.max(5, rMax * (od / Math.max(1, maxD)));
    const ri = Math.max(3, rMax * (id / Math.max(id + 1, maxD)));
    const step = rMax * 2.4, sx = W / 2 - ((cols - 1) * step) / 2, sy = H / 2 - ((rows - 1) * step) / 2;
    for (let i = 0; i < Math.min(16, cnt); i++) {
      const rr = Math.floor(i / cols), cc = i % cols, cx = sx + cc * step, cy = sy + rr * step;
      if (flg) {
        ctx.fillStyle = "rgba(250,204,21,0.22)"; ctx.strokeStyle = "#facc15"; ctx.lineWidth = 2;
        ctx.beginPath(); ctx.arc(cx, cy, rMax, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      }
      ctx.fillStyle = "rgba(56,189,248,0.22)"; ctx.strokeStyle = "#38bdf8"; ctx.lineWidth = 2;
      ctx.beginPath(); ctx.arc(cx, cy, rBody, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      ctx.fillStyle = "#0f172a"; ctx.beginPath(); ctx.arc(cx, cy, ri, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
    }
    document.getElementById("bpTitle").textContent = (flg ? "Flanged Bushing" : "Washer / Spacer") + " (" + cnt + "×)";
    document.getElementById("bpDim").textContent = flg ? ("ID Ø" + id + " · OD Ø" + od + " · Flg Ø" + fd + " mm") : ("ID Ø" + id + " · OD Ø" + od + " mm");
  } else if (activeTab === "cable") {
    const m = document.getElementById("cb_mode").value, d = Number(document.getElementById("cb_d").value || 6.5), l = Number(document.getElementById("cb_l").value || 34);
    if (m === "p_clip") {
      ctx.beginPath(); ctx.arc(W / 2 - 22, H / 2, 34, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      ctx.fillStyle = "#0f172a"; ctx.beginPath(); ctx.arc(W / 2 - 22, H / 2, 20, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      ctx.fillStyle = "rgba(56,189,248,0.18)"; ctx.fillRect(W / 2 + 10, H / 2 - 14, 52, 28); ctx.strokeRect(W / 2 + 10, H / 2 - 14, 52, 28);
      ctx.fillStyle = "#0f172a"; ctx.beginPath(); ctx.arc(W / 2 + 40, H / 2, 7, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
    } else {
      ctx.beginPath(); ctx.moveTo(W/2 - 36, H - 24); ctx.lineTo(W/2 + 36, H - 24); ctx.lineTo(W/2 + 24, H - 40); ctx.lineTo(W/2 + 16, 26); ctx.lineTo(W/2 - 16, 26); ctx.lineTo(W/2 - 24, H - 40); ctx.closePath(); ctx.fill(); ctx.stroke();
    }
    document.getElementById("bpTitle").textContent = m === "p_clip" ? "P-Clip Cable Clamp" : "Cable Strain Relief Boot";
    document.getElementById("bpDim").textContent = "Cable Ø" + d + " mm · L=" + l + " mm";
  } else if (activeTab === "bracket") {
    const la = Number(document.getElementById("br_a").value || 45), lb = Number(document.getElementById("br_b").value || 45), t = Number(document.getElementById("br_t").value || 4.5);
    const sc = Math.min((W - 100) / la, (H - 36) / lb);
    const x0 = (W - la * sc) / 2, yB = (H + lb * sc) / 2, ts = Math.max(8, t * sc);
    ctx.beginPath(); ctx.moveTo(x0, yB); ctx.lineTo(x0 + la * sc, yB); ctx.lineTo(x0 + la * sc, yB - ts); ctx.lineTo(x0 + ts, yB - ts); ctx.lineTo(x0 + ts, yB - lb * sc); ctx.lineTo(x0, yB - lb * sc); ctx.closePath(); ctx.fill(); ctx.stroke();
    if (document.getElementById("br_gus").checked) {
      ctx.beginPath(); ctx.moveTo(x0 + ts, yB - ts); ctx.lineTo(x0 + la * sc * 0.72, yB - ts); ctx.lineTo(x0 + ts, yB - lb * sc * 0.72); ctx.closePath(); ctx.fill(); ctx.stroke();
    }
    document.getElementById("bpTitle").textContent = "Reinforced L-Bracket";
    document.getElementById("bpDim").textContent = la + "×" + lb + "×" + document.getElementById("br_w").value + " mm";
  } else {
    const ln = Number(document.getElementById("hg_l").value || 54), lw = Number(document.getElementById("hg_w").value || 20), nk = Number(document.getElementById("hg_k").value || 5);
    const rh = Math.min(H - 32, 130), rw = Math.min(W - 80, (lw * 2 + 12) * (rh / Math.max(20, ln)));
    const rx = (W - rw) / 2, ry = (H - rh) / 2;
    ctx.fillRect(rx, ry, rw * 0.42, rh); ctx.strokeRect(rx, ry, rw * 0.42, rh);
    ctx.fillRect(rx + rw * 0.58, ry, rw * 0.42, rh); ctx.strokeRect(rx + rw * 0.58, ry, rw * 0.42, rh);
    for (let k = 0; k < nk; k++) {
      const y0 = ry + (rh * k) / nk + 1, kh = rh / nk - 2;
      ctx.fillStyle = k % 2 === 0 ? "#38bdf8" : "#facc15";
      ctx.fillRect(W / 2 - 7, y0, 14, kh);
    }
    document.getElementById("bpTitle").textContent = "Print-in-Place Hinge (" + nk + " knuckles)";
    document.getElementById("bpDim").textContent = ln + "×" + (lw * 2) + " mm · clr " + document.getElementById("hg_c").value + "mm";
  }
}

function syncSubUI() {
  const hm = document.getElementById("hs_mode").value;
  document.getElementById("hs_la_wrap").classList.toggle("hidden", hm === "funnel");
  document.getElementById("hs_grip_wrap").classList.toggle("hidden", hm === "funnel");
  document.getElementById("ws_flg_row").classList.toggle("hidden", !document.getElementById("ws_flg").checked);
  document.getElementById("cb_sc_wrap").classList.toggle("hidden", document.getElementById("cb_mode").value !== "p_clip");
  drawBlueprint();
}

function collectPayload(fmt) {
  const base = { action: "generate", studio: activeTab, format: fmt };
  if (activeTab === "spring") return Object.assign(base, { mode: document.getElementById("sp_mode").value, width_mm: +document.getElementById("sp_w").value, height_mm: +document.getElementById("sp_h").value, depth_mm: +document.getElementById("sp_d").value, wall_mm: +document.getElementById("sp_wall").value, waves: +document.getElementById("sp_waves").value });
  if (activeTab === "hose") return Object.assign(base, { mode: document.getElementById("hs_mode").value, dia_a_mm: +document.getElementById("hs_da").value, dia_b_mm: +document.getElementById("hs_db").value, len_a_mm: +document.getElementById("hs_la").value, len_mid_mm: +document.getElementById("hs_lm").value, len_b_mm: +document.getElementById("hs_lb").value, wall_mm: +document.getElementById("hs_wall").value, grip_rings: document.getElementById("hs_grip").checked });
  if (activeTab === "washer") return Object.assign(base, { inner_dia_mm: +document.getElementById("ws_id").value, outer_dia_mm: +document.getElementById("ws_od").value, height_mm: +document.getElementById("ws_h").value, chamfer_mm: +document.getElementById("ws_ch").value, count: +document.getElementById("ws_cnt").value, flanged: document.getElementById("ws_flg").checked, flange_dia_mm: +document.getElementById("ws_fd").value, flange_h_mm: +document.getElementById("ws_fh").value });
  if (activeTab === "cable") return Object.assign(base, { mode: document.getElementById("cb_mode").value, cable_dia_mm: +document.getElementById("cb_d").value, length_mm: +document.getElementById("cb_l").value, wall_mm: +document.getElementById("cb_w").value, screw_dia_mm: +document.getElementById("cb_sd").value });
  if (activeTab === "bracket") return Object.assign(base, { leg_a_mm: +document.getElementById("br_a").value, leg_b_mm: +document.getElementById("br_b").value, width_mm: +document.getElementById("br_w").value, thick_mm: +document.getElementById("br_t").value, screw_dia_mm: +document.getElementById("br_sd").value, gussets: document.getElementById("br_gus").checked });
  return Object.assign(base, { length_mm: +document.getElementById("hg_l").value, leaf_w_mm: +document.getElementById("hg_w").value, thick_mm: +document.getElementById("hg_t").value, knuckles: +document.getElementById("hg_k").value, clearance_mm: +document.getElementById("hg_c").value, screw_dia_mm: +document.getElementById("hg_sd").value });
}

function handleHostMessage(raw) {
  try {
    const d = typeof raw === "string" ? JSON.parse(raw) : raw;
    if (!d) return;
    if (d.type === "result") {
      setStatus(d.message || "Done!", d.ok ? "ok" : "warn");
      if (!d.loaded_to_plate && d.b64_data && d.filename) triggerDownload(d.filename, d.b64_data, d.mime);
    }
  } catch (e) { setStatus("Error: " + e.message, "warn"); }
}
window.__orca_on_message = handleHostMessage;
if (window.orca && typeof window.orca.onMessage === "function") window.orca.onMessage(handleHostMessage);

document.querySelectorAll(".tab-btn").forEach(b => {
  b.onclick = () => {
    activeTab = b.dataset.tab;
    document.querySelectorAll(".tab-btn").forEach(x => x.classList.toggle("active", x === b));
    document.querySelectorAll(".sec").forEach(s => s.classList.toggle("active", s.id === "sec-" + activeTab));
    syncSubUI();
  };
});
document.querySelectorAll("input, select").forEach(el => {
  if (el.id !== "langSel") { el.addEventListener("input", syncSubUI); el.addEventListener("change", syncSubUI); }
});
document.getElementById("langSel").onchange = e => { applyLang(e.target.value); postHost({ action: "save_config", ui_language: e.target.value }); };
document.getElementById("themeBtn").onclick = () => document.body.classList.toggle("dark");
document.getElementById("btn3mf").onclick = () => { setStatus("Building watertight .3MF...", ""); postHost(collectPayload("3mf")); };
document.getElementById("btnStl").onclick = () => { setStatus("Building binary .STL...", ""); postHost(collectPayload("stl")); };

(function init() {
  if (INIT_STATE.theme === "dark" || (INIT_STATE.theme === "auto" && window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches)) document.body.classList.add("dark");
  const l = INIT_STATE.ui_language && INIT_STATE.ui_language !== "auto" ? INIT_STATE.ui_language : resolveLang(INIT_STATE.app_lang);
  document.getElementById("langSel").value = resolveLang(l);
  applyLang(l);
  syncSubUI();
})();
</script>
</body>
</html>"""


# =============================================================================
# 5. Controller, OrcaSlicer 2.5+ Capabilities & Built-in Self-Test
# =============================================================================
class MechanicalPartsController:
    _dock_handle: Any = None
    _active_page_cap: Any = None
    _owner_cap: Any = None
    _dock_closed_by_user: bool = False
    _shutting_down: bool = False

    @classmethod
    def render_config_ui(cls, cap: Any = None) -> str:
        cfg = MechConfigStore.load(cap)
        safe = json.dumps(cfg, ensure_ascii=False).replace("</", "<\\/")
        return CONFIG_UI_HTML.replace("__PLUGIN_VERSION__", PLUGIN_VERSION).replace("__INITIAL_CFG_JSON__", safe)

    @classmethod
    def render_html(cls, cap: Any = None) -> str:
        cfg = MechConfigStore.load(cap)
        hi = detect_host_info()
        state = {"plugin_version": PLUGIN_VERSION, "app_lang": hi["app_lang"], "ui_language": cfg.get("ui_language", "auto"), "theme": cfg.get("theme", "auto")}
        safe = json.dumps(state, ensure_ascii=False).replace("</", "<\\/")
        return MAIN_UI_HTML.replace("__PLUGIN_VERSION__", PLUGIN_VERSION).replace("__INIT_STATE_JSON__", safe)

    @classmethod
    def handle_message(cls, data: Dict[str, Any], post_fn: Any, cap: Any = None) -> None:
        action = str((data or {}).get("action", "")).strip()
        if action == "save_config":
            MechConfigStore.save(data, cap)
            post_fn(json.dumps({"type": "result", "ok": True, "message": "Settings saved."}))
            return
        if action != "generate":
            return
        studio = str(data.get("studio", "spring"))
        fmt = str(data.get("format", "3mf")).lower()
        try:
            if studio == "spring":
                parts, meta = MechanicalPartsEngine.build_spring(
                    str(data.get("mode", "wave")), float(data.get("width_mm", 28)), float(data.get("height_mm", 44)),
                    float(data.get("depth_mm", 12)), float(data.get("wall_mm", 1.8)), int(data.get("waves", 5)),
                )
            elif studio == "hose":
                parts, meta = MechanicalPartsEngine.build_hose_funnel(
                    str(data.get("mode", "adapter")), float(data.get("dia_a_mm", 35)), float(data.get("dia_b_mm", 27)),
                    float(data.get("len_a_mm", 26)), float(data.get("len_mid_mm", 24)), float(data.get("len_b_mm", 26)),
                    float(data.get("wall_mm", 2.4)), bool(data.get("grip_rings", True)),
                )
            elif studio == "washer":
                parts, meta = MechanicalPartsEngine.build_washer_spacer(
                    float(data.get("inner_dia_mm", 5.3)), float(data.get("outer_dia_mm", 12)), float(data.get("height_mm", 6)),
                    float(data.get("chamfer_mm", 0.5)), bool(data.get("flanged", False)),
                    float(data.get("flange_dia_mm", 16)), float(data.get("flange_h_mm", 2)), int(data.get("count", 4)),
                )
            elif studio == "cable":
                parts, meta = MechanicalPartsEngine.build_cable_relief(
                    str(data.get("mode", "strain_relief")), float(data.get("cable_dia_mm", 6.5)),
                    float(data.get("length_mm", 34)), float(data.get("wall_mm", 2.4)), float(data.get("screw_dia_mm", 4.2)),
                )
            elif studio == "bracket":
                parts, meta = MechanicalPartsEngine.build_l_bracket(
                    float(data.get("leg_a_mm", 45)), float(data.get("leg_b_mm", 45)), float(data.get("width_mm", 24)),
                    float(data.get("thick_mm", 4.5)), float(data.get("screw_dia_mm", 4.4)), bool(data.get("gussets", True)),
                )
            else:
                parts, meta = MechanicalPartsEngine.build_pip_hinge(
                    float(data.get("length_mm", 54)), float(data.get("leaf_w_mm", 20)), float(data.get("thick_mm", 4.2)),
                    int(data.get("knuckles", 5)), float(data.get("clearance_mm", 0.35)), float(data.get("screw_dia_mm", 4.0)),
                )

            base_name = parts[0][0].lower() if parts else studio
            fname = f"orca_mech_{base_name}.{fmt}"
            if fmt == "stl":
                merged = MeshBuilder()
                for _, mb, (ox, oy, oz) in parts:
                    arr = mb.build_array()
                    if len(arr):
                        if ox or oy or oz:
                            arr = arr.copy()
                            arr[:, :, 0] += ox
                            arr[:, :, 1] += oy
                            arr[:, :, 2] += oz
                        merged.add_triangles(arr)
                raw = merged.to_binary_stl_bytes(f"{PLUGIN_NAME} v{PLUGIN_VERSION}")
                mime = "application/octet-stream"
            else:
                raw = export_3mf_bytes(parts)
                mime = "application/vnd.ms-package.3dmanufacturing-3dmodel+xml"

            loaded, detail = _import_bytes_to_plate(raw, fname)
            msg = f"✅ {fname} ({meta.get('triangles', 0):,} tris · {meta.get('volume_cm3', 0)} cm³)"
            resp: Dict[str, Any] = {
                "type": "result", "ok": True, "loaded_to_plate": loaded, "filename": fname, "mime": mime,
                "message": msg if loaded else f"{msg} — downloaded / saved",
                "meta": meta,
            }
            if not loaded and len(raw) <= 6 * 1024 * 1024:
                resp["b64_data"] = base64.b64encode(raw).decode("ascii")
            post_fn(json.dumps(resp))
        except Exception as exc:
            post_fn(json.dumps({"type": "result", "ok": False, "message": f"Error: {exc}"}))

    @classmethod
    def open_or_show_dock_panel(cls, cap: Any = None) -> Any:
        if not orca or cls._shutting_down:
            return None
        cls._owner_cap = cap or cls._owner_cap
        try:
            if cls._dock_handle and hasattr(cls._dock_handle, "is_open") and cls._dock_handle.is_open():
                cls._dock_handle.show()
                return cls._dock_handle
        except Exception:
            cls._dock_handle = None
        try:
            def _on_msg(msg: Any) -> None:
                d = json.loads(msg) if isinstance(msg, str) else (msg or {})
                post_fn = (lambda m: cls._dock_handle.post(m)) if cls._dock_handle else (lambda _m: None)
                cls.handle_message(d, post_fn, cap=cls._owner_cap)
            def _on_close() -> None:
                cls._dock_closed_by_user = True
                cls._dock_handle = None
            cls._dock_handle = orca.host.ui.create_dock_panel(
                html=cls.render_html(cls._owner_cap), title=f"⚙️ {PLUGIN_NAME}",
                width=410, height=660, on_message=_on_msg, on_close=_on_close, dock="right",
            )
            return cls._dock_handle
        except Exception:
            return None

    @classmethod
    def maybe_auto_open_dock(cls, cap: Any = None) -> None:
        if not cls._dock_closed_by_user and MechConfigStore.load(cap).get("auto_open_dock", True):
            cls.open_or_show_dock_panel(cap)

    @classmethod
    def close_dock_panel(cls) -> None:
        if cls._dock_handle and hasattr(cls._dock_handle, "close"):
            try:
                cls._dock_handle.close()
            except Exception:
                pass
        cls._dock_handle = None


_PagesBase = getattr(getattr(orca, "pages", None), "PagesPluginCapabilityBase", object) if orca else object
_ScriptBase = getattr(getattr(orca, "script", None), "ScriptPluginCapabilityBase", object) if orca else object
_PluginBase = getattr(orca, "base", object) if orca else object


class OrcaMechPageCapability(_PagesBase):
    def get_name(self) -> str: return "⚙️ Mechanical Parts"
    def has_config_ui(self) -> bool: return True
    def get_config_ui(self) -> str: return MechanicalPartsController.render_config_ui(self)
    def get_default_config(self) -> Dict[str, Any]: return dict(MechConfigStore._cache)
    def on_load(self) -> None: MechConfigStore.load(self)
    def get_ui(self) -> str:
        MechanicalPartsController._active_page_cap = self
        return MechanicalPartsController.render_html(self)
    def on_message(self, payload: Any) -> None:
        d = json.loads(payload) if isinstance(payload, str) else (payload or {})
        MechanicalPartsController.handle_message(d, getattr(self, "post_message", lambda _m: None), cap=self)


class OrcaMechScriptCapability(_ScriptBase):
    def get_name(self) -> str: return f"⚙️ {PLUGIN_NAME}"
    def has_config_ui(self) -> bool: return True
    def get_config_ui(self) -> str: return MechanicalPartsController.render_config_ui(self)
    def get_default_config(self) -> Dict[str, Any]: return dict(MechConfigStore._cache)
    def on_load(self) -> None:
        MechanicalPartsController._shutting_down = False
        MechConfigStore.load(self)
        MechanicalPartsController.maybe_auto_open_dock(self)
    def on_unload(self) -> None:
        MechanicalPartsController._shutting_down = True
        MechanicalPartsController.close_dock_panel()
    def execute(self) -> Any:
        MechConfigStore.load(self)
        if not orca:
            print(f"[{PLUGIN_NAME} v{PLUGIN_VERSION}] CLI mode active.")
            return None
        try:
            MechanicalPartsController._dock_closed_by_user = False
            MechanicalPartsController.open_or_show_dock_panel(self)
            return orca.ExecutionResult.success("Orca Mechanical Parts Studio ready.")
        except Exception as exc:
            return orca.ExecutionResult.failure(orca.PluginResult.RecoverableError, str(exc))


if orca and hasattr(orca, "plugin"):
    @orca.plugin
    class OrcaMechanicalPartsPlugin(_PluginBase):
        def register_capabilities(self) -> None:
            orca.register_capability(OrcaMechScriptCapability)
            orca.register_capability(OrcaMechPageCapability)


def _run_self_test() -> None:
    t0 = time.perf_counter()
    print(f"=== Validation: {PLUGIN_NAME} v{PLUGIN_VERSION} (by {PLUGIN_AUTHOR}) ===")
    cases = [
        ("Wave Spring", MechanicalPartsEngine.build_spring("wave", 28, 44, 12, 1.8, 5)),
        ("Helical Coil Spring", MechanicalPartsEngine.build_spring("helical", 26, 48, 12, 2.2, 5)),
        ("Vacuum Hose Adapter 35->27", MechanicalPartsEngine.build_hose_funnel("adapter", 35, 27, 26, 24, 26, 2.4, True)),
        ("Parametric Funnel 80->14", MechanicalPartsEngine.build_hose_funnel("funnel", 80, 14, 20, 45, 25, 2.2, False)),
        ("Spacers Batch 6x", MechanicalPartsEngine.build_washer_spacer(5.3, 12.0, 6.0, 0.5, False, 16, 2, 6)),
        ("Flanged Bushing 2x", MechanicalPartsEngine.build_washer_spacer(6.3, 12.0, 10.0, 0.4, True, 18, 2.4, 2)),
        ("Cable Strain Relief", MechanicalPartsEngine.build_cable_relief("strain_relief", 6.5, 34, 2.4, 4.2)),
        ("P-Clip Cable Clamp", MechanicalPartsEngine.build_cable_relief("p_clip", 8.0, 26, 2.4, 4.2)),
        ("Reinforced L-Bracket", MechanicalPartsEngine.build_l_bracket(45, 45, 24, 4.5, 4.4, True)),
        ("Print-in-Place Hinge 5k", MechanicalPartsEngine.build_pip_hinge(54, 20, 4.2, 5, 0.35, 4.0)),
    ]
    for label, (parts, meta) in cases:
        raw = export_3mf_bytes(parts)
        assert len(raw) > 400 and meta["triangles"] > 20
        print(f"  [PASS] {label:28s} | {meta['triangles']:5d} tris | 3MF={len(raw):,} B")
    h1, h2 = MechanicalPartsController.render_html(), MechanicalPartsController.render_config_ui()
    assert "__PLUGIN_VERSION__" not in h1 and "__PLUGIN_VERSION__" not in h2
    print(f"ALL {len(cases)} SELF-TESTS PASSED in {(time.perf_counter() - t0) * 1000:.1f} ms!")


if __name__ == "__main__":
    _run_self_test()