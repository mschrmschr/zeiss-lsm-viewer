# file: tile_scan.py
# VisiView viewer copy (forked from the CQ1 viewer's tile_scan.py, 2026-11-27). Changes:
# Grid.y_down (VisiView stage orientation) and stage values clustered into rows / columns (_clusters). The OME-XML
# readers below (find_ome_dir, read_voxel_size, load_scan_info) are CQ1-only and not used here: the VisiView viewer's data layer
# builds the grids from the companion .ome files.
"""Stitch CQ1 tile scans for quick viewing in the Stack Browser (in RAM, nothing is written).

A CQ1 "tile scan" is an Area of several Fields whose stage positions form a grid; the OME-XML
names them ``W1(R1C1),A2,F10`` (well, area, field). Tiles are placed like the Wholemount tool
(``CQ1_Stitching_Wholemount_MIP``) does: stage X/Y in um -> pixels, higher stage Y at the top,
no tile flip (verified on real data: neighbouring tiles only correlate without flipping).

Two refinements for a *viewer*, which the full-resolution writer does not need:

* Stage coordinates are not exactly the true tile spacing (on the 20x test dataset the vertical
  step was ~0.75% too short, a 12 px seam offset). So after the nominal placement, the true step is
  measured from the overlap strips of neighbouring tiles (normalised cross-correlation, median
  over all pairs) and applied as a per-axis lattice correction. Pure stage placement is used
  when there is too little image content to measure.
* Tiles are block-averaged while they are placed, so a 3x3 grid of 2000 px tiles becomes a
  ~2500 px preview, and blended with a raised-cosine feather across the overlaps (weights
  normalised per pixel, so mosaic borders are not darkened).
"""
from __future__ import annotations

import math
import os
import re
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

OME = "{http://www.openmicroscopy.org/Schemas/OME/2013-06}"
_NAME_RE = re.compile(r"W(\d+)\(R(\d+)C(\d+)\),A(\d+),F(\d+)")
MOSAIC_PX = 2600     # target longest side of the stitched preview
MIN_NCC = 0.5        # overlap correlation needed to trust a measured shift


@dataclass
class Tile:
    f: int       # field number (the F#### in the file names)
    x: float     # stage X, um
    y: float     # stage Y, um


@dataclass
class Grid:
    well: int
    area: int
    tiles: List[Tile]
    px_um: Tuple[float, float]
    tile_px: Tuple[int, int]   # (h, w)
    row: int = 0               # plate position of the well, 1-based (R1C2 -> row 1 = "A", col 2): what a
    col: int = 0               # pre-stitched mosaic's file name "A-02_F####" refers to
    # VisiView stages run the other way in y than the CQ1: higher stage Y = LOWER in the
    # image (image x = +stage X, image y = +stage Y; an earlier overview script scored all 8 flip/swap options on
    # 2026-11-18 and this one won). False = the CQ1 rule (higher stage Y at the top).
    y_down: bool = False
    order: List[int] = field(default_factory=list)   # fields in acquisition order (earliest first); [] = by f


@dataclass
class ScanInfo:
    grids: Dict[Tuple[int, int], Grid]               # (well, area) -> grid
    field_grid: Dict[Tuple[int, int], Tuple[int, int]]  # (well, field) -> (well, area)
    run_dir: str


def find_ome_dir(path: str) -> Optional[str]:
    """`path` or up to two parents containing MeasurementResult.ome.xml (handles Stacks\\ / Image\\)."""
    p = os.path.abspath(path)
    for _ in range(3):
        if os.path.isfile(os.path.join(p, "MeasurementResult.ome.xml")):
            return p
        parent = os.path.dirname(p)
        if parent == p:
            break
        p = parent
    return None


def read_voxel_size(path: str, index) -> Optional[Tuple[float, float, float]]:
    """(z, y, x) um of a dataset, or None if it cannot be found (never a made-up 1.0).

    Assembled stacks (`index` refs are tuples) use their own OME-XML first: a stack built with a Z step has a
    different z spacing than the run's raw XML says. Otherwise the run's MeasurementResult.ome.xml head is used."""
    def from_xml(xml: str):
        px, py, pz = (re.search(rf'PhysicalSize{a}="([\d.]+)"', xml) for a in "XYZ")
        if px and py:
            return (float(pz.group(1)) if pz else 1.0, float(py.group(1)), float(px.group(1)))
        return None

    try:
        ref = next(iter(next(iter(next(iter(index.values())).values())).values()))[0][1]
        if isinstance(ref, tuple):
            import tifffile
            with tifffile.TiffFile(ref[0]) as tf:
                v = from_xml(tf.ome_metadata or "")
            if v:
                return v
    except Exception:
        pass
    run = find_ome_dir(path)
    if run:
        try:
            with open(os.path.join(run, "MeasurementResult.ome.xml"), "rb") as fh:
                return from_xml(fh.read(400_000).decode("utf-8", "ignore"))
        except OSError:
            pass
    return None


def load_scan_info(path: str) -> Optional[ScanInfo]:
    """Read areas/tiles from the OME-XML; None if there is no run folder or no multi-tile area."""
    run_dir = find_ome_dir(path)
    if run_dir is None:
        return None
    tiles: Dict[Tuple[int, int], List[Tile]] = {}
    meta: Dict[Tuple[int, int], tuple] = {}
    for _ev, el in ET.iterparse(os.path.join(run_dir, "MeasurementResult.ome.xml"), events=("end",)):
        if el.tag != OME + "Image":
            continue
        m = _NAME_RE.match(el.attrib.get("Name", ""))
        px = el.find(OME + "Pixels")
        if m and px is not None:
            w, r, c, a, f = (int(g) for g in m.groups())
            plane = px.find(OME + "Plane")
            if plane is not None and plane.get("PositionX") and plane.get("PositionY"):
                tiles.setdefault((w, a), []).append(Tile(f, float(plane.get("PositionX")), float(plane.get("PositionY"))))
                meta.setdefault((w, a), (
                    (float(px.get("PhysicalSizeX", 1) or 1), float(px.get("PhysicalSizeY", 1) or 1)),
                    (int(px.get("SizeY", 0)), int(px.get("SizeX", 0))), r, c))
        el.clear()
    grids = {k: Grid(k[0], k[1], sorted(v, key=lambda t: t.f), *meta[k])
             for k, v in tiles.items() if len(v) > 1}
    if not grids:
        return None
    field_grid = {(g.well, t.f): k for k, g in grids.items() for t in g.tiles}
    return ScanInfo(grids, field_grid, run_dir)


# ----------------------------
# Geometry (placement + measured step correction)
# ----------------------------

def downsample(img: np.ndarray, step: int) -> np.ndarray:
    """Block-average by `step` (float32); crops the remainder rows/cols."""
    if step <= 1:
        return img.astype(np.float32)
    h, w = img.shape[0] // step * step, img.shape[1] // step * step
    img = img[:h, :w]
    # sum of the step*step strided views: ~4x faster than reshape(...).mean() and no large temporary
    acc = img[0::step, 0::step].astype(np.float32)
    for i in range(step):
        for j in range(step):
            if i or j:
                acc += img[i::step, j::step]
    acc *= 1.0 / (step * step)
    return acc


def choose_step(grid: Grid) -> int:
    """Downsample factor so the stitched preview is about MOSAIC_PX on its longest side."""
    xs = [t.x for t in grid.tiles]
    ys = [t.y for t in grid.tiles]
    w_px = (max(xs) - min(xs)) / grid.px_um[0] + grid.tile_px[1]
    h_px = (max(ys) - min(ys)) / grid.px_um[1] + grid.tile_px[0]
    return max(1, math.ceil(max(w_px, h_px) / MOSAIC_PX))


def _ncc(a: np.ndarray, b: np.ndarray) -> float:
    a = a - a.mean()
    b = b - b.mean()
    d = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum() / d) if d > 0 else -1.0


def _scan_shifts(A: np.ndarray, B: np.ndarray, dys, dxs) -> Tuple[float, int, int]:
    """Best NCC over the given (dy, dx) candidates for B[y, x] ~ A[y+dy, x+dx]; returns (ncc, dy, dx)."""
    h, w = A.shape
    best = (-2.0, 0, 0)
    for dy in dys:
        for dx in dxs:
            a = A[max(dy, 0):h + min(dy, 0), max(dx, 0):w + min(dx, 0)]
            b = B[max(-dy, 0):h + min(-dy, 0), max(-dx, 0):w + min(-dx, 0)]
            if a.size < 64:
                continue
            r = _ncc(a, b)
            if r > best[0]:
                best = (r, dy, dx)
    return best


def _best_shift(A: np.ndarray, B: np.ndarray, R: int) -> Tuple[float, int, int]:
    """Shift within +-R px for B[y, x] ~ A[y+dy, x+dx]; returns (ncc, dy, dx).

    Coarse-to-fine: a full search on 2x-decimated strips, then +-2 px around that result at full size."""
    rc = R // 2 + 1
    _r, cdy, cdx = _scan_shifts(A[::2, ::2], B[::2, ::2], range(-rc, rc + 1), range(-rc, rc + 1))
    cdy, cdx = cdy * 2, cdx * 2
    return _scan_shifts(A, B, range(cdy - 2, cdy + 3), range(cdx - 2, cdx + 3))


@dataclass
class Geometry:
    pos: Dict[int, Tuple[int, int]]            # field -> top-left (x, y) in preview px
    size: Tuple[int, int]                      # (H, W)
    tile: Tuple[int, int]                      # (h, w) of one downsampled tile
    taper: Tuple[int, int]                     # feather length (y, x)
    step: int
    rows: int
    cols: int
    measured: bool                             # True if the step correction came from image data
    correction_px: Tuple[float, float] = (0.0, 0.0)   # (per-column dx, per-row dy) in full-res px
    note: str = ""
    boxes: Dict[int, Tuple[int, int, int, int]] = field(default_factory=dict)
    pos_exact: Dict[int, Tuple[float, float]] = field(default_factory=dict)  # un-rounded (x, y), preview px


def _clusters(vals: np.ndarray, tol: float) -> np.ndarray:
    """Sorted cluster centres of 1-D stage values: a gap larger than `tol` starts a new cluster."""
    v = np.sort(np.asarray(vals, float))
    groups, cur = [], [v[0]]
    for a in v[1:]:
        if a - cur[-1] > tol:
            groups.append(cur)
            cur = [a]
        else:
            cur.append(a)
    groups.append(cur)
    return np.array([float(np.mean(g)) for g in groups])


def plan(grid: Grid, step: int, ref: Dict[int, np.ndarray]) -> Geometry:
    """Tile positions in preview px from stage coordinates, corrected by overlap measurements in `ref`
    (field -> downsampled reference plane)."""
    th, tw = next(iter(ref.values())).shape
    psx, psy = grid.px_um[0] * step, grid.px_um[1] * step
    xs = np.array([t.x for t in grid.tiles])
    ys = np.array([t.y for t in grid.tiles])
    # columns / rows: stage values clustered within a third of a tile (VisiView positions of one column differ by a few
    # um, e.g. -49355 / -49353; the CQ1 rounding to 0.1 um would give every tile its own column). Cluster centre = mean.
    ux = _clusters(xs, grid.tile_px[1] * grid.px_um[0] / 3.0)
    uy = _clusters(ys, grid.tile_px[0] * grid.px_um[1] / 3.0)
    if not grid.y_down:
        uy = uy[::-1]                                        # CQ1: row 0 = highest stage Y = top
    col = {t.f: int(np.argmin(np.abs(ux - t.x))) for t in grid.tiles}
    row = {t.f: int(np.argmin(np.abs(uy - t.y))) for t in grid.tiles}
    nx = {t.f: (t.x - xs.min()) / psx for t in grid.tiles}
    ny = {t.f: ((t.y - ys.min()) if grid.y_down else (ys.max() - t.y)) / psy for t in grid.tiles}
    sx = float(np.median(np.diff(ux))) / psx if len(ux) > 1 else tw
    sy = float(np.median(np.abs(np.diff(uy)))) / psy if len(uy) > 1 else th

    at = {(row[f], col[f]): f for f in col}
    R = max(6, 24 // step)
    jobs = []   # (horizontal?, A strip, B strip) for every neighbouring tile pair
    for (r, c), fa in at.items():
        for horizontal, (rb, cb) in ((True, (r, c + 1)), (False, (r + 1, c))):
            fb = at.get((rb, cb))
            if fb is None or fa not in ref or fb not in ref:
                continue
            A, B = ref[fa], ref[fb]
            if horizontal:
                s = int(round(sx)); ov = min(A.shape[1] - s, B.shape[1])
                if ov >= 8:
                    jobs.append((True, A[:, s:s + ov], B[:, :ov]))
            else:
                s = int(round(sy)); ov = min(A.shape[0] - s, B.shape[0])
                if ov >= 8:
                    jobs.append((False, A[s:s + ov, :], B[:ov, :]))
    tried = len(jobs)
    hs, vs = [], []   # accepted (dy, dx) for horizontal / vertical neighbour pairs
    with ThreadPoolExecutor(max_workers=max(1, min(6, os.cpu_count() or 2))) as ex:   # numpy releases the GIL in the sums
        for (horizontal, _a, _b), (ncc, dy, dx) in zip(jobs, ex.map(lambda j: _best_shift(j[1], j[2], R), jobs)):
            if ncc >= MIN_NCC:
                (hs if horizontal else vs).append((dy, dx))
    hdy, hdx = (float(np.median([p[0] for p in hs])), float(np.median([p[1] for p in hs]))) if hs else (0.0, 0.0)
    vdy, vdx = (float(np.median([p[0] for p in vs])), float(np.median([p[1] for p in vs]))) if vs else (0.0, 0.0)
    measured = bool(hs or vs) and (len(hs) + len(vs)) >= max(1, tried // 2)

    pos = {}
    for t in grid.tiles:
        f = t.f
        pos[f] = (nx[f] + col[f] * hdx + row[f] * vdx, ny[f] + row[f] * vdy + col[f] * hdy)
    x0 = min(p[0] for p in pos.values())
    y0 = min(p[1] for p in pos.values())
    pos_exact = {f: (x - x0, y - y0) for f, (x, y) in pos.items()}
    pos = {f: (int(round(x - x0)), int(round(y - y0))) for f, (x, y) in pos.items()}
    W = max(p[0] for p in pos.values()) + tw
    H = max(p[1] for p in pos.values()) + th
    ovx = max(2, int(round(tw - sx - hdx)))
    ovy = max(2, int(round(th - sy - vdy)))
    note = (f"{len(grid.tiles)} tiles, step x{step}; "
            + (f"measured step correction dx={hdx * step:+.0f}px/col, dy={vdy * step:+.0f}px/row "
               f"({len(hs) + len(vs)}/{tried} overlaps matched)" if measured
               else "stage placement (too little overlap signal to measure)"))
    geo = Geometry(pos, (H, W), (th, tw), (ovy, ovx), step, len(uy), len(ux), measured,
                   (hdx * step, vdy * step), note)
    geo.boxes = {f: (x, y, x + tw, y + th) for f, (x, y) in pos.items()}
    geo.pos_exact = pos_exact
    return geo


def _tile_weight(h: int, w: int, ty: int, tx: int) -> np.ndarray:
    """Raised-cosine feather: ramps 0->1 over `t` px at every tile edge (floored so borders keep weight)."""
    def ramp(n, t):
        v = np.ones(n, np.float32)
        t = min(max(t, 1), n // 2)
        r = (1 - np.cos(np.linspace(0, np.pi, t, dtype=np.float32))) * 0.5
        v[:t] = np.maximum(r, 1e-3)
        v[-t:] = np.minimum(v[-t:], np.maximum(r[::-1], 1e-3))
        return v
    return ramp(h, ty)[:, None] * ramp(w, tx)[None, :]


def blend(geo: Geometry, tiles: Dict[int, np.ndarray]) -> np.ndarray:
    """Feather-blend downsampled tiles (field -> 2D float32) into the stitched preview."""
    H, W = geo.size
    th, tw = geo.tile
    mask = _tile_weight(th, tw, *geo.taper)
    num = np.zeros((H, W), np.float32)
    den = np.zeros((H, W), np.float32)
    for f, img in tiles.items():
        if f not in geo.pos:
            continue
        x, y = geo.pos[f]
        h, w = min(img.shape[0], th), min(img.shape[1], tw)
        num[y:y + h, x:x + w] += img[:h, :w] * mask[:h, :w]
        den[y:y + h, x:x + w] += mask[:h, :w]
    out = np.zeros_like(num)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


# =====================================================================================================================
# VisiView (2026-11-27, user: "make this better based on our stitching experience"): the stitched view after
#   a figure tool's stitch_v3.py + render_v3.py (GUIDE_pretty_images_from_CQ1_raw.md, section 3-4)
#   an earlier stitching tool's tile_placement.py (README "Measured placement": accept rules)
# Functions marked (stitch_v3) are copies of that file (2026-11-18 version), not imports: that tool may change.
#   1. placement: every neighbour pair measured on high-pass FULL-RESOLUTION overlap strips by NCC, +-80 px along /
#      +-40 px across the seam (coarse 4x, then fine); accepted when >= 2 channels reach NCC >= 0.5 and agree within 3 px,
#      or with one channel NCC >= 0.8, or NCC >= 0.5 and within 3 px of the median of accepted joins of that direction
#      (Wholemount rules). Unmeasured joins get that median; no join at all -> stage positions. Least squares positions.
#   2. intensity (display only, switch "even tiles"): NO whole-tile gains (they made the 20x overview worse). Per channel
#      a shading profile 1 - A exp(-d / lam) from tile edges whose neighbour was imaged LATER or none (optics), and a
#      bleach profile from edges whose neighbour was imaged EARLIER (divided by the shading); applied only above the
#      floors A 0.03 (shading) / 0.05 (bleach), as in render_v3. Edges count only when >= 90 % of their 0-400 px band is
#      tissue (above the channel's Otsu threshold). Camera offset (0.1th percentile) removed before, added back after.
#   3. composite: tiles painted from the LAST acquired to the FIRST: the earliest (least bleached) tile wins in overlaps,
#      with a 16 px feather at its own border.
#   4. check: seam step = |log| ratio of the mean 20-80 px on either side of every border (raw composite vs corrected).
#      Not independent of the profile fit (same tiles), so the eye at 1:1 decides.
# =====================================================================================================================

PROFILE_BINS = np.arange(0, 400, 10)      # (stitch_v3)
FLOOR_SHADING, FLOOR_BLEACH = 0.03, 0.05  # (render_v3 defaults)
MIN_NCC_V3, MIN_NCC_SINGLE, AGREE_PX = 0.5, 0.8, 3.0
MIN_NCC_WEAK = 0.3   # joins that count for the direction median (see plan_v3)
FEATHER_PX = 16


def _box_blur(img: np.ndarray, r: int) -> np.ndarray:
    """Mean filter of size (2r+1)^2 via integral image (stitch_v3.box_blur)."""
    p = np.pad(img.astype(np.float64), r + 1, mode="edge")
    c = p.cumsum(0).cumsum(1)
    k = 2 * r + 1
    out = c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]
    return (out[: img.shape[0], : img.shape[1]] / (k * k)).astype(np.float32)


def _highpass(img: np.ndarray, r: int = 15) -> np.ndarray:
    img = img.astype(np.float32)
    return img - _box_blur(img, r)


def _ncc_at(A, B, ox, dy, min_w):
    """(stitch_v3) B's origin at (ox, dy) relative to A's origin, B right of A."""
    h, w = A.shape
    if w - ox < min_w or ox <= 0:
        return -2.0
    a = A[max(dy, 0):h + min(dy, 0), ox:w]
    b = B[max(-dy, 0):h + min(-dy, 0), 0:w - ox]
    return _ncc(a, b)


def measure_pair(A, B, horizontal: bool, nominal: float, r_along=80, r_across=40, ds=4):
    """(stitch_v3.measure_pair, + overlap strips cut before the high-pass: ~7x less work on 2048 px tiles)
    Offset of B relative to A (B right of / below A): (ncc, d_along relative to the nominal step, d_across absolute)."""
    if not horizontal:
        A, B = A.T, B.T
    w = A.shape[1]
    a0 = max(0, int(nominal) - r_along - 24)                 # A: only its right part can overlap B
    b1 = min(B.shape[1], w - int(nominal) + r_along + 24)   # B: only its left part
    A, B = A[:, a0:], B[:, :b1]
    nominal = nominal - a0
    hpA, hpB = _highpass(A), _highpass(B)
    # pad B to A's width so the (stitch_v3) indexing stays valid
    if hpB.shape[1] < hpA.shape[1]:
        hpB = np.pad(hpB, ((0, 0), (0, hpA.shape[1] - hpB.shape[1])))
    hpB = hpB[:, :hpA.shape[1]]
    k = ds
    h, w2 = (hpA.shape[0] // k) * k, (hpA.shape[1] // k) * k
    a4 = hpA[:h, :w2].reshape(h // k, k, w2 // k, k).mean(axis=(1, 3))
    b4 = hpB[:h, :w2].reshape(h // k, k, w2 // k, k).mean(axis=(1, 3))
    best = (-2.0, 0, 0)
    for dx in range(-r_along // k, r_along // k + 1):
        for dy in range(-r_across // k, r_across // k + 1):
            v = _ncc_at(a4, b4, int(round(nominal / k)) + dx, dy, 3)
            if v > best[0]:
                best = (v, dx, dy)
    _, cdx, cdy = best
    best = (-2.0, 0, 0)
    base = int(round(nominal))
    for dx in range(cdx * k - k - 1, cdx * k + k + 2):
        for dy in range(cdy * k - k - 1, cdy * k + k + 2):
            v = _ncc_at(hpA, hpB, base + dx, dy, 8)
            if v > best[0]:
                best = (v, dx, dy)
    ncc, d_along, d_across = best
    return ncc, d_along + (base - nominal), d_across


def _grid_cells(grid: Grid):
    """row / column of every field (clustered stage values; VisiView: row 0 = lowest stage Y when y_down)."""
    xs = np.array([t.x for t in grid.tiles])
    ys = np.array([t.y for t in grid.tiles])
    ux = _clusters(xs, grid.tile_px[1] * grid.px_um[0] / 3.0)
    uy = _clusters(ys, grid.tile_px[0] * grid.px_um[1] / 3.0)
    if not grid.y_down:
        uy = uy[::-1]
    col = {t.f: int(np.argmin(np.abs(ux - t.x))) for t in grid.tiles}
    row = {t.f: int(np.argmin(np.abs(uy - t.y))) for t in grid.tiles}
    return row, col


def _nominal_px(grid: Grid) -> Dict[int, Tuple[float, float]]:
    """Full-resolution image position of every tile from its stage position."""
    xs = [t.x for t in grid.tiles]
    ys = [t.y for t in grid.tiles]
    out = {}
    for t in grid.tiles:
        x = (t.x - min(xs)) / grid.px_um[0]
        y = ((t.y - min(ys)) if grid.y_down else (max(ys) - t.y)) / grid.px_um[1]
        out[t.f] = (x, y)
    return out


def acquisition_order(grid: Grid) -> List[int]:
    return list(grid.order) if grid.order else sorted(t.f for t in grid.tiles)


def plan_v3(grid: Grid, full: Dict[int, Dict[int, np.ndarray]], step: int) -> Geometry:
    """Placement (see the section header). `full` = {channel: {field: full-resolution plane}}. Positions are measured at
    full resolution and returned for the preview `step` (Geometry as plan())."""
    nom = _nominal_px(grid)
    row, col = _grid_cells(grid)
    at = {(row[f], col[f]): f for f in row}
    pairs = []
    for (r, c), fa in at.items():
        for hor, nb in ((True, (r, c + 1)), (False, (r + 1, c))):
            fb = at.get(nb)
            if fb is not None:
                pairs.append((fa, fb, hor))
    chans = [c for c in full if full[c]]
    jobs = [(fa, fb, hor, c) for fa, fb, hor in pairs for c in chans if fa in full[c] and fb in full[c]]

    def run(j):
        fa, fb, hor, c = j
        nominal = (nom[fb][0] - nom[fa][0]) if hor else (nom[fb][1] - nom[fa][1])
        if nominal <= 0 or nominal >= (full[c][fa].shape[1] if hor else full[c][fa].shape[0]) - 8:
            return j, (-2.0, 0.0, 0), nominal
        return j, measure_pair(full[c][fa], full[c][fb], hor, nominal), nominal

    res: Dict[tuple, dict] = {}
    with ThreadPoolExecutor(max_workers=max(1, min(6, os.cpu_count() or 2))) as ex:
        for (fa, fb, hor, c), m, nominal in ex.map(run, jobs):
            res.setdefault((fa, fb, hor), {"nominal": nominal, "per": {}})["per"][c] = m
    # accept rules (after Wholemount tile_placement): >= 2 channels agree within 3 px, or one channel NCC >= 0.8.
    # VisiView addition (2026-11-27, one acquisition: single-channel 488 MIPs reach NCC 0.8 in 1 of 24 joins, but the
    # measured shifts of all joins agree: along +2..+10 px): a DIRECTION MEDIAN from every join with NCC >= 0.3; a join
    # with NCC >= 0.5 that lies within 3 px of it is accepted, and every other join of that direction gets the median.
    # Only a direction without any join of NCC >= 0.3 keeps the stage step (said in the note).
    accepted, weak = {}, {}
    for k, v in res.items():
        good = [m for m in v["per"].values() if m[0] >= MIN_NCC_V3]
        if len(good) >= 2:
            al = np.array([g[1] for g in good]); ac = np.array([g[2] for g in good])
            if al.max() - al.min() <= AGREE_PX and ac.max() - ac.min() <= AGREE_PX:
                accepted[k] = (float(np.median(al)), float(np.median(ac)), max(g[0] for g in good))
                continue
        best = max(v["per"].values(), key=lambda m: m[0]) if v["per"] else (-2.0, 0.0, 0)
        if len(good) == 1 and best[0] >= MIN_NCC_SINGLE:
            accepted[k] = (float(best[1]), float(best[2]), best[0])
        elif best[0] >= MIN_NCC_WEAK:
            weak[k] = (float(best[1]), float(best[2]), best[0])
    med, med_src = {}, {}
    for hor in (True, False):
        pool = [v for k, v in list(accepted.items()) + list(weak.items()) if k[2] == hor]
        if pool:
            med[hor] = (float(np.median([a[0] for a in pool])), float(np.median([a[1] for a in pool])))
            med_src[hor] = len(pool)
    for k, v in weak.items():   # a weak join counts when it is good enough and agrees with its direction's median
        m = med.get(k[2])
        if m and v[2] >= MIN_NCC_V3 and abs(v[0] - m[0]) <= AGREE_PX and abs(v[1] - m[1]) <= AGREE_PX:
            accepted[k] = v
    fs = [t.f for t in grid.tiles]
    measured = bool(accepted) or bool(med)
    if measured:
        idx = {f: i for i, f in enumerate(fs)}
        sol = {}
        for axis in (0, 1):
            rows, rhs = [], []
            for k, v in res.items():
                fa, fb, hor = k
                al, ac = (accepted[k][:2] if k in accepted else med.get(hor, (0.0, 0.0)))
                d = (v["nominal"] + al, ac) if hor else (ac, v["nominal"] + al)
                rv = np.zeros(len(fs)); rv[idx[fb]] = 1; rv[idx[fa]] = -1
                rows.append(rv); rhs.append(d[axis])
            rv = np.zeros(len(fs)); rv[0] = 1; rows.append(rv); rhs.append(nom[fs[0]][axis])
            for f in fs:   # weak stage prior keeps unconstrained tiles in place (stitch_v3.solve_positions)
                rv = np.zeros(len(fs)); rv[idx[f]] = 1e-3; rows.append(rv); rhs.append(1e-3 * nom[f][axis])
            sol[axis] = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0]
        posf = {f: (float(sol[0][idx[f]]), float(sol[1][idx[f]])) for f in fs}
    else:
        posf = dict(nom)
    x0 = min(p[0] for p in posf.values()); y0 = min(p[1] for p in posf.values())
    th_full, tw_full = grid.tile_px
    th, tw = th_full // step, tw_full // step
    pos_exact = {f: ((x - x0) / step, (y - y0) / step) for f, (x, y) in posf.items()}
    pos = {f: (int(round(x)), int(round(y))) for f, (x, y) in pos_exact.items()}
    W = max(p[0] for p in pos.values()) + tw
    H = max(p[1] for p in pos.values()) + th
    n_ch = len(chans)
    dirs = "; ".join(f"{'horizontal' if h else 'vertical'} median {med[h][0]:+.0f}/{med[h][1]:+.0f} px from {med_src[h]} joins"
                     for h in (True, False) if h in med)
    no_dir = [("horizontal" if h else "vertical") for h in (True, False)
              if h not in med and any(k[2] == h for k in res)]
    note = (f"{len(fs)} tiles, step x{step}; " + (
        f"placement measured per join (full resolution): {len(accepted)}/{len(res)} joins accepted, the others get "
        f"their direction's median ({dirs})" + (f"; {', '.join(no_dir)}: stage step (nothing measurable)" if no_dir else "")
        if measured else "stage positions (no join could be measured)"))
    geo = Geometry(pos, (H, W), (th, tw), (2, 2), step, len(set(row.values())), len(set(col.values())), measured,
                   (med.get(True, (0.0,))[0], med.get(False, (0.0,))[0]), note)
    geo.boxes = {f: (x, y, x + tw, y + th) for f, (x, y) in pos.items()}
    geo.pos_exact = pos_exact
    geo.joins = {k: (k in accepted, max((m[0] for m in v["per"].values()), default=-2.0)) for k, v in res.items()}
    geo.join_detail = {k: {"nominal": v["nominal"], "per": {c: tuple(float(x) for x in m) for c, m in v["per"].items()},
                           "accepted": accepted.get(k)} for k, v in res.items()}
    return geo


# ---------------------------------------------------------------- intensity profiles (stitch_v3 + render_v3)

def _edge_band(t: np.ndarray, side: str, d0: int, d1: int) -> np.ndarray:
    if side == "left":
        return t[:, d0:d1]
    if side == "right":
        return t[:, t.shape[1] - d1:t.shape[1] - d0]
    if side == "top":
        return t[d0:d1, :]
    return t[t.shape[0] - d1:t.shape[0] - d0, :]


def _edge_profile(t: np.ndarray, side: str) -> np.ndarray:
    ref = float(_edge_band(t, side, 300, 400).mean()) + 1e-6
    return np.array([_edge_band(t, side, d, d + 10).mean() / ref for d in PROFILE_BINS])


def _fit_dip(profile: np.ndarray):
    """(stitch_v3.fit_dip) 1 - A exp(-d / lam): grid search lam, least squares A. Returns (A, lam)."""
    d = PROFILE_BINS + 5.0
    best = (np.inf, 0.0, 50.0)
    for lam in np.arange(10, 301, 5):
        e = np.exp(-d / lam)
        A = float(np.dot(1 - profile, e) / np.dot(e, e))
        err = float(((1 - A * e) - profile) ** 2 @ np.ones_like(d))
        if err < best[0]:
            best = (err, A, float(lam))
    return best[1], best[2]


def _dip_map(shape, A: float, lam: float, sides, step: int) -> np.ndarray:
    """(stitch_v3.dip_map) at preview resolution: distances in full-resolution px = (index + 0.5) * step."""
    h, w = shape
    m = np.ones(shape, np.float32)
    if A <= 0 or not sides:
        return m
    x = (np.arange(w, dtype=np.float32) + 0.5) * step
    y = (np.arange(h, dtype=np.float32) + 0.5) * step
    W, Hh = w * step, h * step
    f = lambda d: (1 - A * np.exp(-d / lam)).astype(np.float32)  # noqa: E731
    if "left" in sides:
        m *= f(x)[None, :]
    if "right" in sides:
        m *= f(W - x)[None, :]
    if "top" in sides:
        m *= f(y)[:, None]
    if "bottom" in sides:
        m *= f(Hh - y)[:, None]
    return m


def _otsu(v: np.ndarray) -> float:
    hist, edges = np.histogram(v, bins=256)
    p = hist.astype(np.float64) / max(1, hist.sum())
    w0 = np.cumsum(p); mu = np.cumsum(p * (edges[:-1] + edges[1:]) / 2)
    mt = mu[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        sb = (mt * w0 - mu) ** 2 / (w0 * (1 - w0))
    sb[~np.isfinite(sb)] = -1
    return float(edges[int(np.argmax(sb)) + 1])


def sides_of(grid: Grid) -> Dict[int, Dict[str, str]]:
    """Per field and image side: 'earlier' / 'later' (neighbour imaged before / after) or 'none' (render_v3)."""
    row, col = _grid_cells(grid)
    at = {(row[f], col[f]): f for f in row}
    rank = {f: i for i, f in enumerate(acquisition_order(grid))}
    out = {}
    for f in row:
        r, c = row[f], col[f]
        nb = {"left": at.get((r, c - 1)), "right": at.get((r, c + 1)), "top": at.get((r - 1, c)),
              "bottom": at.get((r + 1, c))}
        out[f] = {s: ("none" if g is None else ("earlier" if rank.get(g, g) < rank.get(f, f) else "later"))
                  for s, g in nb.items()}
    return out


def fit_profiles(grid: Grid, full: Dict[int, np.ndarray]) -> dict:
    """Shading + bleach profile of ONE channel from its full-resolution tiles (render_v3.fit_profiles, tissue = this
    channel above its Otsu threshold). Returns dict(offset, shading=(A, lam, A_unfloored), bleach=(...), n_edges)."""
    pool = np.concatenate([a[::16, ::16].ravel().astype(np.float32) for a in full.values()])
    off = float(np.percentile(pool, 0.1))
    thr = _otsu(pool)
    sd = sides_of(grid)
    P = {"earlier": [], "optics": []}
    for f, a in full.items():
        if f not in sd:
            continue
        for s, cls in sd[f].items():   # bands are read from `a` directly (no full-tile copy)
            band = _edge_band(a, s, 0, 400)
            if float((band > thr).mean()) < 0.9:
                continue
            prof = np.array([(_edge_band(a, s, d, d + 10).mean() - off) for d in PROFILE_BINS])
            ref = float(_edge_band(a, s, 300, 400).mean() - off)
            if ref <= 1e-6:
                continue
            P["earlier" if cls == "earlier" else "optics"].append(prof / ref)
    sh = np.mean(P["optics"], axis=0) if P["optics"] else np.ones(len(PROFILE_BINS))
    As, ls = _fit_dip(sh) if P["optics"] else (0.0, 50.0)
    if P["earlier"]:
        Ab, lb = _fit_dip(np.mean(P["earlier"], axis=0) / np.maximum(sh, 1e-3))
    else:
        Ab, lb = 0.0, 50.0
    return dict(offset=off, tissue_thr=thr,
                shading=(As if As >= FLOOR_SHADING else 0.0, ls, As),
                bleach=(Ab if Ab >= FLOOR_BLEACH else 0.0, lb, Ab),
                n_edges=(len(P["optics"]), len(P["earlier"])))


def even_tile(small: np.ndarray, f: int, prof: dict, sides: Dict[str, str], step: int) -> np.ndarray:
    """offset + (tile - offset) / (shading on all sides x bleach on the 'earlier' sides): intensity units kept."""
    As, ls, _ = prof["shading"]
    Ab, lb, _ = prof["bleach"]
    m = _dip_map(small.shape, As, ls, ("left", "right", "top", "bottom"), step)
    m *= _dip_map(small.shape, Ab, lb, tuple(s for s, c in sides.items() if c == "earlier"), step)
    off = prof["offset"]
    return off + (small.astype(np.float32) - off) / m


FLAT_MIN_TILES = 6     # retrospective flat field only from this many tiles (fewer: edge profiles)
FLAT_SMOOTH_UM = 20.0  # box radius of the flat-field smoothing (full resolution: ~120 px at 0.167 um/px)


def flat_field(smalls: Dict[int, np.ndarray], offset: float, step: int, px_um: float) -> np.ndarray:
    """illumination of the VisiView system is NOT a symmetric edge dip (one acquisition, 16
    tiles, MIP 488: left edge 0.93, bottom rows 1.07-1.08 of the interior; internal test), so the
    stitch_v3 edge profiles cannot model it. Retrospective flat field: median over tiles of (tile - offset) / its own
    median, box-smoothed, normalised to mean 1. Needs enough tiles with varied content (FLAT_MIN_TILES)."""
    norm = []
    for a in smalls.values():
        s = a.astype(np.float32) - offset
        m = float(np.median(s))
        if m > 1:
            norm.append(s / m)
    if len(norm) < FLAT_MIN_TILES:
        return None
    hh = min(a.shape[0] for a in norm); ww = min(a.shape[1] for a in norm)
    med = np.median(np.stack([a[:hh, :ww] for a in norm]), axis=0)
    r = max(2, int(round(FLAT_SMOOTH_UM / (px_um * step))))
    F = _box_blur(med, r)
    F = np.clip(F / float(F.mean()), 0.3, 3.0)
    return F


def composite_ordered(geo: Geometry, tiles: Dict[int, np.ndarray], order: List[int]) -> np.ndarray:
    """(stitch_v3.composite) earliest acquired tile on top, FEATHER_PX (full resolution) feather at its own border."""
    H, W = geo.size
    th, tw = geo.tile
    r = max(1.0, FEATHER_PX / geo.step)
    rx = np.minimum(np.arange(tw), np.arange(tw)[::-1]).astype(np.float32)
    ry = np.minimum(np.arange(th), np.arange(th)[::-1]).astype(np.float32)
    wmask = np.clip(np.minimum(rx[None, :], ry[:, None]) / r, 0, 1)
    canvas = np.zeros((H, W), np.float32)
    filled = np.zeros((H, W), bool)
    for f in reversed([f for f in order if f in tiles and f in geo.pos]):
        x, y = geo.pos[f]
        t = tiles[f][:th, :tw].astype(np.float32)
        h, w = t.shape
        c, m = canvas[y:y + h, x:x + w], filled[y:y + h, x:x + w]
        canvas[y:y + h, x:x + w] = np.where(m, wmask[:h, :w] * t + (1 - wmask[:h, :w]) * c, t)
        filled[y:y + h, x:x + w] = True
    return canvas


def owner_map(geo: Geometry, order: List[int]) -> np.ndarray:
    """(stitch_v3.owner_map) field on top at every preview pixel (earliest acquired wins); -1 = empty."""
    H, W = geo.size
    th, tw = geo.tile
    o = -np.ones((H, W), np.int32)
    for f in reversed([f for f in order if f in geo.pos]):
        x, y = geo.pos[f]
        o[y:y + th, x:x + tw] = f
    return o


def owner_middle(geo: Geometry) -> np.ndarray:
    """Field whose centre is nearest (max-norm, in tile units) at every preview pixel: the borders lie in the middles of
    the overlaps, where composite_middle passes from one tile to the other; -1 = empty."""
    H, W = geo.size
    th, tw = geo.tile
    best = np.full((H, W), np.inf, np.float32)
    o = -np.ones((H, W), np.int32)
    yy = (np.arange(th, dtype=np.float32) - th / 2.0) / th
    xx = (np.arange(tw, dtype=np.float32) - tw / 2.0) / tw
    dist = np.maximum(np.abs(yy)[:, None], np.abs(xx)[None, :])
    for f, (x, y) in geo.pos.items():
        h, w = min(th, H - y), min(tw, W - x)
        sub = best[y:y + h, x:x + w]
        m = dist[:h, :w] < sub
        sub[m] = dist[:h, :w][m]
        o[y:y + h, x:x + w][m] = f
    return o


def _poisson_neumann(div: np.ndarray) -> np.ndarray:
    """(stitch_v3) Solve lap(R) = div with Neumann borders (mirror extension + FFT)."""
    H, W = div.shape
    ext = np.block([[div, div[:, ::-1]], [div[::-1, :], div[::-1, ::-1]]])
    F = np.fft.fft2(ext)
    u = np.fft.fftfreq(2 * W)[None, :]
    v = np.fft.fftfreq(2 * H)[:, None]
    den = (2 * np.cos(2 * np.pi * u) - 2) + (2 * np.cos(2 * np.pi * v) - 2)
    den[0, 0] = 1.0
    F = F / den
    F[0, 0] = 0
    return np.real(np.fft.ifft2(F))[:H, :W]


def level_seams(img: np.ndarray, owner: np.ndarray, step: int, offset: float, tissue_thr: float,
                blur_px: int = 32, zone_px: int = 64) -> np.ndarray:
    """(stitch_v3.level_seams, distances in FULL-resolution px scaled by the preview step; offset removed first and
    added back) Removes brightness steps along tile borders, keeps all detail: low-frequency log image L, its gradients
    set to 0 within zone_px of every border between tiles, Poisson reconstruction R, image x exp(R - L) with the median
    over tissue = 0. Display only; afterwards seam numbers are no longer independent (judge by eye at 1:1)."""
    from PIL import Image
    H, W = img.shape
    k = 1 if step >= 4 else (2 if step >= 2 else 4)            # work at ~4x below full resolution, as stitch_v3
    h, w = H // k, W // k
    s = img[:h * k, :w * k].astype(np.float32) - offset
    c = s.reshape(h, k, w, k).mean(axis=(1, 3))
    oc = owner[:h * k:k, :w * k:k][:h, :w]
    tissue = c > (tissue_thr - offset)
    eps = 0.05 * (float(np.median(c[tissue])) if tissue.any() else 1.0) + 1e-3
    L = np.log(_box_blur(np.maximum(c, 0), max(1, blur_px // (step * k))) + eps)
    gx = np.zeros_like(L); gy = np.zeros_like(L)
    gx[:, :-1] = L[:, 1:] - L[:, :-1]
    gy[:-1, :] = L[1:, :] - L[:-1, :]
    b = np.zeros(oc.shape, bool)
    b[:, :-1] |= oc[:, 1:] != oc[:, :-1]
    b[:-1, :] |= oc[1:, :] != oc[:-1, :]
    b &= (oc >= 0)
    zone = _box_blur(b.astype(np.float32), max(1, zone_px // (step * k))) > 0
    gx[zone] = 0.0; gy[zone] = 0.0
    div = np.zeros_like(L)
    div[:, 0] = gx[:, 0]; div[:, 1:] = gx[:, 1:] - gx[:, :-1]
    div[0, :] += gy[0, :]; div[1:, :] += gy[1:, :] - gy[:-1, :]
    R = _poisson_neumann(div)
    D = R - L
    D -= float(np.median(D[tissue])) if tissue.any() else float(np.median(D))
    Dfull = np.asarray(Image.fromarray(D.astype(np.float32), mode="F").resize((w * k, h * k), Image.BILINEAR))
    out = img.astype(np.float32).copy()
    out[:h * k, :w * k] = offset + s * np.exp(Dfull)
    out[owner < 0] = 0.0
    return out


BLEND_PX = 128   # full resolution (Wholemount tile_placement default blend_px)


def composite_middle(geo: Geometry, grid: Grid, tiles: Dict[int, np.ndarray]) -> np.ndarray:
    """Wholemount 'measured' blending: in every overlap the weight passes from one tile to the other in the MIDDLE of the
    overlap over BLEND_PX (never more than the overlap); outside overlaps every pixel is a raw value. Brightness
    differences are spread over that width, not corrected."""
    H, W = geo.size
    th, tw = geo.tile
    row, col = _grid_cells(grid)
    at = {(row[f], col[f]): f for f in row}
    num = np.zeros((H, W), np.float32)
    den = np.zeros((H, W), np.float32)
    b = max(2.0, BLEND_PX / geo.step)
    for f, t in tiles.items():
        if f not in geo.pos:
            continue
        x, y = geo.pos[f]
        t = t[:th, :tw].astype(np.float32)
        h, w = t.shape
        wx = np.ones(w, np.float32)
        wy = np.ones(h, np.float32)
        r, c = row[f], col[f]
        for side, nb in (("left", (r, c - 1)), ("right", (r, c + 1)), ("top", (r - 1, c)), ("bottom", (r + 1, c))):
            g = at.get(nb)
            if g is None or g not in geo.pos:
                continue
            gx, gy = geo.pos[g]
            ov = {"left": gx + tw - x, "right": x + tw - gx, "top": gy + th - y, "bottom": y + th - gy}[side]
            if ov <= 0:
                continue
            bb = min(b, ov)
            n = w if side in ("left", "right") else h
            d = np.arange(n, dtype=np.float32) + 0.5                       # distance from this tile's own edge
            if side in ("right", "bottom"):
                d = d[::-1]
            ramp = np.clip((d - (ov / 2.0 - bb / 2.0)) / bb, 0.0, 1.0)
            if side in ("left", "right"):
                wx = np.minimum(wx, ramp)
            else:
                wy = np.minimum(wy, ramp)
        wm = np.maximum(wy[:, None] * wx[None, :], 1e-6)
        num[y:y + h, x:x + w] += t * wm
        den[y:y + h, x:x + w] += wm
    out = np.zeros_like(num)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def seam_steps(geo: Geometry, img: np.ndarray, order: List[int], offset: float = 0.0) -> List[float]:
    """|log| ratio of the mean 20-80 px (full resolution) on either side of each border between neighbours (only where
    the earlier tile is on top: its border is what the eye sees). Offset removed first."""
    d0, d1 = max(1, int(20 / geo.step)), max(2, int(80 / geo.step))
    th, tw = geo.tile
    out = []
    rank = {f: i for i, f in enumerate(order)}
    for (fa, fb, hor), (_acc, _n) in getattr(geo, "joins", {}).items():
        if fa not in geo.pos or fb not in geo.pos:
            continue
        e, l = (fa, fb) if rank.get(fa, 0) < rank.get(fb, 0) else (fb, fa)
        (xe, ye), (xl, yl) = geo.pos[e], geo.pos[l]
        if hor:
            xb = xe + tw if xe < xl else xe          # the earlier tile's border facing the later tile
            y0, y1 = max(ye, yl) + d1, min(ye, yl) + th - d1
            if y1 <= y0:
                continue
            a = img[y0:y1, max(0, xb - d1):xb - d0] if xe < xl else img[y0:y1, xb + d0:xb + d1]
            b = img[y0:y1, xb + d0:xb + d1] if xe < xl else img[y0:y1, max(0, xb - d1):xb - d0]
        else:
            yb = ye + th if ye < yl else ye
            x0, x1 = max(xe, xl) + d1, min(xe, xl) + tw - d1
            if x1 <= x0:
                continue
            a = img[max(0, yb - d1):yb - d0, x0:x1] if ye < yl else img[yb + d0:yb + d1, x0:x1]
            b = img[yb + d0:yb + d1, x0:x1] if ye < yl else img[max(0, yb - d1):yb - d0, x0:x1]
        ma, mb = float(a.mean()) - offset, float(b.mean()) - offset
        if a.size and b.size and ma > 1 and mb > 1:
            out.append(abs(math.log(ma / mb)))
    return out


def stitch_v3(grid: Grid, full: Dict[int, Dict[int, np.ndarray]], step: int, even: bool = True,
              geo: Optional[Geometry] = None):
    """Whole pipeline for the preview / export: -> (mosaics {channel: 2D}, geo, note). `full` = {channel: {field:
    full-resolution plane}}; `geo` = cached placement (same step) or None."""
    if geo is None:
        geo = plan_v3(grid, full, step)
    order = acquisition_order(grid)
    sd = sides_of(grid)
    mosaics, notes, steps_raw, steps_ev = {}, [], [], []
    for c, tl in full.items():
        smalls = {f: downsample(a, step) for f, a in tl.items()}
        raw = composite_middle(geo, grid, smalls)   # Wholemount blending (raw values); composite_ordered kept, unused
        if even and len(tl) > 1:
            prof = fit_profiles(grid, tl)
            F = flat_field(smalls, prof["offset"], step, grid.px_um[0])
            if F is not None:   # enough tiles: 2D flat field (VisiView illumination is asymmetric)
                off = prof["offset"]
                ev = {f: off + (s[:F.shape[0], :F.shape[1]].astype(np.float32) - off) / F for f, s in smalls.items()}
                how = f"flat field from {len(smalls)} tiles (range {F.min():.2f}-{F.max():.2f})"
            else:               # few tiles: the stitch_v3 edge profiles
                ev = {f: even_tile(s, f, prof, sd.get(f, {}), step) for f, s in smalls.items()}
                As, ls, As0 = prof["shading"]; Ab, lb, Ab0 = prof["bleach"]
                how = (f"edge shading A {As0:.3f}{'' if As else ' (below floor, not applied)'} lam {ls:.0f} px, bleach A "
                       f"{Ab0:.3f}{'' if Ab else ' (not applied)'}, edges {prof['n_edges'][0]}/{prof['n_edges'][1]}")
            mos = composite_middle(geo, grid, ev)
            mos = level_seams(mos, owner_middle(geo), step, prof["offset"], prof["tissue_thr"])
            sr, se = seam_steps(geo, raw, order, prof["offset"]), seam_steps(geo, mos, order, prof["offset"])
            steps_raw += sr; steps_ev += se
            notes.append(f"C{c}: {how}, seams levelled")
        else:
            mos = raw
        mosaics[c] = mos
    note = geo.note + "; blend in the middle of each overlap over 128 px (raw values)"   # geo.note is never changed (cached)
    if even:
        note += ("; EVEN TILES (display only; can over-correct where tiles differ in content, check at 1:1): "
                 + "; ".join(notes))
        if steps_raw:
            note += (f"; seam step median {100 * (math.exp(np.median(steps_raw)) - 1):.1f} % -> "
                     f"{100 * (math.exp(np.median(steps_ev)) - 1):.1f} % ({len(steps_ev)} borders; NOT independent: "
                     f"levelling removes exactly these steps - judge by eye at 1:1)")
    return mosaics, geo, note
