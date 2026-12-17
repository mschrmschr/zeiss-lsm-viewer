# file: closeups.py
"""Where do the 40x / 63x close-ups of a folder lie on its 2.5x / 10x / 20x overview? (2026-11-27)

The confocal files hold NO usable stage position for the close-ups (internal test:
Origin / Positions / Sample0X-Y are 0, or the same few um in unrelated folders), so two other sources are used:
  1. drawn markups: rectangles + labels ("1", "2" ...) drawn in Zen on an overview (LSM vector overlay;
     lsm_data.overlay_shapes), label n = close-up "Z<n>"
  2. image matching (the the cq1map tool idea, there with DAPI): each close-up's MIP is shrunk to the overview's pixel size and
     located by normalized cross-correlation (NCC) on the overview's MIP, summed over the laser channels both share.
     Check: peak NCC and its margin over the best peak outside the matched field (the cq1map tool: "clearly above the second peak").
No GUI imports; numpy only (env CQ1 has no scipy).
"""
from __future__ import annotations

import os
import re
from typing import Dict, List, Optional, Tuple

import numpy as np

import lsm_data as fd

LOW_OBJ = re.compile(r"(?i)\b(2\.5|5|10|20)x")
HIGH_OBJ = re.compile(r"(?i)\b(40|63)x")
ZNUM = re.compile(r"(?i)(?:^|[^a-z0-9])z\s?(\d{1,2})(?![0-9])")


def mip_by_slot(container: str, member: str, h: dict, tile: Optional[int] = None,
                all_slots: bool = False) -> Dict[int, np.ndarray]:
    """{laser slot 1-4: MIP over Z (float32)} of one file (tile m of a tile file, else the first). all_slots: also
    unresolved lasers (5-8) and transmitted light (9), for display (2026-11-28)."""
    nm, nt, nz, nc, y, x = fd.dims6(h)
    a = fd.STORE.get(container, member).planes.reshape(nm, nt, nz, nc, y, x)
    m = (tile or 1) - 1
    out = {}
    for i, ch in enumerate(h["channels"][:nc]):
        s = fd.slot_of(ch)
        if s in (1, 2, 3, 4) or (all_slots and s not in out):
            out[s] = a[m, 0, :, i].max(axis=0).astype(np.float32)
    return out


def stage_offsets(h: dict) -> Dict[int, Tuple[int, int]]:
    """{tile 1..n: (x, y) px} of a Zen tile file in the stored-position frame (top-left tile at 0, 0)."""
    pos = np.asarray(h["tile_positions_m"], float)[:, :2] * 1e6 / float(h["px"])
    xs = fd.TILE_X_SIGN * pos[:, 0]
    ys = pos[:, 1] if fd.TILE_Y_DOWN else -pos[:, 1]
    return {i + 1: (int(round(xs[i] - xs.min())), int(round(ys[i] - ys.min()))) for i in range(len(pos))}


def stage_frame_size(h: dict) -> Tuple[int, int]:
    """(height, width) px of the stored-position mosaic of a tile file."""
    _nm, _nt, _nz, _nc, y, x = fd.dims6(h)
    p = stage_offsets(h)
    return max(v[1] for v in p.values()) + y, max(v[0] for v in p.values()) + x


def stage_mosaic_by_slot(container: str, member: str, h: dict) -> Dict[int, np.ndarray]:
    """{laser slot: MIP mosaic} of a Zen tile file, tiles placed by their stored positions only (= Zen's own mosaics,
    internal test: residual 0 px). This is the frame of rectangles drawn on a tile file (2026-11-28,
    internal test: Zen's mosaics are exactly (n-1) x step + 512 px, step =
    position difference / pixel size, and every box fits inside; checked against Zen's mosaic by
    internal test).
    v1 of this function went through tile_scan.Grid / _nominal_px and gave a wrong mosaic (repeated tiles, boxes on
    black: internal test); v2 places the tiles directly:
    x = (pos_x - min pos_x) / px size, y likewise (x as stored, y down, = TILE_X_SIGN / TILE_Y_DOWN).
    v2 still reshaped the decoded array as (M, T, Z, C, Y, X), which garbles the tile contents of these files (positions
    right, tiles striped: internal test); v3 reads every tile through the browser's
    own index -> ref -> plane path (checked == direct read by internal test). `container` = the folder spec."""
    spec = container
    ds = fd.dataset(spec)
    p0 = stage_offsets(h)
    _nm, _nt, _nz, _nc, y, x = fd.dims6(h)
    W = max(p[0] for p in p0.values()) + x
    H = max(p[1] for p in p0.values()) + y
    tile_keys = {ki.s: k for k, ki in ds.keys.items() if ki.member == member and ki.s}
    out = {}
    for f, k in sorted(tile_keys.items()):        # later tiles on top (Zen's mosaics: no blending, checked 2026-11-27)
        t0 = min(ds.index[k])
        for s, zl in ds.index[k][t0].items():
            mip = np.max(np.stack([fd._read_plane(r) for _z, r in zl]), axis=0).astype(np.float32)
            if s not in out:
                out[s] = np.zeros((H, W), np.float32)
            px, py = p0[f]
            out[s][py:py + mip.shape[0], px:px + mip.shape[1]] = mip
    return out


def shrink(img: np.ndarray, factor: float) -> np.ndarray:
    """Area-average `img` by a (non-integer) factor >= 1."""
    h, w = img.shape
    nh, nw = max(1, int(round(h / factor))), max(1, int(round(w / factor)))
    ry = np.linspace(0, h, nh + 1).astype(int)
    rx = np.linspace(0, w, nw + 1).astype(int)
    a = np.add.reduceat(img.astype(np.float64), ry[:-1], axis=0) / np.diff(ry)[:, None]
    a = np.add.reduceat(a, rx[:-1], axis=1) / np.diff(rx)[None, :]
    return a.astype(np.float32)


def ncc_map(image: np.ndarray, templ: np.ndarray) -> np.ndarray:
    """Normalized cross-correlation of `templ` at every valid position of `image` (FFT + running sums)."""
    H, W = image.shape
    h, w = templ.shape
    t = templ.astype(np.float64) - templ.mean()
    tn = np.sqrt((t * t).sum())
    if tn == 0 or h > H or w > W:
        return np.full((max(1, H - h + 1), max(1, W - w + 1)), -1.0)
    im = image.astype(np.float64)
    sh = (H + h, W + w)
    corr = np.fft.irfft2(np.fft.rfft2(im, sh) * np.fft.rfft2(t[::-1, ::-1], sh), sh)[h - 1:H, w - 1:W]
    c1 = np.pad(im, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    c2 = np.pad(im * im, ((1, 0), (1, 0))).cumsum(0).cumsum(1)

    def box(c):
        return c[h:, w:] - c[:-h, w:] - c[h:, :-w] + c[:-h, :-w]
    s1, s2 = box(c1), box(c2)
    var = np.maximum(s2 - s1 * s1 / (h * w), 1e-12)
    return corr / (np.sqrt(var) * tn)


def locate(overview: Dict[int, np.ndarray], ov_px: float, close: Dict[int, np.ndarray], cu_px: float):
    """-> dict(x, y, w, h in overview px (top-left), ncc, second, margin, slots) or None."""
    slots = sorted(set(overview) & set(close))
    if not slots or not ov_px or not cu_px or cu_px >= ov_px:
        return None
    f = ov_px / cu_px
    total = None
    for s in slots:
        t = shrink(close[s], f)
        m = ncc_map(overview[s], t)
        total = m if total is None else total + m
    total /= len(slots)
    th, tw = t.shape
    iy, ix = np.unravel_index(int(np.argmax(total)), total.shape)
    best = float(total[iy, ix])
    other = total.copy()   # best peak outside the matched field (+- one field size)
    other[max(0, iy - th):iy + th + 1, max(0, ix - tw):ix + tw + 1] = -9
    second = float(other.max()) if np.any(other > -9) else -1.0
    return dict(x=int(ix), y=int(iy), w=tw, h=th, ncc=best, second=second, margin=best - second, slots=slots)


def highpass(a: np.ndarray, r: int = 3) -> np.ndarray:
    """Image minus its (2r+1)^2 box mean (removes brightness gradients; keeps nuclei-sized detail)."""
    k = 2 * r + 1
    c = np.pad(a.astype(np.float64), ((r + 1, r), (r + 1, r)), mode="edge").cumsum(0).cumsum(1)
    box = (c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]) / (k * k)
    return (a - box).astype(np.float32)


# Matching rule v2 (2026-11-27). Chosen EXPLORATORY on one folder against its drawn markups
# (internal test): the 40x / 63x images are rotated 180 deg against the 2.5x / 10x / 20x overview;
# DAPI (C1) alone, high-pass on both, gives clear peaks (median margin 0.33 vs <= 0.06 unrotated). Checked on the other
# folders with markups: internal test (results in the developer notes).
ROT90_K = 2


def locate_v2(overview: Dict[int, np.ndarray], ov_px: float, close: Dict[int, np.ndarray], cu_px: float):
    """Rule v2: close-up rotated by ROT90_K x 90 deg, shrunk to the overview's pixel size, DAPI (C1) only if both have it
    (else every shared laser channel), high-pass on both, NCC. Returns like locate() + 'chans'."""
    slots = [1] if (1 in overview and 1 in close) else sorted(set(overview) & set(close))
    if not slots or not ov_px or not cu_px or cu_px >= ov_px:
        return None
    o = {s: highpass(overview[s]) for s in slots}
    c = {s: highpass(shrink(np.rot90(close[s], ROT90_K), ov_px / cu_px)) for s in slots}
    r = locate(o, 1.0, c, 0.999999)
    if r:
        r["chans"] = "C1 DAPI" if slots == [1] else "+".join(f"C{s}" for s in slots)
    return r


def markup_boxes(container: str, member: str) -> Dict[str, Tuple[float, float, float, float]]:
    """Drawn rectangles with their label: {"1": (x0, y0, x1, y1)} in pixels of `member`. A rectangle takes the label
    that follows it in the overlay (Zen's order: rectangle, label, rectangle, label ...)."""
    # 2026-11-28 (internal test): some overlays hold zero-size
    # rectangles (a click without dragging) between a rectangle and its label, and one label number twice. Now:
    # rectangles under 2 px wide or high are ignored; a label takes the rectangle that contains its anchor point (the
    # first point), else the rectangle drawn just before it; a repeated label number becomes "3 (2nd box)".
    shapes = fd.overlay_shapes(container, member)
    rects, out, pending = [], {}, None
    for s in shapes:
        if s["type"] == "rectangle" and len(s["points"]) >= 2:
            (x0, y0), (x1, y1) = s["points"][:2]
            b = (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))
            if b[2] - b[0] >= 2 and b[3] - b[1] >= 2:
                rects.append(b)
                pending = b
    pending = None
    used = set()
    for s in shapes:
        if s["type"] == "rectangle" and len(s["points"]) >= 2:
            (x0, y0), (x1, y1) = s["points"][:2]
            b = (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))
            if b in rects:
                pending = b
        elif s["type"] == "label" and s["text"]:
            ax, ay = s["points"][0] if s["points"] else (None, None)
            inside = [b for b in rects if ax is not None and b[0] <= ax <= b[2] and b[1] <= ay <= b[3] and b not in used]
            b = inside[0] if inside else (pending if pending not in used else None)
            if b is None:
                continue
            lab = s["text"].strip()
            k, n = lab, 2
            while k in out:
                k = f"{lab} ({n}nd box)" if n == 2 else f"{lab} ({n}th box)"
                n += 1
            out[k] = b
            used.add(b)
    return out


def znum(name: str) -> Optional[str]:
    m = ZNUM.search(os.path.splitext(os.path.basename(name))[0])
    return m.group(1).lstrip("0") or "0" if m else None


# ----------------------------------------------------------------------------------------------------------------------
# Overview <-> close-up links of one folder (2026-11-28, user: "show the drawn rectangles in the browser first";
# "only have the other [image matching] as backup if they are missing"; "does the program automatically detect ...
# low magnification ... and closeups ... make montage")
#
# Rules (fixed before the check run internal test):
#   overview  = a file with drawn, labelled rectangles (its Zen vector overlay)
#   close-up  = a file of the same folder whose name has Z<n> (n = the label) and whose objective magnification is
#               higher than the overview's (from the objective text, else 40x / 63x in the file name)
#   several overviews in a folder (OV1 / OV2, A2 / B2, CNP / PLP ...): a close-up goes to the overview whose
#               distinguishing name words (words not in every overview's name) appear in the close-up's name; one that
#               matches none goes to the overview without distinguishing words, else to all (flagged "by name unsure")
#   siblings  = files of the same scan with the same image size (the stack beside its "_Maximum intensity projection",
#               "_markup(s)", "_LABELLED" copy): they get the same rectangles, marked "drawn on <file>"
#   backup    = no drawn rectangles in the folder: the low-magnification files (<= 20x) are overviews, the >= 40x files
#               close-ups; positions only on request by image matching (locate_v2), shown as an UNCONFIRMED GUESS
#               (7 of 165 right in internal test)
# ----------------------------------------------------------------------------------------------------------------------
_MAG = re.compile(r"(\d+(?:[.,]\d+)?)\s*x\s*/", re.I)
_NAME_MAG = re.compile(r"(?i)(?:^|[^0-9.,])(2[.,_]5|5|10|20|40|63|83)\s*x")
_STRIP = re.compile(r"(?i)(_maximum[ _]intensity[ _]projection|_markups?|_labelled|_withmarkups|_zstack| - kopie"
                    r"|_stitch|max intensity with markups for closeups)")
_WORD = re.compile(r"[a-z0-9]+")


def magnification(ki) -> Optional[float]:
    """Objective magnification: from the objective text of the header ('Plan-Apochromat 63x/1.40 Oil'), else from the
    file name ('63x', '2_5x'; '83x' read as 63x: a typo in two folders)."""
    m = _MAG.search(ki.objective or "")
    if m:
        return float(m.group(1).replace(",", "."))
    m = _NAME_MAG.search(os.path.basename(ki.member))
    if m:
        v = float(m.group(1).replace(",", ".").replace("_", "."))
        return 63.0 if v == 83 else v
    return None


_CLOSEUP_NUM = re.compile(r"(?i)close[ _-]?ups?[ _-]?(\d{1,2})(?![0-9])")
# words that only say what kind of copy a file is: not used to tell overviews apart
_STOP = {"kopie", "copy", "labelled", "markup", "markups", "withmarkups", "with", "for", "closeups", "closeup", "close",
         "ups", "maximum", "intensity", "projection", "projection2", "stitch", "max", "mit", "markierung", "notes",
         "marks", "scloseup", "zstack", "newscan"}
_ID = re.compile(r"^([a-z]+)(\d+)$")


def label_num(name: str) -> Optional[str]:
    """Close-up number of a file name: 'Z3' / 'z3' (closeups.znum), else 'Closeup 3', 'Closeup_3', 'Close up 3',
    'Closeup3' (2026-11-28: internal test)."""
    z = znum(name)
    if z is not None:
        return z
    m = _CLOSEUP_NUM.search(os.path.splitext(os.path.basename(name))[0])
    return (m.group(1).lstrip("0") or "0") if m else None


def _ids(words: set) -> Dict[str, set]:
    """ID-like words ('o9', 'ov1', 's3', 'd30') by their letters; Z / close-up numbers and magnifications left out."""
    out: Dict[str, set] = {}
    for w in words:
        m = _ID.match(w)
        if m and m.group(1) not in ("z", "closeup", "x"):
            out.setdefault(m.group(1), set()).add(m.group(2))
    return out


def _id_conflict(a: set, b: set) -> bool:
    """True if two names carry the same kind of ID with different numbers only (O2 vs O9, OV1 vs OV2)."""
    ia, ib = _ids(a), _ids(b)
    return any(ia[k].isdisjoint(ib[k]) for k in set(ia) & set(ib))


def _words(name: str) -> set:
    return set(_WORD.findall(os.path.splitext(os.path.basename(name))[0].lower())) - _STOP


def _scan_base(member: str) -> str:
    b = os.path.splitext(os.path.basename(member))[0]
    prev = None
    while prev != b:
        prev, b = b, _STRIP.sub("", b)
    return "".join(_WORD.findall(b.lower()))     # letters and digits only: Zen export names drop a "+" of the name


def _yx(ki) -> Tuple[int, int]:
    try:
        d = fd.dims6(ki.header)
        return int(d[4]), int(d[5])
    except Exception:
        return 0, 0


def folder_links(spec: str) -> dict:
    """Overview <-> close-up links of the opened folder `spec` (fd.build_source must have run). Reads only the file
    starts of the LSMs (drawn overlays), no image data. Returns
      overviews: {member: {"boxes": {label: (x0, y0, x1, y1) px}, "drawn_on": member, "source": "drawn" | "backup",
                           "closeups": {label: [member, ...]}, "mag": float, "keys": [browser keys]}}
      closeup_of: {member: [(overview member, label), ...]}
      unpaired_labels: [(overview member, label)],  unpaired_closeups: [member],  notes: [text]"""
    ds = fd.dataset(spec)
    files: Dict[str, object] = {}
    keys_of: Dict[str, list] = {}
    for k, ki in ds.keys.items():
        if ki.kind == "broken":
            continue
        files.setdefault(ki.member, ki)
        keys_of.setdefault(ki.member, []).append(k)
    mag = {m: magnification(ki) for m, ki in files.items()}
    drawn = {}
    for m in files:
        b = markup_boxes(ds.zip_path, m)
        if b:
            drawn[m] = b
    res = dict(overviews={}, closeup_of={}, unpaired_labels=[], unpaired_closeups=[], notes=[])
    if drawn:
        ovs = list(drawn)
        common = set.intersection(*[_words(o) for o in ovs]) if len(ovs) > 1 else _words(ovs[0])
        dist = {o: _words(o) - common for o in ovs}
        for o in ovs:
            res["overviews"][o] = dict(boxes=drawn[o], drawn_on=o, source="drawn", closeups={}, mag=mag[o],
                                       keys=keys_of[o])
        # close-up candidates: Z number + higher magnification than every overview it could belong to
        for m, ki in files.items():
            z = label_num(m)
            if z is None or m in drawn:
                continue
            w = _words(m)
            cands = [o for o in ovs if not _id_conflict(w, _words(o))]
            hits = [o for o in cands if dist[o] & w]
            unsure = False
            if not hits:
                plain = [o for o in cands if not dist[o]]
                hits, unsure = (plain, False) if len(plain) == 1 else (cands, len(cands) > 1)
            def higher(o):
                if mag[m] is not None and mag[o] is not None:
                    return mag[m] > mag[o]
                return False      # magnification unknown (no objective text, none in the name): not linked
            hits = [o for o in hits if z in drawn[o] and higher(o)]
            if not hits:
                if (mag[m] or 0) >= 40:
                    res["unpaired_closeups"].append(m)
                continue
            for o in hits:
                res["overviews"][o]["closeups"].setdefault(z, []).append(m)
                res["closeup_of"].setdefault(m, []).append((o, z))
            if unsure:
                res["notes"].append(f"{os.path.basename(m)}: overview by name unsure, linked to all {len(hits)}")
        for o in ovs:
            for z in drawn[o]:
                if z not in res["overviews"][o]["closeups"]:
                    res["unpaired_labels"].append((o, z))
        # siblings of each overview: same scan, same image size -> same rectangles
        for o in ovs:
            base, size = _scan_base(o), _yx(files[o])
            for m, ki in files.items():
                if m in res["overviews"] or m in res["closeup_of"] or ki.kind in ("tiles", "RGB export"):
                    continue
                if _scan_base(m) == base and _yx(ki) == size and size != (0, 0):
                    res["overviews"][m] = dict(boxes=drawn[o], drawn_on=o, source="drawn",
                                               closeups=res["overviews"][o]["closeups"], mag=mag[m], keys=keys_of[m])
        # rectangles drawn on a RAW TILE file (2026-11-28, internal test): their frame is the
        # stored-position mosaic of the tiles; the Zen mosaic of the same folder with exactly that size shows them on the
        # tissue (the 3 tile files concerned store image data for only their first 2 pages, see lsm_data._blank_missing). Such mosaics get the same rectangles ("frame
        # partner"); the tile file keeps them but they are drawn only on the partner.
        for o in ovs:
            try:
                if fd.dims6(files[o].header)[0] <= 1 or not files[o].header.get("tile_positions_m"):
                    continue
                frame = stage_frame_size(files[o].header)
            except Exception:
                continue
            for m, ki in files.items():
                if m in res["overviews"] or m in res["closeup_of"] or ki.kind not in ("mosaic", "MIP export", "stack"):
                    continue
                if _yx(ki) == frame:
                    res["overviews"][m] = dict(boxes=drawn[o], drawn_on=o, source="drawn", frame_partner=True,
                                               closeups=res["overviews"][o]["closeups"], mag=mag[m], keys=keys_of[m])
            res["overviews"][o]["partners"] = [m for m, v in res["overviews"].items()
                                               if v.get("frame_partner") and v["drawn_on"] == o]
    else:
        lows = [m for m in files if mag[m] is not None and mag[m] <= 20 and files[m].kind != "RGB export"]
        highs = [m for m in files if (mag[m] or 0) >= 40 and files[m].kind != "RGB export"]
        if lows and highs:
            for o in lows:
                cl: Dict[str, list] = {}
                for m in highs:
                    if not _id_conflict(_words(m), _words(o)):
                        cl.setdefault(label_num(m) or os.path.splitext(os.path.basename(m))[0], []).append(m)
                        res["closeup_of"].setdefault(m, []).append((o, label_num(m) or
                                                                    os.path.splitext(os.path.basename(m))[0]))
                res["overviews"][o] = dict(boxes={}, drawn_on="", source="backup", mag=mag[o], keys=keys_of[o],
                                           closeups=cl)
            res["notes"].append("no drawn rectangles in this folder: overview / close-ups only by magnification; "
                                "positions = image-matching guess on request (unconfirmed)")
    return res


SLOT_RGB = {1: (0.24, 0.35, 1.0), 2: (0.0, 1.0, 0.0), 3: (1.0, 0.0, 1.0), 4: (0.0, 0.9, 0.9)}   # browser defaults
BOX_COLOR = (1.0, 0.85, 0.0)      # drawn in Zen
GUESS_COLOR = (1.0, 0.45, 0.0)    # image-matching guess (backup)


def display_rgb(planes: Dict[int, np.ndarray]) -> np.ndarray:
    """Display copy: each channel stretched 0.5-99.95 % on its own, channels combined by maximum (user 2026-11-27:
    the first figures were heavily saturated)."""
    out = None
    for s, img in planes.items():
        lo, hi = np.percentile(img, [0.5, 99.95])
        n = np.clip((img.astype(np.float32) - lo) / max(float(hi - lo), 1e-6), 0, 1)
        c = n[..., None] * np.array(SLOT_RGB.get(s, (0.7, 0.7, 0.7)), np.float32)[None, None]
        out = c if out is None else np.maximum(out, c)
    return out


def _nice(v: float) -> float:
    e = 10 ** np.floor(np.log10(v))
    return min((1, 2, 5, 10), key=lambda k: abs(k * e - v)) * e


def _bar(ax, shape, um_px, color="white"):
    """Scale bar: always bottom-right, 4 % in from the edges (user: same corner in every panel, never auto-placed)."""
    h, w = shape[:2]
    if not um_px or not 0.01 <= um_px <= 100:     # implausible stored size (a Zen gallery export: 2e-17 m/px): no bar
        return
    L = _nice(w * um_px / 5)
    px = L / um_px
    x1, y = w * 0.96, h * 0.95
    ax.plot([x1 - px, x1], [y, y], color=color, lw=2.5, solid_capstyle="butt")
    ax.text(x1 - px / 2, y - h * 0.015, f"{L:g} µm", color=color, fontsize=7, ha="center", va="bottom")


def make_montage(spec: str, overview: str, links: dict, out_png: str, guesses: Optional[dict] = None) -> str:
    """Overview (MIP, drawn rectangles + labels) as panel a, then one panel per linked close-up (MIP; the Zen MIP export
    if there is one, else the stack's MIP over Z), in label order. Writes `out_png` and `<out_png>.txt` (legend with the
    source files). `guesses` = {label: (x0, y0, x1, y1)} from image matching (backup only). Returns the legend text."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.patches import Rectangle
    ds = fd.dataset(spec)
    kinds = {ki.member: ki for ki in ds.keys.values()}
    ov = links["overviews"][overview]
    # user 2026-11-28: "not the MIP exports, only the raw, we can make our own MIP": the overview image comes from a raw
    # file of the same scan and size (a sibling with the same rectangles) when there is one; close-ups from the raw
    # stack (preferred(): stack first); a Zen MIP export only when the folder has no raw file for it (said in the legend)
    # rank: raw stack / plane first; for boxes drawn on a raw tile file its frame partner (Zen mosaic of the same size;
    # a Z-stack mosaic before a MIP export); the tile file itself last (its boxes cannot be drawn on one tile)
    sibs = ([m for m, v in links["overviews"].items() if v["boxes"] == ov["boxes"]] if ov["boxes"]    # copies of one
            else [overview])                                     # drawing carry identical rectangles (incl. "Kopie")

    def rank(m):
        k = kinds[m]
        if k.kind == "tiles" or fd.dims6(k.header)[0] > 1:
            return 9
        r = {"stack": 0, "image": 1, "mosaic": 2, "MIP export": 4}.get(k.kind, 5)
        return r - (1 if r == 4 and fd.dims6(k.header)[2] > 1 else 0)     # a "MIP export" name holding a Z stack
    ordered = sorted(sibs, key=lambda m: (rank(m), m.lower()))
    cands = [m for m in ordered if rank(m) < 9] or ordered
    shown_o = first_complete(ds.zip_path, cands) if cands else overview   # an incomplete file only if no other
    ki_o = kinds[shown_o]
    is_tiles = fd.dims6(ki_o.header)[0] > 1
    # 2026-11-28: rectangles drawn on a RAW TILE file (3 overviews) are in a frame not resolved: the stored-position
    # mosaic (stage_mosaic_by_slot) showed repeated tiles and the boxes on black (internal test
    # montage_tiles_2_stage_mosaic_rejected.png). No overview panel and no boxes for these until that is solved (open item).
    o_mip = {} if is_tiles else mip_by_slot(ds.zip_path, shown_o, ki_o.header, all_slots=True)
    o_px = ki_o.voxel[2] if ki_o.voxel else None
    boxes = dict(ov["boxes"]) if ov["boxes"] else {}
    shown_boxes, color = (boxes, BOX_COLOR) if boxes else (guesses or {}, GUESS_COLOR)
    order = sorted(ov["closeups"], key=lambda s: (int(s) if str(s).isdigit() else 999, str(s)))
    panels = []
    for lab in order:
        ms = [m for m in ov["closeups"][lab] if kinds[m].kind != "RGB export"]
        if not ms:
            continue
        order_m = preferred(ms, {k: v.kind for k, v in kinds.items()})                    # raw stack first
        panels.append((lab, first_complete(ds.zip_path, order_m)))
    n = len(panels)
    cols = min(4, max(1, n))
    rows = int(np.ceil(n / cols)) if n else 0
    W = max(3.0 * cols if n else 6.0, 6.0)
    leg_in = 0.115 * (n + 8) + 0.15          # legend: one line per panel + ~8 wrapped lines, 6.5 pt
    if o_mip:      # overview row as tall as the image needs at full width (no empty bands; user: compact figures)
        _a = next(iter(o_mip.values()))
        ov_h = float(min(W * 0.9, max(2.0, W * _a.shape[0] / _a.shape[1])))
    else:
        ov_h = 1.5
    H = ov_h + 3.0 * rows + leg_in + 0.3
    fig = Figure(figsize=(W, H), facecolor="white")
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(1 + rows, cols, height_ratios=[ov_h] + [3.0] * rows,
                          left=0.01, right=0.99, top=1 - 0.3 / H, bottom=leg_in / H, hspace=0.12, wspace=0.03)
    a = fig.add_subplot(gs[0, :])
    a.set_axis_off()
    if is_tiles:
        a.text(0.5, 0.5, "overview is a raw tile file: the frame of its drawn rectangles is not resolved yet,\n"
               "so they are not drawn. Open the file in the browser and press s for the stitched view.",
               ha="center", va="center", fontsize=9, transform=a.transAxes)
        shown_boxes, img = {}, np.zeros((10, 10, 3))
    else:
        img = display_rgb(o_mip)
        a.imshow(img, interpolation="nearest")
    for lab, (x0, y0, x1, y1) in shown_boxes.items():
        a.add_patch(Rectangle((x0 - 0.5, y0 - 0.5), x1 - x0, y1 - y0, fill=False, ec=color, lw=1.2,
                              ls="-" if boxes else "--"))
        a.text(x0 - 0.5, y0 - 2, f"{show_label(lab)}" + ("" if boxes else "?"), color=color, fontsize=8, va="bottom",
               fontweight="bold")
    if not is_tiles:
        _bar(a, img.shape, o_px)
    a.set_title(f"a  overview {os.path.basename(shown_o)}  ({ov['mag']:g}x)" if ov.get("mag") else
                f"a  overview {os.path.basename(shown_o)}", fontsize=8, loc="left")
    letters = "bcdefghijklmnopqrstuvwxyz"
    used = []
    for j, (lab, m) in enumerate(panels):
        ki = kinds[m]
        ax = fig.add_subplot(gs[1 + j // cols, j % cols])
        try:
            cm = mip_by_slot(ds.zip_path, m, ki.header, all_slots=True)
            ci = display_rgb(cm)
            ax.imshow(ci, interpolation="nearest")
            _bar(ax, ci.shape, ki.voxel[2] if ki.voxel else None)
            used.append((letters[j], lab, m, ki))
        except Exception as e:      # unreadable file: say so in the panel
            ax.text(0.5, 0.5, f"cannot read:\n{type(e).__name__}", ha="center", va="center", fontsize=7,
                    transform=ax.transAxes)
        ax.set_axis_off()
        mg = magnification(ki)
        ax.set_title(f"{letters[j % len(letters)]}  {show_label(lab)}  {mg:g}x" if mg else f"{letters[j]}  {show_label(lab)}", fontsize=8,
                     loc="left")
    chans = ", ".join(f"C{s}" for s in sorted(o_mip))
    legend = [f"Overview and close-ups of {ds.zip_path}" + (f" :: {ds.folder}" if ds.folder else ""),
              f"a: {os.path.basename(shown_o)} ({ki_o.kind}"
              + (", Zen MIP export: no raw file of this scan in the folder" if ki_o.kind == "MIP export"
                 and not links["overviews"].get(shown_o, {}).get("frame_partner") else "")
              + (", Zen's mosaic of the tile scan the rectangles were drawn on (same frame: the tiles placed by their "
                 "stored positions), "
                 "checked against the stored tiles" if links["overviews"].get(shown_o, {}).get("frame_partner")
                 else "")
              + f"), maximum projection over Z made here, channels {chans}" + _missing_txt(ds.zip_path, shown_o)
              + (f", raw tile file ({fd.dims6(ki_o.header)[0]} tiles): frame of the drawn rectangles not resolved, "
                 "overview and rectangles NOT shown" if is_tiles else "")
              + (f"; rectangles drawn in Zen on {os.path.basename(ov['drawn_on'])} (yellow, label = close-up Z number)"
                 if boxes else "; NO rectangles drawn in Zen: dashed orange = image-matching GUESS, unconfirmed "
                               "(7 of 165 right in a held-out test)" if guesses else
                               "; no rectangles drawn in Zen, no positions")]
    for let, lab, m, ki in used:
        legend.append(f"{let}: {show_label(lab)} = {os.path.basename(m)}{_missing_txt(ds.zip_path, m)} ("
                      + ("Zen MIP export: no raw stack in the folder" if ki.kind == "MIP export" else ki.kind)
                      + f", {ki.objective or 'objective not stored'}, "
                      f"{ki.voxel[2]:.3f} µm/px)" if ki.voxel else f"{let}: {show_label(lab)} = {os.path.basename(m)}")
    legend.append("Display: each channel stretched 0.5-99.95 % on its own, channels combined by maximum "
                  "(C1 405 blue, C2 488 green, C3 561 magenta, C4 633 cyan, laser not known grey). Close-ups shown as stored: their "
                  "orientation against the overview is not stored and differs between folders (180° in some). "
                  "Scale bars bottom right. Made by closeups.py make_montage of the "
                  "zeiss-lsm-viewer.")
    unp = [z for o, z in links["unpaired_labels"] if o in (overview, ov["drawn_on"])]
    if unp:
        legend.append("Drawn labels without a close-up file: " + ", ".join(f"Z{z}" for z in unp))
    fig.text(0.01, 0.003, "\n".join(_wrap(legend, int(W * 21))), fontsize=6.5, va="bottom", ha="left")
    fig.savefig(out_png, dpi=150)
    txt = "\n".join(legend)
    open(os.path.splitext(out_png)[0] + "_legend.txt", "w", encoding="utf-8").write(txt + "\n")
    return txt


def guess_positions(spec: str, overview: str, links: dict) -> Dict[str, Tuple[int, int, int, int]]:
    """BACKUP only (no drawn rectangles): where each linked close-up may lie on the overview, by image matching rule v2
    (locate_v2). UNCONFIRMED: 7 of 165 right in internal test {label: (x0, y0, x1, y1) px}."""
    ds = fd.dataset(spec)
    kinds = {ki.member: ki for ki in ds.keys.values()}
    ki_o = kinds[overview]
    if not ki_o.voxel:
        return {}
    o = (stage_mosaic_by_slot(spec, overview, ki_o.header) if fd.dims6(ki_o.header)[0] > 1
         else mip_by_slot(ds.zip_path, overview, ki_o.header))
    out = {}
    for lab, ms in links["overviews"][overview]["closeups"].items():
        cand = [m for m in preferred(ms, {k: v.kind for k, v in kinds.items()})
                if kinds[m].kind != "RGB export" and kinds[m].voxel and fd.dims6(kinds[m].header)[0] == 1]
        if not cand:
            continue
        m = cand[0]
        r = locate_v2(o, ki_o.voxel[2], mip_by_slot(ds.zip_path, m, kinds[m].header), kinds[m].voxel[2])
        if r:
            out[lab] = (r["x"], r["y"], r["x"] + r["w"], r["y"] + r["h"])
    return out


def show_label(lab: str) -> str:
    return f"Z{lab}" if str(lab)[:1].isdigit() else str(lab)


def _wrap(lines: List[str], width: int) -> List[str]:
    import textwrap
    out = []
    for ln in lines:
        out += textwrap.wrap(ln, width) or [""]
    return out


def _missing_txt(container: str, member: str) -> str:
    m = fd.MISSING.get((container, member))
    return (f" [INCOMPLETE FILE: image data for only {m[1] - m[0]} of {m[1]} planes, projection of the stored "
            "planes]") if m else ""


def first_complete(container: str, members: List[str]) -> str:
    """The first of `members` (already ordered by preference) whose file holds all its planes (reads them in turn;
    lsm_data._blank_missing); the first one if none does."""
    for m in members:
        try:
            if not fd.STORE.get(container, m).missing:
                return m
        except Exception:
            continue
    return members[0]


def preferred(members: List[str], files_kind: Dict[str, str]) -> List[str]:
    """Order close-up files for opening: raw stack first, then the Zen MIP export, CZI, RGB export last."""
    rank = {"stack": 0, "image": 1, "mosaic": 2, "MIP export": 3, "CZI": 4, "RGB export": 9}
    return sorted(members, key=lambda m: (rank.get(files_kind.get(m, ""), 5), m.lower()))

