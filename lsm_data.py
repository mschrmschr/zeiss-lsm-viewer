# file: lsm_data.py
"""Data layer of the Zeiss LSM viewer: Zeiss LSM / CZI files and Zen RGB TIFF exports, inside zip archives or in plain
folders. No GUI imports. Same interface as the data layer of the CQ1 viewer, so the GUI works with few changes:

    Index = {(well, field): {T: {C: [(Z, ref), ...]}}}

Here
    dataset spec = "<zip path>::<folder inside the zip>"  or  "<plain folder>"  (a folder that directly holds images)
    well  = 1 (one folder = one group)
    field = one image file, numbered in name order; a Zen tile scan ("Markups", axis M) gives one field per tile
    T     = time point of the file (1 almost everywhere)
    C     = LASER SLOT, the same in every file of every folder: C1 = 405, C2 = 488, C3 = 561, C4 = 633 nm;
            C5.. = channels whose laser could not be resolved (stored channel order), C9 = transmitted light,
            C11-C13 = R, G, B of RGB exports. The file's own (stored) channel is carried in the ref.
            Why: the stored order differs between files (one folder: track 1 = 633+405; another folder's 63x: track 1 = 633+488), so a stored-
            order C would put one file's DAPI range on another file's NF when the contrast is locked.
    Z     = plane
    ref   = "<zip or folder>::<member> [plane <n>]", n = flat index into the decoded file array (M, T, Z, C, Y, X):
            n = ((m * nT + t) * nZ + z) * nC + c   (all 0-based, c = stored channel)

Read cost: every image member is deflate-compressed in the zips (checked 2026-11-27, internal test), so the unit
of reading is the WHOLE member: inflated + decoded once into one numpy array (the raw bytes are dropped), kept in a RAM
LRU (MemberStore). Measured: 793 MB LSM (94 x 4 x 1024 x 1024 uint16) read + inflated in 3.5 s from a network share.
Headers (axes, shape, pixel size, lasers) are read from the zip stream (no full read where the format allows it) and
remembered on this computer (%LOCALAPPDATA%\\zeiss-lsm-viewer\\member_info).

Channel -> laser (LSM and, since 2026-11-28, CZI): the "track rule" (see laser_assignment, czi_assignment). The stain is
never in the file: it comes from the file name, else the folder path (name_channels.stains_from_name, copied from an earlier figure tool); the source is shown.
"""
from __future__ import annotations

import hashlib
import io
import itertools
import json
import math
import os
import re
import threading
import warnings
import zipfile
from collections import OrderedDict, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field as dc_field
from typing import Dict, List, Optional, Tuple

import numpy as np
from tifffile import TiffFile

from name_channels import stains_from_name

# ----------------------------
# Performance profile (env ZEISS_LITE=1, ZEISS_STORE_MB=<MB>)
# ----------------------------


def system_memory_mb():
    """(total, available) physical RAM in MB, or None (non-Windows)."""
    try:
        import ctypes

        class _MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                        ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                        ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                        ("sullAvailExtendedVirtual", ctypes.c_ulonglong)]
        m = _MS()
        m.dwLength = ctypes.sizeof(_MS)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullTotalPhys / 2 ** 20, m.ullAvailPhys / 2 ** 20
    except Exception:
        return None


_MEM = system_memory_mb()
LITE = (os.environ.get("ZEISS_LITE", "") not in ("", "0")
        or (_MEM is not None and _MEM[0] < 8192)
        or (os.cpu_count() or 4) <= 2)


def _default_store_mb() -> int:
    """RAM for decoded files: the largest is ~800 MB. Default 30 % of the free RAM, 1-16 GB (lite <= 2 GB)."""
    env = os.environ.get("ZEISS_STORE_MB", "")
    if env.isdigit():
        return int(env)
    if _MEM is None:
        return 1024 if LITE else 4096
    return int(max(1024, min(2048 if LITE else 16384, 0.3 * _MEM[1])))


CACHE_MB = _default_store_mb()
IO_THREADS = 2 if LITE else 6
MIP_CACHE_MB = 512 if LITE else 2048


def profile_text() -> str:
    return f"{'lite' if LITE else 'standard'} profile: RAM for decoded files {CACHE_MB} MB, {IO_THREADS} read threads"


Index = Dict[Tuple[int, int], Dict[int, Dict[int, List[Tuple[int, str]]]]]

ZIP_SEP = "::"
IMG_EXT = (".lsm", ".czi", ".tif", ".tiff")
NOTE_SKIP = re.compile(r"(?i)tileconfiguration|robocopy|desktop\.ini|thumbs")
SKIP_DIRS = re.compile(r"(?i)^(backups?|_.*)$")      # folders not listed by list_datasets (backups, _montage_*)

# laser slots (module docstring); 546 in names = the 561 laser
SLOT_OF_LASER = {405: 1, 488: 2, 561: 3, 633: 4}
LASER_OF_SLOT = {v: k for k, v in SLOT_OF_LASER.items()}
SLOT_UNRESOLVED0 = 5          # C5 + stored channel index
SLOT_TL = 9                   # transmitted light (empty emission window)
SLOT_RGB = {0: 11, 1: 12, 2: 13}

_LOCAL = os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "zeiss-lsm-viewer")
INFO_DIR = os.path.join(_LOCAL, "member_info")
THUMB_DIR = os.path.join(_LOCAL, "thumbs")
THUMB_PX = 256
THUMB_MAX_MB = int(os.environ.get("ZEISS_THUMB_MB", "2000") or 2000)
_LOCAL_OFF = os.environ.get("ZEISS_LOCAL_CACHE", "").lower() == "off"
HEADER_VERSION = 3            # bump when header() changes what it stores (old cached headers are then re-read)
CZI_RULE = 2                  # 2026-11-28 track rule for CZI: cached CZI headers without this number are re-read


# ----------------------------
# Specs and listings
# ----------------------------

def make_spec(container: str, folder: Optional[str]) -> str:
    """container = zip path or plain folder; folder = folder inside the zip (None / "" for a plain folder)."""
    if container.lower().endswith(".zip"):
        return f"{os.path.normpath(container)}{ZIP_SEP}{folder or ''}"
    return os.path.normpath(container)


def parse_spec(spec: str) -> Tuple[str, Optional[str]]:
    """'<zip>::<folder>' -> (zip, folder); '<zip>' -> (zip, None); '<plain folder>' -> (folder, None)."""
    spec = (spec or "").strip().strip('"')
    if ZIP_SEP in spec:
        z, f = spec.split(ZIP_SEP, 1)
        return os.path.normpath(z), f.strip("/")
    return (os.path.normpath(spec) if spec else ""), None


def _is_zip(container: str) -> bool:
    return container.lower().endswith(".zip")


def _plain_images(folder: str) -> List[str]:
    try:
        return sorted((f for f in os.listdir(folder) if f.lower().endswith(IMG_EXT)
                       and os.path.isfile(os.path.join(folder, f))), key=str.lower)   # same order as zip folders
    except OSError:
        return []


def is_spec(spec: str) -> bool:
    """True for '<zip>::<folder>' of an existing zip, or a plain folder that directly holds image files."""
    z, f = parse_spec(spec)
    if f is not None:
        return os.path.isfile(z)
    return bool(z) and os.path.isdir(z) and bool(_plain_images(z))


def ref_of(container: str, member: str, plane: int) -> str:
    return f"{container}{ZIP_SEP}{member} [plane {plane}]"


_REF_RE = re.compile(r"^(?P<zip>.*?)::(?P<member>.*) \[plane (?P<page>\d+)\]$")


def parse_ref(ref: str) -> Tuple[str, str, int]:
    """-> (zip or folder, member, flat plane index); see the module docstring for the index."""
    m = _REF_RE.match(ref)
    if not m:
        raise ValueError(f"not a Zeiss LSM viewer plane ref: {ref}")
    return m.group("zip"), m.group("member"), int(m.group("page"))


def _zip_image_folders(zf: zipfile.ZipFile) -> Dict[str, Tuple[int, int]]:
    out: Dict[str, List[int]] = {}
    for i in zf.infolist():
        if i.is_dir() or not i.filename.lower().endswith(IMG_EXT):
            continue
        e = out.setdefault(os.path.dirname(i.filename), [0, 0])
        e[0] += 1
        e[1] += i.file_size
    return {k: (v[0], v[1]) for k, v in out.items()}


def list_datasets(path: str) -> List[Tuple[str, str]]:
    """Datasets under `path` (a folder with zips and / or image folders, one zip, or one image folder):
    [(spec, one-line summary)], zips first. Reads only zip directories and folder listings, no image data."""
    path = (path or "").strip().strip('"')
    out = []
    if os.path.isfile(path) and _is_zip(path):
        zips, plain_root = [path], None
    else:
        zips = sorted(os.path.join(path, f) for f in os.listdir(path) if f.lower().endswith(".zip"))
        plain_root = path
    for z in zips:
        try:
            zf = _zip_master(z)   # parsed once per session (speed-up 2026-11-27)
            for d, (n, b) in sorted(_zip_image_folders(zf).items()):
                out.append((make_spec(z, d), f"{os.path.basename(z)} :: {d or '(zip root)'}   "
                                             f"{n} images, {b / 1e9:.2f} GB"))
        except (OSError, zipfile.BadZipFile) as e:
            out.append(("", f"{os.path.basename(z)}: cannot be read ({e})"))
    if plain_root:
        for dirpath, dirnames, filenames in os.walk(plain_root):
            dirnames[:] = sorted(d for d in dirnames if not SKIP_DIRS.match(d))
            imgs = [f for f in filenames if f.lower().endswith(IMG_EXT)]
            if imgs:
                b = sum(os.path.getsize(os.path.join(dirpath, f)) for f in imgs)
                rel = os.path.relpath(dirpath, plain_root)
                out.append((make_spec(dirpath, None), f"(folder) {rel}   {len(imgs)} images, {b / 1e9:.2f} GB"))
    return out


# ----------------------------
# Opening members (zip stream or plain file)
# ----------------------------

_TLS = threading.local()


_MASTERS: Dict[str, Tuple[tuple, zipfile.ZipFile]] = {}
_MASTER_LOCK = threading.Lock()


def _zip_master(zip_path: str) -> zipfile.ZipFile:
    """The zip's table of contents, parsed ONCE per session (and again only when the zip changes on disk).
    Speed-up 2026-11-27 (internal test): opening a large zip's directory costs 2-5 s on a network share, and the first
    version opened it again in every new worker thread (folder open, stitched view, all-images sheet)."""
    st = os.stat(zip_path)
    key = (st.st_size, int(st.st_mtime))
    with _MASTER_LOCK:
        hit = _MASTERS.get(zip_path)
        if hit is None or hit[0] != key:
            hit = _MASTERS[zip_path] = (key, zipfile.ZipFile(zip_path))
        return hit[1]


def _zip_handle(zip_path: str) -> zipfile.ZipFile:
    """One ZipFile per thread and zip (a ZipFile shares one file handle under one lock, so parallel reads need their
    own): a shallow copy of the master (shared, read-only table of contents) with its own file handle and lock."""
    import copy
    d = getattr(_TLS, "zips", None)
    if d is None:
        d = _TLS.zips = {}
    master = _zip_master(zip_path)
    zf = d.get(zip_path)
    if zf is None or zf.filelist is not master.filelist:
        zf = copy.copy(master)
        zf.fp = open(zip_path, "rb")
        zf._fileRefCnt = 1
        zf._lock = threading.RLock()
        zf._seekable = True
        zf._writing = False
        d[zip_path] = zf
    return zf


def _member_bytes(container: str, member: str) -> bytes:
    if _is_zip(container):
        return _zip_handle(container).read(member)
    with open(os.path.join(container, member), "rb") as fh:
        return fh.read()


def _member_stream(container: str, member: str):
    """A seekable file object: a zip member stream (seeking forward inflates, backward restarts) or the plain file."""
    if _is_zip(container):
        return _zip_handle(container).open(member)
    return open(os.path.join(container, member), "rb")


def _member_stamp(container: str, member: str) -> str:
    """Identity of a member for the local caches: zip size / mtime + member CRC and size, or the plain file's size / mtime."""
    if _is_zip(container):
        st = os.stat(container)
        i = _zip_handle(container).getinfo(member)
        return f"{os.path.normcase(os.path.abspath(container))}|{st.st_size}|{int(st.st_mtime)}|{member}|{i.CRC}|{i.file_size}"
    p = os.path.join(container, member)
    st = os.stat(p)
    return f"{os.path.normcase(os.path.abspath(p))}|{st.st_size}|{int(st.st_mtime)}"


# ----------------------------
# Channel -> laser
# ----------------------------

def laser_from_emission(lo_nm, hi_nm) -> Optional[int]:
    """Emission window -> laser line, the rule of an earlier figure tool\\lsm_io.py (kept for comparison: it FAILS on
    spectral ChS channels, e.g. in one folder ChS1-T1 553-583 nm is the 405 channel of a 633 + 405 track)."""
    if not (lo_nm and hi_nm) or hi_nm <= lo_nm:
        return None
    mid = 0.5 * (lo_nm + hi_nm)
    return 405 if mid < 470 else 488 if mid < 560 else 561 if mid < 640 else 633


def laser_from_excitation(nm) -> Optional[int]:
    """Excitation wavelength (CZI) -> laser line: < 430 = 405, < 530 = 488, < 620 = 561, else 633."""
    if not nm:
        return None
    return 405 if nm < 430 else 488 if nm < 530 else 561 if nm < 620 else 633


def _nominal(nm: float) -> int:
    """Stored laser wavelength (e.g. 405.0000006, 543, 594) -> nearest of the four slots' lines."""
    return min((405, 488, 561, 633), key=lambda l: abs(l - nm))


def laser_assignment(channels: List[dict]) -> None:
    """Track rule, fills ch['laser'], ch['laser_src'] in place. `channels` = stored order, each with 'track' (1-based or
    None), 'lo' / 'hi' (emission window nm), 'track_lasers' ([nm] of that track).
    - empty window -> transmitted light ('TL')
    - inside one track: every fluorescence channel gets a different laser of ITS track with laser < window start + 1 nm;
      exactly one such assignment -> 'track'; several -> the one with the smallest total gap if it is unique ('track,
      closest'), else unresolved
    - no track information -> emission rule ('emission window, no track info')
    - unresolved -> laser None ('?')."""
    by_track = defaultdict(list)
    for ch in channels:
        ch["laser"], ch["laser_src"] = None, "?"
        if not (ch.get("lo") and ch.get("hi")) or ch["hi"] <= ch["lo"]:
            ch["laser"], ch["laser_src"] = "TL", "empty emission window = transmitted light"
            continue
        by_track[ch.get("track")].append(ch)
    for tr, chs in by_track.items():
        lasers = sorted(set(chs[0].get("track_lasers") or []))
        if tr is None or not lasers:
            for ch in chs:
                ch["laser"] = laser_from_emission(ch["lo"], ch["hi"])
                ch["laser_src"] = "emission window, no track info" if ch["laser"] else "?"
            continue
        valid = []
        if len(lasers) >= len(chs):
            for perm in itertools.permutations(lasers, len(chs)):
                if all(l < ch["lo"] + 1 for l, ch in zip(perm, chs)):
                    valid.append((sum(ch["lo"] - l for l, ch in zip(perm, chs)), perm))
        if len(valid) == 1:
            for l, ch in zip(valid[0][1], chs):
                ch["laser"], ch["laser_src"] = _nominal(l), f"track {tr} lasers {'/'.join(str(round(x)) for x in lasers)}"
        elif len(valid) > 1:
            valid.sort()
            if valid[0][0] < valid[1][0]:
                for l, ch in zip(valid[0][1], chs):
                    ch["laser"], ch["laser_src"] = _nominal(l), (f"track {tr} lasers {'/'.join(str(round(x)) for x in lasers)}"
                                                                 f" (closest of {len(valid)} possible)")
            else:
                for ch in chs:
                    ch["laser_src"] = f"? track {tr}: {len(valid)} equally possible assignments"
        elif len(lasers) < len(chs):
            # fewer lasers stored than channels (inventory 2026-11-27: 30 LSMs, e.g. track 2 lists only 488
            # for Ch1 493-551 and ChS2 581-629 nm): each stored laser goes to the channel whose window starts closest
            # above it; the other channels stay '?', with what their window would suggest
            free = list(chs)
            for l in lasers:
                cand = sorted((ch["lo"] - l, k) for k, ch in enumerate(free) if l < ch["lo"] + 1)
                if cand and (len(cand) == 1 or cand[0][0] < cand[1][0]):
                    ch = free.pop(cand[0][1])
                    ch["laser"], ch["laser_src"] = _nominal(l), (f"track {tr} lists only {'/'.join(str(round(x)) for x in lasers)}"
                                                                 f": given to the nearest window")
            for ch in free:
                hint = laser_from_emission(ch["lo"], ch["hi"])
                ch["laser_src"] = (f"? track {tr} lists only {'/'.join(str(round(x)) for x in lasers)} nm"
                                   + (f"; window {ch['lo']:.0f}-{ch['hi']:.0f} nm would fit {hint}" if hint else ""))
        else:
            for ch in chs:
                ch["laser_src"] = f"? track {tr}: no laser of the track below the window"


# ----------------------------
# Headers (no image data where the format allows it)
# ----------------------------

def _kind(name: str, axes: str, rgb: bool, ext: str) -> str:
    low = name.lower()
    if rgb:
        return "RGB export"
    if ext == ".czi":
        return "CZI"
    if "M" in axes:      # raw tiles whatever the name says (e.g. '..._Stitch_Maximum intensity projection.lsm' with M)
        return "tiles"
    if re.search(r"maximum[ _]intensity|projection", low):
        return "MIP export"
    if "stitch" in low:
        return "mosaic"
    if "M" in axes:
        return "tiles"
    return "stack" if "Z" in axes else "image"


def _hexcol(c) -> Optional[str]:
    try:
        r, g, b = (int(v) for v in list(c)[:3])
        return f"#{r:02x}{g:02x}{b:02x}"
    except Exception:
        return None


def _lsm_header(tf: TiffFile) -> dict:
    s = tf.series[0]
    md = tf.lsm_metadata or {}
    si = md.get("ScanInformation") or {}
    tracks = si.get("Tracks") or []
    nc = int(md.get("DimensionChannels") or 1)
    cw = np.asarray(md.get("ChannelWavelength", []), dtype=float).reshape(-1, 2) * 1e9
    cc = md.get("ChannelColors") or {}
    names = list(cc.get("ColorNames") or []) if isinstance(cc, dict) else []
    cols = list(cc.get("Colors") or []) if isinstance(cc, dict) else []
    track_lasers = []
    for t in tracks:
        ls = []
        for il in (t.get("IlluminationChannels") or []):
            wl, acq = il.get("Wavelength"), il.get("Acquire")
            if wl and (acq is None or acq):
                ls.append(float(wl))
        track_lasers.append(ls)
    chans = []
    for i in range(nc):
        nm = names[i] if i < len(names) else f"C{i + 1}"
        m = re.search(r"-T(\d+)$", nm)
        tr = int(m.group(1)) if m else None
        lo, hi = (float(cw[i][0]), float(cw[i][1])) if i < len(cw) else (0.0, 0.0)
        chans.append({"stored": i, "name": nm, "track": tr, "lo": round(lo, 1), "hi": round(hi, 1),
                      "track_lasers": track_lasers[tr - 1] if tr and tr <= len(track_lasers) else [],
                      "zen_color": _hexcol(cols[i]) if i < len(cols) else None,
                      "emission_rule": laser_from_emission(lo, hi)})
    if len(tracks) == 1 and all(ch["track"] is None for ch in chans):   # one track, names without -T#: all in it
        for ch in chans:
            ch["track"], ch["track_lasers"] = 1, track_lasers[0]
    laser_assignment(chans)
    pos = md.get("TilePositions")
    tiles = [[float(v) for v in row] for row in np.asarray(pos).reshape(-1, 3)] if pos is not None else []
    notes = [str(si.get(k)).strip() for k in ("Notes", "Description") if si.get(k) and str(si.get(k)).strip()]
    return dict(axes=s.axes, shape=list(s.shape), dtype=str(s.dtype),
                px=(md.get("VoxelSizeX") or 0) * 1e6 or None, z_um=(md.get("VoxelSizeZ") or 0) * 1e6 or None,
                objective=si.get("Objective") or "", zoom=si.get("ZoomX"), channels=chans,
                tile_positions_m=tiles if len(tiles) > 1 else [], notes=notes)


def _czi_header(raw: bytes) -> dict:
    import czifile
    import xml.etree.ElementTree as ET
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        cz = czifile.CziFile(io.BytesIO(raw))
        try:
            xml = cz.metadata()
            axes, shape, dtype = cz.axes, list(cz.shape), str(cz.dtype)
        finally:
            cz.close()
    if not isinstance(xml, str):
        raise ValueError("broken CZI: " + ("; ".join(str(a.message) for a in w) or "no metadata segment"))
    root = ET.fromstring(xml)
    sc = {}
    for d in root.iter("Distance"):
        v = d.find("Value")
        if v is not None and v.text:
            sc[d.get("Id")] = float(v.text) * 1e6
    ax = dict(zip(axes, shape))
    nc = int(ax.get("C", 1))
    chans = czi_channels(root, nc)
    obj = root.find(".//Objectives/Objective")
    return dict(axes=axes, shape=shape, dtype=dtype, px=sc.get("X"), z_um=sc.get("Z") if ax.get("Z", 1) > 1 else None,
                objective=(obj.get("Name") if obj is not None else "") or "", zoom=None, channels=chans,
                tile_positions_m=[], notes=[], czi_rule=CZI_RULE)


def czi_channels(root, nc: int) -> List[dict]:
    """Per stored CZI channel: name, track ('-T<n>'), detection range (lo / hi), the light sources of its track, then
    czi_assignment. Fix 2026-11-28: the ExcitationWavelength entry alone was wrong in many files (two channels with one
    line) or absent."""
    def num(text) -> float:
        try:
            return float(text) if text else 0.0
        except ValueError:
            return 0.0

    found = root.findall(".//Image/Dimensions/Channels/Channel")
    chans = []
    for i in range(nc):
        c = found[i] if i < len(found) else None

        def tx(tag):
            return "" if c is None else (c.findtext(tag) or "").strip()

        name = (c.get("Name") if c is not None else None) or f"C{i + 1}"
        m = re.search(r"-T(\d+)$", name)
        r = re.match(r"\s*([\d.]+)\s*-\s*([\d.]+)", tx("DetectionWavelength/Ranges"))
        lo, hi = (round(num(r.group(1)), 1), round(num(r.group(2)), 1)) if r else (0.0, 0.0)
        src = [] if c is None else [num(w.text) for s in c.findall("LightSourcesSettings/LightSourceSettings")
                                    for w in s.findall("Wavelength") if w.text]
        chans.append({"stored": i, "name": name, "track": int(m.group(1)) if m else None, "lo": lo, "hi": hi,
                      "sources": src, "excitation_nm": num(tx("ExcitationWavelength")),
                      "contrast": tx("ContrastMethod"), "illumination": tx("IlluminationType"), "zen_color": None,
                      "emission_rule": laser_from_emission(lo, hi)})
    for ch in chans:
        ch["track_lasers"] = sorted({w for o in chans if o["track"] == ch["track"] for w in o["sources"]})
    czi_assignment(chans)
    return chans


def czi_assignment(channels: List[dict]) -> None:
    """CZI laser per channel. With '-T<n>', a detection range and light sources in the track -> the LSM track rule
    (laser_assignment). Any other channel (not met in the 109 CZIs surveyed 2026-11-28): transmitted light only if it has
    no detection range AND the file says transmitted / non-fluorescence contrast; else the excitation entry; else '?'."""
    by_rule = [c for c in channels if c.get("track") and c.get("track_lasers") and c["hi"] > c["lo"] > 0]
    laser_assignment(by_rule)
    done = {id(c) for c in by_rule}
    for c in channels:
        if id(c) in done:
            continue
        no_range = not c["hi"] > c["lo"] > 0
        if no_range and (c.get("illumination") == "Transmitted" or c.get("contrast") not in ("", None, "Fluorescence")):
            c["laser"], c["laser_src"] = "TL", "transmitted light (file header)"
        else:
            c["laser"] = laser_from_excitation(c.get("excitation_nm"))
            c["laser_src"] = (f"CZI excitation {c['excitation_nm']:.0f} nm (no track / detection range)" if c["laser"]
                              else "? no excitation in the CZI")


def _tif_header(tf: TiffFile) -> dict:
    s = tf.series[0]
    axes = s.axes
    rgb = "S" in axes and s.shape[axes.index("S")] in (3, 4)
    px = None
    try:
        xr = tf.pages[0].tags.get("XResolution")
        unit = tf.pages[0].tags.get("ResolutionUnit")
        desc = tf.pages[0].description or ""
        if tf.is_imagej and xr and "unit=micron" in desc.replace("\\u00B5", "micron"):
            num, den = xr.value
            px = den / num if num else None
        elif xr and unit and int(unit.value) == 3:     # centimetre
            num, den = xr.value
            px = 1e4 * den / num if num else None
    except Exception:
        px = None
    nc = 3 if rgb else (s.shape[axes.index("C")] if "C" in axes else 1)
    chans = [{"stored": i, "name": ("RGB"[i] if rgb else f"C{i + 1}"), "track": None, "lo": 0, "hi": 0,
              "track_lasers": [], "zen_color": None, "emission_rule": None,
              "laser": ("RGB" if rgb else None), "laser_src": ("RGB export (display copy)" if rgb else "? plain TIFF")}
             for i in range(nc)]
    return dict(axes=axes, shape=list(s.shape), dtype=str(s.dtype), px=px, z_um=None, objective="", zoom=None,
                channels=chans, tile_positions_m=[], notes=[], rgb=rgb)


def _info_path(stamp: str) -> str:
    return os.path.join(INFO_DIR, hashlib.sha1(stamp.encode("utf-8")).hexdigest()[:24] + ".json")


_HEADER_MEMO: Dict[Tuple[str, str], dict] = {}


def header(container: str, member: str, use_cache: bool = True) -> dict:
    """Header of one image file: axes, shape, dtype, px / z_um (um), objective, channels (stored order, with laser +
    source), kind, notes; or {'error': ...}. Cached on this computer (keyed by the member's CRC / size / mtime), and
    kept in RAM for the session (2026-11-28 speed-up)."""
    if use_cache:
        hit = _HEADER_MEMO.get((container, member))
        if hit is not None:
            return hit
    d = _header_uncached(container, member, use_cache)
    if use_cache:
        _HEADER_MEMO[(container, member)] = d
    return d


def _header_uncached(container: str, member: str, use_cache: bool = True) -> dict:
    try:
        stamp = _member_stamp(container, member)
    except (OSError, KeyError) as e:
        return {"member": member, "error": f"{type(e).__name__}: {e}"}
    p = _info_path(stamp)
    if use_cache and not _LOCAL_OFF:
        try:
            with open(p, encoding="utf-8") as fh:
                d = json.load(fh)
            stale = (member.lower().endswith(".czi") and not d.get("error")     # cached before the CZI fix: re-read
                     and d.get("czi_rule") != CZI_RULE)                          # (only CZIs; LSM caches stay)
            if d.get("member") == member and d.get("v") == HEADER_VERSION and not stale:
                if not d.get("error") and member.lower().endswith(".lsm"):
                    laser_assignment(d["channels"])   # the rule runs on the cached raw fields: a rule change needs no re-read
                if not d.get("error") and member.lower().endswith(".czi"):
                    czi_assignment(d["channels"])
                if not d.get("error"):                # same for the kind tag
                    d["kind"] = _kind(os.path.basename(member), d["axes"], d.get("rgb", False),
                                      os.path.splitext(member)[1].lower())
                return d
        except (OSError, ValueError):
            pass
    ext = os.path.splitext(member)[1].lower()
    try:
        if ext == ".czi":
            d = _czi_header(_member_bytes(container, member))
        else:
            with _member_stream(container, member) as fh:
                with TiffFile(fh) as tf:
                    if not len(tf.pages):
                        raise ValueError("no readable image page (broken TIFF header)")
                    d = _lsm_header(tf) if tf.is_lsm else _tif_header(tf)
        d["kind"] = _kind(os.path.basename(member), d["axes"], d.get("rgb", False), ext)
    except Exception as e:
        d = {"error": f"{type(e).__name__}: {e}"}
    d["member"], d["v"] = member, HEADER_VERSION
    if not _LOCAL_OFF:
        try:
            os.makedirs(INFO_DIR, exist_ok=True)
            with open(p + ".tmp", "w", encoding="utf-8") as fh:
                json.dump(d, fh)
            os.replace(p + ".tmp", p)
        except OSError:
            pass
    return d


def dims6(h: dict) -> Tuple[int, int, int, int, int, int]:
    """(nM, nT, nZ, nC, Y, X) of a header; RGB exports count their samples as C."""
    ax = dict(zip(h["axes"], h["shape"]))
    nm = 1
    for k in ("M", "S", "B", "V", "R", "I", "H"):   # CZI scenes / mosaic tiles count as M; other CZI axes are size 1
        if k == "S" and h.get("rgb"):
            continue
        nm *= int(ax.get(k, 1))
    if h.get("rgb"):
        nc = 3
    else:
        nc = int(ax.get("C", 1)) * (int(ax.get("0", 1)) if int(ax.get("0", 1)) > 1 else 1)
    return nm, int(ax.get("T", 1)), int(ax.get("Z", 1)), nc, int(ax.get("Y", 0)), int(ax.get("X", 0))


# ----------------------------
# Dataset (one folder)
# ----------------------------

@dataclass
class KeyInfo:
    label: str                 # list text: "[MIP export] Z1_63x_..." or "... tile 3/6"
    sample: str                # file name without extension
    sg: Optional[int]          # unused (VisiView scan group), always None
    s: Optional[int]           # tile number of a Zen tile scan, else None
    voxel: Optional[Tuple[float, float, float]]     # (z, y, x) um; None = unknown (no scale bar)
    z_source: str
    objective: str
    stage_xy: Optional[Tuple[float, float]]
    companion: str             # unused, ""
    member: str = ""
    kind: str = ""
    header: dict = dc_field(default_factory=dict)
    chan_text: Dict[int, str] = dc_field(default_factory=dict)   # slot -> "ChS1-T1 553-583 nm -> 405 (track 1 ...); stain NF (file name)"
    slot_stored: Dict[int, int] = dc_field(default_factory=dict)  # slot -> stored channel index of this file
    members: Dict[Tuple[int, int], str] = dc_field(default_factory=dict)
    times: dict = dc_field(default_factory=dict)
    pending_tc: set = dc_field(default_factory=set)
    bad: Dict[Tuple[int, int], str] = dc_field(default_factory=dict)

    @property
    def pending(self) -> bool:
        return bool(self.pending_tc)

    def channels_at(self, t: int) -> List[int]:
        return sorted(c for (tt, c) in self.members if tt == t)


@dataclass
class Dataset:
    spec: str
    zip_path: str              # zip path or plain folder
    folder: str                # folder inside the zip ("" for a plain folder)
    index: Index
    ch_names: Dict[int, str]
    keys: Dict[Tuple[int, int], KeyInfo]
    notes: List[str]
    sources: Dict[Tuple[int, int], str]
    lock: threading.Lock = dc_field(default_factory=threading.Lock)


_DATASETS: Dict[str, Dataset] = {}


def dataset(spec: str) -> Optional[Dataset]:
    return _DATASETS.get(spec)


def slot_of(ch: dict) -> int:
    las = ch.get("laser")
    if las == "TL":
        return SLOT_TL
    if las == "RGB":
        return SLOT_RGB.get(ch["stored"], 14)
    if isinstance(las, int) and las in SLOT_OF_LASER:
        return SLOT_OF_LASER[las]
    return SLOT_UNRESOLVED0 + int(ch["stored"])


def _stains(member: str, folder_path: str) -> Tuple[Dict[int, str], str]:
    """laser -> stain from the file name, else from the folder path (deepest folder first). -> (dict, source text)."""
    base = os.path.basename(member)
    d, _note = stains_from_name(base)
    if d:
        return d, "file name"
    parts = [p for p in re.split(r"[\\/]", folder_path) if p]
    for p in reversed(parts):
        d, _note = stains_from_name(p)
        if d:
            return d, f"folder name '{p}'"
    return {}, "not in the file or folder name"


def build_source(spec: str):
    """Index one folder: (index, channel names per slot, key -> source text, mode, {}) like cq1_data.build_source.
    Reads every image's header (zip stream; remembered on this computer), no image data."""
    container, folder = parse_spec(spec)
    if _is_zip(container):
        if folder is None:
            raise ValueError("give a zip dataset as '<zip>::<folder>' (use Browse... to pick one)")
        zf = _zip_handle(container)   # shared table of contents (speed-up 2026-11-27)
        infos = [i for i in zf.infolist() if not i.is_dir() and os.path.dirname(i.filename) == folder]
        notes = _notes_zip(zf, infos)
        members = sorted((i.filename for i in infos if i.filename.lower().endswith(IMG_EXT)), key=str.lower)
        folder_path = folder
    else:
        folder = ""
        members = _plain_images(container)
        notes = _notes_plain(container)
        folder_path = container
    spec = make_spec(container, folder or None) if _is_zip(container) else make_spec(container, None)

    with ThreadPoolExecutor(max_workers=max(1, min(IO_THREADS, len(members) or 1))) as ex:
        import copy
        # own copies: the loop below marks doubled lasers in them, the RAM header memo must stay as read
        heads = [copy.deepcopy(h) for h in ex.map(lambda m: header(container, m), members)]

    index: Index = {}
    keys: Dict[Tuple[int, int], KeyInfo] = {}
    sources: Dict[Tuple[int, int], str] = {}
    stain_per_slot: Dict[int, set] = defaultdict(set)
    laser_conflicts, bad_files = [], []
    f_no = 0
    for member, h in zip(members, heads):
        base = os.path.basename(member)
        stem = os.path.splitext(base)[0]
        if h.get("error"):
            f_no += 1
            key = (1, f_no)
            ki = KeyInfo(label=f"[cannot be read] {stem}", sample=stem, sg=None, s=None, voxel=None, z_source="",
                         objective="", stage_xy=None, companion="", member=member, kind="broken", header=h)
            index[key] = {1: {SLOT_UNRESOLVED0: [(0, ref_of(container, member, 0))]}}
            ki.members[(1, SLOT_UNRESOLVED0)] = member
            ki.bad[(1, SLOT_UNRESOLVED0)] = h["error"]
            keys[key], sources[key] = ki, f"{container}{ZIP_SEP}{member}"
            bad_files.append(f"{base}: {h['error']}")
            continue
        nm, nt, nz, nc, _y, _x = dims6(h)
        stains, st_src = _stains(member, folder_path)
        slots = [slot_of(ch) for ch in h["channels"]]
        dup = {s_ for s_ in slots if slots.count(s_) > 1}
        if dup:   # two channels claim one laser (e.g. a CZI storing 561 nm for the 488 and the 561 channel): which one is
            for i, s_ in enumerate(slots):    # really that laser is unknown, so BOTH become 'laser ?' (never one picked)
                if s_ in dup:
                    slots[i] = SLOT_UNRESOLVED0 + h["channels"][i]["stored"]
                    h["channels"][i]["laser_src"] += " -> ? (another channel of this file claims the same laser)"
                    h["channels"][i]["laser"] = None
        lasers_rule = [ch.get("laser") for ch in h["channels"]]
        em = [ch.get("emission_rule") for ch in h["channels"]]
        if any(e for e in em) and [e for e in em] != [l if isinstance(l, int) else None for l in lasers_rule]:
            laser_conflicts.append(base)
        px = h.get("px")
        voxel = (h.get("z_um") or 1.0, px, px) if px else None
        z_src = ("z step from the file header" if h.get("z_um") else "z step unknown (one plane)") if px else ""
        for m in range(nm):
            f_no += 1
            key = (1, f_no)
            tag = h["kind"]
            label = f"[{tag}] {stem}" + (f"  tile {m + 1}/{nm}" if nm > 1 else "")
            ki = KeyInfo(label=label, sample=stem, sg=None, s=(m + 1 if nm > 1 else None), voxel=voxel, z_source=z_src,
                         objective=h.get("objective", ""), stage_xy=None, companion="", member=member, kind=tag,
                         header=h)
            ki.slot_stored = {slots[ci]: ch["stored"] for ci, ch in enumerate(h["channels"][:nc])}
            tdict: Dict[int, Dict[int, List[Tuple[int, str]]]] = {}
            for t in range(nt):
                cd = {}
                for ci, ch in enumerate(h["channels"][:nc]):
                    c_slot = slots[ci]
                    cd[c_slot] = [(z, ref_of(container, member, ((m * nt + t) * nz + z) * nc + ci)) for z in range(nz)]
                    ki.members[(t + 1, c_slot)] = member
                tdict[t + 1] = cd
            for ci, ch in enumerate(h["channels"][:nc]):
                las = ch.get("laser")
                stain = stains.get(las) if isinstance(las, int) else None
                if isinstance(las, int):
                    stain_per_slot[slots[ci]].add(stain or "")
                win = f"{ch['lo']:.0f}-{ch['hi']:.0f} nm" if ch.get("hi") else ""
                ki.chan_text[slots[ci]] = (f"{ch['name']} {win} -> {las if las is not None else '?'} ({ch['laser_src']})"
                                           + (f"; stain {stain} ({st_src})" if stain else ""))
            index[key], keys[key] = tdict, ki
            sources[key] = f"{container}{ZIP_SEP}{member}"

    ch_names: Dict[int, str] = {}
    all_slots = sorted({c for td in index.values() for cd in td.values() for c in cd})
    for c in all_slots:
        if c in LASER_OF_SLOT:
            st = sorted(s for s in stain_per_slot.get(c, set()) if s)
            stain = st[0] if len(st) == 1 and "" not in stain_per_slot[c] else ("mixed" if len(st) > 1 else
                                                                                 (st[0] + "?" if st else ""))
            ch_names[c] = (f"{stain} " if stain else "") + f"({LASER_OF_SLOT[c]} nm)"
        elif c == SLOT_TL:
            ch_names[c] = "T-PMT brightfield"
        elif c in SLOT_RGB.values():
            ch_names[c] = f"{'RGB'[c - SLOT_RGB[0]]} of RGB export"
        else:
            ch_names[c] = f"laser ? (stored channel {c - SLOT_UNRESOLVED0 + 1})"
    if laser_conflicts:
        notes.append(f"{len(laser_conflicts)} file(s) where the emission-window rule (an earlier figure tool before 2026-11-28) "
                     f"gives other lasers than the track rule used here, e.g. {laser_conflicts[0]}")
    if bad_files:
        notes.append(f"{len(bad_files)} file(s) cannot be read: " + "; ".join(bad_files[:5]))
    mixed = [c for c, n in ch_names.items() if n.startswith("mixed")]
    if mixed:
        notes.append("channels with different stains in different files of this folder: "
                     + ", ".join(f"C{c}" for c in mixed) + " (the stain of each file is in the status line)")
    ds = Dataset(spec, container, folder, index, ch_names, keys, notes, sources)
    _DATASETS[spec] = ds
    return index, ch_names, sources, "zip" if _is_zip(container) else "folder", {}


def ensure(spec: str, key, t: Optional[int] = None) -> bool:
    """Headers give every plane up front, so nothing is pending (kept for the GUI)."""
    return False


def _note_lines(entries) -> List[str]:
    """entries = [(name, size, reader)] of .txt files: empty = the name is the note."""
    out = []
    for base, size, reader in entries:
        if NOTE_SKIP.search(base):
            continue
        stem = os.path.splitext(base)[0]
        if size == 0:
            out.append(f'"{stem}"   (empty file: the name is the note)')
        elif size <= 6000:
            out.append(f"{base}: " + re.sub(r"\s+", " ", reader().decode("utf-8", "ignore")).strip())
        else:
            out.append(f"{base} ({size} bytes, not shown)")
    return out


def _notes_zip(zf: zipfile.ZipFile, infos) -> List[str]:
    txt = [(os.path.basename(i.filename), i.file_size, (lambda i=i: zf.read(i)))
           for i in sorted(infos, key=lambda e: e.filename) if i.filename.lower().endswith(".txt")]
    out = _note_lines(txt)
    counts = defaultdict(int)
    for i in infos:
        e = os.path.splitext(i.filename)[1].lower()
        if e not in IMG_EXT + (".txt", ""):
            counts[e] += 1
    if counts:
        out.append("other files here (not shown by the browser): " + ", ".join(f"{n} {e}" for e, n in sorted(counts.items())))
    return out


def _notes_plain(folder: str) -> List[str]:
    files = sorted(os.listdir(folder))
    txt = []
    for f in files:
        p = os.path.join(folder, f)
        if f.lower().endswith(".txt") and os.path.isfile(p):
            txt.append((f, os.path.getsize(p), (lambda p=p: open(p, "rb").read())))
    out = _note_lines(txt)
    counts = defaultdict(int)
    for f in files:
        e = os.path.splitext(f)[1].lower()
        if os.path.isfile(os.path.join(folder, f)) and e not in IMG_EXT + (".txt", ""):
            counts[e] += 1
    if counts:
        out.append("other files here (not shown by the browser): " + ", ".join(f"{n} {e}" for e, n in sorted(counts.items())))
    return out


def read_measurement_description(spec: str):
    """The 'd' panel: (title, [(date, user, text)]) = the folder's notes, Zen notes per file, and per-channel details."""
    ds = _DATASETS.get(spec)
    if ds is None:
        return None
    lines = list(ds.notes) or ["(no notes next to the images in this folder)"]
    lines.append("")
    lines.append("Channels: C1 405, C2 488, C3 561, C4 633 nm in every folder (laser from the file header, stain from the "
                 "file / folder name: NOT checked against a staining protocol).")
    seen = set()
    for key in sorted(ds.keys):
        ki = ds.keys[key]
        if ki.member in seen:
            continue
        seen.add(ki.member)
        h = ki.header
        lines.append("")
        lines.append(f"{os.path.basename(ki.member)}   [{ki.kind}]")
        if h.get("error"):
            lines.append(f"   cannot be read: {h['error']}")
            continue
        px = h.get("px")
        lines.append(f"   {h['axes']} {h['shape']} {h['dtype']};  {h.get('objective') or 'objective unknown'};  "
                     f"pixel {px:.4f} um" if px else f"   {h['axes']} {h['shape']} {h['dtype']};  pixel size unknown")
        if h.get("z_um"):
            lines[-1] += f";  z step {h['z_um']:.3f} um"
        for c in sorted(ki.chan_text):
            lines.append(f"   C{c}: {ki.chan_text[c]}")
        for n in h.get("notes", []):
            lines.append(f"   Zen note: {n}")
    where = f"{ds.zip_path} :: {ds.folder}" if ds.folder else ds.zip_path
    return (f"Notes in {where}", [("", "", "\n".join(lines))])


def key_info(spec: str, key) -> Optional[KeyInfo]:
    ds = _DATASETS.get(spec)
    return ds.keys.get(key) if ds else None


def mosaic_id(_src):
    return None


def read_voxel_size(spec: str, _index=None):
    ds = _DATASETS.get(spec)
    if ds is None:
        return None
    return next((k.voxel for k in ds.keys.values() if k.voxel), None)


def format_elapsed(seconds: float, span: float = None) -> str:
    span = seconds if span is None else span
    if span < 3600:
        m, s = divmod(int(round(seconds)), 60)
        return f"{m:02d}:{s:02d} min"
    total = int((seconds + 30) // 60)
    h, m = divmod(total, 60)
    if span >= 360000:
        d, h = divmod(h, 24)
        return f"{d} d {h:02d}:{m:02d}"
    return f"{h:02d}:{m:02d} h"


def time_points(spec: str, index, key):
    return None, None, "no time stamps read from confocal files (fixed stainings, one time point)"


# ----------------------------
# Drawn markups (LSM vector overlay): rectangles / labels drawn in Zen, e.g. where the 63x close-ups were taken
# ----------------------------
# Layout from the description of Bio-Formats' ZeissLSMReader.parseOverlays (read 2026-11-27,
# github.com/ome/bioformats, components/formats-gpl/.../ZeissLSMReader.java); own implementation:
#   overlay header: int32 n_shapes, int32 size, 20 bytes, int32 valid, 164 bytes  (= 196 bytes)
#   per shape: int32 type, int32 block_length, ... 196-byte shape header, then type data; next shape at start + block_length
#   TEXT (13): float64 x, float64 y, C string;  RECTANGLE (18): 4 bytes, float64 x0, y0, x1, y1;  LINE (14): as RECTANGLE
#   ELLIPSE (19) / polylines (20, 21, 26) / beziers (22, 23, 27): int32 n, n x (float64 x, y);  CIRCLE (24): 4 bytes, cx, cy, px, py
# Coordinates: pixels of the image the overlay belongs to.
OVERLAY_TYPES = {13: "text", 14: "line", 15: "scale bar", 16: "arrow", 17: "arrow", 18: "rectangle", 19: "ellipse",
                 20: "polygon", 21: "polyline", 22: "bezier", 23: "bezier", 24: "circle", 25: "palette", 26: "polyline",
                 27: "bezier", 28: "angle", 29: "circle"}


def parse_overlay(buf: bytes, off: int) -> List[dict]:
    """Shapes of one LSM vector overlay starting at byte `off` of `buf`: [{'type', 'points': [(x, y)], 'text'}]."""
    import struct
    if not off or off + 8 > len(buf):
        return []
    n, size = struct.unpack_from("<ii", buf, off)
    if n <= 0 or size <= 194:
        return []
    out, p = [], off + 196
    for _ in range(n):
        if p + 196 > len(buf):
            break
        typ, blen = struct.unpack_from("<ii", buf, p)
        q = p + 196
        shape = {"type": OVERLAY_TYPES.get(typ, f"type {typ}"), "points": [], "text": ""}
        # Layout found in the data (2026-11-27, internal test on one markup file;
        # it differs from the Bio-Formats reading by 8 bytes): after the 196-byte shape header come 8 zero bytes, int32
        # n_points, n_points x (float64 x, float64 y), and for labels (type 33, Zen "text with leader") a C string after
        # the points. Rectangles (18): 2 points = opposite corners.
        try:
            k = struct.unpack_from("<i", buf, q + 8)[0]
            if 0 < k < 10000:
                shape["points"] = [struct.unpack_from("<dd", buf, q + 12 + 16 * j) for j in range(k)]
                # labels (33) store one point more than n_points (the label anchor), then the text
                t0 = q + 12 + 16 * (k + (1 if typ == 33 else 0))
                if typ in (13, 33) and t0 < p + blen:
                    end = buf.index(b"\x00", t0)
                    shape["text"] = buf[t0:min(end, p + blen)].decode("latin-1", "replace").strip()
        except (struct.error, ValueError):
            pass
        if typ == 33:
            shape["type"] = "label"
        out.append(shape)
        if blen <= 0:
            break
        p += blen
    return out


def lsm_info_offsets(head: bytes) -> Optional[dict]:
    """From the first bytes of an LSM: the CZ_LSMINFO block (TIFF tag 34412 of the first IFD) -> its offsets, without
    walking the file's IFDs (which, from a zip stream, inflates the whole member: ~3 s per file).
    Field positions in CZ_LSMINFO (Zeiss LSM 5 format; same as tifffile's CZ_LSMINFO table): MagicNumber 0, DimensionX 8,
    ..., VoxelSizeX 40 (f64), OffsetVectorOverlay 96 (u32), OffsetChannelColors 108, OffsetScanInformation 124,
    OffsetRoi 140, OffsetTilePositions ... (only the ones used are read). Checked against tifffile:
    internal test"""
    import struct
    if len(head) < 16 or head[:4] != b"II*\x00":
        return None
    ifd = struct.unpack_from("<I", head, 4)[0]
    if ifd + 2 > len(head):
        return None
    n = struct.unpack_from("<H", head, ifd)[0]
    for i in range(n):
        e = ifd + 2 + 12 * i
        if e + 12 > len(head):
            return None
        tag, typ, cnt, val = struct.unpack_from("<HHII", head, e)
        if tag == 34412:
            if val + 160 > len(head):
                return {"lsminfo": val}
            return {"lsminfo": val, "vector_overlay": struct.unpack_from("<I", head, val + 96)[0],
                    "voxel_x": struct.unpack_from("<d", head, val + 40)[0]}
    return None


def overlay_shapes(container: str, member: str) -> List[dict]:
    """Drawn markups of an LSM. Reads only the start of the file (the CZ_LSMINFO block and the overlay sit before the
    image data): no IFD walk (2026-11-27 speed-up; the first version opened TiffFile, ~3 s per file from a zip)."""
    if not member.lower().endswith(".lsm"):
        return []
    try:
        with _member_stream(container, member) as fh:
            head = fh.read(65536)
            info = lsm_info_offsets(head)
            off = (info or {}).get("vector_overlay") or 0
            if info and "vector_overlay" not in info:      # CZ_LSMINFO beyond 64 KB (not seen so far): read on
                head += fh.read(info["lsminfo"] + 200 - len(head))
                info = lsm_info_offsets(head)
                off = (info or {}).get("vector_overlay") or 0
            if not off:
                return []
            buf = head if off + 8 <= len(head) else head + fh.read(off + 8 - len(head))
            import struct
            size = struct.unpack_from("<i", buf, off + 4)[0]
            if off + size > len(buf):
                buf += fh.read(off + size - len(buf))
        return parse_overlay(buf, off)
    except Exception:
        return []


GEO_DIR = os.path.join(_LOCAL, "stitch_geometry")


def _geo_path(container: str, member: str, extra: str) -> Optional[str]:
    try:
        s = _member_stamp(container, member) + "|" + extra
    except (OSError, KeyError):
        return None
    return os.path.join(GEO_DIR, hashlib.sha1(s.encode("utf-8")).hexdigest()[:24] + ".json")


def save_geometry(container: str, member: str, extra: str, geo) -> None:
    """Speed-up 2026-11-27: keep a tile scan's measured placement (tile_scan.Geometry) on this computer as JSON, so the
    stitched view of a later visit skips the measuring (5-11 s for 9-20 tiles)."""
    if _LOCAL_OFF or not getattr(geo, "measured", False):
        return
    p = _geo_path(container, member, extra)
    if p is None:
        return
    d = dict(pos={str(k): v for k, v in geo.pos.items()}, size=geo.size, tile=geo.tile, taper=geo.taper, step=geo.step,
             rows=geo.rows, cols=geo.cols, measured=geo.measured, correction_px=geo.correction_px, note=geo.note,
             boxes={str(k): v for k, v in geo.boxes.items()},
             pos_exact={str(k): v for k, v in geo.pos_exact.items()},
             joins=[[k[0], k[1], bool(k[2]), bool(v[0]), float(v[1])] for k, v in getattr(geo, "joins", {}).items()])
    try:
        os.makedirs(GEO_DIR, exist_ok=True)
        with open(p + ".tmp", "w", encoding="utf-8") as fh:
            json.dump(d, fh)
        os.replace(p + ".tmp", p)
    except OSError:
        pass


def load_geometry(container: str, member: str, extra: str):
    if _LOCAL_OFF:
        return None
    p = _geo_path(container, member, extra)
    if p is None or not os.path.exists(p):
        return None
    try:
        import tile_scan
        with open(p, encoding="utf-8") as fh:
            d = json.load(fh)
        geo = tile_scan.Geometry({int(k): tuple(v) for k, v in d["pos"].items()}, tuple(d["size"]), tuple(d["tile"]),
                                 tuple(d["taper"]), d["step"], d["rows"], d["cols"], d["measured"],
                                 tuple(d["correction_px"]), d["note"] + " (placement kept from an earlier visit)")
        geo.boxes = {int(k): tuple(v) for k, v in d["boxes"].items()}
        geo.pos_exact = {int(k): tuple(v) for k, v in d["pos_exact"].items()}
        geo.joins = {(a, b, h): (acc, n) for a, b, h, acc, n in d["joins"]}
        return geo
    except Exception:
        return None


# Orientation of the LSM tile positions (TilePositions, metres): image x = +stage X, image y = +stage Y (y down).
# Chosen 2026-11-27 by internal test: of 4 sign options this one matches Zen's own mosaics (median NCC
# 0.988 on a trial folder; full run: internal test).
TILE_X_SIGN, TILE_Y_DOWN = 1, True


def load_scan_info(spec: str):
    """tile_scan.ScanInfo: one grid per Zen tile file (axis M, tile positions stored in the file). Fields = the file's tile
    entries (one key per tile). Zen's own 'Stitch' mosaics stay plain images."""
    import tile_scan
    ds = _DATASETS.get(spec)
    if ds is None:
        return None
    by_member: Dict[str, List[Tuple[int, KeyInfo]]] = defaultdict(list)
    for (w, f), ki in ds.keys.items():
        if ki.s is not None and ki.header.get("tile_positions_m"):
            by_member[ki.member].append((f, ki))
    grids, field_grid = {}, {}
    for area, (member, lst) in enumerate(sorted(by_member.items()), start=1):
        lst.sort(key=lambda e: e[1].s)
        h = lst[0][1].header
        pos = h["tile_positions_m"]
        if len(pos) != len(lst) or not h.get("px"):
            continue
        _nm, _nt, _nz, _nc, y, x = dims6(h)
        tiles = [tile_scan.Tile(f, TILE_X_SIGN * pos[ki.s - 1][0] * 1e6, pos[ki.s - 1][1] * 1e6) for f, ki in lst]
        g = tile_scan.Grid(1, area, tiles, (h["px"], h["px"]), (y, x), y_down=TILE_Y_DOWN, order=[f for f, _k in lst])
        grids[(1, area)] = g
        for f, _ki in lst:
            field_grid[(1, f)] = (1, area)
    if not grids:
        return None
    return tile_scan.ScanInfo(grids, field_grid, spec)


# ----------------------------
# Reading whole members
# ----------------------------

@dataclass
class Stack:
    planes: np.ndarray          # (M*T*Z*C, Y, X), read-only
    nbytes: int
    missing: int = 0            # planes the file holds NO image data for (set to 0 = black), see _blank_missing


# (container, member) -> (planes without data, planes in all); filled when such a file is read
MISSING: Dict[Tuple[str, str], Tuple[int, int]] = {}


def _blank_missing(arr: np.ndarray, pages) -> Tuple[np.ndarray, int]:
    """Some saved LSMs hold image data for only a few of their planes; the other TIFF pages point to data offset 0
    (2026-11-28, internal test: two '..._Markups' files and one tile
    '_Maximum intensity projection' file hold 2 of 66 / 21 pages). tifffile then returns the file's FIRST BYTES as
    pixels: noise that looks like an image. Here such planes are set to 0. -> (array, number of 2D planes blanked)."""
    pages = list(pages)
    if not pages:
        return arr, 0
    bad = []
    for i, p in enumerate(pages):
        if p is None:
            bad.append((i, None))
            continue
        k = [j for j, (o, n) in enumerate(zip(p.dataoffsets, p.databytecounts)) if int(o) == 0 or int(n) == 0]
        if k:
            bad.append((i, (k, len(p.dataoffsets))))
    if not bad:
        return arr, 0
    if arr.size % len(pages):
        raise ValueError("file with missing image data whose planes cannot be told apart")
    if not arr.flags.writeable:
        arr = np.array(arr)
    flat = arr.reshape(len(pages), arr.size // len(pages))
    y, x = arr.shape[-2:]
    per_page = flat.shape[1] // (y * x)          # 2D planes (channels) in one page
    n = 0
    for i, info in bad:
        if info is not None and info[1] == per_page and len(info[0]) < per_page:    # one strip per channel
            for j in info[0]:
                flat[i, j * y * x:(j + 1) * y * x] = 0
                n += 1
        else:
            flat[i] = 0
            n += per_page
    return arr, n


def _to6(arr: np.ndarray, axes: str, h: dict) -> np.ndarray:
    """Any decoded array -> (M, T, Z, C, Y, X)."""
    rgb = h.get("rgb", False)
    ax = list(axes)
    a = arr
    if rgb:                              # YXS -> C = S
        ax = ["C" if k == "S" else k for k in ax]
    elif "0" in ax:                      # CZI sample axis
        if a.shape[ax.index("0")] == 1:
            a = np.take(a, 0, axis=ax.index("0"))
            ax.remove("0")
        else:
            raise ValueError("CZI with several samples per pixel (RGB CZI) is not supported")
    m_axes = [k for k in ax if k in "MSBVRIH"]
    for k in ax:
        if k not in "MTZCYX" and k not in m_axes:
            raise ValueError(f"unsupported axis {k!r} in axes {axes}")
    # merge all M-like axes into one M
    order = m_axes + [k for k in "TZCYX" if k in ax]
    a = np.transpose(a, [ax.index(k) for k in order])
    shp = list(a.shape)
    nm = int(np.prod(shp[:len(m_axes)])) if m_axes else 1
    rest = order[len(m_axes):]
    a = a.reshape([nm] + shp[len(m_axes):])
    full = ["M"] + rest
    for i, k in enumerate("MTZCYX"):
        if k not in full:
            a = np.expand_dims(a, i)
            full.insert(i, k)
    return a


def read_member(container: str, member: str) -> Stack:
    """Read + inflate one member, decode it whole, keep ONE array (raw bytes dropped)."""
    h = header(container, member)
    if h.get("error"):
        raise OSError(h["error"])
    raw = _member_bytes(container, member)
    ext = os.path.splitext(member)[1].lower()
    missing = 0
    if ext == ".czi":
        import czifile
        cz = czifile.CziFile(io.BytesIO(raw))
        try:
            arr, axes = cz.asarray(), cz.axes
        finally:
            cz.close()
    else:
        with TiffFile(io.BytesIO(raw)) as tf:
            s = tf.series[0]
            arr, axes = s.asarray(), s.axes
            if not h.get("rgb"):
                arr, missing = _blank_missing(arr, s.pages)
    del raw
    a6 = _to6(arr, axes, h)
    nm, nt, nz, nc, y, x = a6.shape
    planes = np.ascontiguousarray(a6).reshape(nm * nt * nz * nc, y, x)
    planes.setflags(write=False)
    if missing:
        MISSING[(container, member)] = (missing, planes.shape[0])
    return Stack(planes, planes.nbytes, missing)


class MemberStore:
    """Thread-safe LRU of decoded members (container, member) -> Stack, capped by bytes; never reads one member twice at once."""

    def __init__(self, max_mb: int = None):
        self.max_bytes = (CACHE_MB if max_mb is None else max_mb) * 1024 * 1024
        self._d: "OrderedDict[tuple, Stack]" = OrderedDict()
        self._bytes = 0
        self._lock = threading.Lock()
        self._busy: Dict[tuple, threading.Event] = {}
        self.failed: Dict[tuple, str] = {}
        self.read_s = 0.0
        self.read_n = 0

    def peek(self, container: str, member: str) -> Optional[Stack]:
        with self._lock:
            return self._d.get((container, member))

    def get(self, container: str, member: str) -> Stack:
        k = (container, member)
        if k in self.failed:
            raise OSError(f"cannot be read: {member}: {self.failed[k]}")
        while True:
            with self._lock:
                st = self._d.get(k)
                if st is not None:
                    self._d.move_to_end(k)
                    return st
                busy = self._busy.get(k)
                if busy is None:
                    busy = self._busy[k] = threading.Event()
                    break
            busy.wait()
        try:
            import time as _t
            t0 = _t.time()
            try:
                st = read_member(container, member)
            except Exception as e:
                self.failed[k] = f"{type(e).__name__}: {e}"
                raise
            with self._lock:
                self.read_s += _t.time() - t0
                self.read_n += 1
                self._d[k] = st
                self._bytes += st.nbytes
                while self._bytes > self.max_bytes and len(self._d) > 1:
                    _, old = self._d.popitem(last=False)
                    self._bytes -= old.nbytes
            try:
                _save_thumbs(container, member, st, dims6(header(container, member)))
            except Exception:
                pass
            return st
        finally:
            with self._lock:
                self._busy.pop(k, None)
            busy.set()

    @property
    def used_mb(self) -> float:
        return self._bytes / 2 ** 20


STORE = MemberStore()


def _read_plane(ref: str) -> np.ndarray:
    """One plane (read-only view) of a decoded member; decodes the whole member on first use."""
    z, m, p = parse_ref(ref)
    st = STORE.get(z, m)
    if p >= len(st.planes):
        raise IndexError(f"{m} has {len(st.planes)} plane(s), plane {p} asked")
    return st.planes[p]


class PlaneCache:
    """Same API as cq1_data.PlaneCache, on top of MemberStore. Planes are views (not copied); MIPs are arrays in a small LRU."""

    def __init__(self, max_mb: int = None):
        self.max_bytes = STORE.max_bytes
        self._pool = ThreadPoolExecutor(max_workers=IO_THREADS)
        self._pf: list = []
        self._pf_lock = threading.Lock()
        self._mips: "OrderedDict[tuple, np.ndarray]" = OrderedDict()
        self._mip_bytes = 0
        self._lock = threading.Lock()

    def has(self, ref) -> bool:
        try:
            z, m, _p = parse_ref(ref)
        except ValueError:
            return False
        return STORE.peek(z, m) is not None

    def get(self, ref) -> np.ndarray:
        return _read_plane(ref)

    def get_many(self, refs: List[str]) -> List[np.ndarray]:
        return list(self._pool.map(self.get, refs))

    def get_now(self, refs: List) -> List[np.ndarray]:
        if len(refs) < 2:
            return [self.get(r) for r in refs]
        with ThreadPoolExecutor(max_workers=min(len(refs), IO_THREADS)) as ex:
            return list(ex.map(self.get, refs))

    def get_mip(self, refs: List) -> np.ndarray:
        key = ("mip", refs[0], refs[-1], len(refs))
        with self._lock:
            hit = self._mips.get(key)
            if hit is not None:
                self._mips.move_to_end(key)
                return hit
        out = None
        for r in refs:
            a = self.get(r)
            if out is None:
                out = np.array(a)
            else:
                np.maximum(out, a, out=out)
        with self._lock:
            self._mips[key] = out
            self._mip_bytes += out.nbytes
            while self._mip_bytes > MIP_CACHE_MB * 2 ** 20 and len(self._mips) > 1:
                _, old = self._mips.popitem(last=False)
                self._mip_bytes -= old.nbytes
        return out

    def prefetch(self, refs: List) -> None:
        members = []
        for r in dict.fromkeys(refs):
            try:
                z, m, _p = parse_ref(r)
            except ValueError:
                continue
            if (z, m) not in members and STORE.peek(z, m) is None and (z, m) not in STORE.failed:
                members.append((z, m))
        with self._pf_lock:
            self._pf = [f for f in self._pf if not f.done()]
            self._pf += [self._pool.submit(STORE.get, z, m) for z, m in members[:IO_THREADS]]

    def cancel_prefetch(self) -> None:
        with self._pf_lock:
            for f in self._pf:
                f.cancel()
            self._pf = []

    @property
    def used_mb(self) -> float:
        return STORE.used_mb + self._mip_bytes / 2 ** 20


def _thumb_path(container: str, member: str) -> Optional[str]:
    try:
        return os.path.join(THUMB_DIR, hashlib.sha1(_member_stamp(container, member).encode("utf-8")).hexdigest()[:24] + ".npz")
    except (OSError, KeyError):
        return None


_THUMB_LOCK = threading.Lock()
_THUMB_FULL = [None]


def _thumb_room() -> bool:
    if _LOCAL_OFF:
        return False
    with _THUMB_LOCK:
        if _THUMB_FULL[0] is None:
            try:
                used = sum(e.stat().st_size for e in os.scandir(THUMB_DIR)) if os.path.isdir(THUMB_DIR) else 0
            except OSError:
                used = 0
            _THUMB_FULL[0] = used > THUMB_MAX_MB * 2 ** 20
        return not _THUMB_FULL[0]


def _small(a: np.ndarray) -> np.ndarray:
    step = max(1, int(math.ceil(max(a.shape) / THUMB_PX)))
    return np.ascontiguousarray(a[::step, ::step])


def _save_thumbs(container: str, member: str, st: "Stack", dims) -> None:
    """Speed-up 2026-11-27 (as the VisiView viewer): when a file is decoded, keep its 256 px MIP and middle plane per
    (tile, T, stored channel) on this computer, so the all-images sheet shows it later without reading the file."""
    if not _thumb_room():
        return
    p = _thumb_path(container, member)
    if p is None or os.path.exists(p):
        return
    try:
        nm, nt, nz, nc, y, x = dims
        a = st.planes.reshape(nm, nt, nz, nc, y, x)
        arrs = {}
        for m in range(nm):
            for t in range(nt):
                for c in range(nc):
                    arrs[f"mip_{m}_{t}_{c}"] = _small(a[m, t, :, c].max(axis=0))
                    arrs[f"mid_{m}_{t}_{c}"] = _small(a[m, t, nz // 2, c])
        os.makedirs(THUMB_DIR, exist_ok=True)
        tmp = p + ".tmp.npz"
        np.savez(tmp, nz=np.array([nz]), **arrs)
        os.replace(tmp, p)
    except Exception:
        pass


_THUMB_MEMO: "OrderedDict[tuple, Optional[dict]]" = OrderedDict()   # (container, member) -> {name: array} | None


def _thumbs_of(z: str, m: str) -> Optional[dict]:
    """All thumbnails of one file, loaded from disk ONCE per session (2026-11-28 fix: the sheet asked per entry and
    channel, re-opening the npz and the header every time: 56 s for 107 entries)."""
    k = (z, m)
    if k in _THUMB_MEMO:
        return _THUMB_MEMO[k]
    path = _thumb_path(z, m)
    d = None
    if path is not None and os.path.exists(path):
        try:
            with np.load(path) as f:
                d = {n: f[n] for n in f.files}
        except Exception:
            d = None
    _THUMB_MEMO[k] = d
    while len(_THUMB_MEMO) > 400:
        _THUMB_MEMO.popitem(last=False)
    return d


def _thumb_from_disk(ref_list: List[str], which) -> Optional[np.ndarray]:
    if _LOCAL_OFF:
        return None
    z, m, p0 = parse_ref(ref_list[0])
    if STORE.peek(z, m) is not None:
        return None          # in RAM anyway
    d = _thumbs_of(z, m)
    if d is None:
        return None
    nz = int(d["nz"][0])
    if len(ref_list) != nz:
        return None
    h = header(z, m)
    nm, nt, _nz, nc, _y, _x = dims6(h)
    c = p0 % nc
    t = (p0 // (nc * nz)) % nt
    mm = p0 // (nc * nz * nt)
    if which == "mip":
        return d.get(f"mip_{mm}_{t}_{c}")
    if int(which) == nz // 2:
        return d.get(f"mid_{mm}_{t}_{c}")
    return None


def thumbnail(ref_list: List[str], which, px: int) -> Tuple[np.ndarray, str]:
    """Small plane for the all-images sheet: `which` = "mip" or a plane index into ref_list. From the thumbnails kept on
    this computer when they hold it (MIP, middle plane), else from the member (read)."""
    hit = _thumb_from_disk(ref_list, which)
    if hit is not None:
        return hit, "disk"
    if which == "mip":
        out = None
        for r in ref_list:
            a = _read_plane(r)
            out = np.array(a) if out is None else np.maximum(out, a, out=out)
    else:
        out = _read_plane(ref_list[int(which)])
    # same sampling as the thumbnails on disk, so a sheet of disk + freshly read tiles has one tile size
    step = max(1, int(math.ceil(max(out.shape) / THUMB_PX)))
    return out[::step, ::step].copy(), "read"
