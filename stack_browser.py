# file: stack_browser.py
"""Zeiss LSM viewer: read-only quick look at Zeiss confocal data written by ZEN (.lsm, .czi and ZEN .tif exports), inside zip
archives (nothing extracted) or as plain folders.

Data layer: lsm_data.py. Dataset = "<zip>::<folder inside it>" or a plain folder, "well" = 1 (one folder = one group),
"field" = one image file (a ZEN tile file gives one field per tile), T = time point, C = LASER SLOT (C1 405, C2 488, C3 561,
C4 633 nm; the same in every file, whatever the stored channel order), Z = plane. The window is a port of the
yokogawa-cq1-viewer (https://github.com/mschrmschr/yokogawa-cq1-viewer); the names Index / well / field come from there.

Additions for ZEN data: laser per channel from the stored tracks, stains from file / folder names, stitching of ZEN tile
files, the close-up rectangles drawn in ZEN (closeups.py) and an orthogonal view as in ZEN.

Keys (click the image first so it has focus):
    Up / Down        previous / next field (list entry)
    Left / Right     Z -1 / +1
    Ctrl + wheel     Z -1 / +1 (wheel up / down, mouse over the image)
    wheel            zoom the image at the cursor; drag (left when zoomed in, right / middle always) = pan; r = reset zoom
    PgUp / PgDn      T -1 / +1
    Space            toggle single plane <-> MIP over Z
    m                mark / unmark current field (+ T) as suitable
    z / t            play / stop through Z (switches MIP off) or T (respects MIP)
    g                view "Channels of this image": one panel per channel of the current image
                     (+ a merge panel of the checked channels)
    o                view "All images in folder": one tile per image/field at this T, built from
                     the checked channels (click a tile to open it)
    a                auto contrast per channel from the image on screen (fluorescence: min = 25th percentile, max with
                     0.175 % saturated; brightfield: low / high %), then LOCKED:
                     the same min/max for every Z / T / field until you untick "lock" (Min/Max... = sliders)
    e                save the current image (or stitched tile scan) as a high-resolution PNG: one Z plane,
                     MIP of all Z or MIP of a Z range; checked channels, current colours and contrast
    s                view "Stitched tile scan": all tiles of the current field's multi-tile area, stitched
                     (click a tile to open it; m marks the whole scan)
    v                cycle single image -> channels of this image -> all images -> tile scan
    c / u            crop picker on / off, undo the last box
    k / j            montage frame: keep / remove the view on screen, undo the last one kept
    f                save a video of a time course
  close-ups drawn in ZEN on an overview (closeups.folder_links):
    click a box      open that close-up (raw stack first)
    b                drawn boxes on / off
    w                close-up -> its overview (box highlighted); overview -> back to that close-up
    x                close-up montage: overview + boxes and every linked close-up (MIPs from the raw files) as PNG
    y                Ortho view (as ZEN): XY, XZ above, YZ right, same um/px; click or drag moves the cuts, wheel zooms
                     the XY area (XZ / YZ follow; r = whole), "cut px" = thickness, e = PNG / TIFF of the three panels

Usage: ``python stack_browser.py [zip | folder | "<zip>::<folder>"]``, or double-click ``start_viewer.bat``.
"""
from __future__ import annotations

import csv
import os
import queue
import sys
import textwrap
import threading
import time
from collections import OrderedDict, defaultdict
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, List, Optional, Tuple

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, colorchooser
from tkinter import font as tkfont

import numpy as np
from tifffile import imread, TiffFile
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

import re

roi_map = None   # no CQ1 well map (no MeasurementProtocol / Map\ in the zips)

try:  # stitched tile-scan view
    import tile_scan
except Exception:  # pragma: no cover
    tile_scan = None


import lsm_data as fd  # noqa: E402  data layer (same names as the VisiView viewer's data layer / cq1_data)
from lsm_data import (  # noqa: E402
    CACHE_MB, IO_THREADS, LITE, Index, PlaneCache, _read_plane, build_source, profile_text,
    read_measurement_description, mosaic_id, time_points, format_elapsed,
)
import ortho_clean  # noqa: E402  ('clean' in the Ortho view)
import ui_layout as ui  # noqa: E402  (colours and headed groups of the window)
import video_export  # noqa: E402  (frames + MP4 / TIFF writers for time-course videos)
import montage_frames  # noqa: E402  (picked montage frames -> CSV)
STAMP_MODES = ["off", "elapsed", "date + time"]

# Standard MIP colours = mip_defaults.channel_colors of the stack pipeline (also its GUI default);
# read from its jobs_ome.json when that sits next to this folder, so both tools stay in sync.
# Colours past the 4th continue with mip_plotter's fallback palette.
_PIPELINE_JOBS = ""   # no pipeline settings file here: the built-in colours below are used


def _wavelength_color(name: str) -> Optional[str]:
    """default colour from the excitation in the channel name (the CQ1 order blue / magenta / ... would show
    488 nm magenta): 405 blue, 488 green, 561 magenta, 640 cyan. None = no wavelength in the name."""
    m = re.search(r"\((\d{3}) nm\)|conf(\d{3})", str(name))
    if not m:
        return None
    nm = int(m.group(1) or m.group(2))
    return wave_color(nm) if nm in (405, 488, 561, 640) else None


def _name_wavelength(name: str) -> Optional[int]:
    """excitation (nm) from the channel name ('conf488 (488 nm)', 'conf561'), None if there is none."""
    m = re.search(r"\((\d{3}) nm\)|conf(\d{3})", str(name))
    return int(m.group(1) or m.group(2)) if m else None
_MIP_COLORS = ["#0000FF", "#FF00FF", "#00FFFF", "#FFB000"]
_EXTRA_COLORS = ["#00FF00", "#FFFF00", "#FF0000", "#FFFFFF", "#FFA500"]


def _brightfield_channels(path: str, ch_names: Dict[int, str]) -> set:
    """Channel numbers that are brightfield / phase contrast: Method="BrightField" in the run's MeasurementProtocol.xml
    (looked for in the dataset folder and its parent), else a channel name containing 'bright'/'BF'/'phase'."""
    out = set()
    for d in (path, os.path.dirname(path.rstrip("\\/"))):
        xml = os.path.join(d, "MeasurementProtocol.xml")
        if os.path.isfile(xml):
            try:
                with open(xml, "r", encoding="utf-8", errors="ignore") as fh:
                    txt = fh.read()
                for m in re.finditer(r'<icm:Channel\b[^>]*?icm:Number="(\d+)"[^>]*?icm:Method="([^"]*)"', txt):
                    if m.group(2) in ("BrightField", "PhaseContrast"):
                        out.add(int(m.group(1)))
            except Exception:
                pass
            break
    for c, n in (ch_names or {}).items():
        if re.search(r"bright|phase|(^|[\s_\-])bf($|[\s_\-])", str(n), re.I):
            out.add(c)
    return out


def _channel_wavelengths(path: str) -> Dict[int, int]:
    """Excitation wavelength (nm) per channel number from the run's MeasurementProtocol.xml (dataset folder or its parent):
    the channel's LightSourceParameter name, e.g. '488nm'. Brightfield ('Lamp') and anything unreadable are left out. (2026-11-27)"""
    out: Dict[int, int] = {}
    for d in (path, os.path.dirname(path.rstrip("\\/"))):
        xml = os.path.join(d, "MeasurementProtocol.xml")
        if os.path.isfile(xml):
            try:
                with open(xml, "r", encoding="utf-8", errors="ignore") as fh:
                    txt = fh.read()
                for m in re.finditer(r"<icm:Channel\b([^>]*)>(.*?)</icm:Channel>", txt, re.S):
                    num = re.search(r'icm:Number="(\d+)"', m.group(1))
                    light = re.search(r'<icm:LightSourceParameter[^>]*icm:Name="(\d{3})\s*nm"', m.group(2))
                    if num and light:
                        out[int(num.group(1))] = int(light.group(1))
            except Exception:
                pass
            break
    return out


# Default colour by excitation wavelength (user 2026-11-27: colours automatically from the channel in the XML, not by channel order).
# Nearest line wins; a colour picked on the chip always overrides. Colours = the stain colours of pretty.FC_COLORS
# for the stain usually on that line in the
# 4-channel runs (C1..C4 = DAPI 405, NFH 488, MBP 561, BCAS1 640): DAPI blue (0.24, 0.35, 1.0) = #3D59FF (without cq1map's 0.55 underlay
# dimming), MBP magenta #FF00FF, BCAS1 cyan #00E6E6. 488 stays green (suits GFP / Citrine reporters; the NFH stain colour orange is in the palette).
WAVE_COLORS = [(405, "#3D59FF"), (488, "#00FF00"), (561, "#FF00FF"), (640, "#00E6E6")]


def wave_color(nm: int) -> str:
    return min(WAVE_COLORS, key=lambda wc: abs(wc[0] - nm))[1]


AUTO_OPEN_SCAN = False  # True = tile-scan datasets open in the stitched view instead of "Single image"


def _load_default_colors() -> List[str]:
    colors = _MIP_COLORS
    try:
        import json
        with open(_PIPELINE_JOBS, encoding="utf-8") as fh:
            cfg = json.load(fh).get("mip_defaults", {}).get("channel_colors")
        if cfg:
            colors = [str(c) for c in cfg]
    except (OSError, ValueError):
        pass
    return colors + [c for c in _EXTRA_COLORS if c.upper() not in {x.upper() for x in colors}]


DEFAULT_COLORS = _load_default_colors()

# Channel colour choices, named like napari's colormaps (2026-11-08). A colour is a hex tint (additive blend), except GRAY_R:
# an inverted ramp (high signal = dark on white). As soon as one channel is gray_r, composite() blends ALL channels
# subtractively on white (like stains on paper) -- meant for one channel, a mix of gray_r + colours is still well defined.
GRAY_R = "gray_r"
PALETTE = [("gray", "#ffffff"), ("gray_r", GRAY_R), ("green", "#00ff00"), ("magenta", "#ff00ff"), ("cyan", "#00ffff"),
           ("yellow", "#ffff00"), ("red", "#ff0000"), ("blue", "#0000ff"),
           ("bop orange", "#ff8000"), ("bop purple", "#a040ff"), ("bop blue", "#0080ff"),
           ("pipeline blue", "#0000ff"), ("pipeline amber", "#ffb000"),
           # figure stain colours (pretty.FC_COLORS), selectable on the chip
           ("figure orange (NFH)", "#ff9600"), ("figure magenta (MBP)", "#ff00ff"),
           ("figure cyan (BCAS1)", "#00e6e6"), ("figure blue (DAPI)", "#3d59ff")] + ui.MORE_COLOURS

# ----------------------------
# Dark theme
# ----------------------------
T = dict(bg="#0e0e12", panel="#16161c", widget="#22232b", hover="#2c2e38", border="#33343e",
         fg="#e9e9ee", muted="#8d8e9a", accent="#5aa9ff", accent_dim="#2f5f9e", mark="#ffd24a",
         image_bg="#050507")
UI_FONT = ("Segoe UI", 10)
MONO_FONT = ("Cascadia Mono", 10)
DATA_ROOT = os.environ.get("ZEISS_DATA_ROOT", "")   # start folder of the pickers (empty = none)
# fixed colours of the slots that are not lasers (RGB exports: their own R / G / B; transmitted light white)
SLOT_COLORS = {fd.SLOT_TL: "#ffffff", fd.SLOT_RGB[0]: "#ff0000", fd.SLOT_RGB[1]: "#00ff00", fd.SLOT_RGB[2]: "#0000ff"}


def apply_dark_theme(root: tk.Tk) -> None:
    """Style ttk (clam base) and the root window dark; tk-only widgets are styled where created."""
    root.configure(bg=T["bg"])
    root.option_add("*Font", UI_FONT)
    root.option_add("*TCombobox*Listbox*Background", T["widget"])
    s = ttk.Style(root)
    s.theme_use("clam")
    s.configure(".", background=T["bg"], foreground=T["fg"], fieldbackground=T["widget"],
                bordercolor=T["border"], lightcolor=T["border"], darkcolor=T["border"],
                troughcolor=T["widget"], focuscolor=T["bg"], font=UI_FONT)
    s.configure("TFrame", background=T["bg"])
    s.configure("Panel.TFrame", background=T["panel"])
    s.configure("TLabel", background=T["bg"], foreground=T["fg"])
    s.configure("Muted.TLabel", background=T["bg"], foreground=T["muted"], font=("Segoe UI", 9))
    s.configure("Status.TLabel", background=T["panel"], foreground=T["muted"], padding=(10, 5),
                font=("Segoe UI", 9))
    s.configure("TButton", background=T["widget"], foreground=T["fg"], padding=(12, 5),
                borderwidth=1, relief="flat")
    s.map("TButton", background=[("pressed", T["accent_dim"]), ("active", T["hover"])],
          bordercolor=[("active", T["accent"])])
    s.configure("Accent.TButton", background=T["accent"], foreground="#06121f", padding=(14, 5))
    s.map("Accent.TButton", background=[("pressed", T["accent_dim"]), ("active", "#7dbcff")],
          foreground=[("pressed", "#ffffff")])
    s.configure("TCheckbutton", background=T["bg"], foreground=T["fg"], indicatorbackground=T["widget"],
                indicatorforeground="#06121f", upperbordercolor=T["border"], lowerbordercolor=T["border"],
                padding=(2, 3))
    s.map("TCheckbutton", background=[("active", T["bg"])], foreground=[("active", "#ffffff")],
          indicatorbackground=[("pressed", T["hover"]), ("selected", T["accent"]), ("!selected", T["widget"])],
          indicatorforeground=[("selected", "#06121f")])
    s.configure("Horizontal.TScale", background=T["accent"], troughcolor=T["widget"], bordercolor=T["border"],
                lightcolor=T["accent"], darkcolor=T["accent"])
    s.map("Horizontal.TScale", background=[("active", "#8cc4ff")], lightcolor=[("active", "#8cc4ff")],
          darkcolor=[("active", "#8cc4ff")])
    s.configure("TEntry", fieldbackground=T["widget"], foreground=T["fg"], insertcolor=T["fg"],
                padding=(6, 4), bordercolor=T["border"])
    s.map("TEntry", bordercolor=[("focus", T["accent"])])
    s.configure("TSpinbox", fieldbackground=T["widget"], foreground=T["fg"], insertcolor=T["fg"],
                arrowcolor=T["muted"], background=T["widget"], bordercolor=T["border"])
    s.map("TSpinbox", arrowcolor=[("active", T["accent"])], bordercolor=[("focus", T["accent"])])
    s.configure("TCombobox", fieldbackground=T["widget"], foreground=T["fg"], background=T["widget"],
                arrowcolor=T["muted"], insertcolor=T["fg"], bordercolor=T["border"])
    # clam paints a read-only box light grey by default: white text on it was unreadable
    s.map("TCombobox", fieldbackground=[("readonly", T["widget"])], foreground=[("readonly", T["fg"])],
          selectbackground=[("readonly", T["widget"])], selectforeground=[("readonly", T["fg"])],
          arrowcolor=[("active", T["accent"])], bordercolor=[("focus", T["accent"])])
    root.option_add("*TCombobox*Listbox*Foreground", T["fg"])
    s.configure("TSeparator", background=T["border"])


def _dark_title_bar(root: tk.Tk) -> None:
    """Ask Windows for a dark title bar (Win10 1809+/11); silently does nothing elsewhere."""
    try:
        import ctypes
        root.update_idletasks()
        hwnd = ctypes.windll.user32.GetParent(root.winfo_id())
        on = ctypes.c_int(1)
        for attr in (20, 19):  # DWMWA_USE_IMMERSIVE_DARK_MODE: 20 on 2004+, 19 on older builds
            ctypes.windll.dwmapi.DwmSetWindowAttribute(hwnd, attr, ctypes.byref(on), ctypes.sizeof(on))
    except Exception:
        pass


def _slider(parent, var, from_, to, command, resolution: float = 1.0, length: int = 420, fmt: str = "{:g}",
            style: str = "", count: bool = False):
    """Themed slider with a value readout; returns (frame, ttk.Scale).

    `command()` fires on user changes. The value snaps to `resolution` (ttk.Scale itself is
    continuous), and the readout follows `var`, so programmatic changes show too.
    count=True (Z and T, 2026-11-30): the readout is position / number of positions (1-based, e.g. 3/25); `var` and the
    scale stay 0-based. It shows "–" until the range has been set.
    """
    frame = ttk.Frame(parent)

    def on_move(v):
        val = round(float(v) / resolution) * resolution
        var.set(int(val) if resolution >= 1 else round(val, 3))
        command()

    scale = ttk.Scale(frame, variable=var, from_=from_, to=to, orient="horizontal", length=length,
                      command=on_move, **({"style": style} if style else {}))
    scale.pack(side="left", fill="x", expand=True)
    lbl = ttk.Label(frame, style="Muted.TLabel", width=5, anchor="e")
    lbl.pack(side="left", padx=(6, 0))
    ranged = []   # count=True: set once the scale has a real range

    def show(*_):
        if not count:
            lbl.configure(text=fmt.format(var.get()))
        elif not ranged:
            lbl.configure(text="–")
        else:
            n = int(round(float(scale.cget("to")))) + 1
            i = min(max(int(var.get()), 0), n - 1) + 1
            lbl.configure(text=f"{i}/{n}", width=max(5, 2 * len(str(n)) + 1))

    def range_set(_event):
        ranged.append(True)
        show()

    if count:
        scale.bind("<<RangeChanged>>", range_set, add="+")   # sent by ttk.Scale.configure(from_ / to)
    var.trace_add("write", show)
    show()
    return frame, scale
GRID_TILE_PX = 768 if LITE else 1024   # grid panels are downsampled to at most this many px per side
THUMB_PX = 300 if LITE else 400        # overview thumbnails: at most this many px per side
DISPLAY_OVERSAMPLE = 1.0 if LITE else 1.25   # single view is composed at ~this x the canvas size (not full resolution)
if LITE and tile_scan is not None:
    tile_scan.MOSAIC_PX = 1600         # stitched tile-scan preview: smaller on weak computers (default 2600)
GRID_GAP = 6
PAN_DRAG_PX = 4   # a held left mouse button must move this many screen pixels before it pans instead of clicking
WAIT_MS = 250  # another image not drawn after this long: the old picture is hidden (_hide_old_picture)

# ----------------------------
# Rendering
# ----------------------------

def _hex_to_rgb(h: str) -> np.ndarray:
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)], dtype=np.float32)


# Tone curve per channel (added 2026-11-27, user: "more options to adjust brightness, like gamma ... especially for videos").
# Applied AFTER min/max (n = 0..1), so min and max keep their meaning: ("linear", 1) | ("gamma", g): n ** g, g < 1 lifts
# faint structures | ("asinh", k): asinh(k n) / asinh(k), k > 1 compresses a long bright tail (bright cells next to faint
# processes) more evenly than gamma. Display / export only; a non-linear curve is written into every file note.
TONE_CURVES = ("linear", "gamma", "asinh")
TONE_DEFAULT = {"linear": 1.0, "gamma": 0.6, "asinh": 10.0}


def norm_tone(tone) -> Tuple[str, float]:
    """A tone spec as (curve, value); anything unusable or neutral (gamma 1, asinh <= 0) becomes ('linear', 1)."""
    try:
        curve, val = tone
        val = float(val)
    except (TypeError, ValueError):
        return ("linear", 1.0)
    if curve == "gamma" and val > 0 and abs(val - 1.0) > 1e-9:
        return ("gamma", val)
    if curve == "asinh" and val > 0:
        return ("asinh", val)
    return ("linear", 1.0)


def apply_tone(n: np.ndarray, tone) -> np.ndarray:
    """In place on a float32 array already scaled to 0..1 (see TONE_CURVES)."""
    curve, val = norm_tone(tone)
    if curve == "gamma":
        np.power(n, val, out=n)
    elif curve == "asinh":
        n *= val
        np.arcsinh(n, out=n)
        n *= 1.0 / float(np.arcsinh(val))
    return n


def tone_text(tones: Dict[int, tuple], chans) -> str:
    """'' when every shown channel is linear, else e.g. 'tone C1 gamma 0.6, C2 linear' (for status lines and file notes)."""
    specs = {c: norm_tone(tones.get(c)) for c in chans}
    if all(s[0] == "linear" for s in specs.values()):
        return ""
    return "tone " + ", ".join(f"C{c} {s[0]}" + (f" {s[1]:g}" if s[0] != "linear" else "") for c, s in specs.items())


BF_UNDERLAY = 0.35   # brightfield in a merge with fluorescence: drawn at this brightness under it (user 2026-11-27: "dim grey underlay")


def composite(planes: List[np.ndarray], colors: List[str], p_low: float, p_high: float,
              as_uint8: bool = False, ranges: Optional[List[Optional[Tuple[float, float]]]] = None,
              tones: Optional[List] = None, underlay: Optional[List[bool]] = None) -> np.ndarray:
    """Percentile-normalize each channel and additively blend into an RGB image (float32 0..1, or uint8).

    Works in place on one (3, H, W) float32 buffer and only touches the colour components a channel actually has
    (blue/magenta/cyan/amber use 1-2 of 3), ~3x faster and far fewer temporaries than the earlier broadcast version;
    `as_uint8` returns the display-ready 8-bit image (a quarter of the memory and of the draw time).
    `ranges`: per plane a fixed (min, max) in intensity units (locked contrast) or None = this image's percentiles.
    `tones`: per plane a tone spec (see TONE_CURVES) or None = linear (the image is then byte-identical to before).
    `underlay`: per plane True = brightfield; when at least one other plane is in the merge, it is scaled to BF_UNDERLAY (dim grey
    under the fluorescence). Alone it is shown at full range."""
    h, w = planes[0].shape
    dim = (underlay is not None and any(underlay[:len(planes)]) and not all(underlay[:len(planes)]))
    on_white = GRAY_R in colors   # subtractive blend on white (see GRAY_R)
    acc = np.ones((3, h, w), np.float32) if on_white else np.zeros((3, h, w), np.float32)
    for i, (img, col) in enumerate(zip(planes, colors)):
        if ranges is not None and i < len(ranges) and ranges[i] is not None:
            lo, hi = ranges[i]
        else:
            sub = img[::4, ::4]  # percentiles on a subsample: plenty for display, much faster
            lo, hi = np.percentile(sub, [p_low, p_high])
        n = img.astype(np.float32)
        n -= lo
        n *= 1.0 / max(float(hi) - float(lo), 1e-6)
        np.clip(n, 0.0, 1.0, out=n)
        if tones is not None and i < len(tones) and tones[i] is not None:
            apply_tone(n, tones[i])
        if dim and i < len(underlay) and underlay[i]:
            n *= BF_UNDERLAY
        rgb3 = np.ones(3, np.float32) if col == GRAY_R else (1.0 - _hex_to_rgb(col) if on_white else _hex_to_rgb(col))
        for k, comp in enumerate(rgb3):
            if comp > 0:
                if on_white:
                    acc[k] -= n if comp >= 0.999 else n * comp
                else:
                    acc[k] += n if comp >= 0.999 else n * comp
    np.clip(acc, 0.0, 1.0, out=acc)
    if as_uint8:
        out = np.empty((h, w, 3), np.uint8)
        acc *= 255.0
        acc += 0.5
        for k in range(3):
            np.copyto(out[..., k], acc[k], casting="unsafe")
        return out
    return np.ascontiguousarray(np.moveaxis(acc, 0, -1))


_PRETTY = None


def _pretty():
    """pretty.py (vendored from the cq1map library; numpy + Pillow only): the 'clean' display (added 2026-11-27)."""
    global _PRETTY
    if _PRETTY is None:
        import pretty
        _PRETTY = pretty
    return _PRETTY


def clean_planes(planes: Dict[int, np.ndarray], um_per_px, settings) -> Dict[int, np.ndarray]:
    """Display only: top-hat haze removal (needs the pixel size) + unsharp (cq1map.pretty.clean; its Gaussian is 0 since 2026-11-30,
    smoothing is per channel: smooth_planes, applied before). settings None = unchanged.
    Keys of `planes` are channel numbers; channels in settings.skip_ch (transmitted light / brightfield) are left untouched
    (2026-11-29, as in the VisiView and CQ1 browsers)."""
    if settings is None:
        return planes
    p = _pretty()
    skip = getattr(settings, "skip_ch", None) or set()
    return {c: (a if a is None or c in skip else p.clean(a, um_per_px, settings)) for c, a in planes.items()}


def clean_legend(clean_s, haze: bool, nonlinear: bool) -> str:
    """cq1map.pretty.legend_text with its last sentence replaced (2026-11-29, user: "yes fix both"; as in the VisiView viewer):
    that sentence is figure's ("linear contrast per channel, 0 to the Nth percentile, the same for all panels of the
    figure; no gamma ...; DAPI not shown in the merge") and is not true here, where the range is each image's low % - high % or
    the locked range, a tone curve may be used and every ticked channel is shown. Range and tone are named in the same note."""
    txt = _pretty().legend_text(clean_s, haze=haze)
    head, marker, _tail = txt.partition("linear contrast per channel")
    if not marker:   # the other tool's wording changed: stop, never write an unchecked contrast sentence
        raise ValueError("cq1map.pretty.legend_text no longer has the expected contrast sentence; check clean_legend")
    contrast = ("contrast range per channel and tone curve as named in this note (non-linear, display only)" if nonlinear
                else "linear contrast per channel, range as named in this note; no gamma")
    txt = f"{head}{contrast}; no local contrast."
    skip = sorted(getattr(clean_s, "skip_ch", None) or ())
    if skip:
        txt += " Clean is not applied to brightfield channels (" + "+".join(f"C{c}" for c in skip) + ")."
    return txt


def _style_swatch(lbl, col: str, text=None) -> None:
    """Colour chip of a channel: the tint itself; gray_r (not a hex colour) is white with a black-to-white 'inverted' mark."""
    if col == GRAY_R:
        lbl.configure(bg="#ffffff", fg="#000000", text="inv", font=("Segoe UI", 7))
    else:
        lbl.configure(bg=col, text=text or "", fg="#ffffff")


def _to_u8(rgb: np.ndarray) -> np.ndarray:
    """Float 0..1 RGB -> uint8 (a quarter of the memory; matplotlib draws it faster). uint8 input passes through."""
    if rgb.dtype == np.uint8:
        return rgb
    return (np.clip(rgb, 0.0, 1.0) * 255.0 + 0.5).astype(np.uint8)


def grid_mosaic(tiles: List[np.ndarray], names: List[str]):
    """Lay RGB tiles out in a near-square grid; returns (mosaic, [(x, y, name), ...]) for labels."""
    n = len(tiles)
    cols = int(np.ceil(np.sqrt(n)))
    rows = int(np.ceil(n / cols))
    h, w = tiles[0].shape[:2]
    out = np.full((rows * h + (rows - 1) * GRID_GAP, cols * w + (cols - 1) * GRID_GAP, 3), 0.09, np.float32)
    labels = []
    for i, (tile, name) in enumerate(zip(tiles, names)):
        r, c = divmod(i, cols)
        y0, x0 = r * (h + GRID_GAP), c * (w + GRID_GAP)
        out[y0:y0 + tile.shape[0], x0:x0 + tile.shape[1]] = tile
        labels.append((x0 + 8, y0 + h - 8, name))  # bottom-left, clear of the title line
    return out, labels


class _ExportCancelled(Exception):
    """Raised inside the PNG export worker when the user pressed 'Cancel PNG export'."""


def export_peak_gb(h: int, w: int, n_ch: int) -> float:
    """Rough peak RAM of a PNG export of an h x w image with n_ch channels: one float32 plane per channel, the blend's
    num/den/out and composite's float32 accumulator (3 planes), the uint8 RGB."""
    return h * w * (4 * n_ch + 4 * 3 + 12 + 3) / 1e9


def _short_note(short: Dict[int, int], zi: int) -> str:
    """Status-line warning for channels whose Z stack ends before plane `zi` (0-based), e.g. a CQ1 camera dropout that
    truncated DAPI: those channels are shown blank there instead of repeating their last plane."""
    if not short:
        return ""
    parts = ", ".join(f"C{c} has only {n} z" for c, n in sorted(short.items()))
    return f"   |   ⚠ {parts}: blank at Z {zi + 1}"


CROP_UM_DEFAULT = 83.0   # side of a crop box in µm (2026-11-30); = 512 px, the former default, at 0.162 µm/px (CQ1 40x)

AUTO_SATURATED = 0.35   # % of pixels saturated by "Auto" (Fiji's default), split between both ends


def ortho_range(xy: np.ndarray, xz: np.ndarray, yz: np.ndarray, plow: float, phigh: float) -> Tuple[float, float]:
    """Unlocked contrast of one channel in the Ortho view (2026-11-29, user saw saturated XZ / YZ): the percentiles of the
    XY panel, with the maximum raised to the same percentile of XZ + YZ when that is higher. (Before: XY only, so a dim XY
    plane clipped up to 80 % of the section pixels, the CQ1 viewer's internal test)"""
    lo, hi = np.percentile(xy[::2, ::2], [plow, phigh])
    side = np.percentile(np.concatenate([xz.ravel(), yz.ravel()]), phigh)
    return float(lo), float(max(hi, side))


def _thin(img: np.ndarray) -> np.ndarray:
    """Every 2nd row and column of a very large plane; pooled 1-D pixels ("Auto T/Z") are used as they are (2026-11-30:
    indexing them as a plane raised, so "Auto T/Z" failed above 4 million pooled pixels)."""
    return img[::2, ::2] if img.ndim == 2 and img.size > 4_000_000 else img


def auto_range(img: np.ndarray) -> Tuple[float, float]:
    """Fiji-style auto contrast of one channel: (min, max) with AUTO_SATURATED % of the pixels clipped."""
    sub = _thin(img)
    lo, hi = np.percentile(sub, [AUTO_SATURATED / 2, 100 - AUTO_SATURATED / 2])
    if hi <= lo:
        hi = lo + 1
    return float(lo), float(hi)


AUTO_FLOOR_PCT = 25.0   # "Auto": minimum of a fluorescence channel = this percentile (2026-11-29, "idea 1" of auto_multichannel)


def auto_button_range(img: np.ndarray, brightfield: bool, p_low: float, p_high: float) -> Tuple[float, float]:
    """The range "Auto" / "Auto T/Z" lock. Fluorescence: min = the AUTO_FLOOR_PCT percentile (darker background, so several
    channels do not add up to a pale merge; the dimmest pixels turn black), max as auto_range. Brightfield: its normal
    contrast (low % - high %)."""
    sub = _thin(img)
    if brightfield:
        lo, hi = np.percentile(sub, [p_low, p_high])
    else:
        lo, hi = np.percentile(sub, AUTO_FLOOR_PCT), auto_range(img)[1]
    return float(lo), float(max(hi, lo + 1))


def smooth_plane(img: Optional[np.ndarray], sigma) -> Optional[np.ndarray]:
    """Per-channel smoothing (display only): Gaussian of `sigma` CAMERA pixels on the full-resolution plane, before any
    resizing or 'clean'. sigma None / 0 = the plane unchanged."""
    if img is None or not sigma:
        return img
    return _pretty().gaussian(img, float(sigma))


def smooth_planes(planes: Dict[int, np.ndarray], smooth: Optional[Dict[int, float]]) -> Dict[int, np.ndarray]:
    """smooth_plane for every channel that has a sigma in `smooth` {channel: sigma}."""
    if not smooth:
        return planes
    return {c: smooth_plane(a, smooth.get(c)) for c, a in planes.items()}


def smooth_text(smooth: Optional[Dict[int, float]], chans) -> str:
    """'' or e.g. 'smoothed C2 sigma 1 px (Gaussian, camera pixels)' for the shown channels (status line, file notes)."""
    parts = [f"C{c} sigma {smooth[c]:g} px" for c in chans if smooth and smooth.get(c)]
    return f"smoothed {', '.join(parts)} (Gaussian, camera pixels)" if parts else ""




def _nice_bar_um(width_px: int, um_per_px: float) -> float:
    """Scale-bar length: the 'nice' value (1, 2, 5, 10 ...) closest to a fifth of the image width."""
    nice = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]
    return min(nice, key=lambda v: abs(v - width_px * um_per_px / 5))


def burn_scale_bar(img: np.ndarray, um_per_px: float, label: bool = False) -> np.ndarray:
    """Draw a white scale bar (+ its length as text if `label`) into a uint8 image (H, W) or (H, W, 3), bottom-right
    (for PNG export). The length is `_nice_bar_um(width, um_per_px)`; without the label it is in the file name/metadata."""
    from PIL import Image, ImageDraw, ImageFont
    h, w = img.shape[:2]
    length = _nice_bar_um(w, um_per_px)
    px = length / um_per_px
    pil = Image.fromarray(img)
    d = ImageDraw.Draw(pil)
    white = 255 if img.ndim == 2 else (255, 255, 255)
    margin = max(4, round(min(h, w) * 0.03))
    thick = max(2, round(w * 0.006))
    x1, y1 = w - margin, h - margin
    x0, y0 = x1 - px, y1 - thick
    d.rectangle([x0, y0, x1, y1], fill=white)
    if not label:
        return np.asarray(pil)
    try:
        font = ImageFont.truetype("arial.ttf", max(10, round(w * 0.022)))
    except OSError:
        font = ImageFont.load_default()
    text = f"{length:g} µm" if length < 1000 else f"{length / 1000:g} mm"
    l, t, r, b = d.textbbox((0, 0), text, font=font)
    d.text(((x0 + x1) / 2 - (r - l) / 2 - l, y0 - thick - (b - t) - t), text, fill=white, font=font)
    return np.asarray(pil)


def save_image(path: str, img: np.ndarray, um_per_px: Optional[float], note: str) -> None:
    """Write the export by file extension: `.tif` / `.tiff` = an ImageJ TIFF (8-bit grey or RGB) whose pixel size Fiji
    reads (resolution in px/µm + unit 'micron' in the ImageJ metadata; PNG pixel sizes are ignored by Fiji), else PNG."""
    if os.path.splitext(path)[1].lower() in (".tif", ".tiff"):
        import tifffile
        kw = {}
        if um_per_px:
            kw["resolution"] = (1.0 / um_per_px, 1.0 / um_per_px)
        tifffile.imwrite(path, img, imagej=True, photometric="rgb" if img.ndim == 3 else "minisblack",
                         metadata={"unit": "micron" if um_per_px else "pixel", "Info": note}, **kw)
        return
    save_png(path, img, um_per_px, note)


def save_png(path: str, img: np.ndarray, um_per_px: Optional[float], note: str) -> None:
    """Write an 8-bit PNG (grey or RGB) with the pixel size as resolution (DPI) and a text note."""
    from PIL import Image
    from PIL.PngImagePlugin import PngInfo
    info = PngInfo()
    info.add_text("Description", note)
    if um_per_px:
        info.add_text("PixelSize_um", f"{um_per_px:.6g}")
    kw = {"dpi": (25400.0 / um_per_px,) * 2} if um_per_px else {}
    Image.fromarray(img).save(path, pnginfo=info, **kw)


# ----------------------------
# GUI
# ----------------------------

class MapWindow:
    """Separate window with the stitched well overview and every field's footprint on it.

    Built with the cq1map library (see roi_map.py; until 2026-11-27 older ROI tool ). Footprint colours: red = field with images,
    grey = in the protocol but not in the opened data, gold = marked, blue = currently shown.
    Left click opens a field, wheel zooms at the cursor, right/middle drag pans.
    """

    def __init__(self, parent: tk.Tk, on_pick, on_close):
        self.on_pick, self.on_close = on_pick, on_close
        self.top = tk.Toplevel(parent)
        self.top.configure(bg=T["bg"])
        self.top.protocol("WM_DELETE_WINDOW", self.close)
        self.fig = Figure(facecolor=T["image_bg"])
        self.ax = self.fig.add_axes([0.01, 0.01, 0.98, 0.98])
        self.ax.set_axis_off()
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.top)
        w = self.canvas.get_tk_widget()
        w.configure(bg=T["image_bg"], highlightthickness=0)
        w.pack(fill="both", expand=True)
        self.status = tk.StringVar(value="")
        ttk.Label(self.top, textvariable=self.status, style="Status.TLabel").pack(fill="x")
        self.wm = None
        self.well: Optional[int] = None
        self.rects: Dict[int, "matplotlib.patches.Rectangle"] = {}
        self._pan = None
        self._sized = False
        self.canvas.mpl_connect("button_press_event", self._press)
        self.canvas.mpl_connect("button_release_event", lambda e: setattr(self, "_pan", None))
        self.canvas.mpl_connect("motion_notify_event", self._motion)
        self.canvas.mpl_connect("scroll_event", self._scroll)
        _dark_title_bar(self.top)

    def close(self) -> None:
        self.top.destroy()
        self.on_close()

    def alive(self) -> bool:
        try:
            return bool(self.top.winfo_exists())
        except tk.TclError:
            return False

    def show_map(self, well: int, wm) -> None:
        from matplotlib.patches import Rectangle
        self.well, self.wm = well, wm
        self.ax.clear()
        self.ax.set_axis_off()
        self.ax.imshow(wm.img, cmap="gray", interpolation="bilinear")
        self.rects = {}
        fw, fh = wm.field_px
        for f, (cx, cy) in wm.boxes.items():
            r = Rectangle((cx - fw / 2, cy - fh / 2), fw, fh, fill=True)
            self.ax.add_patch(r)
            self.rects[f] = r
            self.ax.text(cx, cy - fh / 2 - 2, f"F{f}", color=T["mark"], fontsize=7, ha="center", va="bottom",
                         clip_on=True)
        h, w = wm.img.shape
        self.ax.set_xlim(0, w)
        self.ax.set_ylim(h, 0)
        self.ax.set_aspect("equal")
        self.top.title(f"Well map - well {well}")
        if not self._sized:  # size the window to the map's shape once
            self._sized = True
            sh = self.top.winfo_screenheight()
            hh = min(sh - 140, 950)
            ww = int(min(max(hh * w / h + 20, 420), 1200)) if h >= w else 1100
            if h < w:
                hh = int(min(max(ww * h / w + 60, 360), sh - 140))
            self.top.geometry(f"{ww}x{hh}+40+40")
        self.canvas.draw_idle()

    def update(self, current: Optional[int], present: set, marked: set) -> None:
        """Recolour footprints: `current` field, `present` (has data), `marked` (user marks)."""
        if not self.rects:
            return
        for f, r in self.rects.items():
            if f == current:
                r.set(edgecolor=T["accent"], facecolor=T["accent"], alpha=1.0, linewidth=2.2)
                r.set_facecolor((*self._rgb(T["accent"]), 0.30))
            elif f in marked:
                r.set_edgecolor(T["mark"])
                r.set_facecolor((*self._rgb(T["mark"]), 0.35))
                r.set_linewidth(1.8)
            elif f in present:
                r.set_edgecolor("#ff5a5a")
                r.set_facecolor((1, 0.35, 0.35, 0.06))
                r.set_linewidth(1.1)
            else:
                r.set_edgecolor("#6b6c76")
                r.set_facecolor((0.4, 0.4, 0.45, 0.04))
                r.set_linewidth(0.8)
        n_marked = len([f for f in marked if f in self.rects])
        self.status.set(f"Well {self.well}: {len(self.rects)} fields in protocol, {len(present)} with data, "
                        f"{n_marked} marked   |   click = open · wheel = zoom · right-drag = pan")
        if current in self.wm.boxes:  # keep the current field in view if the user has zoomed in
            cx, cy = self.wm.boxes[current]
            (x0, x1), (y1, y0) = self.ax.get_xlim(), self.ax.get_ylim()
            if not (x0 <= cx <= x1 and y0 <= cy <= y1):
                dx, dy = cx - (x0 + x1) / 2, cy - (y0 + y1) / 2
                self.ax.set_xlim(x0 + dx, x1 + dx)
                self.ax.set_ylim(y1 + dy, y0 + dy)
        self.canvas.draw_idle()

    @staticmethod
    def _rgb(hex_color: str):
        return tuple(int(hex_color[i:i + 2], 16) / 255 for i in (1, 3, 5))

    # ---- interaction ----
    def _press(self, e) -> None:
        if e.inaxes is not self.ax or e.xdata is None:
            return
        if e.button in (2, 3):
            self._pan = (e.xdata, e.ydata)
        elif e.button == 1 and self.wm is not None:
            fw, fh = self.wm.field_px
            hits = [(abs(e.xdata - cx) / fw + abs(e.ydata - cy) / fh, f) for f, (cx, cy) in self.wm.boxes.items()
                    if abs(e.xdata - cx) <= fw * 0.65 and abs(e.ydata - cy) <= fh * 0.65]
            if hits:
                self.on_pick(self.well, min(hits)[1])

    def _motion(self, e) -> None:
        if self._pan is None or e.inaxes is not self.ax or e.xdata is None:
            return
        dx, dy = self._pan[0] - e.xdata, self._pan[1] - e.ydata
        x0, x1 = self.ax.get_xlim()
        y1, y0 = self.ax.get_ylim()
        self.ax.set_xlim(x0 + dx, x1 + dx)
        self.ax.set_ylim(y1 + dy, y0 + dy)
        self.canvas.draw_idle()

    def _scroll(self, e) -> None:
        if e.inaxes is not self.ax or e.xdata is None or self.wm is None:
            return
        k = 0.8 if e.button == "up" else 1.25
        x0, x1 = self.ax.get_xlim()
        y1, y0 = self.ax.get_ylim()
        h, w = self.wm.img.shape
        nx0, nx1 = e.xdata - (e.xdata - x0) * k, e.xdata + (x1 - e.xdata) * k
        ny0, ny1 = e.ydata - (e.ydata - y0) * k, e.ydata + (y1 - e.ydata) * k
        if nx1 - nx0 > w * 1.05 or ny1 - ny0 > h * 1.05:  # don't zoom out past the whole map
            nx0, nx1, ny0, ny1 = 0, w, 0, h
        self.ax.set_xlim(nx0, nx1)
        self.ax.set_ylim(ny1, ny0)
        self.canvas.draw_idle()


class StackBrowser:
    def __init__(self, root: tk.Tk, initial_path: str = ""):
        self.root = root
        root.title("Zeiss LSM viewer (read only; zips are not extracted)")
        self._vkey = None   # key whose voxel size the `voxel` property returns (set on the Tk thread by _render)
        self._voxel_default = None
        root.geometry("1400x900")

        self.cache = PlaneCache()
        self.index: Index = {}
        self.keys: List[Tuple[int, int]] = []
        self.channels: List[int] = []
        # (W, F, T, Z) -> "field" | "scan"; Z = 1-based plane, 0 = the MIP (a mark is for exactly what was on screen)
        self.marks: Dict[Tuple[int, int, int, int], str] = {}
        self._saved_marks: Dict[Tuple[int, int, int, int], str] = {}   # marks as last written to a CSV
        # crop picker (2026-11-08): boxes of a fixed size on the single image, a separate list and CSV (the marks above are
        # unchanged). One dict per box: well, field, t, y0, x0, size (full-resolution px), kind, n_z, chans.
        self.crops: List[dict] = []
        self._saved_crops: List[dict] = []                               # as last written to a CSV
        self.crop_var = tk.BooleanVar(value=False)                       # crop mode on / off (key c)
        self.crop_px = tk.IntVar(value=512)                              # box size in full-resolution pixels
        self.crop_um = tk.StringVar(value=f"{CROP_UM_DEFAULT:g}")        # box side in µm, used when the pixel size is known
        # which folder load is current: answers of earlier loads' threads are dropped (_poll); what the picture on screen shows
        self._load_no = 0
        self._asked: tuple = (0, None)               # (generation, _view_id) of the picture being made
        self._screen_view: Optional[tuple] = None    # _view_id of the picture on screen
        # 'old picture hidden while another image loads' (2026-12-03): what the picture on screen / the last request shows
        self._picture_what: Optional[tuple] = None
        self._asked_what: Optional[tuple] = None
        self._wait_msg = None
        self.crop_kind = tk.StringVar(value="positive")                  # positive (structure in it) | empty (none)
        self._crop_geom = None                                           # (full h, full w, display step) of the image shown
        # overview <-> close-up links of the open folder (closeups.folder_links), drawn boxes
        self._links = None
        self._box_artists = []
        self._boxes_on = True
        self._guesses: Dict[str, dict] = {}       # overview member -> {label: box} from image matching (backup only)
        self._came_from = None                    # (overview key, label) of the last close-up opened from a box
        self._back_to = None                      # close-up key to return to with w from its overview
        # orthogonal view (ZEN "Ortho"): cut position in full-resolution px, thickness, layout
        self._ortho_xy = None                     # (x, y) of the cut lines, None = image centre
        self.ortho_thick_var = tk.IntVar(value=1)
        self._ortho_layout = None                 # dict: step, fz, h, w, nzs, gap (display px) of the image shown
        self._ortho_artists = []
        self._ortho_roi = None                    # zoomed XY area (x0, y0, x1, y1) full px; None = whole image
        self._crop_artists: list = []
        self._crop_prev = None                                           # dashed preview box that follows the mouse
        self._crop_t = 0.0
        # montage frames (2026-11-27): views kept for a figure montage (key k), a list and a CSV of their own
        self.frames: List[dict] = []
        self._saved_frames: List[dict] = []                              # as last written to a CSV
        self._frames_picked = 0                                          # running number: order of picking
        self._shown = None                                               # what the single image on screen is made of
        self._frame_artists: list = []
        self._loaded_path = ""                                           # folder whose data is shown
        # marks of another source of the same run that could not be mapped onto the open one (raw tiles <-> Stacks\):
        # folder -> {"marks", "sources", "saved"}; they come back when that folder is opened again and are saved too
        self._parked: Dict[str, dict] = {}
        self._carry = None          # snapshot of the previous source's marks while the next one loads
        self._origin = None         # last carry: {path, to, orig marks, derived: new mark -> {original marks}}
        self._scan_done = False     # scan info for the current load has arrived (needed to map tiles <-> mosaics)
        self.ch_names: Dict[int, str] = {}
        self.sources: Dict[Tuple[int, int], str] = {}  # stacks mode: key -> stack file
        self.mode = "raw"
        self._results: "queue.Queue" = queue.Queue()
        self._gen = 0  # bumped per render request; stale results are dropped
        self._walk_keys = None                 # compressed stacks waiting for the background page walk
        self._times_info: Dict[tuple, object] = {}   # field -> time_points(...) result, or "loading"
        self._view_info = None                 # (field, T) of the single image / channels view being rendered
        self._stamp_artist = None
        self._stamp_note = ""
        self._walk_stop = threading.Event()    # set when another folder is loaded / the window closes
        self._im = None

        self.path_var = tk.StringVar(value=initial_path)
        self.t_var = tk.IntVar(value=0)
        self.z_var = tk.IntVar(value=0)
        self.mip_var = tk.BooleanVar(value=False)  # single Z plane by default; the MIP is opt-in (checkbox / space)
        self.plow_var = tk.DoubleVar(value=1.0)
        self.phigh_var = tk.DoubleVar(value=99.8)
        # 'clean' display (2026-11-27, cq1map.pretty = figure recipe): top-hat haze removal + Gaussian, display / export only
        self.clean_var = tk.BooleanVar(value=False)
        self.clean_bg_var = tk.StringVar(value="25")      # top-hat radius, um
        self._clean_now = None                            # settings of the last render (read on the Tk thread), used by exports
        # tone curve per channel (2026-11-27): channel -> (curve, value), missing = linear; 'γ' entry in the contrast row
        # sets gamma for ALL channels, the Min/Max window sets curve and value per channel
        self.ch_tone: Dict[int, Tuple[str, float]] = {}
        # per-channel smoothing (2026-11-30, as in the CQ1 browser): channel -> Gaussian sigma in camera pixels (missing = off)
        self.ch_smooth: Dict[int, float] = {}
        self.ch_smooth_vars: Dict[int, tk.StringVar] = {}
        self._smooth_sig: Dict[int, tuple] = {}
        self._smooth_now: Dict[int, float] = {}   # smoothing of the last render, used by exports (as _clean_now)
        self.gamma_var = tk.StringVar(value="1")
        # contrast: off = every image scaled by its own low/high % (default); on = fixed per-channel min/max
        # (set by "Auto" from the image on screen, or by hand in the Min/Max window) so images are comparable
        self.lock_var = tk.BooleanVar(value=False)
        self.fixed_contrast: Dict[int, Tuple[float, float]] = {}   # channel -> (min, max), intensity units
        # channel -> (source mode, channel name) the range was set for: a lock must not move to another stain when a
        # folder with different channels is opened (raw C# and stack channels need not match, e.g. 5 raw / 4 stack)
        self._fixed_sig: Dict[int, Tuple[str, str]] = {}
        self._chan_max: Dict[int, float] = {}                        # channel -> brightest value seen (slider range)
        self._last_planes: Dict[int, np.ndarray] = {}                # channel -> plane last shown (for Auto)
        self.contrast_win = None
        self.status_var = tk.StringVar(value="Choose a dataset folder and click Load.")
        self.ch_vars: Dict[int, tk.BooleanVar] = {}
        self.ch_colors: Dict[int, str] = {}
        self._picked_colors_by_name: Dict[str, str] = {}   # picked colour per channel NAME
        self._picked_colors: set = set()        # channels whose colour was picked on the chip (beats the XML colour)
        self._bf: set = set()                   # brightfield / phase channels of the open folder (from the XML)
        self._channel_waves: Dict[int, int] = {}  # excitation nm per channel from MeasurementProtocol.xml (2026-11-27)
        self.fps_var = tk.DoubleVar(value=5.0)
        self.loop_var = tk.BooleanVar(value=True)
        self.play_axis: Optional[str] = None  # None | "z" | "t"
        self._play_id = None
        # View mode: "single" image, "channels" = one panel per channel of the current image,
        # "all" = one tile per image (field) in the folder. grid_var/overview_var mirror it
        # (kept as the flags the render code reads); change it only through _set_view().
        self.view_var = tk.StringVar(value="single")
        self.grid_var = tk.BooleanVar(value=False)
        self.grey_var = tk.BooleanVar(value=False)
        self.merge_var = tk.BooleanVar(value=True)   # channels view: extra merge panel of the checked channels
        self.scale_var = tk.BooleanVar(value=True)   # scale bar on the image (single / channels / tile-scan views)
        # stitched view, shading / bleach profiles of figure stitch_v3 (display only; status line says so)
        self.even_var = tk.BooleanVar(value=False)   # off by default: can over-correct (internal test)
        self.voxel = None                            # (z, y, x) um, from the OME-XML; None = unknown
        self._bar_artists: list = []
        self._last_um = None
        self._tile_texts: list = []
        self.proj: Index = {}  # CQ1 Projection\ planes (raw mode): (W,F) -> T -> C -> [(0, path)]
        self.overview_var = tk.BooleanVar(value=False)
        self._thumbs: Dict[tuple, np.ndarray] = {}  # (key, T, C) -> downsampled plane, RAM only
        self._ov_layout = None  # (cols, tile_h, tile_w, [key per tile]) of the last overview sheet
        self.roi_info = None  # roi_map.RoiInfo of the opened run (None: no MeasurementProtocol/Map found)
        self.well_maps: Dict[int, object] = {}  # well -> roi_map.WellMap (RAM only)
        self._map_loading: set = set()
        self.map_win: Optional[MapWindow] = None
        self.map_var = tk.BooleanVar(value=False)
        # measurement description (MeasurementDescription.xml of the run): shown in a panel above the image, off by default
        self.desc_var = tk.BooleanVar(value=False)
        self._desc = None        # (xml path, [(date, user, text)]) | None = no file | "loading"
        self.scan_info = None  # tile_scan.ScanInfo: multi-tile areas of the run (None: single fields only)
        self._scan_geo: Dict[tuple, object] = {}  # (grid, T, step) -> tile_scan.Geometry (measured only)
        self._scan_layout = None  # (well, {field: (x0, y0, x1, y1)}) of the last stitched image, for clicks
        self.view_radios: Dict[str, ttk.Radiobutton] = {}

        apply_dark_theme(root)
        self._ortho_cleaner = ortho_clean.OrthoClean()   # cleaned planes of the Ortho picture ('clean')
        try:  # own window icon instead of Tk's feather (default=True: also for the map window)
            import base64
            from app_icon import png_bytes
            self._icons = [tk.PhotoImage(data=base64.b64encode(png_bytes(s))) for s in (64, 32)]
            root.iconphoto(True, *self._icons)
        except Exception:
            pass
        self._build()
        root.protocol("WM_DELETE_WINDOW", self._on_close)   # ask about unsaved marks first
        _dark_title_bar(root)
        root.after(50, self._poll)
        if initial_path:
            root.after(100, self._load)

    # the pixel size is per image here (one acquisition mixes 20x 0.334 and 40x 0.166 um/px), not per folder.
    # Every `self.voxel` of the CQ1 code now reads the voxel of the image being shown (self._vkey, set by _render on the
    # Tk thread, so worker threads never touch Tk); None = unknown (no scale bar, never a made-up 1.0).
    @property
    def voxel(self):
        ki = fd.key_info(self._loaded_path, self._vkey) if self._vkey is not None else None
        if ki is not None:
            return ki.voxel
        return self._voxel_default

    @voxel.setter
    def voxel(self, value):
        self._voxel_default = value

    def _save_dir(self) -> Optional[str]:
        """start folder of the save dialogs = the folder of the opened zip (a dataset is not a folder)."""
        z, _f = fd.parse_spec(self._loaded_path or self.path_var.get() or "")
        d = os.path.dirname(z) if z else ""
        return d if d and os.path.isdir(d) else None

    def _pick_dataset(self, path: str) -> Optional[str]:
        """list the zip folders with images under `path` (a folder of zips or one zip); returns the chosen spec.
        A zip with a single image folder is opened directly."""
        self.status_var.set(f"Listing the zip folders in {path} ...")
        self.root.update_idletasks()
        try:
            entries = [e for e in fd.list_datasets(path) if e[0]]
        except OSError as e:
            messagebox.showerror("Cannot list", str(e))
            return None
        if not entries:
            messagebox.showerror("Nothing found", f"No folder with .lsm / .czi / .tif files in\n{path}")   # Confocal
            return None
        if len(entries) == 1:
            return entries[0][0]
        top = tk.Toplevel(self.root)
        top.title("Choose a folder in the zips")
        top.configure(bg=T["panel"])
        top.transient(self.root)
        ttk.Label(top, text="Double-click a zip :: folder to open it (images are read from the zip, nothing is extracted)",
                  style="Muted.TLabel").pack(anchor="w", padx=8, pady=(8, 4))
        lb = tk.Listbox(top, width=90, height=min(30, len(entries)), font=MONO_FONT, bg=T["panel"], fg=T["fg"],
                        selectbackground=T["accent_dim"], selectforeground="#ffffff", highlightthickness=1,
                        highlightbackground=T["border"], bd=0, relief="flat", activestyle="none", exportselection=False)
        lb.pack(fill="both", expand=True, padx=8, pady=4)
        for _s, text in entries:
            lb.insert("end", text)
        cur = self._loaded_path
        lb.selection_set(next((i for i, e in enumerate(entries) if e[0] == cur), 0))
        lb.see(lb.curselection()[0])
        out = [None]

        def ok(_e=None):
            sel = lb.curselection()
            if sel:
                out[0] = entries[sel[0]][0]
            top.destroy()
        lb.bind("<Double-Button-1>", ok)
        lb.bind("<Return>", ok)
        top.bind("<Escape>", lambda e: top.destroy())
        bf = ttk.Frame(top)
        bf.pack(fill="x", padx=8, pady=(0, 8))
        ttk.Button(bf, text="Open", style="Accent.TButton", command=ok).pack(side="right")
        ttk.Button(bf, text="Cancel", command=top.destroy).pack(side="right", padx=6)
        lb.focus_set()
        top.grab_set()
        self.root.wait_window(top)
        return out[0]

    # ---- layout ----
    def _build(self) -> None:
        """Create all widgets. Layout B (2026-11-29): dataset bar on top; left column = fields, mark and crop, montage and
        export, open; middle = image with View, Z and time under it; right column = channels,
        brightness and contrast, image enhancement; status line at the bottom. Then the mouse handlers and key bindings.
        The PACK ORDER matters: what is packed first keeps its space and the image takes what is left. (2026-11-29: the
        image asked for ~800 px, was packed before the status line and pushed it off a 1536 x 889 window.)"""
        ui.add_styles(self.root, T)
        top = ttk.Frame(self.root, padding=(8, 8, 8, 4))
        top.pack(fill="x")
        ttk.Label(top, text="Dataset (zip::folder):").pack(side="left")
        ttk.Entry(top, textvariable=self.path_var, style="Slim.TEntry").pack(side="left", fill="x", expand=True, padx=4)
        ttk.Button(top, text="Browse...", style="Grey.TButton", command=self._browse).pack(side="left")
        ttk.Button(top, text="Load", style="Look.TButton", command=self._load).pack(side="left", padx=(6, 0))
        ttk.Label(self.root, textvariable=self.status_var, anchor="w", style="Status.TLabel").pack(side="bottom", fill="x")

        body = ttk.Frame(self.root, padding=(8, 2, 8, 6))
        body.pack(fill="both", expand=True)
        left = ttk.Frame(body)
        left.pack(side="left", fill="y", padx=(0, 8))
        right = ttk.Frame(body)
        right.pack(side="right", fill="y", padx=(8, 0))
        middle = ttk.Frame(body)
        middle.pack(side="left", fill="both", expand=True)
        self._build_left(left)
        self._build_look(right)
        under = ttk.Frame(middle)                    # packed before the image: keeps its height
        under.pack(side="bottom", fill="x")
        under.columnconfigure(0, weight=1)
        self._build_under_image(under)

        # measurement description panel (read-only, selectable text); packed above the image only while switched on
        self.desc_text = tk.Text(middle, height=3, wrap="word", font=MONO_FONT, bg=T["panel"], fg=T["fg"],
                                 insertbackground=T["fg"], highlightthickness=1, highlightbackground=T["border"],
                                 bd=0, relief="flat", padx=6, pady=4)
        self.desc_text.configure(state="disabled")

        self.fig = Figure(figsize=(8, 8), facecolor=T["image_bg"])
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.set_axis_off()
        self.canvas = FigureCanvasTkAgg(self.fig, master=middle)
        w = self.canvas.get_tk_widget()
        w.configure(bg=T["image_bg"], highlightthickness=1, highlightbackground=T["border"],
                    highlightcolor=T["accent"])
        w.pack(side="top", fill="both", expand=True, pady=(0, 5))
        # add="+" (2026-11-08): without it this REPLACES matplotlib's own <Button-1> binding on the same widget, so a real left click
        # never reached button_press_event (clicks on tiles and crop boxes did nothing; only handler calls in tests worked)
        w.bind("<Button-1>", lambda e: w.focus_set(), add="+")
        # zoom / pan of the main image: wheel = zoom at the cursor, drag = pan (left only when zoomed in, right / middle always),
        # r = reset. (Ctrl + wheel is Z and has its own, more specific Tk binding.)
        # A left click acts on RELEASE (_pan_release -> _on_canvas_click), only if the mouse did not drag (2026-11-08).
        self._pan = None         # (xdata, ydata, x px, y px, button) of the press, while a button is held on the image
        self._pan_moved = False  # True once the held mouse has actually moved the image
        self.canvas.mpl_connect("scroll_event", self._zoom_scroll)
        self.canvas.mpl_connect("button_press_event", self._pan_press)
        self.canvas.mpl_connect("motion_notify_event", self._pan_motion)
        self.canvas.mpl_connect("button_release_event", self._pan_release)
        # where the mouse is over the image: `m` in the all-images sheet marks the tile under it
        self._hover = None
        self._sel_box = None   # outline of the list-selected field's tile in the all-images sheet
        self.canvas.mpl_connect("motion_notify_event", self._track_hover)
        self.canvas.mpl_connect("figure_leave_event", lambda e: setattr(self, "_hover", None))
        self.canvas.mpl_connect("motion_notify_event", self._crop_motion)   # preview box in crop mode

        for seq, fn in [("<Up>", lambda e: self._step_list(-1)), ("<Down>", lambda e: self._step_list(1)),
                        ("<Left>", lambda e: self._step(self.z_var, self.z_scale, -1)),
                        ("<Right>", lambda e: self._step(self.z_var, self.z_scale, 1)),
                        ("<Prior>", lambda e: self._step(self.t_var, self.t_scale, -1)),
                        ("<Next>", lambda e: self._step(self.t_var, self.t_scale, 1)),
                        ("<space>", lambda e: (self.mip_var.set(not self.mip_var.get()), self._render())),
                        ("m", lambda e: self._toggle_mark()),
                        ("c", lambda e: self._toggle_crop_mode()),
                        ("u", lambda e: self._undo_crop()),
                        ("k", lambda e: self._toggle_frame()),
                        ("j", lambda e: self._undo_frame()),
                        ("z", lambda e: self._toggle_play("z")),
                        ("t", lambda e: self._toggle_play("t")),
                        ("g", lambda e: self._set_view("single" if self.view_var.get() == "channels"
                                                       else "channels")),
                        ("o", lambda e: self._set_view("single" if self.view_var.get() == "all" else "all")),
                        ("s", lambda e: self._set_view("single" if self.view_var.get() == "scan" else "scan")),
                        ("v", lambda e: self._cycle_view()),
                        ("p", lambda e: self._toggle_map(flip=True)),
                        ("d", lambda e: self._toggle_desc(flip=True)),
                        ("r", lambda e: self._reset_zoom()),
                        ("e", lambda e: self._export_dialog()),
                        ("f", lambda e: self._video_dialog()),
                        ("a", lambda e: self._auto_contrast()),
                        # close-ups drawn in Zen on the overview
                        ("b", lambda e: self._toggle_closeup_boxes()),
                        ("w", lambda e: self._jump_closeup_overview()),
                        ("x", lambda e: self._closeup_montage_dialog()),
                        ("y", lambda e: self._set_view("single" if self.view_var.get() == "ortho" else "ortho"))]:
            w.bind(seq, fn)
            if seq not in ("<Up>", "<Down>"):  # the listbox already handles Up/Down itself
                self.listbox.bind(seq, fn)
        # Ctrl + mouse wheel scrolls through Z (wheel down = next plane, like Fiji); debounced render
        w.bind("<Control-MouseWheel>", self._wheel_z)
        self.listbox.bind("<Control-MouseWheel>", self._wheel_z)

    def _build_left(self, left) -> None:
        """Left column: the field list, then Mark and crop, Montage and export, Open. The three lower groups are packed
        from the bottom first, so they stay whole in a low window and the list takes what is left."""
        tk.Frame(left, width=ui.LEFT_WIDTH, height=0, bg=T["bg"]).pack(side="top")
        open_box, open_in = ui.group(left, "Open", "Other", T)
        montage_box, montage = ui.group(left, "Montage and export", "Keep", T)
        mark_box, mark = ui.group(left, "Mark and crop", "Keep", T)
        for box in (open_box, montage_box, mark_box):
            box.pack(side="bottom", fill="x", pady=(5, 0))

        fields_box, fields = ui.group(left, "Fields   (* = marked)", "Look", T)
        fields_box.pack(side="top", fill="both", expand=True)
        # height=4 is only its smallest size (it takes all spare height): the buttons below must fit on small screens
        self.listbox = tk.Listbox(fields, width=20, height=4, exportselection=False, font=MONO_FONT, bg=T["panel"],
                                  fg=T["fg"], selectbackground=ui.SELECT, selectforeground="#ffffff",
                                  highlightthickness=1, highlightbackground=T["border"],
                                  highlightcolor=ui.HUE["Look"], bd=0, relief="flat", activestyle="none")
        self.listbox.pack(fill="both", expand=True)
        self.listbox.bind("<<ListboxSelect>>", lambda e: self._render())

        def button(parent, text, command, style="Grey", expand=True, padx=(0, 0), **kw):
            b = ttk.Button(parent, text=text, command=command, style=f"{style}.TButton", **kw)
            b.pack(side="left", fill="x", expand=expand, padx=padx)
            return b

        r = ui.row(mark)
        button(r, "Mark (m)", self._toggle_mark, "Keep", width=8)
        button(r, "Save marks...", self._save_marks, padx=(4, 0), width=11)
        # crop picker: click puts a box of this size on the image (single view), a click inside a box removes it
        r = ui.row(mark, (4, 1))
        ttk.Checkbutton(r, text="Pick crops (c)", variable=self.crop_var, style="Keep.TCheckbutton",
                        command=self._on_crop_mode).pack(side="left")
        r = ui.row(mark)
        ui.muted(r, "box")   # side of the box: µm, or px where the pixel size is unknown (_crop_size_widgets)
        self.crop_spin = ttk.Spinbox(r, from_=5, to=2000, increment=5, width=6, textvariable=self.crop_um,
                                     style="Slim.TSpinbox")
        self.crop_spin.pack(side="left", padx=4)
        self.crop_unit = ui.muted(r, "µm")
        self.crop_px_label = ttk.Label(ui.row(mark), text="", style="Muted.TLabel", wraplength=180, justify="left")
        self.crop_px_label.pack(side="left")
        self._crop_mode = "um"
        for var in (self.crop_um, self.crop_px):
            var.trace_add("write", lambda *_: self._crop_size_widgets())
        r = ui.row(mark)
        for text in ("positive", "empty"):
            ttk.Radiobutton(r, text=text, value=text, variable=self.crop_kind,
                            style="Keep.TRadiobutton").pack(side="left", padx=(0, 10))
        self.crop_label = ttk.Label(ui.row(mark), text="no crops picked", style="Muted.TLabel", wraplength=180,
                                    justify="left")
        self.crop_label.pack(side="left")
        r = ui.row(mark)
        button(r, "Undo (u)", self._undo_crop, width=8)
        button(r, "Save crops...", self._save_crops, "Keep", padx=(4, 0), width=11)

        # montage frames: keep the view on screen (field, T, Z / MIP, zoomed area, channels, contrast) for a figure
        button(ui.row(montage), "Montage frame (k)", self._toggle_frame, "Keep")
        self.frame_label = ttk.Label(ui.row(montage), text="no montage frames", style="Muted.TLabel", wraplength=180,
                                     justify="left")
        self.frame_label.pack(side="left")
        r = ui.row(montage)
        button(r, "Undo (j)", self._undo_frame, width=7)
        button(r, "Save montage...", self._save_montage, "Keep", padx=(4, 0), width=14)
        self.export_btn = button(ui.row(montage, 2), "Save PNG... (e)", self._export_dialog, "Keep")
        self._export_dir = None   # last folder a PNG was saved to
        self._export_cancel = threading.Event()
        self._exporting = False
        self.video_btn = button(ui.row(montage, 2), "Save video... (f)", self._video_dialog, "Keep")   # time courses

        button(ui.row(open_in, 2), "Other folder...", self._browse_root, "Other")
        # The CQ1 viewer's raw <-> Stacks\ button is kept as an object (code paths use it) but not shown.
        self.source_btn = ttk.Button(open_in, text="Other source: none", command=self._switch_source, state="disabled")
        self._alt_path = None

    def _build_look(self, right) -> None:
        """Right column, everything about how the picture looks: Channels (one row per channel, filled in by _load),
        Brightness and contrast, Image enhancement (display only)."""
        tk.Frame(right, width=ui.RIGHT_WIDTH, height=0, bg=T["bg"]).pack(side="top")
        redraw = lambda: self._render(debounce=True)  # noqa: E731

        box, channels = ui.group(right, "Channels", "Chan", T)
        box.pack(side="top", fill="x")
        self.ch_frame = ttk.Frame(channels)
        self.ch_frame.pack(side="top", fill="x")
        r = ui.row(channels, (4, 1))
        for text, var in (("grey panels", self.grey_var), ("merge panel", self.merge_var)):
            ttk.Checkbutton(r, text=text, variable=var, style="Chan.TCheckbutton",
                            command=self._render).pack(side="left", padx=(0, 14))

        box, contrast = ui.group(right, "Brightness and contrast", "Contrast", T)
        box.pack(side="top", fill="x", pady=(5, 0))
        for text, var, lo_, hi_, step, attr in (("low %", self.plow_var, 0, 20, 0.5, "plow_scale"),
                                                ("high %", self.phigh_var, 90, 100, 0.1, "phigh_scale")):
            r = ui.row(contrast)
            ttk.Label(r, text=text, style="Muted.TLabel", width=6).pack(side="left")
            frame, scale = _slider(r, var, lo_, hi_, redraw, resolution=step, length=150, fmt="{:.1f}",
                                   style="Contrast.Horizontal.TScale")
            frame.pack(side="left", fill="x", expand=True)
            setattr(self, attr, scale)
        r = ui.row(contrast, 2)
        ttk.Button(r, text="Auto (a)", style="Contrast.TButton", command=self._auto_contrast).pack(side="left")
        ttk.Checkbutton(r, text="lock", variable=self.lock_var, style="Contrast.TCheckbutton",
                        command=self._on_lock).pack(side="left", padx=(10, 0))
        r = ui.row(contrast, 2)
        ttk.Button(r, text="Min/Max/γ...", style="Grey.TButton", command=self._open_contrast_win).pack(side="left")
        ui.muted(r, "γ", (10, 3))
        ge = ttk.Entry(r, textvariable=self.gamma_var, width=4, style="Slim.TEntry")
        ge.pack(side="left")
        ge.bind("<Return>", lambda ev: self._set_gamma_all())
        ge.bind("<FocusOut>", lambda ev: self._set_gamma_all())
        self.gamma_entry = ge

        box, enhance = ui.group(right, "Image enhancement (display only)", "Enh", T)
        box.pack(side="top", fill="x", pady=(5, 0))
        ttk.Checkbutton(ui.row(enhance), text="clean (remove haze)", variable=self.clean_var, style="Enh.TCheckbutton",
                        command=self._render).pack(side="left")
        r = ui.row(enhance, 2)
        ui.muted(r, "haze size")   # smoothing is per channel, in the channel list (2026-11-30)
        e = ttk.Entry(r, textvariable=self.clean_bg_var, width=3, style="Slim.TEntry")
        e.pack(side="left")
        e.bind("<Return>", lambda ev: self._render())
        ui.muted(r, "µm", (3, 12))
        r = ui.row(enhance, 2)
        ttk.Checkbutton(r, text="scale bar", variable=self.scale_var, style="Enh.TCheckbutton",
                        command=self._render).pack(side="left", padx=(0, 14))
        ttk.Checkbutton(r, text="even tiles (stitched)", variable=self.even_var, style="Enh.TCheckbutton",
                        command=self._render).pack(side="left")   # stitched view only
        r = ui.row(enhance, 2)
        ui.muted(r, "time stamp", (0, 6))
        self.stamp_var = tk.StringVar(value="elapsed")   # time stamp on time courses (drawn top left)
        sc = ttk.Combobox(r, textvariable=self.stamp_var, values=STAMP_MODES, state="readonly", width=11,
                          style="Slim.TCombobox")
        sc.pack(side="left")
        sc.bind("<<ComboboxSelected>>", lambda e: (self._render(), self.canvas.get_tk_widget().focus_set()))

    def _build_under_image(self, under) -> None:
        """Under the image: View (row 0) and Z and time (row 1)."""
        redraw = lambda: self._render(debounce=True)  # noqa: E731
        box, view = ui.group(under, "View", "Look", T)
        box.grid(row=0, column=0, sticky="we")
        r = ui.row(view)
        for text, mode in [("Single image", "single"), ("Channels (g)", "channels"), ("Ortho (y)", "ortho"),
                           ("All images (o)", "all"), ("Stitched tile scan (s)", "scan")]:
            rb = ttk.Radiobutton(r, text=text, value=mode, variable=self.view_var, style="Look.TRadiobutton",
                                 command=lambda: self._set_view(self.view_var.get()))
            rb.pack(side="left", padx=(0, 10))
            self.view_radios[mode] = rb
        self.view_radios["scan"].state(["disabled"])  # enabled once multi-tile areas are found
        # thickness of the ortho cuts (ZEN "Thickness": MIP over this many pixels around each cut)
        ui.muted(r, "cut px", (0, 3))
        osb = ttk.Spinbox(r, from_=1, to=200, width=4, textvariable=self.ortho_thick_var, style="Slim.TSpinbox",
                          command=lambda: self._render())
        osb.pack(side="left", padx=(0, 10))
        osb.bind("<Return>", lambda e: self._render())
        ttk.Separator(r, orient="vertical").pack(side="left", fill="y", padx=(0, 10))
        # no well map (kept as an object, not shown); Description -> the notes kept next to the images
        self.map_btn = ttk.Checkbutton(r, text="Well map (p)", variable=self.map_var, style="Look.TCheckbutton",
                                       command=self._toggle_map, state="disabled")
        ttk.Checkbutton(r, text="Notes (d)", variable=self.desc_var, style="Look.TCheckbutton",
                        command=self._toggle_desc).pack(side="left")

        box, zt = ui.group(under, "Z and time", "Look", T)
        box.grid(row=1, column=0, sticky="we", pady=(5, 0))
        r = ui.row(zt)
        ttk.Checkbutton(r, text="MIP over Z (space)", variable=self.mip_var, style="Look.TCheckbutton",
                        command=self._render).pack(side="left", padx=(0, 10))
        ttk.Checkbutton(r, text="loop", variable=self.loop_var, style="Look.TCheckbutton").pack(side="right")
        ttk.Spinbox(r, from_=0.5, to=30, increment=0.5, width=4, textvariable=self.fps_var,
                    style="Slim.TSpinbox").pack(side="right", padx=(0, 8))
        ui.muted(r, "fps", (8, 3), side="right")
        self.play_t_btn = ttk.Button(r, text="▶ Play T (t)", width=11, style="Look.TButton",
                                     command=lambda: self._toggle_play("t"))
        self.play_t_btn.pack(side="right", padx=(4, 0))
        self.play_z_btn = ttk.Button(r, text="▶ Play Z (z)", width=11, style="Look.TButton",
                                     command=lambda: self._toggle_play("z"))
        self.play_z_btn.pack(side="right", padx=(10, 0))
        for text, var, attr in (("Z", self.z_var, "z_scale"), ("T", self.t_var, "t_scale")):
            ttk.Label(r, text=text).pack(side="left", padx=(0, 4))
            frame, scale = _slider(r, var, 0, 0, redraw, count=True, length=60, style="Look.Horizontal.TScale")
            frame.pack(side="left", fill="x", expand=True, padx=(0, 10 if text == "Z" else 0))
            setattr(self, attr, scale)

    # ---- loading ----
    def _browse(self) -> None:
        """pick a zip (then a folder inside it)."""
        start = self._save_dir() or (DATA_ROOT if os.path.isdir(DATA_ROOT) else None)
        z = filedialog.askopenfilename(initialdir=start, title="Choose a zip (then a folder inside it)",
                                       filetypes=[("zip", "*.zip"), ("all", "*.*")])
        if z:
            self.path_var.set(os.path.normpath(z))
            self._load()

    def _browse_root(self) -> None:
        """Choose among all image folders of a data folder (the folder of the opened zip, else ZEISS_DATA_ROOT, else ask)."""
        root = self._save_dir() or DATA_ROOT
        if not root or not os.path.isdir(root):
            root = filedialog.askdirectory(title="Choose a folder with zips or with ZEN image files", mustexist=True)
            if not root:
                return
        spec = self._pick_dataset(root)
        if spec:
            self.path_var.set(spec)
            self._load()

    def _load(self) -> None:
        path = self.path_var.get().strip().strip('"')
        # a dataset is "<zip>::<folder>"; a zip or a folder of zips opens the folder picker first
        if not fd.is_spec(path):
            z, f = fd.parse_spec(path)
            if f is not None and not os.path.isfile(z):
                messagebox.showerror("Not found", f"Zip not found:\n{z}")
                return
            if not (os.path.isdir(path) or (os.path.isfile(path) and path.lower().endswith(".zip"))):
                messagebox.showerror("Not found", f"Neither a zip, a folder of zips nor zip::folder:\n{path}")
                return
            spec = self._pick_dataset(path)
            if not spec:
                self.path_var.set(self._loaded_path)
                return
            path = spec
            self.path_var.set(path)
        if not (self._confirm_crops("opening another folder")      # crop boxes and montage frames belong to the
                and self._confirm_frames("opening another folder")):  # source they were picked on
            self.path_var.set(self._loaded_path)
            return
        if self._same_run(self._loaded_path, path) and (self.marks or self._parked):
            # raw tiles <-> Stacks\ of the same run (or a reload): marks are carried over once the new index is in
            # (_maybe_carry), so nothing is lost and nothing needs asking
            self._carry = self._carry_snapshot()
        else:
            if not self._confirm_marks("opening another folder"):
                self.path_var.set(self._loaded_path)   # stay on the current folder
                return
            self._carry = None
            self._parked = {}
            self._origin = None
        if self.play_axis:   # Play must not go on over the old folder's list once the path has changed
            self._toggle_play(self.play_axis)
        self._loaded_path = path
        self._load_no += 1   # answers of the threads of earlier loads are dropped from now on (_poll)
        load_no = self._load_no
        self._screen_view = None

        def post(*msg):   # from a load thread: counts only while this load is the current one
            self._results.put(("load", load_no, msg))
        self._walk_stop.set()
        self._walk_stop, self._walk_keys = threading.Event(), None
        self._times_info, self._view_info = {}, None
        self._saved_marks = {}
        self._scan_done = False
        self.status_var.set(f"Loading folder {path} ... please wait (reading file names / TIFF headers)")
        self._show_loading(f"Loading folder ...\nplease wait\n\n{os.path.basename(path.rstrip(chr(92) + '/')) or path}")
        self.marks.clear()
        self.crops, self._saved_crops, self._crop_geom = [], [], None
        self._crop_label_update()
        self.frames, self._saved_frames, self._frames_picked, self._shown = [], [], 0, None
        self._frame_label_update()
        self._gen += 1   # a picture of the previous folder that is still being read must not come back
        self._clear_folder_widgets()
        self.roi_info = None
        self.well_maps.clear()
        self._map_loading.clear()
        self.map_btn.state(["disabled"])

        self.voxel = None  # (z, y, x) um for the scale bar; None = unknown -> no bar
        # a locked contrast is KEPT across folders (compare datasets with the same min/max); Auto needs a new image
        self._last_planes = {}
        self._indexed, self._auto_scan_done, self._alt_path = False, False, None
        self.source_btn.configure(text="Other source: none", state="disabled")

        def work():
            try:
                src = build_source(path)
                # voxel size first: the index message triggers the first render, which needs it for the scale bar
                post("voxel", fd.read_voxel_size(path, src[0]))
                post("source_hint", None)
                post("index", src)
                # tile scans and notes need the index (companion positions), so they follow it here
                try:
                    post("desc", path, read_measurement_description(path))
                except Exception:
                    post("desc", path, None)
                try:
                    post("scan_info", fd.load_scan_info(path) if tile_scan else None)
                except Exception:
                    post("scan_info", None)
            except Exception as e:
                post("error", f"Indexing failed: {e}")
                post("scan_info", None)
        threading.Thread(target=work, daemon=True).start()

        self._desc = "loading"
        self._fill_desc()
        # notes and tile scans come from the index thread above; no well map (roi) here

        self.scan_info = None
        self._scan_geo.clear()
        self._scan_layout = None
        self.view_radios["scan"].state(["disabled"])
        if self.view_var.get() == "scan":
            self._set_view("single", render=False)
        # scan info is posted by the index thread (it needs the companion positions of the index)

    def _show_loading(self, text: Optional[str]) -> None:
        """Big centred message on the (cleared) image area + busy cursor while a folder loads; None removes it."""
        self._end_wait(redraw=False)
        self._picture_what = None
        msg = getattr(self, "_loading_msg", None)
        if msg is not None:
            try:
                msg.remove()
            except Exception:
                pass
            self._loading_msg = None
        if text is None:
            try:
                self.root.configure(cursor="")
            except tk.TclError:
                pass
            self.canvas.draw_idle()
            return
        self.ax.clear()          # drop the previous folder's image so the message is not drawn over it
        self.ax.set_axis_off()
        self._im = None
        self._tile_texts, self._bar_artists = [], []
        self._loading_msg = self.fig.text(0.5, 0.5, text, color=T["fg"], fontsize=18, ha="center", va="center",
                                          linespacing=1.6)
        try:
            self.root.configure(cursor="watch")
        except tk.TclError:
            pass
        self.canvas.draw()       # draw now: indexing may keep the Tk loop busy for a moment

    # ---- clear what belongs to the previous folder as soon as another one is opened (2026-11-30, from the CQ1 browser) ----
    def _clear_folder_widgets(self) -> None:
        """Empty the field list and the channel boxes of the previous folder while the next one is read (_on_index fills
        them again). Before: the old list stayed clickable and drew the old folder's images under the new folder's path."""
        self.keys, self.channels = [], []
        self._ov_layout = self._scan_layout = None   # a click or `m` during loading must not look up the old fields
        self.listbox.delete(0, "end")
        for child in self.ch_frame.winfo_children():
            child.destroy()
        self.ch_vars.clear()
        self.ch_smooth_vars.clear()

    # ---- per-channel smoothing (2026-11-30, as in the CQ1 browser) ----
    def _on_smooth(self, c: int) -> None:
        """A 'smooth σ' box of the channel list was left or Enter pressed: 0 = off, else 0.3 - 10 camera pixels."""
        var = self.ch_smooth_vars.get(c)
        if var is None:
            return
        old = self.ch_smooth.get(c, 0.0)
        try:
            new = float(var.get().strip().replace(",", ".") or 0)
        except ValueError:
            new = None
        if new is None or not (new == 0 or 0.3 <= new <= 10):
            var.set(f"{old:g}")
            self.status_var.set(f"C{c} smooth σ: 0 (off) or 0.3 to 10 camera pixels (1 is a mild start).")
            return
        var.set(f"{new:g}")
        if new == old:
            return
        if new:
            self.ch_smooth[c] = new
            self._smooth_sig[c] = (self._chan_sig(c), self._channel_waves.get(c))
        else:
            self.ch_smooth.pop(c, None)
        self._render()

    def _smoothing(self) -> Dict[int, float]:
        """{channel: sigma in camera pixels} of the smoothed channels (copy, read on the Tk thread; never brightfield)."""
        return {c: s for c, s in self.ch_smooth.items() if s > 0 and c not in self._bf}

    def _on_index(self, source) -> None:
        index, self.ch_names, self.sources, self.mode, self.proj = source
        if not index:
            self._show_loading(None)
            self.status_var.set("Nothing found: no .lsm / .czi / .tif files in this folder.")   # Confocal
            return
        self.index = index
        self._thumbs.clear()
        self._ov_layout = None
        self.keys = sorted(index.keys())  # by acquisition (sample, sg), then position s
        first_t = index[self.keys[0]][min(index[self.keys[0]])]
        self.z_var.set(max(len(zl) for zl in first_t.values()) // 2)  # start at the middle Z plane (in focus more often than plane 1)
        self.t_var.set(0)
        chans = sorted({c for tdict in index.values() for cdict in tdict.values() for c in cdict})
        self.channels = chans
        for child in self.ch_frame.winfo_children():
            child.destroy()
        self.ch_vars.clear()
        self.ch_smooth_vars.clear()
        bf = _brightfield_channels(self._loaded_path, self.ch_names)
        first_fl = next((c for c in chans if c not in bf), chans[0] if chans else None)
        waves = {c: nm for c in chans if (nm := _name_wavelength(self.ch_names.get(c, '')))}   # from the name
        self._channel_waves = waves
        self._bf = set(bf)   # brightfield channels: dim grey underlay in merges (composite underlay=)
        # smoothing is kept for a channel number only while it still means the same stain (mode, name, wavelength)
        for c in list(self.ch_smooth):
            if c not in chans or c in bf or self._smooth_sig.get(c) != (self._chan_sig(c), waves.get(c)):
                del self.ch_smooth[c]
        ttk.Label(self.ch_frame, text="smooth σ px", style="Muted.TLabel").grid(row=0, column=1, columnspan=2, sticky="e")
        self.ch_frame.columnconfigure(0, weight=1)
        name_font = tkfont.Font(root=self.root, font=UI_FONT)

        def fit(text, room=160):   # a long channel name is cut: the colour chip and the sigma box must stay in the column
            if name_font.measure(text) <= room:
                return text
            while text and name_font.measure(text + "…") > room:
                text = text[:-1]
            return text.rstrip() + "…"
        for i, c in enumerate(chans, 1):
            # brightfield channels are shown white; the first non-brightfield channel is the one checked on open.
            # colour per folder from the excitation in the channel name (WAVE_COLORS, same as CQ1 since
            # 2026-11-27); a colour picked on the chip is kept for a channel of the SAME NAME in another folder (channel
            # numbers mean different stains in different folders, so not by number as in CQ1)
            name = str(self.ch_names.get(c, ''))
            if name in self._picked_colors_by_name:
                self.ch_colors[c] = self._picked_colors_by_name[name]
            else:
                self.ch_colors[c] = (SLOT_COLORS[c] if c in SLOT_COLORS   # RGB export / transmitted light
                                     else "#ffffff" if c in bf else wave_color(waves[c]) if c in waves
                                     else "#b0b0b0")                      # laser unknown = grey
            self.ch_vars[c] = tk.BooleanVar(value=(c == first_fl))
            ttk.Checkbutton(self.ch_frame, text=fit(f"C{c} {self.ch_names.get(c, '')}".strip()), variable=self.ch_vars[c],
                            style="Chan.TCheckbutton", command=self._render).grid(row=i, column=0, sticky="w")
            sw = tk.Label(self.ch_frame, width=3, cursor="hand2", bd=0, highlightthickness=1, highlightbackground=T["border"])
            _style_swatch(sw, self.ch_colors[c])
            sw.grid(row=i, column=1, sticky="w", padx=(10, 0), pady=2)
            sw.bind("<Button-1>", lambda e, c=c, sw=sw: self._pick_color(c, sw))
            sv = tk.StringVar(value="–" if c in bf else f"{self.ch_smooth.get(c, 0):g}")
            se = ttk.Entry(self.ch_frame, textvariable=sv, width=4, style="Slim.TEntry", justify="right")
            se.grid(row=i, column=2, sticky="e", padx=(8, 0), pady=1)
            if c in bf:
                se.state(["disabled"])   # brightfield is never smoothed
            else:
                self.ch_smooth_vars[c] = sv
                se.bind("<Return>", lambda e, c=c: self._on_smooth(c))
                se.bind("<FocusOut>", lambda e, c=c: self._on_smooth(c))
        self._refresh_list()
        n_t = max(len(t) for t in index.values()) if index else 0
        ds = fd.dataset(self._loaded_path)
        n_acq = len({k[0] for k in self.keys})
        n_pend = sum(1 for k in ds.keys.values() if k.pending) if ds else 0
        n_files = len({k.member for k in ds.keys.values()}) if ds else len(self.keys)   # Confocal
        self.status_var.set(f"{n_files} files ({len(self.keys)} entries; tile scans list each tile). Files are read whole "
                            f"on first view (~0.5 s per 100 MB). Channels: "
                            + ", ".join(f"C{c} {self.ch_names.get(c, '')}" for c in chans)
                            + ("   |   'd' shows notes and every file's channels" if ds else ""))
        self._lock_note = self._check_lock_channels()   # shown with the first image (the status line is rewritten)
        self._sync_gamma_entry()   # tone is kept per channel number; a new channel is linear -> the γ entry shows 'mix'
        self._indexed = True
        self._start_links()     # overview <-> close-up links (drawn Zen rectangles), background
        refs = {k: next((zl[0][1] for td in index[k].values() for zl in td.values() if zl), None) for k in self.keys}
        self._walk_keys = [k for k, r in refs.items() if isinstance(r, tuple) and r[2] is None]
        self._maybe_carry(render=False)                 # the render below shows the carried marks
        if getattr(self, "_loading_msg", None) is not None:
            self._loading_msg.set_text(f"Opening first image ...\nplease wait\n\n{len(self.keys)} fields found")
            self.canvas.draw_idle()
        if self.keys:
            self.listbox.selection_set(0)
            self._maybe_auto_scan(render=False)   # tile scans open stitched (needs the scan info; else it follows later)
            self._render()

    def _cycle_view(self) -> str:
        modes = ["single", "channels", "all"] + (["scan"] if self.scan_info else [])
        cur = self.view_var.get()
        return self._set_view(modes[(modes.index(cur) + 1) % len(modes)] if cur in modes else "single")

    def _on_scan_info(self, info) -> None:
        self.scan_info = info
        if info is not None:
            self.view_radios["scan"].state(["!disabled"])
            n = len(info.grids)
            self.status_var.set(self.status_var.get() + f"   |   {n} tile scan{'s' if n != 1 else ''} found "
                                f"(view: Stitched tile scan, key s)")
        self._scan_done = True
        self._maybe_carry(render=True)   # tiles <-> mosaics need the scan info (it may arrive after the index)
        self._maybe_auto_scan()

    # ---- marks across sources of the same run (raw tiles <-> Stacks\) ----
    @staticmethod
    def _same_run(a: str, b: str) -> bool:
        """True if folders `a` and `b` are the same, or two views (raw Image\\ / Stacks\\) of the same CQ1 run."""
        if not a or not b:
            return False
        norm = lambda p: os.path.normcase(os.path.abspath(p.rstrip("\\/")))  # noqa: E731
        if norm(a) == norm(b):
            return True
        try:
            ra, rb = tile_scan.find_ome_dir(a), tile_scan.find_ome_dir(b)
        except Exception:
            return False
        return bool(ra and rb and norm(ra) == norm(rb))

    def _carry_snapshot(self) -> dict:
        """What _maybe_carry needs from the source being left: its marks, depths (Z per field/T) and tile scans."""
        return dict(path=self._loaded_path, mode=self.mode, marks=dict(self.marks), sources=dict(self.sources),
                    saved=bool(self.marks) and self.marks == self._saved_marks or not self.marks,
                    scan=self.scan_info,
                    depth={k: {t: max((len(zl) for zl in cd.values()), default=0) for t, cd in td.items()}
                           for k, td in self.index.items()})

    @staticmethod
    def _map_z(z: int, old_n: int, new_n: int) -> Optional[int]:
        """Z plane (1-based; 0 = MIP) of one source in another source of the same field. Same plane count: same plane.
        A stack built with a Z step k has ~old_n / k planes: plane z -> (z - 1) // k + 1 (and back). Else None."""
        if z == 0:
            return 0
        if not old_n or not new_n:
            return None
        if old_n == new_n:
            return z
        if old_n > new_n:
            k = round(old_n / new_n)
            if k >= 2 and abs(old_n - k * new_n) < k:
                return min(new_n, (z - 1) // k + 1)
        else:
            k = round(new_n / old_n)
            if k >= 2 and abs(new_n - k * old_n) < k:
                return min(new_n, (z - 1) * k + 1)
        return None

    def _map_mark(self, mk, view: str, c: dict) -> List[Tuple[tuple, str]]:
        """Marks in the open source that correspond to mark `mk` of the previous source `c` ([] = no match):
        the same (well, field); a raw tile -> the pre-stitched mosaic of its well and area; a mosaic -> every tile of
        that area (view "scan"). T must exist; Z is mapped by plane count (_map_z).

        Mosaics have keys (0, n) and are identified by file name: "A-02_F0001" = plate row A, column 2, area 1
        (mosaic_id; the key's n is NOT the area when several wells repeat it). A mosaic named only "F0003" counts as
        area 3, which is only unambiguous if a single well has an area 3."""
        w, f, t, z = mk
        si = self.scan_info or c["scan"]
        gk = si.field_grid.get((w, f)) if si is not None else None
        if (w, f) in self.index:
            targets, new_view = [(w, f)], view
        elif gk is not None:
            g = si.grids[gk]
            hits = [k for k, src in self.sources.items() if k[0] == 0 and mosaic_id(src) == (g.row, g.col, g.area)]
            if not hits:
                plain = (0, g.area)
                if (plain in self.index and mosaic_id(self.sources.get(plain)) is None
                        and sum(1 for o in si.grids.values() if o.area == g.area) == 1):
                    hits = [plain]
            if len(hits) != 1:   # no mosaic of this area, or two files claim it
                return []
            targets, new_view = hits, "field"
        elif w == 0 and si is not None:
            mid = mosaic_id(c["sources"].get((w, f)))
            grids = [g for g in si.grids.values()
                     if ((g.row, g.col, g.area) == mid if mid else g.area == f)]
            if len(grids) != 1:
                return []
            targets, new_view = [(grids[0].well, tl.f) for tl in grids[0].tiles
                                 if (grids[0].well, tl.f) in self.index], "scan"
        else:
            return []
        out = []
        old_n = c["depth"].get((w, f), {}).get(t, 0)
        for k in targets:
            cd = self.index[k].get(t)
            if not cd:
                continue
            z2 = self._map_z(z, old_n, max(len(zl) for zl in cd.values()))
            if z2 is not None:
                out.append(((k[0], k[1], t, z2), new_view))
        return out

    def _maybe_carry(self, render: bool) -> None:
        """Once index AND scan info of the new source are in: map the previous source's marks onto it, restore marks
        parked for this folder earlier, park what has no match here. Notes the result in the next status line."""
        c = self._carry
        if c is None or not self._indexed or not self._scan_done:
            return
        self._carry = None
        new: Dict[tuple, str] = {}
        back = self._parked.pop(self._loaded_path, None)
        if back:
            new.update({mk: v for mk, v in back["marks"].items() if (mk[0], mk[1]) in self.index})
            still = {mk: v for mk, v in back["marks"].items() if (mk[0], mk[1]) not in self.index}
            if still:   # the folder changed meanwhile: never drop a mark silently, keep it aside (and saved with the rest)
                self._parked[self._loaded_path] = dict(back, marks=still)
        unmatched = {}
        norm = lambda p: os.path.normcase(os.path.abspath(p.rstrip("\\/")))  # noqa: E731
        o = self._origin
        # coming back to the source the marks were carried FROM: a mark that was derived there (e.g. 2 single tiles ->
        # their area's mosaic) returns as the exact original marks, not as every tile of the area
        back_from = o if (o and norm(o["path"]) == norm(self._loaded_path) and norm(o["to"]) == norm(c["path"])) else None
        derived: Dict[tuple, set] = {}
        for mk, view in c["marks"].items():
            if back_from and mk in back_from["derived"]:
                for om in back_from["derived"][mk]:
                    new[om] = back_from["orig"][om]
                continue
            got = self._map_mark(mk, view, c)
            if got:
                new.update(dict(got))
                for nk, _v in got:
                    derived.setdefault(nk, set()).add(mk)
            else:
                unmatched[mk] = view
        self._origin = dict(path=c["path"], to=self._loaded_path, orig=dict(c["marks"]), derived=derived)
        if unmatched and c["path"] != self._loaded_path:
            prev = self._parked.get(c["path"], {"marks": {}, "sources": c["sources"], "saved": True})
            prev["marks"].update(unmatched)
            prev["saved"] = prev["saved"] and c["saved"]
            self._parked[c["path"]] = prev
        self.marks = new
        all_saved = c["saved"] and (back is None or back["saved"])
        self._saved_marks = dict(new) if all_saved else {}
        if c["marks"] or back:
            parts = [f"{len(new)} mark(s) carried over from the other source"]
            if back:
                parts.append(f"{len(back['marks'])} restored")
            if unmatched:
                parts.append(f"{len(unmatched)} without a match here kept aside (back when you return; saved too)")
            self._lock_note = getattr(self, "_lock_note", "") + "   |   " + ", ".join(parts)
        self._refresh_list()
        if render:
            self._render()

    def _maybe_auto_scan(self, render: bool = True) -> None:
        """A dataset made of tile scans opens in the STITCHED view (once per load): the single tiles are only fragments
        of what the user imaged. Needs both the index and the scan info (they arrive in either order), only applies to
        raw tiles whose fields belong to a multi-tile area (not to a Stacks\\ folder of finished mosaics), and never
        overrides a view the user already chose."""
        if (self._auto_scan_done or not getattr(self, "_indexed", False) or self.scan_info is None
                or not any(k in self.scan_info.field_grid for k in self.keys)):
            return
        self._auto_scan_done = True
        # Datasets always open as "Single image"; the stitched view is opt-in (key s / radio button).
        # Set AUTO_OPEN_SCAN = True to restore opening tile-scan datasets stitched.
        if AUTO_OPEN_SCAN and self.view_var.get() == "single":
            self._set_view("scan", render=render)

    def _key_text(self, w: int, f: int) -> str:
        """'F0005  W0001' for raw tiles; for a stack file without a well in its name (e.g. 'A-01_F0001.ome.tif', well 0)
        the file's own name, which is what the user knows it by."""
        ki = fd.key_info(self._loaded_path, (w, f))   # the name typed at acquisition + sg + s
        if ki is not None:
            return ki.label
        return f"F{f:04d}  W{w:04d}"

    def _sheet_name(self, w: int, f: int) -> str:
        """Tile label of the all-images sheet, two lines so it fits a small tile; stack files without a well in their
        name keep their file name (a mosaic "A-02_F0001" as "A-02" / "F0001")."""
        ki = fd.key_info(self._loaded_path, (w, f))   # "S1 sg1" / "s3"
        if ki is not None:
            head = ki.sample + (f" sg{ki.sg}" if ki.sg is not None else "")
            return head + (f"\ns{ki.s}" if ki.s is not None else "")
        return f"F{f:04d}\nW{w:04d}"

    @staticmethod
    def _sibling_source(path: str, mode: str):
        """(button text, folder to open) for the other way to look at the same run, or None:
        raw tiles + a Stacks\\ folder with files -> the pre-stitched stacks; a Stacks\\ folder -> the raw tiles."""
        return None   # CQ1 only (the code below is kept unchanged for comparison)
        try:
            run = tile_scan.find_ome_dir(path) if tile_scan else None
            if not run:
                return None
            if mode == "raw":
                stacks = os.path.join(run, "Stacks")
                n = len(_find_stack_files(stacks)) if os.path.isdir(stacks) else 0
                return (f"Open pre-stitched Stacks\\ ({n})", stacks) if n else None
            return ("Open the raw tiles (Image\\)", run) if os.path.isdir(os.path.join(run, "Image")) else None
        except Exception:
            return None

    def _on_source_hint(self, hint) -> None:
        self._alt_path = hint[1] if hint else None
        self.source_btn.configure(text=hint[0] if hint else "Other source: none", state="normal" if hint else "disabled")

    def _switch_source(self) -> None:
        if self._alt_path:
            self.path_var.set(self._alt_path)
            self._load()

    def _set_view(self, mode: str, render: bool = True) -> str:
        """Switch between single image / channels of one image / all images in the folder / stitched tile scan."""
        if mode == "scan" and self.scan_info is None:
            self.status_var.set("No tile scans in this folder (needs an acquisition with several positions about one "
                                "field apart in its companion .ome).")
            mode = "single"
        self.view_var.set(mode)
        self.grid_var.set(mode == "channels")
        self.overview_var.set(mode == "all")
        if render:
            self._render()
        return "break"

    # ---- well map (roi_map.py, cq1map library) ----
    def _on_roi(self, info) -> None:
        self.roi_info = info
        if info is not None and info.fields:
            self.map_btn.state(["!disabled"])
        if self.map_var.get():
            self._update_map()

    def _toggle_map(self, flip: bool = False) -> str:
        if flip:
            if self.map_btn.instate(["disabled"]):
                self.status_var.set("No well map for confocal data (no plate overview); "
                                    "use the stitched tile scan (s) or the all-images sheet (o).")
                return "break"
            self.map_var.set(not self.map_var.get())
        if self.map_var.get():
            if self.map_win is None or not self.map_win.alive():
                self.map_win = MapWindow(self.root, self._pick_from_map, self._map_closed)
            self._update_map()
        elif self.map_win is not None and self.map_win.alive():
            self.map_win.close()
        return "break"

    # ---- measurement description (MeasurementDescription.xml) ----
    def _toggle_desc(self, flip: bool = False) -> str:
        """Show / hide the description panel above the image (checkbox or key d)."""
        if flip:
            self.desc_var.set(not self.desc_var.get())
        if self.desc_var.get():
            self.desc_text.pack(fill="x", pady=(6, 0), before=self.canvas.get_tk_widget())
            self._fill_desc()
        else:
            self.desc_text.pack_forget()
        return "break"

    def _fill_desc(self) -> None:
        """Write the current folder's description into the panel (also while hidden, so switching on is instant)."""
        d = self._desc
        if d == "loading":
            lines = ["Reading the notes in this zip folder ..."]
        elif d is None:
            lines = ["No notes for this folder."]
        else:
            xml, entries = d
            lines = [xml]   # "Notes in <zip> :: <folder>"
            if not entries or not any(t for _d, _u, t in entries):
                lines.append("(no notes next to the images)")
            for date, user, text in entries:
                if not text:
                    continue
                if len(entries) > 1 and (date or user):
                    lines.append(f"[{date}{'  ' + user if user else ''}]")
                lines += text.splitlines()
        self.desc_text.configure(state="normal")
        self.desc_text.delete("1.0", "end")
        self.desc_text.insert("1.0", "\n".join(lines))
        self.desc_text.configure(state="disabled", height=max(1, min(len(lines), 10)))

    def _map_closed(self) -> None:
        self.map_win = None
        self.map_var.set(False)

    def _update_map(self) -> None:
        """Show the current field's well in the map window (stitching it in the background if needed)."""
        if not (self.map_var.get() and self.map_win and self.map_win.alive() and self.roi_info):
            return
        key = self._current_key()
        if key is None:
            return
        well = key[0]
        if self.map_win.well != well:
            wm = self.well_maps.get(well)
            if wm is not None:
                self.map_win.show_map(well, wm)
            elif well not in self._map_loading:
                self._map_loading.add(well)
                self.map_win.status.set(f"Stitching well {well} overview ...")

                def work(load_no=self._load_no):
                    try:
                        self._results.put(("load", load_no, ("map", well, roi_map.build_well_map(self.roi_info, well))))
                    except Exception as e:
                        self._results.put(("load", load_no, ("map", well, e)))
                threading.Thread(target=work, daemon=True).start()
                return
            else:
                return
        marked = {f for (w, f, _t, _z) in self.marks if w == well}
        present = {f for (w, f) in self.index if w == well}
        self.map_win.update(key[1], present, marked)

    def _on_map(self, well: int, result) -> None:
        self._map_loading.discard(well)
        if isinstance(result, Exception):
            if self.map_win and self.map_win.alive():
                self.map_win.status.set(f"Well {well} map failed: {result}")
            return
        self.well_maps[well] = result
        key = self._current_key()
        if self.map_win and self.map_win.alive() and key and key[0] == well:
            self.map_win.show_map(well, result)
            self._update_map()

    def _pick_from_map(self, well: int, field: int) -> None:
        key = (well, field)
        if key not in self.keys:
            self.status_var.set(f"F{field:04d} W{well:04d} is in the protocol but not in the opened data.")
            return
        if self.overview_var.get():
            self._set_view("single", render=False)
        i = self.keys.index(key)
        self.listbox.selection_clear(0, "end")
        self.listbox.selection_set(i)
        self.listbox.see(i)
        self._render()

    def _pick_color(self, c: int, sw: tk.Label) -> None:
        """Palette popup with napari-style colormap names (PALETTE), plus 'custom...' = the system colour chooser."""
        top = tk.Toplevel(self.root)
        top.title(f"Colour of C{c}")
        top.configure(bg=T["panel"])
        top.transient(self.root)
        top.resizable(False, False)

        def choose(col):
            top.destroy()
            if col == "custom":
                col = colorchooser.askcolor(self.ch_colors[c] if self.ch_colors[c] != GRAY_R else "#ffffff")[1]
            if col:
                self.ch_colors[c] = col
                self._picked_colors.add(c)   # kept over the XML colour when another folder is opened
                self._picked_colors_by_name[str(self.ch_names.get(c, ''))] = col   # by name
                _style_swatch(sw, col)
                self._render()

        ui.fill_palette(top, dict(PALETTE), T, _style_swatch, choose, UI_FONT)
        top.bind("<Escape>", lambda e: top.destroy())
        ui.place_popup(top, sw)
        top.grab_set()

    # ---- navigation ----
    def _current_key(self) -> Optional[Tuple[int, int]]:
        sel = self.listbox.curselection()
        return self.keys[sel[0]] if sel else None

    def _times(self, key) -> List[int]:
        return sorted(self.index[key].keys())

    def _step_list(self, d: int) -> str:
        sel = self.listbox.curselection()
        i = max(0, min(len(self.keys) - 1, (sel[0] if sel else 0) + d))
        self.listbox.selection_clear(0, "end")
        self.listbox.selection_set(i)
        self.listbox.see(i)
        self._render()
        return "break"

    def _step(self, var: tk.IntVar, scale: ttk.Scale, d: int) -> str:
        var.set(max(int(float(scale.cget("from"))), min(int(float(scale.cget("to"))), var.get() + d)))
        self._render()
        return "break"

    def _wheel_z(self, event) -> str:
        d = 1 if event.delta < 0 else -1
        lo, hi = int(float(self.z_scale.cget("from"))), int(float(self.z_scale.cget("to")))
        z = max(lo, min(hi, self.z_var.get() + d))
        if z != self.z_var.get():
            self.z_var.set(z)
            self._render(debounce=True)
        return "break"

    def _refresh_list(self) -> None:
        sel = self.listbox.curselection()
        self.listbox.delete(0, "end")
        for w, f in self.keys:
            n = sum(1 for k in self.marks if k[:2] == (w, f))
            star = "*" if n else " "
            # marks are per T and per Z plane / MIP: the count says how many views of this field are marked
            self.listbox.insert("end", f"{star} {self._key_text(w, f)}" + (f" ({n})" if n else ""))
        if sel:
            self.listbox.selection_set(sel[0])

    # ---- rendering ----
    # ---- what is on screen (2026-11-30: a crop box drawn on one folder's picture was saved under another folder) ----
    def _view_id(self) -> Optional[tuple]:
        """(folder, image, T, Z plane or 0 = MIP) that the controls ask for; None = nothing selected."""
        key = self._current_key()
        if key is None or key not in self.index:
            return None
        times = self._times(key)
        return (self._loaded_path, key, times[min(self.t_var.get(), len(times) - 1)],
                0 if self.mip_var.get() else self.z_var.get() + 1)

    def _picture_is_asked(self) -> bool:
        """True if the picture on screen is the one the controls ask for. Otherwise crop boxes, marks and montage frames
        are refused: their coordinates would come from the picture, their folder / image / T / Z from the controls."""
        if self._screen_view is not None and self._screen_view == self._view_id():
            return True
        self.status_var.set("Not done: the picture of what is selected is not on screen yet. Try again when it is "
                            "(stop Play first).")
        return False

    def _render(self, debounce: bool = False) -> None:
        if debounce:  # coalesce slider drags into one request
            if getattr(self, "_debounce_id", None):
                self.root.after_cancel(self._debounce_id)
            self._debounce_id = self.root.after(120, self._render)
            return
        self._debounce_id = None
        if self.overview_var.get() and self.keys:
            self._render_overview()
            return
        key = self._current_key()
        if key is None:
            return
        times = self._times(key)
        self.t_scale.configure(from_=0, to=len(times) - 1)
        self.t_scale.state(["disabled" if len(times) < 2 else "!disabled"])  # nothing to slide with one time point
        self.t_var.set(min(self.t_var.get(), len(times) - 1))
        t = times[self.t_var.get()]
        # pixel size of THIS image (voxel property); files without a companion are read once to find their
        # planes, then the view is rendered again; channels whose file is broken are left out with a note
        self._vkey = key
        ki = fd.key_info(self._loaded_path, key)
        if ki is not None and any(T == t for (T, _c) in ki.pending_tc):
            self._gen += 1
            gen_e, spec_e, load_e = self._gen, self._loaded_path, self._load_no
            self.status_var.set(f"Reading {ki.label} T{t} once to find its planes (no companion .ome for this file) ...")
            once, note = ("planes", self._loaded_path, key), f"Reading {ki.label} once ...\nplease wait"
            self.root.after(WAIT_MS, lambda: self._hide_old_picture(gen_e, once, note))

            def ens():
                try:
                    fd.ensure(spec_e, key, t)
                except Exception as e:
                    self._results.put(("load", load_e, ("error", f"{ki.label}: {e}")))
                    return
                self._results.put(("rerender", gen_e))
            threading.Thread(target=ens, daemon=True).start()
            return
        cdict = self.index[key][t]
        bad_c = [c for c in self.channels if ki is not None and (t, c) in ki.bad and c in cdict]
        chans = [c for c in self.channels if self.ch_vars[c].get() and c in cdict and c not in bad_c]
        bad_note = ("   |   ⚠ cannot be read: " + "; ".join(f"C{c} {ki.bad[(t, c)]}" for c in bad_c)) if bad_c else ""
        scan_grid = None  # tile_scan.Grid to stitch when the view is "Stitched tile scan"
        if self.view_var.get() == "scan" and self.scan_info is not None:
            gk = self.scan_info.field_grid.get(key)
            if gk is None:
                self.status_var.set("This field is not part of a multi-tile area; showing it on its own.")
            else:
                scan_grid = self.scan_info.grids[gk]
        grid = self.grid_var.get()
        grid_chans = [c for c in self.channels if c in cdict and c not in bad_c]  # grid: every channel, checked or not
        if not chans and not grid:
            self.status_var.set("No channel selected (or selected channels missing at this T)." + bad_note)
            self._gen += 1   # drop in-flight loads
            self._end_wait()              # nothing is coming: no 'Loading ...' message may stay up
            self._picture_what = None
            self._shown = None
            if self._im is not None:   # blank the canvas instead of leaving the previous image up
                self._draw_frames()    # removes a montage badge: nothing is shown to keep
                self._im.set_data(np.zeros_like(self._im.get_array()))
                for txt in self._tile_texts:
                    txt.remove()
                self._tile_texts = []
                self.canvas.draw_idle()
            return
        load_chans = grid_chans if grid else chans
        if not load_chans:   # channels view at a T where every file is unreadable (e.g. a broken 8-byte file)
            self.status_var.set("No readable channel at this T." + bad_note)
            self._gen += 1   # drop in-flight loads
            self._end_wait()
            self._picture_what = None
            return
        n_z = max(len(cdict[c]) for c in load_chans)
        self.z_scale.configure(from_=0, to=n_z - 1)
        self.z_scale.state(["disabled" if n_z < 2 else "!disabled"])
        self.z_var.set(min(self.z_var.get(), n_z - 1))
        zi = self.z_var.get()
        mip = self.mip_var.get()
        colors = {c: self.ch_colors[c] for c in load_chans}
        grey = self.grey_var.get()
        show_merge = self.merge_var.get()   # read on the Tk thread, used by the worker
        plow, phigh = self.plow_var.get(), self.phigh_var.get()
        rng = self._ranges()
        tones = self._tones()               # tone curve per channel (read on the Tk thread)
        bfs = set(self._bf)                 # brightfield channels: dim underlay in merges
        clean_s = self._clean_settings()    # None = off (read on the Tk thread)
        self._clean_now = clean_s
        smooth = self._smoothing()          # per-channel sigma (read on the Tk thread)
        self._smooth_now = smooth
        if (clean_s is None and not smooth) or self.view_var.get() != "ortho":
            self._ortho_cleaner.clear()     # cleaned Ortho planes are only kept while they are in use (~1 GB)
        even_now = self.even_var.get()      # 'even tiles' (read on the Tk thread)
        self._even_last = even_now          # the PNG export of a scan uses the setting of the screen
        ortho = self.view_var.get() == "ortho" and scan_grid is None and not grid   # Confocal 2026-11-28
        if ortho and getattr(self, "_ortho_key", None) != key:     # another file: zoom and cuts start over
            self._ortho_roi, self._ortho_xy, self._ortho_key = None, None, key
        ortho_roi = self._ortho_roi
        try:
            ortho_thick = max(1, int(self.ortho_thick_var.get()))
        except (tk.TclError, ValueError):
            ortho_thick = 1

        self._gen += 1
        gen = self._gen
        self._asked = (gen, self._view_id())   # what the picture of this generation will show
        self._view_info = None if scan_grid is not None and len(times) < 2 else (key, t)
        self.cache.cancel_prefetch()   # reads queued for the previous position must not delay this one
        canvas_w = self.canvas.get_tk_widget()
        disp_px = max(400, canvas_w.winfo_width(), canvas_w.winfo_height())   # on the Tk thread; used by the worker
        w, f = key
        fast_mip = mip and all(self._proj_entry(key, t, c) for c in load_chans)
        mode_txt = ("MIP (Projection)" if fast_mip else "MIP") if mip else f"Z {zi + 1}/{n_z}"
        if mip and scan_grid is None and clean_s is not None and clean_s.focus_planes > 0:
            mode_txt = "MIP of in-focus planes (clean)"   # the image is NOT the CQ1 Projection then (cq1map session report 2026-11-27)
        if scan_grid is not None:
            acq = (ki.sample + (f" sg{ki.sg}" if ki.sg is not None else "")) if ki else f"W{w:04d}"   # VisiView
            label = (f"Tile scan {acq} ({len(scan_grid.tiles)} tiles)  "
                     f"T{t:04d}  {mode_txt}  " + "+".join(f"C{c}" for c in chans))
        else:
            label = (f"{self._key_text(w, f)}  T{t:04d} ({self.t_var.get() + 1}/{len(times)})  " + mode_txt + "  "
                     + ("channels of this image" if grid else "+".join(f"C{c}" for c in chans)))
        label += bad_note
        # laser + stain of the shown channels of THIS file (stains can differ between files of a folder)
        if ki is not None and scan_grid is None and not grid:
            info = [f"C{c} {ki.chan_text[c].split(' -> ', 1)[-1]}" for c in chans if c in ki.chan_text]
            if info:
                label += "   |   " + "; ".join(info)
            if ki.kind == "RGB export":
                label += "   |   RGB export (display copy made in Zen, not raw data)"
            # 22 folders mix 8-bit and 16-bit files; a range locked on one does not fit the other
            dt = (ki.header or {}).get("dtype", "")
            if self.lock_var.get() and self.fixed_contrast and dt:
                his = [self.fixed_contrast[c][1] for c in chans if c in self.fixed_contrast]
                if dt == "uint8" and any(h > 255 for h in his):
                    label += "   |   ⚠ locked range is above 255: this file is 8-bit (lock set on a 16-bit file?)"
                elif dt == "uint16" and his and all(h <= 255 for h in his):
                    label += "   |   ⚠ this file is 16-bit, the locked range looks 8-bit (lock set on an 8-bit file?)"
        # one file holds all channels: count files, not channels
        mems = set()
        for c in load_chans:
            zp, mem, _p = fd.parse_ref(cdict[c][0][1])
            if fd.STORE.peek(zp, mem) is None:
                mems.add((zp, mem))
        n_read = len(mems)
        self.status_var.set(f"Loading {label} ..." + (f"   (reading the file whole{' from the zip' if n_read else ''}, "
                                                        f"~0.5 s per 100 MB)" if n_read else ""))
        # 2026-12-03 (user: "when i click on a new field can the other field release/turn off so it doesnt look like
        # nothing happens"): another image / grid / view not on screen after WAIT_MS: hide the old picture, say what loads
        shown_what = (self._loaded_path, self.view_var.get(),
                      (scan_grid.well, scan_grid.area) if scan_grid is not None else key)
        self._asked_what = (gen, shown_what)
        if shown_what != self._picture_what and not self.play_axis:
            what = (f"tile scan {acq} ({len(scan_grid.tiles)} tiles)" if scan_grid is not None else self._key_text(w, f))
            msg = f"Loading {what} ...\nplease wait" + (f"\n\n{n_read} file(s) to read" if n_read else "")
            self.root.after(WAIT_MS, lambda: self._hide_old_picture(gen, shown_what, msg))

        def work():
            try:
                if scan_grid is not None:
                    rgb, tile_labels, note, um = self._scan_rgb(scan_grid, w, t, chans, mip, zi, colors, plow, phigh,
                                                                rng, gen, clean=clean_s, tones=tones, even=even_now, bfs=bfs,
                                                                smooth=smooth)
                    if gen == self._gen:
                        self._results.put(("image", gen, rgb, f"{label}   |   {note}", tile_labels, um))
                    return
                if ortho:      # XY + XZ + YZ (ZEN Ortho view)
                    res = self._ortho_rgb(
                        key, t, chans, cdict, colors, plow, phigh, rng, tones, bfs, zi, disp_px, ortho_thick, ki, gen,
                        roi=ortho_roi, clean=clean_s, smooth=smooth)
                    if res is None:
                        return
                    rgb, tile_labels, um, note, layout = res
                    if gen == self._gen:      # the layout travels WITH its image; _show installs both (Tk thread)
                        self._results.put(("image", gen, rgb, f"{label.replace(mode_txt, f'Z {zi + 1}/{n_z}')}   |   "
                                                              f"{note}", tile_labels, um, None, None, layout))
                    return
                planes = {}
                geom = None   # (full h, full w, display step) of a single image: the crop picker maps clicks with it
                short: Dict[int, int] = {}   # channel -> its Z count, for stacks that end before this plane: shown blank
                if not mip:   # the channels of one plane are read side by side (faster on a share, and for stacks)
                    want = [c for c in load_chans if zi < len(cdict[c])]
                    got = dict(zip(want, self.cache.get_now([cdict[c][zi][1] for c in want])))
                focus = None   # 'clean' + MIP: projection of the in-focus planes only (2026-11-27, user's choice)
                if mip and clean_s is not None and clean_s.focus_planes > 0:
                    focus = self._focus_planes(key, t, load_chans, cdict, clean_s.focus_planes, gen)
                for c in load_chans:
                    if gen != self._gen:   # superseded while reading: stop at once (saves reads on slow shares)
                        return
                    zl = cdict[c]
                    if mip:
                        planes[c] = focus[0][c] if focus and c in focus[0] else self._mip_plane(key, t, c, zl)
                    elif c in got:
                        planes[c] = got[c]
                    else:
                        planes[c] = None
                        short[c] = len(zl)
                if gen != self._gen:
                    return
                ref_plane = next((p for p in planes.values() if p is not None), None)
                if ref_plane is None:
                    raise ValueError(f"no plane at Z {zi + 1} in the shown channels")
                for c in planes:
                    if planes[c] is None:
                        planes[c] = np.zeros(ref_plane.shape, ref_plane.dtype)
                planes = smooth_planes(planes, smooth)   # full resolution, before any resizing / 'clean'
                label_now = label + _short_note(short, zi)
                if focus:
                    label_now += f"   |   in-focus Z {focus[1][0]}-{focus[1][1]} of {focus[1][2]}"
                if grid:
                    first = planes[load_chans[0]]
                    step = max(1, int(np.ceil(max(first.shape) / GRID_TILE_PX)))
                    small = {c: p[::step, ::step] for c, p in planes.items()}
                    small = clean_planes(small, self.voxel[2] * step if self.voxel else None, clean_s)
                    tiles = [composite([small[c]], ["#FFFFFF" if grey else colors[c]], plow, phigh,
                                       ranges=[rng.get(c)], tones=[tones.get(c)]) for c in load_chans]
                    names = [f"C{c} {self.ch_names.get(c, '')}".strip()
                             + (f"  (only {short[c]} z: blank)" if c in short else "") for c in load_chans]
                    if len(chans) >= 2 and show_merge:  # merge of the checked channels as an extra panel
                        tiles.append(composite([small[c] for c in chans], [colors[c] for c in chans], plow, phigh,
                                               ranges=[rng.get(c) for c in chans], tones=[tones.get(c) for c in chans],
                                               underlay=[c in bfs for c in chans]))
                        names.append("Merge " + "+".join(f"C{c}" for c in chans))
                    shown = small
                    rgb, tile_labels = grid_mosaic(tiles, names)
                    rgb = _to_u8(rgb)
                    um = self.voxel[2] * step if self.voxel else None  # panels are downsampled by `step`
                else:
                    # compose at about the display size, not at full resolution: a 2000 px plane shown in a ~900 px
                    # canvas is composed at ~1100 px, which is ~3x less work per Z step / field change
                    first = planes[chans[0]]
                    step = max(1, int(round(max(first.shape) / (DISPLAY_OVERSAMPLE * disp_px))))
                    use = {c: (tile_scan.downsample(planes[c], step) if step > 1 and tile_scan else planes[c])
                           for c in chans}
                    if step == 1 or not tile_scan:
                        step = 1
                    use = clean_planes(use, self.voxel[2] * step if self.voxel else None, clean_s)
                    geom = (int(first.shape[0]), int(first.shape[1]), int(step))
                    rgb = composite([use[c] for c in chans], [colors[c] for c in chans], plow, phigh, as_uint8=True,
                                    ranges=[rng.get(c) for c in chans], tones=[tones.get(c) for c in chans],
                                    underlay=[c in bfs for c in chans])
                    tile_labels = []
                    um = self.voxel[2] * step if self.voxel else None
                    shown = use
                if gen == self._gen:
                    # what "Auto" measures (a blanked short channel would give a 0..1 range: leave it out)
                    self._last_planes = {c: a for c, a in shown.items() if c not in short}
                made_of = None   # the single image: what a montage frame records (planes = what was composed)
                if not grid:
                    made_of = dict(key=key, t=t, z=0 if mip else zi + 1, chans=list(chans), planes=dict(use),
                                   short=dict(short), colors=[colors[c] for c in chans], ranges=dict(rng),
                                   plow=plow, phigh=phigh, tones={c: tones[c] for c in chans if c in tones},
                                   bf=[c for c in chans if c in bfs],
                                   smooth={c: smooth[c] for c in chans if c in smooth},
                                   n_z=max(len(cdict[c]) for c in chans), files={
                                       c: [] if c in short else
                                       [cdict[c][zi][1]] if not mip else
                                       [self._proj_entry(key, t, c)] if self._proj_entry(key, t, c) else
                                       [r for _z, r in cdict[c]] for c in chans})
                self._results.put(("image", gen, rgb, label_now, tile_labels, um, geom, made_of))
                self._prefetch_neighbours(key, t, load_chans, mip, zi)
            except Exception as e:
                self._results.put(("error", f"{label}: {e}"))
        threading.Thread(target=work, daemon=True).start()

    def _scan_rgb(self, grid, well: int, t: int, chans: List[int], mip: bool, zi: int, colors: Dict[int, str],
                  plow: float, phigh: float, rng: Optional[Dict[int, tuple]] = None, gen: Optional[int] = None, clean=None,
                  tones: Optional[Dict[int, tuple]] = None, even: bool = True, bfs=None, smooth=None):
        """Stitch one tile-scan grid for the checked channels (runs in a worker thread).

        Each tile's plane (Projection/MIP or the chosen Z plane) is block-averaged while loading, the
        placement is measured once per grid/T from the first channel's overlaps and cached, and all
        channels are feather-blended with that shared geometry. Returns (rgb, tile labels, note).
        """
        step = tile_scan.choose_step(grid)
        fields = [tl.f for tl in grid.tiles]

        short: Dict[int, int] = {}   # channel -> shortest Z count among its tiles, if a tile ends before this plane

        def full_plane(job):   # full-resolution planes (views of the zip members in RAM; MIPs are arrays)
            f, c = job
            k = (well, f)
            zl = self.index.get(k, {}).get(t, {}).get(c)
            if not zl:
                return None
            if not mip and zi >= len(zl):   # this tile's stack of this channel ends earlier: leave the tile out
                short[c] = min(short.get(c, len(zl)), len(zl))
                return None
            plane = self._mip_plane(k, t, c, zl) if mip else self.cache.get(zl[zi][1])
            return smooth_plane(plane, (smooth or {}).get(c))

        full: Dict[int, Dict[int, np.ndarray]] = {}
        with ThreadPoolExecutor(max_workers=IO_THREADS) as ex:  # separate from the cache's own pool (no nested waits)
            for c in chans:
                full[c] = {f: p for f, p in zip(fields, ex.map(full_plane, [(f, c) for f in fields])) if p is not None}
        if not any(full.values()):
            raise ValueError("none of this scan's tiles has the selected channels at this T")
        smalls = full   # (for the 'missing tiles' note below)

        # figure stitch_v3 method (tile_scan.stitch_v3): per-join measured placement on full
        # resolution, earliest acquired tile on top, shading / bleach profiles when 'even tiles' is on (display only).
        # The placement is cached per grid / T / plane kind / channels (a different plane may measure differently).
        # placement is measured ONCE per grid / T on the MIP of the shown channels and used for every Z plane
        # (Wholemount: one position per tile for all planes; a single noisy plane gave 1 usable join of 24 on one acquisition)
        gkey = (well, grid.area, t, step, tuple(sorted(full)))
        geo = self._scan_geo.get(gkey)
        # placement kept on this computer from an earlier visit (same tile file, channels, step, T)
        ki_g = fd.key_info(self._loaded_path, (well, fields[0]))
        g_cont = fd.dataset(self._loaded_path).zip_path if fd.dataset(self._loaded_path) else None
        g_extra = f"t{t}|step{step}|ch{','.join(map(str, sorted(full)))}|v4"   # v4: missing planes now black
        if geo is None and ki_g is not None and g_cont:
            geo = fd.load_geometry(g_cont, ki_g.member, g_extra)
            if geo is not None:
                self._scan_geo[gkey] = geo
        smoothing = any(c in full for c in (smooth or {}))
        if geo is None and (not mip or smoothing):   # smoothing must not move the tiles: measured on the raw MIPs
            mip_full = {}
            for c in full:
                mip_full[c] = {f: self._mip_plane((well, f), t, c, self.index[(well, f)][t][c])
                               for f in full[c] if c in self.index.get((well, f), {}).get(t, {})}
            geo = tile_scan.plan_v3(grid, mip_full, step)
            if geo.measured and not mip:
                self._scan_geo[gkey] = geo
        mos, geo, v3note = tile_scan.stitch_v3(grid, {c: full[c] for c in chans if full.get(c)}, step,
                                               even=even, geo=geo)
        if geo.measured:
            if gkey not in self._scan_geo and ki_g is not None and g_cont:
                fd.save_geometry(g_cont, ki_g.member, g_extra, geo)   # for the next visit
            self._scan_geo[gkey] = geo
        mosaics = [mos[c] if c in mos else np.zeros(geo.size, np.float32) for c in chans]
        if clean is not None:   # 'clean' display: per channel on the stitched mosaic (pixel size = voxel x step)
            cm = clean_planes(dict(zip(chans, mosaics)), self.voxel[2] * geo.step if self.voxel else None, clean)
            mosaics = [cm[c] for c in chans]
        rng = rng or {}
        tones = tones or {}
        bfs = self._bf if bfs is None else bfs
        rgb = composite(mosaics, [colors[c] for c in chans], plow, phigh, as_uint8=True,
                        ranges=[rng.get(c) for c in chans], tones=[tones.get(c) for c in chans],
                        underlay=[c in bfs for c in chans])
        if gen is None or gen == self._gen:
            self._last_planes = {c: m for c, m in zip(chans, mosaics) if c not in short}   # what "Auto" measures
        zm = 0 if mip else zi + 1
        def _tname(f):   # the tile's number in its Zen tile file
            ki_t = fd.key_info(self._loaded_path, (well, f))
            return f"tile {ki_t.s}" if ki_t is not None and ki_t.s is not None else f"s{f}"
        labels = [((x0 + x1) / 2, (y0 + y1) / 2, ("* " if (well, f, t, zm) in self.marks else "") + _tname(f), "center")
                  for f, (x0, y0, x1, y1) in geo.boxes.items()]
        self._scan_layout = (well, geo.boxes)
        missing = [f for f in fields if not any(f in s for s in smalls.values())]   # no channel has this tile
        note = v3note + (f"; missing tiles: {missing}" if missing else "") + _short_note(short, zi)
        return rgb, labels, note, (self.voxel[2] * geo.step if self.voxel else None)

    def _proj_entry(self, key, t, c):
        """Path of CQ1's own max-projection plane for (field, T, channel), or None if unavailable."""
        lst = self.proj.get(key, {}).get(t, {}).get(c)
        return lst[0][1] if lst else None

    def _focus_planes(self, key, t, chans, cdict, n: int, gen=None):
        """'clean' MIP: maximum over the n consecutive in-focus planes (rule of cq1map.pretty.focus_window: highest summed fine-detail energy of
        the marker channels = all shown channels except DAPI). -> ({channel: plane}, (z_first, z_last, n_z)) 1-based, or None (single plane,
        or superseded). The window per (field, T, channels) is remembered."""
        p = _pretty()
        zl = {c: [path for _z, path in cdict[c]] for c in chans if cdict.get(c)}
        if not zl:
            return None
        nz = min(len(v) for v in zl.values())
        if nz < 2:
            return None
        wkey = (key, t, tuple(sorted(zl)), n)
        win = getattr(self, "_focus_win", {}).get(wkey)
        if win is None:
            # marker channels only: no DAPI, and no brightfield (its texture would pick the window; 2026-11-27)
            sig = [c for c in zl if not p.is_dapi(self.ch_names.get(c, "")) and c not in self._bf] or list(zl)
            energy = np.zeros(nz)
            for c in sig:
                for z in range(nz):
                    if gen is not None and gen != self._gen:
                        return None
                    energy[z] += p.hp_energy(self.cache.get(zl[c][z])[::4, ::4])
            win = p.focus_window(energy, n)
            self._focus_win = getattr(self, "_focus_win", {})
            self._focus_win[wkey] = win
        z0, z1 = win
        out = {}
        for c, paths in zl.items():
            if gen is not None and gen != self._gen:
                return None
            out[c] = np.max(np.stack([self.cache.get(paths[z]) for z in range(z0, z1 + 1)]), axis=0)
        return out, (z0 + 1, z1 + 1, nz)

    def _mip_plane(self, key, t, c, zl) -> np.ndarray:
        """MIP over Z of one channel: the single Projection plane if present, else a max over all Z planes."""
        pe = self._proj_entry(key, t, c)
        if pe:
            return self.cache.get(pe)
        return self.cache.get_mip([p for _z, p in zl])   # running max, planes not cached (see PlaneCache.get_mip)

    def _prefetch_neighbours(self, key, t, chans, mip, zi) -> None:
        """Warm the cache for what you're likely to look at next: next field and next T."""
        paths: List = []
        i = self.keys.index(key)
        targets = []
        first = next((zl[0][1] for zl in self.index[key][t].values() if zl), None)
        compressed = isinstance(first, tuple) and first[2] is None   # 20-80 MB reads: guess less far ahead
        if i + 1 < len(self.keys):
            nk = self.keys[i + 1]
            if t in self.index[nk]:
                targets.append((nk, t))
        times = self._times(key)
        ti = times.index(t)
        if self.play_axis == "t":   # playing: the next time points matter more than the next field
            targets = [(key, times[(ti + j) % len(times)]) for j in range(1, min(8, len(times)))]
        elif ti + 1 < len(times):
            targets.append((key, times[ti + 1]))
        for k, tt in targets:
            cd = self.index[k][tt]
            for c in chans:
                zl = cd.get(c, [])
                if not zl:
                    continue
                if mip:
                    pe = self._proj_entry(k, tt, c)
                    paths += [pe] if pe else [p for _z, p in zl]
                else:
                    paths.append(zl[min(zi, len(zl) - 1)][1])
        if not mip:
            # scrubbing through Z: the planes next to the current one are what the next key press needs
            reach = 1 if (LITE or compressed) else 2
            near = []
            for dz in range(1, reach + 1):
                for sign in (1, -1):
                    for c in chans:
                        zl = self.index[key][t].get(c, [])
                        if 0 <= zi + sign * dz < len(zl):
                            near.append(zl[zi + sign * dz][1])
            paths = near + paths
        if compressed:   # never guess more than half the cache: large mosaic planes would push out what is on screen
            fit = max(1, self.cache.max_bytes // 2 // (first[3][0] * first[3][1] * np.dtype(first[4]).itemsize))
            paths = paths[:fit]
        self.cache.prefetch(paths)

    # ---- compressed stacks: find the page positions in the background ----
    def _start_page_walk(self) -> None:
        """Once the first image of a folder of compressed stacks is up: walk each file's page headers in the background
        (the current file first), so a later Z plane / channel / file does not have to wait for it."""
        self._walk_keys = None
        return   # CQ1 compressed Stacks\ only (zip members are read whole; the code below is kept unchanged)
        keys = self._walk_keys
        if not keys:
            return
        i = max(0, keys.index(self._current_key())) if self._current_key() in keys else 0
        todo: "queue.Queue" = queue.Queue()
        for k in keys[i:] + keys[:i]:
            todo.put(self.sources[k])
        stop = self._walk_stop

        def work():
            while not stop.is_set():
                try:
                    path = todo.get_nowait()
                except queue.Empty:
                    return
                try:
                    find_pages(path, stop=stop)
                except Exception:
                    pass   # only a head start: reading the plane reports real problems
        for _ in range(2 if LITE else 4):   # latency-bound small reads: a few files side by side
            threading.Thread(target=work, daemon=True).start()

    def _render_overview(self) -> None:
        """Contact sheet: one small tile per field at the current T, built in the background.

        Follows the MIP checkbox: single Z plane (the Z slider's plane) by default; with MIP on, CQ1's
        Projection planes (1 read per field/channel) when available, else the middle Z plane.
        Thumbnails are kept in RAM only, so toggling channels/colours/contrast re-renders instantly
        after the first load.
        """
        key = self._current_key() or self.keys[0]
        times = self._times(key)
        self.t_scale.configure(from_=0, to=len(times) - 1)
        self.t_scale.state(["disabled" if len(times) < 2 else "!disabled"])  # nothing to slide with one time point
        self.t_var.set(min(self.t_var.get(), len(times) - 1))
        t = times[self.t_var.get()]
        chans = [c for c in self.channels if self.ch_vars[c].get()]
        if not chans:
            self.status_var.set("All images: tick at least one channel.")
            self._gen += 1   # drop in-flight loads
            self._end_wait()
            self._picture_what = None
            return
        colors = {c: self.ch_colors[c] for c in chans}
        plow, phigh = self.plow_var.get(), self.phigh_var.get()
        rng = self._ranges()
        tones = self._tones()
        bfs = set(self._bf)
        keys = list(self.keys)
        mip, zi = self.mip_var.get(), self.z_var.get()
        zsel = "mip" if mip else zi  # part of the thumbnail key: MIP and each Z plane are separate thumbnails

        self._gen += 1
        gen = self._gen
        self._view_info = None   # no time stamp on the all-images sheet
        label = (f"All {len(keys)} images in folder  T{t:04d}  " + ("MIP" if mip else f"Z {zi + 1}") + "  "
                 + "+".join(f"C{c}" for c in chans) + "  - click one to open it")
        spec_ov = self._loaded_path   # VisiView

        def work():
            try:
                need = [(k, c) for k in keys if t in self.index[k] for c in chans
                        if c in self.index[k][t] and (k, t, c, zsel) not in self._thumbs]
                done = [0]
                used_fallback = [False]
                from_disk = [0]   # thumbnails found on this computer (not read from the zip)

                def load(kc):
                    k, c = kc
                    if gen != self._gen:
                        return
                    zl = self.index[k][t][c]
                    pe = self._proj_entry(k, t, c) if mip else None
                    if not mip and zi >= len(zl):   # this channel's stack ends earlier (camera dropout): blank
                        self._thumbs[(k, t, c, zsel)] = None
                        done[0] += 1
                        return
                    # true MIP of the file (no Projection\ here), from the thumbnail kept on this computer
                    # when there is one (middle plane + MIP of every file read before), else the file is read
                    ki_k = fd.key_info(spec_ov, k)
                    if ki_k is not None and (t, c) in ki_k.bad:
                        self._thumbs[(k, t, c, zsel)] = None
                        done[0] += 1
                        return
                    try:
                        small, how = fd.thumbnail([r for _z, r in zl], "mip" if mip else zi, THUMB_PX)
                    except Exception:
                        self._thumbs[(k, t, c, zsel)] = None
                        done[0] += 1
                        return
                    if how == "disk":
                        from_disk[0] += 1
                    self._thumbs[(k, t, c, zsel)] = small
                    done[0] += 1
                    if done[0] % 4 == 0 or done[0] == len(need):
                        self._results.put(("status", gen, f"All images: loading thumbnails {done[0]}/{len(need)} "
                                                          f"({from_disk[0]} from this computer, the rest read from the "
                                                          f"zip, ~3 s per file) ..."))

                if need:   # whole-member reads, so no more threads than the member reads use
                    with ThreadPoolExecutor(max_workers=IO_THREADS) as ex:
                        list(ex.map(load, need))
                if gen != self._gen:
                    return
                order, per_tile = [], []
                for k in keys:
                    arrs = [self._thumbs[(k, t, c, zsel)] for c in chans if (k, t, c, zsel) in self._thumbs]
                    if (arrs and any(a is not None for a in arrs)
                            and len(arrs) == sum(1 for c in chans if c in self.index[k].get(t, {}))):
                        order.append(k)
                        per_tile.append(arrs)
                if not order:
                    self._results.put(("error", "All images: no thumbnails available at this T."))
                    return
                # images can differ in size and shape (stitched mosaics): every tile is shown WHOLE, centred in a
                # cell as large as the largest one (cropping all to the smallest cut mosaics off)
                sizes = [(min(a.shape[0] for a in arrs if a is not None), min(a.shape[1] for a in arrs if a is not None))
                         for arrs in per_tile]
                h, w = max(s[0] for s in sizes), max(s[1] for s in sizes)
                n_short = sum(1 for arrs in per_tile if any(a is None for a in arrs))
                tiles, names = [], []
                for k, arrs, (th, tw) in zip(order, per_tile, sizes):
                    cs = [c for c in chans if (k, t, c, zsel) in self._thumbs]
                    blank = np.zeros((th, tw), np.float32)   # a channel whose stack ends before this Z
                    img = composite([blank if a is None else a[:th, :tw] for a in arrs], [colors[c] for c in cs],
                                    plow, phigh, ranges=[rng.get(c) for c in cs], tones=[tones.get(c) for c in cs],
                                    underlay=[c in bfs for c in cs])
                    cell = np.full((h, w, 3), 0.09, np.float32)   # padded AFTER composing: padding must not shift contrast
                    y0, x0 = (h - th) // 2, (w - tw) // 2
                    cell[y0:y0 + th, x0:x0 + tw] = img
                    tiles.append(cell)
                    star = "* " if (k[0], k[1], t, 0 if mip else zi + 1) in self.marks else ""
                    names.append(star + self._sheet_name(*k))
                rgb, tile_labels = grid_mosaic(tiles, names)
                rgb = _to_u8(rgb)
                cols = int(np.ceil(np.sqrt(len(tiles))))
                self._ov_layout = (cols, h, w, order)
                note = "  (middle Z plane: no Projection plane)" if used_fallback[0] else ""
                if n_short:
                    note += (f"   |   ⚠ {n_short} image(s) have a channel with fewer Z planes: "
                             f"that channel is blank at Z {zi + 1}")
                self._results.put(("image", gen, rgb, label + note, tile_labels))
            except Exception as e:
                self._results.put(("error", f"All images: {e}"))
        self.status_var.set("All images: loading ...")
        shown_what = (spec_ov, "all images")
        self._asked_what = (gen, shown_what)
        if shown_what != self._picture_what and not self.play_axis:
            msg = f"Loading all {len(keys)} images ...\nplease wait"
            self.root.after(WAIT_MS, lambda: self._hide_old_picture(gen, shown_what, msg))
        threading.Thread(target=work, daemon=True).start()

    # ---- zoom / pan of the main image ----
    def _reset_zoom(self) -> None:
        if self._im is None:
            return
        if self.view_var.get() == "ortho" and self._ortho_roi is not None:   # whole XY area again
            self._ortho_roi = None
            self._render()
            return
        h, w = self._im.get_array().shape[:2]
        self.ax.set_xlim(-0.5, w - 0.5)
        self.ax.set_ylim(h - 0.5, -0.5)
        self._redraw_bar()
        self.canvas.draw_idle()

    def _zoom_scroll(self, e) -> None:
        if self._im is None or e.inaxes is not self.ax or e.xdata is None:
            return
        k = 0.8 if e.button == "up" else 1.25
        if self.view_var.get() == "ortho" and self._ortho_layout is not None:   # zoom the XY area
            self._ortho_zoom(e.xdata, e.ydata, k)
            return
        h, w = self._im.get_array().shape[:2]
        x0, x1 = self.ax.get_xlim()
        y1, y0 = self.ax.get_ylim()
        nx0, nx1 = e.xdata - (e.xdata - x0) * k, e.xdata + (x1 - e.xdata) * k
        ny0, ny1 = e.ydata - (e.ydata - y0) * k, e.ydata + (y1 - e.ydata) * k
        if nx1 - nx0 >= w or ny1 - ny0 >= h:      # zoomed out to the whole image: back to the full view
            self._reset_zoom()
            return
        if nx1 - nx0 < 20 or ny1 - ny0 < 20:      # stop at ~20 px across
            return
        self.ax.set_xlim(nx0, nx1)
        self.ax.set_ylim(ny1, ny0)
        self._redraw_bar()
        self.canvas.draw_idle()

    def _is_zoomed(self) -> bool:
        if self._im is None:
            return False
        h, w = self._im.get_array().shape[:2]
        x0, x1 = self.ax.get_xlim()
        y1, y0 = self.ax.get_ylim()
        return x1 - x0 < w - 0.01 or y1 - y0 < h - 0.01

    def _pan_press(self, e) -> None:
        # in the Ortho view a left press on a panel grabs the crosshair (drag = move the cuts, as in
        # ZEN); right / middle drag still pans
        if (e.button == 1 and e.inaxes is self.ax and e.xdata is not None and self.view_var.get() == "ortho"
                and self._ortho_layout is not None and self._ortho_panel(e.xdata, e.ydata)):
            self._ortho_drag = True
            self._ortho_move_to(e.xdata, e.ydata, render="debounce")
            return
        if e.button in (1, 2, 3) and e.inaxes is self.ax and e.xdata is not None:
            self._pan = (e.xdata, e.ydata, e.x, e.y, e.button)
            self._pan_moved = False

    def _pan_motion(self, e) -> None:
        if getattr(self, "_ortho_drag", False):
            if e.inaxes is self.ax and e.xdata is not None:
                self._ortho_move_to(e.xdata, e.ydata, render="debounce")
            return
        if self._pan is None or e.inaxes is not self.ax or e.xdata is None:
            return
        if self.view_var.get() == "ortho":      # no canvas pan in the Ortho view (zoom with the wheel instead)
            return
        xd, yd, xp, yp, button = self._pan
        if not self._pan_moved:
            if button == 1 and not self._is_zoomed():   # whole image in view: nothing to move, it stays a click
                return
            if abs(e.x - xp) < PAN_DRAG_PX and abs(e.y - yp) < PAN_DRAG_PX:   # a shaky click is not a drag
                return
            self._pan_moved = True
        dx, dy = xd - e.xdata, yd - e.ydata
        x0, x1 = self.ax.get_xlim()
        y1, y0 = self.ax.get_ylim()
        self.ax.set_xlim(x0 + dx, x1 + dx)
        self.ax.set_ylim(y1 + dy, y0 + dy)
        self._redraw_bar()
        self.canvas.draw_idle()

    def _pan_release(self, e) -> None:
        """End of a press on the image: a left press that did not drag is a click (opens a tile / puts or removes a crop box)."""
        if getattr(self, "_ortho_drag", False):      # end of a crosshair drag -> final render
            self._ortho_drag = False
            if getattr(self, "_debounce_id", None):
                self.root.after_cancel(self._debounce_id)
                self._debounce_id = None
            if e.inaxes is self.ax and e.xdata is not None and self._ortho_panel(e.xdata, e.ydata):
                self._ortho_move_to(e.xdata, e.ydata)     # the release point counts, not only the last motion event
            else:
                self._render()
            return
        pan, moved = self._pan, self._pan_moved
        self._pan, self._pan_moved = None, False
        if pan is not None and pan[4] == 1 and e.button == 1 and not moved:
            self._on_canvas_click(e)

    def _track_hover(self, e) -> None:
        self._hover = (e.xdata, e.ydata) if (e.inaxes is self.ax and e.xdata is not None) else None

    def _tile_at(self, x: float, y: float):
        """(well, field) of the all-images tile at image position (x, y), or None (gap / outside / no sheet)."""
        if not (self.overview_var.get() and self._ov_layout):
            return None
        cols, h, w, order = self._ov_layout
        col, row = int(x // (w + GRID_GAP)), int(y // (h + GRID_GAP))
        if x < 0 or y < 0 or x % (w + GRID_GAP) >= w or y % (h + GRID_GAP) >= h or not 0 <= col < cols:
            return None
        i = row * cols + col
        return order[i] if 0 <= i < len(order) else None

    def _on_canvas_click(self, event) -> None:
        """A click on a tile (all-images sheet or stitched tile scan) opens that field in the single view."""
        if event.button != 1:
            return
        if not (event.inaxes is self.ax and event.xdata is not None and event.ydata is not None):
            return
        if self._crop_active():   # crop mode: a click puts / removes a box (the single view has no other click action)
            self._crop_click(event)
            return
        if self._click_ortho(event):         # ortho view, a click moves the cuts
            return
        if self._click_closeup_box(event):   # a drawn close-up box opens that close-up
            return
        if self.view_var.get() == "scan" and self._scan_layout:
            well, boxes = self._scan_layout
            hits = [(abs(event.xdata - (x0 + x1) / 2) + abs(event.ydata - (y0 + y1) / 2), f)
                    for f, (x0, y0, x1, y1) in boxes.items()
                    if x0 <= event.xdata < x1 and y0 <= event.ydata < y1 and (well, f) in self.keys]
            if hits:  # nearest tile centre wins in the overlap strips
                key = (well, min(hits)[1])
                self._set_view("single", render=False)
                i = self.keys.index(key)
                self.listbox.selection_clear(0, "end")
                self.listbox.selection_set(i)
                self.listbox.see(i)
                self._render()
            return
        if not (self.overview_var.get() and self._ov_layout):
            return
        cols, h, w, order = self._ov_layout
        col, row = int(event.xdata // (w + GRID_GAP)), int(event.ydata // (h + GRID_GAP))
        i = row * cols + col
        if not (0 <= col < cols and 0 <= i < len(order)):
            return
        self._set_view("single", render=False)
        self.listbox.selection_clear(0, "end")
        self.listbox.selection_set(self.keys.index(order[i]))
        self.listbox.see(self.keys.index(order[i]))
        self._render()

    def _draw_scale_bar(self, rgb: np.ndarray, um_per_px) -> None:
        """White scale bar with its length, bottom-right of the image. Length: the 'nice' value (1, 2, 5, 10 ...) closest
        to a fifth of the image width. `um_per_px` is the pixel size of what is on screen (None: no bar, e.g. the
        all-images sheet whose tiles have different downsampling, or an unknown voxel size)."""
        for a in self._bar_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._bar_artists = []
        if not (self.scale_var.get() and um_per_px):
            return
        x_left, x_right = self.ax.get_xlim()       # the visible part: the bar stays in the corner when zoomed
        y_bottom, y_top = self.ax.get_ylim()
        keep = (x_left, x_right, y_bottom, y_top)
        L = getattr(self, "_ortho_layout", None)
        if self.view_var.get() == "ortho" and L is not None:   # bar in the XY panel (bottom right), not on YZ
            x_left, x_right = -0.5, L["w"] - 0.5
            y_top, y_bottom = L["nzs"] + L["gap"] - 0.5, L["nzs"] + L["gap"] + L["h"] - 0.5
        w, h = x_right - x_left, y_bottom - y_top
        nice = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
        length = min(nice, key=lambda v: abs(v - w * um_per_px / 5))
        px = length / um_per_px
        x1, y = x_left + w * 0.97, y_top + h * 0.965
        self._bar_artists = [
            self.ax.plot([x1 - px, x1], [y, y], color="white", lw=3, solid_capstyle="butt")[0],
            self.ax.text(x1 - px / 2, y - h * 0.012, f"{length:g} µm" if length < 1000 else f"{length / 1000:g} mm",
                         color="white", fontsize=9, ha="center", va="bottom",
                         bbox=dict(boxstyle="round,pad=0.2", facecolor=T["image_bg"], alpha=0.6, edgecolor="none")),
        ]
        self.ax.set_xlim(keep[0], keep[1])         # drawing the bar must never change the zoom
        self.ax.set_ylim(keep[2], keep[3])

    def _redraw_bar(self) -> None:
        if self._im is not None:
            self._draw_scale_bar(self._im.get_array(), getattr(self, "_last_um", None))

    # ---- time stamp ----
    @staticmethod
    def _stamp_text(info, t: int, mode: str) -> str:
        """Stamp of time point `t` from a time_points() result; nominal (not measured) times say so."""
        elapsed, clock, _source = info
        if mode == "off" or elapsed is None or t not in elapsed:
            return ""
        if mode == "date + time" and clock:
            return clock[t].strftime("%Y-%m-%d %H:%M") if t in clock else ""
        text = format_elapsed(elapsed[t], max(elapsed.values()))
        return text if clock else text + " (nominal)"

    def _draw_stamp(self) -> None:
        if self._stamp_artist is not None:
            try:
                self._stamp_artist.remove()
            except Exception:
                pass
            self._stamp_artist = None
        self._stamp_note = ""
        info, mode = self._view_info, self.stamp_var.get()
        if info is None or mode == "off" or info[0] not in self.index or len(self.index[info[0]]) < 2:
            return
        key, t = info
        data = self._times_info.get(key)
        if data is None:                  # read the field's time points once, in the background
            self._times_info[key] = "loading"
            path, index = self._loaded_path, self.index

            def work():
                try:
                    res = time_points(path, index, key)
                except Exception as e:
                    res = (None, None, f"times could not be read: {e}")
                self._results.put(("times", path, key, res))
            threading.Thread(target=work, daemon=True).start()
            return
        if data == "loading":
            return
        text = self._stamp_text(data, t, mode)
        self._stamp_note = f"    |    time: {data[2]}"
        if text:
            y = 0.92 if self.ax.get_title(loc="left") else 0.985   # below the MARKED badge
            self._stamp_artist = self.ax.text(
                0.012, y, text, transform=self.ax.transAxes, ha="left", va="top", color="white", fontsize=13,
                fontweight="bold", bbox=dict(boxstyle="round,pad=0.3", facecolor=T["image_bg"], alpha=0.6,
                                             edgecolor="none"))

    def _hide_old_picture(self, gen: int, what: tuple, text: str) -> None:
        """The picture asked for in request `gen` is still not there: hide the one of the previous image (the axes are
        only made invisible: zoom stays, and clicks on the hidden picture do nothing) and say what is loading."""
        if gen != self._gen or self._picture_what == what or self.play_axis:
            return
        self._end_wait(redraw=False)
        if getattr(self, "_loading_msg", None) is not None:   # a folder is loading: its own message is up
            return
        self.ax.set_visible(False)
        text = "\n".join(textwrap.fill(line, 52) for line in text.split("\n"))   # long file names: over several lines
        self._wait_msg = self.fig.text(0.5, 0.5, text, color=T["fg"], fontsize=16, ha="center", va="center",
                                       linespacing=1.6)
        self._picture_what = None
        self._screen_view = None   # nothing is on screen: no mark / crop / montage frame on the hidden picture
        self._hover = None
        self.root.configure(cursor="watch")
        self.canvas.draw_idle()

    def _end_wait(self, redraw: bool = True) -> None:
        if self._wait_msg is None:
            return
        self._wait_msg.remove()
        self._wait_msg = None
        self.ax.set_visible(True)
        self.root.configure(cursor="")
        if redraw:
            self.canvas.draw_idle()

    def _show(self, rgb: np.ndarray, label: str, tile_labels=(), um_per_px=None, crop_geom=None,
              made_of=None, ortho_layout=None) -> None:
        self._end_wait(redraw=False)
        asked = self._asked_what[1] if self._asked_what and self._asked_what[0] == self._gen else None   # what this shows
        # the Ortho layout (what a click means) changes only together with the picture it belongs to
        # (before: set by the render thread, so a click could be mapped through the next picture's layout). The cut lines
        # follow the newest cut, which may be ahead of this picture while the crosshair is being dragged.
        if ortho_layout is not None and self._ortho_xy is not None:
            L, (x, y) = ortho_layout, self._ortho_xy
            rx0, ry0, rx1, ry1 = L["roi"]
            if rx0 <= x < rx1 and ry0 <= y < ry1:
                L.update(xd=min(int((x - L["ox"]) / L["step"]), L["w"] - 1),
                         yd=min(int((y - L["oy"]) / L["step"]), L["h"] - 1),
                         zrow=min(int(self.z_var.get() * L["fz"] + L["fz"] / 2), L["nzs"] - 1))
        self._ortho_layout = ortho_layout
        if ortho_layout is not None:   # what "Auto" measures in the Ortho view (before 2026-11-29: the last other view)
            self._last_planes = dict(ortho_layout["auto_xy"])
            self._ortho_side = ortho_layout["auto_side"]
        if getattr(self, "_loading_msg", None) is not None:
            self._show_loading(None)
        self._picture_what = asked   # after _show_loading, which forgets it
        self._crop_geom = crop_geom   # None outside the single view: the crop picker is off there
        self._shown = made_of         # None unless a single image is up
        self._crop_size_widgets()
        if self._walk_keys:
            self._start_page_walk()
        self._clear_crop_preview()
        if self._im is None or self._im.get_array().shape != rgb.shape:
            self.ax.clear()
            self.ax.set_axis_off()
            self._im = self.ax.imshow(rgb, interpolation="nearest")
            self._tile_texts = []
            self._bar_artists = []
            self._crop_artists = []
            self._frame_artists = []
            self._stamp_artist = None
        else:
            self._im.set_data(rgb)
        if self.view_var.get() == "ortho":      # the Ortho view zooms its XY area, never the canvas
            self.ax.set_xlim(-0.5, rgb.shape[1] - 0.5)
            self.ax.set_ylim(rgb.shape[0] - 0.5, -0.5)
        self._draw_scale_bar(rgb, um_per_px)
        self._last_um = um_per_px
        for txt in self._tile_texts:
            txt.remove()
        # tile labels are (x, y, text[, "center"]); default anchor is the bottom-left of a tile
        fs = 9.0
        if self.overview_var.get() and self._ov_layout and tile_labels:
            # all-images sheet: shrink the label font so the longest label line fits inside one tile
            cw, ch = self.canvas.get_tk_widget().winfo_width(), self.canvas.get_tk_widget().winfo_height()
            scale = min(cw / rgb.shape[1], ch / rgb.shape[0]) if cw > 1 and ch > 1 else 1.0
            tile_px = self._ov_layout[2] * scale
            longest = max(len(ln) for lab in tile_labels for ln in lab[2].split("\n"))
            fs = max(3.5, min(9.0, (tile_px * 0.9) / (longest * 0.62) * 72.0 / self.fig.dpi))
        self._tile_texts = [self.ax.text(lab[0], lab[1], lab[2],
                                         color=T["mark"] if lab[2].startswith("*") else T["fg"], fontsize=fs,
                                         va="center" if len(lab) > 3 else "bottom",
                                         ha="center" if len(lab) > 3 else "left",
                                         bbox=dict(boxstyle="round,pad=0.25,rounding_size=0.3",
                                                   facecolor=T["image_bg"], alpha=0.65, edgecolor="none"))
                            for lab in tile_labels]
        if self._sel_box is not None:
            try:
                self._sel_box.remove()
            except Exception:
                pass
            self._sel_box = None
        if self.overview_var.get() and self._ov_layout and self._current_key() in self._ov_layout[3]:
            # outline the list-selected field: that is what `m` marks when the mouse is not over a tile
            from matplotlib.patches import Rectangle
            cols, th, tw, order = self._ov_layout
            r, c = divmod(order.index(self._current_key()), cols)
            self._sel_box = self.ax.add_patch(Rectangle((c * (tw + GRID_GAP) - 0.5, r * (th + GRID_GAP) - 0.5), tw, th,
                                                        fill=False, edgecolor=T["accent"], linewidth=2))
        key = self._current_key()
        t = self._times(key)[self.t_var.get()] if key else None
        marked = (key is not None and not self.overview_var.get()
                  and (key[0], key[1], t, self._mark_z()) in self.marks)
        # no title text over the image (the label is in the status bar); only a badge when marked
        self.ax.set_title("★ MARKED" if marked else "", color=T["mark"],
                          fontsize=10, loc="left", y=0.985, pad=-14, x=0.012, va="top",
                          bbox=dict(boxstyle="round,pad=0.4,rounding_size=0.4", facecolor=T["image_bg"],
                                    alpha=0.7, edgecolor=T["mark"], linewidth=1) if marked else None)
        self._draw_crops()
        self._draw_closeup_boxes()
        self._draw_ortho_lines()
        self._draw_frames()
        self._draw_stamp()
        self.canvas.draw_idle()
        self._update_map()
        note, self._lock_note = getattr(self, "_lock_note", ""), ""
        cs = self._clean_now
        clean_txt = ""
        if cs is not None:
            steps = [f"top-hat {cs.bg_um:g} µm"] \
                + ([f"unsharp {cs.sharpen:g}"] if cs.sharpen > 0 else []) + ([f"MIP of {cs.focus_planes} in-focus planes"] if cs.focus_planes > 0 and self.mip_var.get() else [])
            bf_txt = "+".join(f"C{c}" for c in sorted(getattr(cs, "skip_ch", None) or ())
                              if c in self.ch_vars and self.ch_vars[c].get())
            clean_txt = f"    |    CLEAN display ({', '.join(steps)})" + (f", brightfield {bf_txt} not cleaned" if bf_txt else "")
        tt = tone_text(self.ch_tone, [c for c in self.channels if c in self.ch_vars and self.ch_vars[c].get()])
        clean_txt += f"    |    {tt.upper()[:4]}{tt[4:]} (non-linear)" if tt else ""
        sc_ = (self.channels if self.grid_var.get() else   # channels view shows (and smooths) every channel
               [c for c in self.channels if c in self.ch_vars and self.ch_vars[c].get()])
        st = "" if self.overview_var.get() else smooth_text(self._smooth_now, sc_)   # the all-images sheet is never smoothed
        clean_txt += f"    |    {st.upper()[:8]}{st[8:]}, display only" if st else ""
        self.status_var.set(f"{label}{note}{'    |    contrast LOCKED' if self.lock_var.get() else ''}{clean_txt}"
                            f"    |    cache {self.cache.used_mb:.0f}/{CACHE_MB} MB{' (lite)' if LITE else ''}    |    "
                            f"{len(self.marks)} mark(s)" + (f"    |    playing {self.play_axis.upper()}"
                                                            if self.play_axis else "") + self._stamp_note
                            + self._closeup_note())
        miss = self._missing_note()      # file without data for some planes -> said first
        if miss:
            self.status_var.set(miss + "    |    " + self.status_var.get())
        if self.play_axis:  # advance only once this frame is on screen, so playback never outruns loading
            try:
                fps = max(0.1, float(self.fps_var.get()))
            except (tk.TclError, ValueError):
                fps = 5.0
            self._play_id = self.root.after(int(1000 / fps), self._play_tick)

    # ---- playback ----
    def _toggle_play(self, axis: str) -> str:
        if self._play_id:
            self.root.after_cancel(self._play_id)
            self._play_id = None
        self.play_axis = None if self.play_axis == axis else axis
        if self.play_axis and self.overview_var.get():
            self._set_view("single", render=False)  # playback steps one image, not the all-images sheet
        if self.play_axis == "z" and self.mip_var.get():
            self.mip_var.set(False)  # stepping through Z needs single planes, not the MIP
        self.play_z_btn.configure(text="■ Stop Z (z)" if self.play_axis == "z" else "▶ Play Z (z)")
        self.play_t_btn.configure(text="■ Stop T (t)" if self.play_axis == "t" else "▶ Play T (t)")
        self._render()
        return "break"

    def _play_tick(self) -> None:
        self._play_id = None
        if not self.play_axis:
            return
        var, scale = (self.z_var, self.z_scale) if self.play_axis == "z" else (self.t_var, self.t_scale)
        nxt = var.get() + 1
        if nxt > int(float(scale.cget("to"))):
            if not self.loop_var.get():
                self._toggle_play(self.play_axis)  # reached the end: stop
                return
            nxt = 0
        var.set(nxt)
        self._render()

    def _poll(self) -> None:
        try:
            while True:
                msg = self._results.get_nowait()
                if msg[0] == "load":   # from a thread of a folder load: counts only while that load is the current one
                    if msg[1] != self._load_no:
                        continue
                    msg = msg[2]
                if msg[0] == "index":
                    self._on_index(msg[1])
                elif msg[0] == "roi":
                    self._on_roi(msg[1])
                elif msg[0] == "desc":
                    if msg[1] == self._loaded_path:   # drop a late answer for a folder that is no longer open
                        self._desc = msg[2]
                        self._fill_desc()
                elif msg[0] == "times":
                    if msg[1] == self._loaded_path:
                        self._times_info[msg[2]] = msg[3]
                        if self._view_info and self._view_info[0] == msg[2] and self._im is not None:
                            self._draw_stamp()
                            self.canvas.draw_idle()
                            if self._stamp_note and self._stamp_note not in self.status_var.get():
                                self.status_var.set(self.status_var.get() + self._stamp_note)
                elif msg[0] == "links":
                    if msg[1] == self._loaded_path:
                        self._links = msg[2]
                        if self._im is not None and self.view_var.get() == "single":
                            self._draw_closeup_boxes()
                            self.canvas.draw_idle()
                            self.status_var.set(self.status_var.get() + self._closeup_note())
                elif msg[0] == "voxel":
                    self.voxel = msg[1]
                    self._crop_size_widgets()
                elif msg[0] == "source_hint":
                    self._on_source_hint(msg[1])
                elif msg[0] == "scan_info":
                    self._on_scan_info(msg[1])
                elif msg[0] == "map":
                    self._on_map(msg[1], msg[2])
                elif msg[0] == "export":
                    self.status_var.set(msg[1])
                elif msg[0] == "export_done":
                    self._exporting = False
                    self.export_btn.configure(text="Save PNG... (e)", command=self._export_dialog)
                    self.video_btn.configure(text="Save video... (f)", command=self._video_dialog)
                elif msg[0] == "status" and msg[1] == self._gen:
                    self.status_var.set(msg[2])
                elif msg[0] == "rerender" and msg[1] == self._gen:   # planes of a file are now known
                    self._render()
                elif msg[0] == "image" and msg[1] == self._gen:
                    self._screen_view = self._asked[1] if self._asked[0] == msg[1] else None
                    self._show(*msg[2:])
                elif msg[0] == "error":
                    self._end_wait()
                    if getattr(self, "_loading_msg", None) is not None:
                        self._show_loading(None)
                    if self.play_axis:
                        self._toggle_play(self.play_axis)  # stop playback, it would stall here anyway
                    self.status_var.set("ERROR: " + msg[1])
        except queue.Empty:
            pass
        self.root.after(50, self._poll)

    # ---- marks ----
    def _mark_z(self) -> int:
        """Z part of a mark key: 0 = the MIP, else the 1-based Z plane on screen."""
        return 0 if self.mip_var.get() else self.z_var.get() + 1

    def _toggle_mark(self) -> str:
        """Mark / unmark exactly what is on screen: field + T + (Z plane, or the MIP when MIP is on).
        In the all-images sheet: the tile under the mouse, else the list-selected field (outlined in the sheet)."""
        if self.overview_var.get():
            return self._toggle_mark_sheet()
        key = self._current_key()
        if key is None:
            return "break"
        if self.play_axis:   # Play moves T / Z before the picture arrives: mark the one that IS on screen
            seen = self._screen_view
            if seen is None or seen[:2] != (self._loaded_path, key):
                self.status_var.set("Not marked: the picture of this image is not on screen yet.")
                return "break"
            t, z = seen[2], seen[3]
        else:
            if not self._picture_is_asked():
                return "break"
            t, z = self._times(key)[self.t_var.get()], self._mark_z()
        gk = self.scan_info.field_grid.get(key) if (self.scan_info and self.view_var.get() == "scan") else None
        if gk is not None:  # in the stitched view, marking applies to the whole tile scan
            mks = [(key[0], tl.f, t, z) for tl in self.scan_info.grids[gk].tiles if (key[0], tl.f) in self.index]
            if all(mk in self.marks for mk in mks):
                for mk in mks:
                    del self.marks[mk]
            else:
                for mk in mks:
                    self.marks[mk] = "scan"
        else:
            mk = (key[0], key[1], t, z)
            if mk in self.marks:
                del self.marks[mk]
            else:
                self.marks[mk] = "field"
        self._refresh_list()
        self._render()
        return "break"

    def _toggle_mark_sheet(self) -> str:
        """`m` in the all-images sheet: toggle the mark of the tile under the mouse pointer (or, with the pointer
        elsewhere, of the list-selected field, which is outlined) at the sheet's T and Z / MIP."""
        if self._wait_msg is not None:
            self.status_var.set("Not marked: the all-images sheet is not on screen yet.")
            return "break"
        k =self._tile_at(*self._hover) if self._hover else None
        how = "tile under the mouse"
        if k is None:
            k, how = self._current_key(), "selected field (outlined); point at a tile to mark that one"
        if k is None:
            return "break"
        ref = self._current_key() or self.keys[0]
        times = self._times(ref)
        t = times[min(self.t_var.get(), len(times) - 1)]   # the T the sheet shows
        if t not in self.index[k]:
            self.status_var.set(f"{self._key_text(*k)} has no T{t:04d}.")
            return "break"
        mk = (k[0], k[1], t, self._mark_z())
        if mk in self.marks:
            del self.marks[mk]
            verb = "unmarked"
        else:
            self.marks[mk] = "field"
            verb = "marked"
        self._lock_note = (f"   |   {verb} {self._key_text(*k)} T{t} "
                           f"{'MIP' if mk[3] == 0 else 'Z' + str(mk[3])} ({how})")
        self._refresh_list()
        self._render()   # thumbnails are cached: the sheet redraws at once with the * on that tile
        return "break"

    def _clean_settings(self):
        """'clean' switch -> cq1map.pretty.CleanSettings (top-hat radius um; no Gaussian), or None when off / unreadable."""
        if not self.clean_var.get():
            return None
        try:
            bg = max(0.0, float(self.clean_bg_var.get().replace(",", ".")))
            s = _pretty().CleanSettings(bg, 0.0, self.phigh_var.get())   # no Gaussian in 'clean': per channel (_smoothing)
            s.skip_ch = set(self._bf)   # transmitted light / brightfield is never cleaned (clean_planes)
            return s
        except Exception as e:
            self.status_var.set(f"clean display off: {e}")
            return None

    # ---- contrast: per-image percentiles (default) or locked per-channel min/max ----
    def _ranges(self) -> Dict[int, Tuple[float, float]]:
        """Fixed (min, max) per channel while 'lock' is on, else {} (= each image uses its low/high %)."""
        return dict(self.fixed_contrast) if self.lock_var.get() else {}

    def _tones(self) -> Dict[int, Tuple[str, float]]:
        """Tone curve per channel (copy, read on the Tk thread; only non-linear channels are listed)."""
        return {c: norm_tone(t) for c, t in self.ch_tone.items() if norm_tone(t)[0] != "linear"}

    def _set_gamma_all(self) -> None:
        """'γ' entry: gamma for every channel (1 = linear). Typing 'mix' back or an unreadable value changes nothing."""
        txt = self.gamma_var.get().strip().replace(",", ".")
        try:
            g = float(txt)
        except ValueError:
            self._sync_gamma_entry()
            return
        if not 0.05 <= g <= 10:
            self.status_var.set("γ must be between 0.05 and 10 (1 = linear; < 1 = faint structures brighter).")
            self._sync_gamma_entry()
            return
        new = {c: ("gamma", g) for c in self.channels} if abs(g - 1) > 1e-9 else {}
        if new == self.ch_tone:
            return
        self.ch_tone = new
        self._refresh_contrast_win()
        self._render()

    def _sync_gamma_entry(self) -> None:
        """Show the common gamma of all channels in the 'γ' entry, or 'mix' when the channels differ."""
        specs = {norm_tone(self.ch_tone.get(c)) for c in self.channels} or {("linear", 1.0)}
        if len(specs) == 1:
            curve, val = next(iter(specs))
            self.gamma_var.set("1" if curve == "linear" else f"{val:g}" if curve == "gamma" else "mix")
        else:
            self.gamma_var.set("mix")

    def _contrast_text(self, chans) -> str:
        tt = tone_text(self.ch_tone, chans)
        tt = f"; {tt}" if tt else ""
        if not self.lock_var.get():
            return f"contrast per image: low {self.plow_var.get():.1f}% high {self.phigh_var.get():.1f}%{tt}"
        return "contrast locked: " + ", ".join(
            f"C{c} {self.fixed_contrast[c][0]:.0f}-{self.fixed_contrast[c][1]:.0f}" if c in self.fixed_contrast
            else f"C{c} auto %" for c in chans) + tt

    def _chan_sig(self, c: int) -> Tuple[str, str]:
        """What channel number `c` means in the open folder: (raw | stacks, channel name)."""
        return (self.mode, str(self.ch_names.get(c, "")).strip().lower())

    def _check_lock_channels(self) -> str:
        """After a folder load: drop locked ranges whose channel number now means something else (other source mode or
        channel name) or no longer exists. Returns a status note ('' if nothing changed)."""
        if not self.fixed_contrast:
            return ""
        dropped = [c for c in list(self.fixed_contrast)
                   if c not in self.channels or self._fixed_sig.get(c) != self._chan_sig(c)]
        for c in dropped:
            self.fixed_contrast.pop(c, None)
            self._fixed_sig.pop(c, None)
        if not dropped:
            return ""
        if not self.fixed_contrast and self.lock_var.get():
            self.lock_var.set(False)
            self._lock_widgets()
        self._refresh_contrast_win()
        return ("   |   contrast lock cleared for " + ", ".join(f"C{c}" for c in dropped)
                + " (different channels in this folder)" + ("; lock off" if not self.lock_var.get() else ""))

    def _lock_widgets(self) -> None:
        """The low/high % sliders do nothing while the contrast is locked: grey them out."""
        st = ["disabled"] if self.lock_var.get() else ["!disabled"]
        self.plow_scale.state(st)
        self.phigh_scale.state(st)

    def _auto_contrast(self) -> str:
        """Auto: each channel's min/max from the image on screen (auto_button_range: fluorescence min = 25th percentile, max
        0.175 % saturated; brightfield / transmitted light its low / high %), then lock them."""
        planes = dict(self._last_planes)
        if not planes:
            self.status_var.set("Auto contrast: show an image first (single, channels or tile-scan view).")
            return "break"
        for c, a in planes.items():
            lo, hi = auto_button_range(a, c in self._bf, self.plow_var.get(), self.phigh_var.get())
            side = getattr(self, "_ortho_side", {}) if self.view_var.get() == "ortho" else {}
            if c in side:   # Ortho view: the sections must not clip either (as ortho_range)
                hi = max(hi, auto_range(side[c])[1])
            self.fixed_contrast[c] = (lo, hi)
            self._fixed_sig[c] = self._chan_sig(c)
            self._chan_max[c] = max(self._chan_max.get(c, 0.0), float(a.max()))
        self.lock_var.set(True)
        self._lock_widgets()
        self._refresh_contrast_win()
        self._render()
        return "break"

    def _on_lock(self) -> None:
        if self.lock_var.get() and not self.fixed_contrast:
            if not self._last_planes:
                self.lock_var.set(False)
                self.status_var.set("Lock: show an image first, then press Auto (a).")
                return
            self._auto_contrast()   # locking without values = lock what Auto gives for the image on screen
            return
        self._lock_widgets()
        self._refresh_contrast_win()
        self._render()

    def _open_contrast_win(self) -> None:
        if self.contrast_win is not None and self.contrast_win.winfo_exists():
            self.contrast_win.lift()
            return
        self.contrast_win = tk.Toplevel(self.root)
        self.contrast_win.title("Contrast (min / max and tone per channel)")
        self.contrast_win.configure(bg=T["bg"])
        self.contrast_win.transient(self.root)
        self.contrast_win.bind("a", lambda e: self._auto_contrast())
        self._refresh_contrast_win()
        _dark_title_bar(self.contrast_win)

    def _refresh_contrast_win(self) -> None:
        """(Re)build the Min/Max window: two sliders per channel. Moving one locks the contrast."""
        win = self.contrast_win
        if win is None or not win.winfo_exists():
            return
        for ch in win.winfo_children():
            ch.destroy()
        frm = ttk.Frame(win, padding=12)
        frm.pack(fill="both", expand=True)
        self._sync_gamma_entry()
        ttk.Label(frm, text="Intensity range shown per channel (locked: the same for every Z / T / field).",
                  style="Muted.TLabel").grid(row=0, column=0, columnspan=4, sticky="w", pady=(0, 8))
        redraw = lambda: self._render(debounce=True)  # noqa: E731
        row = 1
        for c in self.channels:
            if c in self.fixed_contrast:
                lo, hi = self.fixed_contrast[c]
            elif c in self._last_planes:
                lo, hi = auto_button_range(self._last_planes[c], c in self._bf, self.plow_var.get(), self.phigh_var.get())
            else:
                lo, hi = 0.0, max(self._chan_max.get(c, 0.0), 1.0)
            if c in self._last_planes:
                self._chan_max[c] = max(self._chan_max.get(c, 0.0), float(self._last_planes[c].max()))
            smax = max(self._chan_max.get(c, 0.0), hi * 1.25, 10.0)
            res = 1.0 if smax > 200 else 0.01
            vlo, vhi = tk.DoubleVar(value=round(lo, 2)), tk.DoubleVar(value=round(hi, 2))

            def changed(c=c, vlo=vlo, vhi=vhi, res=res):
                a, b = float(vlo.get()), float(vhi.get())
                if b <= a:
                    b = a + res
                self.fixed_contrast[c] = (a, b)
                self._fixed_sig[c] = self._chan_sig(c)
                if not self.lock_var.get():
                    self.lock_var.set(True)
                    self._lock_widgets()
                redraw()
            sw = tk.Label(frm, width=2, bd=0)
            _style_swatch(sw, self.ch_colors.get(c, "#ffffff"))
            sw.grid(row=row, column=0, rowspan=2, sticky="ns", padx=(0, 6), pady=2)
            ttk.Label(frm, text=f"C{c} {self.ch_names.get(c, '')}".strip()).grid(row=row, column=1, rowspan=2, sticky="w",
                                                                              padx=(0, 10))
            fmt = "{:.0f}" if res >= 1 else "{:.2f}"
            ttk.Label(frm, text="min", style="Muted.TLabel").grid(row=row, column=2, sticky="e")
            f1, _ = _slider(frm, vlo, 0, smax, changed, resolution=res, length=320, fmt=fmt)
            f1.grid(row=row, column=3, sticky="we")
            ttk.Label(frm, text="max", style="Muted.TLabel").grid(row=row + 1, column=2, sticky="e")
            f2, _ = _slider(frm, vhi, 0, smax, changed, resolution=res, length=320, fmt=fmt)
            f2.grid(row=row + 1, column=3, sticky="we")
            # tone curve of this channel (2026-11-27): applied after min / max
            curve0, val0 = norm_tone(self.ch_tone.get(c))
            cv, vv = tk.StringVar(value=curve0), tk.StringVar(value=f"{val0:g}")
            ttk.Label(frm, text="tone", style="Muted.TLabel").grid(row=row + 2, column=2, sticky="e")
            tb = ttk.Frame(frm)
            tb.grid(row=row + 2, column=3, sticky="w", pady=(2, 8))

            def tone_changed(_e=None, c=c, cv=cv, vv=vv, picked=False):
                curve = cv.get()
                if picked:   # a new curve starts at its useful default value (gamma 0.6, asinh 10)
                    vv.set(f"{TONE_DEFAULT[curve]:g}")
                try:
                    val = float(vv.get().replace(",", "."))
                except ValueError:
                    self.status_var.set(f"C{c} tone: '{vv.get()}' is not a number.")
                    return
                spec = norm_tone((curve, val))
                if spec[0] == "linear":
                    self.ch_tone.pop(c, None)
                else:
                    self.ch_tone[c] = spec
                self._sync_gamma_entry()
                redraw()
            cb = ttk.Combobox(tb, textvariable=cv, values=TONE_CURVES, state="readonly", width=7)
            cb.pack(side="left")
            cb.bind("<<ComboboxSelected>>", lambda e, f=tone_changed: f(picked=True))
            ve = ttk.Entry(tb, textvariable=vv, width=5)
            ve.pack(side="left", padx=(4, 0))
            ve.bind("<Return>", tone_changed)
            ve.bind("<FocusOut>", tone_changed)
            row += 3
        ttk.Label(frm, text="tone (after min / max):  gamma < 1 = faint structures brighter (0.4-0.7 typical);  "
                            "asinh 5-50 = bright cells AND faint processes visible (stronger = larger).\n"
                            "Display and exports only; written into the PNG / video / montage notes.",
                  style="Muted.TLabel", justify="left").grid(row=row, column=0, columnspan=4, sticky="w", pady=(0, 6))
        row += 1
        btns = ttk.Frame(frm)
        btns.grid(row=row, column=0, columnspan=4, sticky="e", pady=(6, 0))
        ttk.Button(btns, text="Auto from image (a)", style="Accent.TButton",
                   command=self._auto_contrast).pack(side="left")
        ttk.Button(btns, text="Unlock: per-image %",
                   command=lambda: (self.lock_var.set(False), self._on_lock())).pack(side="left", padx=6)

    # ---- PNG export ----
    def _export_dialog(self) -> str:
        """Ask what to save (one Z plane / MIP of all Z / MIP of a Z range, resolution, scale bar), then write the PNG(s)
        in the background. Uses the checked channels, their colours and the current low/high % contrast."""
        key = self._current_key()
        if key is None or not self.index:
            return "break"
        if self._exporting:
            self.status_var.set("A PNG export is still running (button 'Cancel PNG export' stops it).")
            return "break"
        if self.view_var.get() == "ortho":      # the three ortho panels
            return self._export_ortho()
        if self.view_var.get() == "all":
            messagebox.showinfo("Save PNG", "PNG export saves one image or one stitched tile scan.\n"
                                            "Click a tile to open that image first.")
            return "break"
        times = self._times(key)
        t = times[min(self.t_var.get(), len(times) - 1)]
        cdict = self.index[key][t]
        chans = [c for c in self.channels if self.ch_vars[c].get() and c in cdict]
        if not chans:
            messagebox.showinfo("Save PNG", "Tick at least one channel (present at this T).")
            return "break"
        scan_grid = None
        if self.view_var.get() == "scan" and self.scan_info is not None:
            gk = self.scan_info.field_grid.get(key)
            scan_grid = self.scan_info.grids[gk] if gk is not None else None
        n_z = max(len(cdict[c]) for c in chans)
        zi = min(self.z_var.get(), n_z - 1)
        w, f = key

        # full-resolution size of what will be saved
        if scan_grid is not None:
            xs, ys = [tl.x for tl in scan_grid.tiles], [tl.y for tl in scan_grid.tiles]
            full_w = int((max(xs) - min(xs)) / scan_grid.px_um[0] + scan_grid.tile_px[1])
            full_h = int((max(ys) - min(ys)) / scan_grid.px_um[1] + scan_grid.tile_px[0])
            what = f"Stitched tile scan W{w:04d} A{scan_grid.area} ({len(scan_grid.tiles)} tiles)"
        else:
            zl0 = cdict[chans[0]]
            full_h, full_w = self.cache.get(zl0[min(zi, len(zl0) - 1)][1]).shape[:2]
            what = self._key_text(w, f)
        factors = [1, 2, 4, 8]
        default_factor = next((k for k in factors if max(full_w, full_h) / k <= 16000), 8)

        top = tk.Toplevel(self.root)
        top.title("Save PNG")
        top.configure(bg=T["bg"])
        top.transient(self.root)
        top.resizable(False, False)
        frm = ttk.Frame(top, padding=14)
        frm.pack(fill="both", expand=True)
        ttk.Label(frm, text=f"{what}   T{t:04d}   " + "+".join(f"C{c}" for c in chans)).grid(
            row=0, column=0, columnspan=6, sticky="w")
        ttk.Label(frm, text="checked channels, current colours and contrast (low/high %)",
                  style="Muted.TLabel").grid(row=1, column=0, columnspan=6, sticky="w", pady=(0, 10))

        zmode = tk.StringVar(value="all" if self.mip_var.get() else "plane")
        zplane = tk.IntVar(value=zi + 1)
        z0v, z1v = tk.IntVar(value=1), tk.IntVar(value=n_z)
        ttk.Label(frm, text="Z", style="Muted.TLabel").grid(row=2, column=0, sticky="nw", padx=(0, 10))

        def spin(var, col, row):
            sb = ttk.Spinbox(frm, from_=1, to=n_z, width=5, textvariable=var)
            sb.grid(row=row, column=col, sticky="w", padx=(2, 4))
            return sb
        ttk.Radiobutton(frm, text="Selected plane   Z", value="plane", variable=zmode).grid(row=2, column=1, sticky="w")
        sp = spin(zplane, 2, 2)
        ttk.Label(frm, text=f"of {n_z}", style="Muted.TLabel").grid(row=2, column=3, sticky="w")
        ttk.Radiobutton(frm, text=f"MIP of all Z  ({n_z} planes)", value="all", variable=zmode).grid(
            row=3, column=1, columnspan=4, sticky="w", pady=2)
        ttk.Radiobutton(frm, text="MIP of Z range   from", value="range", variable=zmode).grid(row=4, column=1, sticky="w")
        s0 = spin(z0v, 2, 4)
        ttk.Label(frm, text="to").grid(row=4, column=3, sticky="w")
        s1 = spin(z1v, 4, 4)
        for sb, mode in ((sp, "plane"), (s0, "range"), (s1, "range")):   # editing a number selects its option
            sb.bind("<FocusIn>", lambda e, m=mode: zmode.set(m))
            sb.configure(command=lambda m=mode: zmode.set(m))

        ttk.Label(frm, text="Size", style="Muted.TLabel").grid(row=5, column=0, sticky="w", padx=(0, 10), pady=(12, 0))
        fac_var = tk.StringVar()
        fac_labels = {k: (f"full resolution ({full_w} x {full_h} px)" if k == 1
                          else f"1/{k}  ({full_w // k} x {full_h // k} px)") for k in factors}
        fac_var.set(fac_labels[default_factor])
        ttk.Combobox(frm, textvariable=fac_var, values=[fac_labels[k] for k in factors], state="readonly",
                     width=34).grid(row=5, column=1, columnspan=4, sticky="w", pady=(12, 0))
        mem = fd.system_memory_mb()   # was `from cq1_data import ...` (not in this folder: the dialog failed)
        free_gb = mem[1] / 1024 if mem else None
        ram_lbl = ttk.Label(frm, style="Muted.TLabel")   # next to the size combo
        ram_lbl.grid(row=5, column=5, sticky="w", padx=(10, 0), pady=(12, 0))

        def ram_need(k: int) -> float:
            return export_peak_gb(full_h // k, full_w // k, len(chans))

        def update_ram(*_):
            k = next(k for k, lab in fac_labels.items() if lab == fac_var.get())
            need = ram_need(k)
            txt = f"needs ≈ {need:.1f} GB RAM" + (f"  ({free_gb:.1f} GB free)" if free_gb else "")
            too_much = free_gb is not None and need > 0.7 * free_gb
            ram_lbl.configure(text=txt + ("  ⚠ too much: choose a smaller size" if too_much else ""),
                              foreground="#ff9d57" if too_much else T["muted"])
        # default: the largest size that is <= 16000 px AND fits comfortably in the free RAM
        default_factor = next((k for k in factors if max(full_w, full_h) / k <= 16000
                               and (free_gb is None or ram_need(k) <= 0.5 * free_gb)), 8)
        fac_var.set(fac_labels[default_factor])
        fac_var.trace_add("write", update_ram)
        update_ram()
        bar_var = tk.BooleanVar(value=bool(self.scale_var.get() and self.voxel))
        sep_var = tk.BooleanVar(value=self.view_var.get() == "channels")
        label_var = tk.BooleanVar(value=False)   # bar only by default; its length goes into the file name
        cb = ttk.Checkbutton(frm, text="burn in scale bar", variable=bar_var)
        cb.grid(row=6, column=1, columnspan=2, sticky="w", pady=(8, 0))
        cbl = ttk.Checkbutton(frm, text="with µm text", variable=label_var)
        cbl.grid(row=6, column=3, columnspan=2, sticky="w", pady=(8, 0))
        if not self.voxel:
            cb.state(["disabled"])
            cbl.state(["disabled"])
            bar_var.set(False)
        ttk.Checkbutton(frm, text="also save each channel as its own grey image", variable=sep_var).grid(
            row=7, column=1, columnspan=4, sticky="w")
        fmt_var = tk.StringVar(value=getattr(self, "_export_fmt", "png"))
        ttk.Label(frm, text="Format", style="Muted.TLabel").grid(row=8, column=0, sticky="w", padx=(0, 10), pady=(8, 0))
        ffr = ttk.Frame(frm)
        ffr.grid(row=8, column=1, columnspan=5, sticky="w", pady=(8, 0))
        ttk.Radiobutton(ffr, text="PNG", value="png", variable=fmt_var).pack(side="left")
        ttk.Radiobutton(ffr, text="TIFF (Fiji reads the µm pixel size)", value="tif",
                        variable=fmt_var).pack(side="left", padx=(12, 0))

        def do_save():
            try:
                mode = zmode.get()
                if mode == "plane":
                    zsel = ("plane", max(1, min(n_z, int(zplane.get()))) - 1)
                    ztxt = f"Z{zsel[1] + 1:02d}"
                elif mode == "range":
                    a, b = int(z0v.get()), int(z1v.get())
                    if not (1 <= a <= b <= n_z):
                        messagebox.showerror("Save PNG", f"Z range must satisfy 1 <= from <= to <= {n_z}.", parent=top)
                        return
                    zsel = ("range", a - 1, b - 1) if (a, b) != (1, n_z) else ("all",)
                    ztxt = f"MIP_Z{a:02d}-{b:02d}" if zsel[0] == "range" else "MIP"
                else:
                    zsel, ztxt = ("all",), "MIP"
            except (tk.TclError, ValueError):
                messagebox.showerror("Save PNG", "Z values must be whole numbers.", parent=top)
                return
            factor = next(k for k, lab in fac_labels.items() if lab == fac_var.get())
            if free_gb is not None and ram_need(factor) > 0.7 * free_gb:
                if not messagebox.askyesno(
                        "Save PNG", f"This export needs about {ram_need(factor):.1f} GB of RAM, but only "
                                    f"{free_gb:.1f} GB are free. It may fail or make the computer swap.\n\n"
                                    f"Save anyway? (No = pick a smaller size)", parent=top):
                    return
            base = (f"W{w:04d}_A{scan_grid.area}_scan" if scan_grid is not None
                    else re.sub(r"\s+", "_", self._key_text(w, f)))
            name = f"{base}_T{t:04d}_{ztxt}_" + "+".join(f"C{c}" for c in chans) + ("" if factor == 1 else f"_bin{factor}")
            bar_um = _nice_bar_um(full_w // factor, self.voxel[2] * factor) if (bar_var.get() and self.voxel) else None
            if bar_um:
                name += f"_bar{bar_um:g}um"
            ext = "." + fmt_var.get()
            self._export_fmt = fmt_var.get()   # remembered for the next export in this session
            types = [("PNG", "*.png"), ("TIFF (ImageJ / Fiji)", "*.tif")]
            out = filedialog.asksaveasfilename(parent=top, defaultextension=ext, initialfile=name + ext,
                                               initialdir=self._export_dir,
                                               filetypes=types if ext == ".png" else types[::-1])
            if not out:
                return
            self._export_dir = os.path.dirname(out)
            opts = dict(key=key, t=t, chans=chans, scan_grid=scan_grid, zsel=zsel, factor=factor,
                        bar=bar_var.get(), bar_label=label_var.get(), separate=sep_var.get(), colors={c: self.ch_colors[c] for c in chans},
                        plow=self.plow_var.get(), phigh=self.phigh_var.get(), out=out, ranges=self._ranges(),
                        tones=self._tones(), bfs=set(self._bf),
                        smooth=self._smoothing(),
                        desc=f"{self._loaded_path} | {what} T{t} {ztxt} "
                             + "+".join(f"C{c}" for c in chans) + " | " + self._contrast_text(chans)
                             + (f" | {smooth_text(self._smoothing(), chans)}, display only"
                                if smooth_text(self._smoothing(), chans) else "")
                             + f" | binning {factor}")
            top.destroy()
            self.status_var.set(f"Saving PNG {os.path.basename(out)} ... (reading planes)")
            self._export_cancel.clear()
            self._exporting = True
            self.export_btn.configure(text="Cancel PNG export", command=self._cancel_export)
            threading.Thread(target=self._export_work, kwargs=opts, daemon=True).start()

        btns = ttk.Frame(frm)
        btns.grid(row=8, column=0, columnspan=6, sticky="e", pady=(14, 0))
        ttk.Button(btns, text="Cancel", command=top.destroy).pack(side="right")
        ttk.Button(btns, text="Save...", style="Accent.TButton", command=do_save).pack(side="right", padx=(0, 6))
        top.bind("<Escape>", lambda e: top.destroy())
        top.bind("<Return>", lambda e: do_save())
        _dark_title_bar(top)
        try:   # modal; grab needs the window mapped first
            top.wait_visibility()
            top.grab_set()
        except tk.TclError:
            pass
        return "break"

    def _cancel_export(self) -> None:
        self._export_cancel.set()
        self.status_var.set("Cancelling the PNG export ... (stops after the planes being read)")

    def _export_plane(self, key, t: int, c: int, zsel: tuple, notes: Optional[set] = None) -> Optional[np.ndarray]:
        """Full-resolution plane of one channel for the export: a Z plane, the MIP of all Z (CQ1 Projection plane when
        available) or the MIP of a Z range. A channel whose own stack is shorter (camera dropout) is NOT clamped:
        past its end it gives None (= blank, as in the display), a range is cut to its planes; `notes` collects why."""
        zl = self.index.get(key, {}).get(t, {}).get(c)
        if not zl:
            return None
        last = len(zl) - 1
        if zsel[0] == "plane":
            if zsel[1] > last:
                if notes is not None:
                    notes.add(f"C{c} blank (only {len(zl)} z)")
                return None
            return self.cache.get(zl[zsel[1]][1])
        if zsel[0] == "all" or (zsel[1] == 0 and zsel[2] >= last):
            return self._mip_plane(key, t, c, zl)
        if zsel[1] > last:
            if notes is not None:
                notes.add(f"C{c} blank (only {len(zl)} z)")
            return None
        if zsel[2] > last and notes is not None:
            notes.add(f"C{c} MIP over Z{zsel[1] + 1}-{len(zl)} only (stack ends)")
        return self.cache.get_mip([p for _z, p in zl[zsel[1]:min(zsel[2], last) + 1]])

    def _export_work(self, key, t, chans, scan_grid, zsel, factor, bar, separate, colors, plow, phigh, out, desc,
                     bar_label=False, ranges=None, tones=None, bfs=None, smooth=None):
        ranges = ranges or {}
        tones = tones or {}   # tone curve per channel; already in `desc` (via _contrast_text)
        notes: set = set()   # short channels (camera dropout): blank / cut range -> status line + PNG Description
        cancel = self._export_cancel

        def check():
            if cancel.is_set():
                raise _ExportCancelled()

        try:
            def shrink(a):
                if factor <= 1:
                    return a
                return tile_scan.downsample(a, factor) if tile_scan else a[::factor, ::factor]

            mosaics: Dict[int, np.ndarray] = {}
            if scan_grid is None:
                for c in chans:
                    check()
                    p = self._export_plane(key, t, c, zsel, notes)
                    if p is not None:
                        mosaics[c] = shrink(smooth_plane(p, (smooth or {}).get(c)))
            else:
                # the same stitching as the screen (tile_scan.stitch_v3: measured joins, earliest tile on top,
                # 'even tiles' as on screen), at the export resolution; full planes are views of the members in RAM
                well = key[0]
                fields = [tl.f for tl in scan_grid.tiles]
                full: Dict[int, Dict[int, np.ndarray]] = {}
                for i, c in enumerate(chans):
                    check()
                    self._results.put(("export", f"Saving PNG: reading tiles of C{c} ({i + 1}/{len(chans)}) ... "
                                                 f"(button 'Cancel PNG export' stops it)"))

                    def one(f_):
                        check()
                        return smooth_plane(self._export_plane((well, f_), t, c, zsel, notes), (smooth or {}).get(c))
                    with ThreadPoolExecutor(max_workers=IO_THREADS) as ex:
                        res = ex.map(one, fields)
                        tl_c = {f_: p for f_, p in zip(fields, res) if p is not None}
                    if tl_c:
                        full[c] = tl_c
                check()
                if full:
                    self._results.put(("export", "Saving PNG: measuring tile overlaps, stitching ..."))
                    even_x = getattr(self, "_even_last", False)
                    geo_x = None
                    # placement from the raw MIP, as on screen (one position per tile for all planes; never smoothed tiles)
                    if zsel[0] != "all" or any(c in full for c in (smooth or {})):
                        mip_full = {c: {f_: self._mip_plane((well, f_), t, c, self.index[(well, f_)][t][c])
                                        for f_ in full[c]} for c in full}
                        geo_x = tile_scan.plan_v3(scan_grid, mip_full, max(1, factor))
                    mosaics, _geo, st_note = tile_scan.stitch_v3(scan_grid, full, max(1, factor), even=even_x,
                                                                 geo=geo_x)
                    desc += " | stitching: " + st_note
                del full
            if not mosaics:
                raise ValueError("no plane of the checked channels at this T"
                                 + (f" ({'; '.join(sorted(notes))})" if notes else ""))
            check()
            self._results.put(("export", "Saving PNG: composing ..."))
            ref = next(iter(mosaics.values()))
            for c in chans:   # a channel past its stack end stays in the merge as a blank plane (same as the screen)
                if c not in mosaics and c in self.index.get(key, {}).get(t, {}):
                    mosaics[c] = np.zeros(ref.shape, np.float32)
            if notes:
                desc += " | " + "; ".join(sorted(notes))
            use = [c for c in chans if c in mosaics]
            um = self.voxel[2] * factor if self.voxel else None
            clean_s = self._clean_now   # the 'clean' switch as on screen (display only; written into the file note)
            if clean_s is not None:
                mosaics = clean_planes(mosaics, um, clean_s)
                desc += " | " + clean_legend(clean_s, bool(um), any(tones.get(c) for c in use))
            rgb = composite([mosaics[c] for c in use], [colors[c] for c in use], plow, phigh, as_uint8=True,
                            ranges=[ranges.get(c) for c in use], tones=[tones.get(c) for c in use],
                            underlay=[c in (bfs or ()) for c in use])
            if bfs and any(c in bfs for c in use) and any(c not in bfs for c in use):
                desc += f" | brightfield {'+'.join(f'C{c}' for c in use if c in bfs)} as dim grey underlay ({BF_UNDERLAY:g} of its range)"
            bar_txt = ""
            if bar and um:
                bar_um = _nice_bar_um(rgb.shape[1], um)
                bar_txt = f"scale bar {bar_um:g} um"
                desc += f" | {bar_txt}"
                rgb = burn_scale_bar(rgb, um, bar_label)
                # the dialog guessed the bar length for the file name from the expected size: keep the name true
                out = os.path.join(os.path.dirname(out), re.sub(r"_bar[\d.]+um", f"_bar{bar_um:g}um",
                                                                os.path.basename(out)))
            save_image(out, rgb, um, desc)
            written = [out]
            if separate:
                stem, ext = os.path.splitext(out)
                for c in use:
                    g = composite([mosaics[c]], ["#FFFFFF"], plow, phigh, as_uint8=True,
                                  ranges=[ranges.get(c)], tones=[tones.get(c)])[..., 0].copy()
                    if bar and um:
                        g = burn_scale_bar(g, um, bar_label)
                    p = f"{stem}_C{c}{ext or '.png'}"
                    save_image(p, g, um, desc + f" | channel C{c} grey")
                    written.append(p)
            h, w_ = rgb.shape[:2]
            extra = f" + {len(written) - 1} grey channel image(s)" if len(written) > 1 else ""
            kind = "TIFF (Fiji-calibrated)" if out.lower().endswith((".tif", ".tiff")) else "PNG"
            self._results.put(("export", f"Saved {w_} x {h} px {kind}: {out}{extra}"
                                         + (f"   ({um:.4g} µm/px)" if um else "")
                                         + (f"   {bar_txt.replace('um', 'µm')}" if bar_txt else "")
                                         + (f"   |   ⚠ {'; '.join(sorted(notes))}" if notes else "")))
        except _ExportCancelled:
            self._results.put(("export", "PNG export cancelled (nothing written)."))
        except MemoryError:
            self._results.put(("error", "PNG export failed: out of memory. Choose a smaller size (1/2, 1/4) "
                                        "or fewer channels."))
        except Exception as e:
            self._results.put(("error", f"PNG export failed: {e}"))
        finally:
            self._results.put(("export_done",))

    # ---- time-course video ----
    def _view_region(self):
        """(y0, y1, x0, x1) in full-resolution px of the zoomed single image on screen, or None (not zoomed / not the
        single view). Display pixel i covers full-resolution pixels [i * step, (i + 1) * step)."""
        if self._crop_geom is None or not self._is_zoomed():
            return None
        full_h, full_w, step = self._crop_geom
        xa, xb = self.ax.get_xlim()
        yb, ya = self.ax.get_ylim()
        x0, x1 = max(0, int((xa + 0.5) * step)), min(full_w, int(np.ceil((xb + 0.5) * step)))
        y0, y1 = max(0, int((ya + 0.5) * step)), min(full_h, int(np.ceil((yb + 0.5) * step)))
        return (y0, y1, x0, x1) if (x1 - x0 >= 8 and y1 - y0 >= 8) else None

    def _video_frames(self, key, times, chans, zsel):
        """What to read for every frame, fixed when the export starts (browsing meanwhile changes nothing):
        [(T, {channel: ("plane", ref) | ("mip", [refs]) | None})] and notes about channels that are blank somewhere."""
        frames, notes = [], set()
        for t in times:
            spec = {}
            for c in chans:
                zl = self.index[key].get(t, {}).get(c)
                spec[c] = None
                if not zl:
                    notes.add(f"C{c} missing at some time points (blank)")
                elif zsel[0] == "plane":
                    if zsel[1] < len(zl):
                        spec[c] = ("plane", zl[zsel[1]][1])
                    else:
                        notes.add(f"C{c} blank where it has fewer than {zsel[1] + 1} z")
                elif zsel[0] == "all" or (zsel[1] == 0 and zsel[2] >= len(zl) - 1):
                    pe = self._proj_entry(key, t, c)
                    spec[c] = ("plane", pe) if pe else ("mip", [r for _z, r in zl])
                else:
                    part = zl[zsel[1]:zsel[2] + 1]
                    if part:
                        spec[c] = ("mip", [r for _z, r in part])
                    else:
                        notes.add(f"C{c} blank where its stack ends before the Z range")
            frames.append((t, spec))
        return frames, notes

    def _video_dialog(self) -> str:
        """Ask for time points, Z, area (zoom), size, speed, time stamp, scale bar and format, then write the video."""
        key = self._current_key()
        if key is None or not self.index:
            return "break"
        if self._exporting:
            self.status_var.set("An export is still running (its Cancel button stops it).")
            return "break"
        times = self._times(key)
        if len(times) < 2:
            messagebox.showinfo("Save video", "This image has only one time point.")
            return "break"
        if self.view_var.get() not in ("single", "channels"):
            messagebox.showinfo("Save video", "Videos are made of one image over time: switch to the single image "
                                              "view (stitched tile scans and the all-images sheet are not supported).")
            return "break"
        cdict = self.index[key][times[min(self.t_var.get(), len(times) - 1)]]
        chans = [c for c in self.channels if self.ch_vars[c].get() and c in cdict]
        if not chans:
            messagebox.showinfo("Save video", "Tick at least one channel.")
            return "break"
        n_z = max(len(cdict[c]) for c in chans)
        zi = min(self.z_var.get(), n_z - 1)
        ref = cdict[chans[0]][min(zi, len(cdict[chans[0]]) - 1)][1]
        full_h, full_w = self.cache.get(ref).shape[:2]
        region = self._view_region()
        um = self.voxel[2] if self.voxel else None
        w_, f_ = key

        top = tk.Toplevel(self.root)
        top.title("Save video")
        top.configure(bg=T["bg"])
        top.transient(self.root)
        top.resizable(False, False)
        frm = ttk.Frame(top, padding=14)
        frm.pack(fill="both", expand=True)

        def head(row, text):
            ttk.Label(frm, text=text, style="Muted.TLabel").grid(row=row, column=0, sticky="nw", padx=(0, 12),
                                                                 pady=(6, 0))
            box = ttk.Frame(frm)
            box.grid(row=row, column=1, sticky="w", pady=(6, 0))
            return box

        ttk.Label(frm, text=f"{self._key_text(w_, f_)}   " + "+".join(f"C{c}" for c in chans)
                  + f"   {len(times)} time points").grid(row=0, column=0, columnspan=2, sticky="w")

        b = head(1, "Time points")
        t_from, t_to, t_every = tk.IntVar(value=1), tk.IntVar(value=len(times)), tk.IntVar(value=1)
        for text, var, hi in (("from", t_from, len(times)), ("to", t_to, len(times)), ("every", t_every, len(times))):
            ttk.Label(b, text=text).pack(side="left", padx=(0, 3))
            ttk.Spinbox(b, from_=1, to=hi, width=5, textvariable=var).pack(side="left", padx=(0, 10))

        b = head(2, "Z")
        zmode = tk.StringVar(value="all" if self.mip_var.get() else "plane")
        zplane, z0v, z1v = tk.IntVar(value=zi + 1), tk.IntVar(value=1), tk.IntVar(value=n_z)
        r1, r2, r3 = ttk.Frame(b), ttk.Frame(b), ttk.Frame(b)
        for r in (r1, r2, r3):
            r.pack(anchor="w")
        ttk.Radiobutton(r1, text="Selected plane   Z", value="plane", variable=zmode).pack(side="left")
        ttk.Spinbox(r1, from_=1, to=n_z, width=5, textvariable=zplane,
                    command=lambda: zmode.set("plane")).pack(side="left", padx=4)
        ttk.Label(r1, text=f"of {n_z}", style="Muted.TLabel").pack(side="left")
        ttk.Radiobutton(r2, text=f"MIP of all Z  ({n_z} planes)", value="all", variable=zmode).pack(side="left")
        ttk.Radiobutton(r3, text="MIP of Z range   from", value="range", variable=zmode).pack(side="left")
        for var in (z0v, z1v):
            ttk.Spinbox(r3, from_=1, to=n_z, width=5, textvariable=var,
                        command=lambda: zmode.set("range")).pack(side="left", padx=4)

        b = head(3, "Area")
        area = tk.StringVar(value="zoom" if region else "whole")

        def size_of(which):
            return (region[1] - region[0], region[3] - region[2]) if which == "zoom" and region else (full_h, full_w)

        def area_text(which):
            h, w = size_of(which)
            return f"{w} x {h} px" + (f"  =  {w * um:.0f} x {h * um:.0f} µm" if um else "")
        rz = ttk.Radiobutton(b, value="zoom", variable=area,
                             text="zoomed area on screen:  " + (area_text("zoom") if region else
                                                                "(zoom in with the mouse wheel first)"))
        rz.pack(anchor="w")
        if not region:
            rz.state(["disabled"])
        ttk.Radiobutton(b, value="whole", variable=area, text="whole image:  " + area_text("whole")).pack(anchor="w")

        b = head(4, "Video size")
        factors = [0.25, 0.5, 1, 2, 3, 4, 6, 8, 12]
        size_var = tk.StringVar()
        size_box = ttk.Combobox(b, textvariable=size_var, state="readonly", width=36)
        size_box.pack(anchor="w")
        smooth_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(b, text="smooth enlargement (interpolated; off = sharp original pixels)",
                        variable=smooth_var).pack(anchor="w")
        labels: Dict[str, float] = {}

        def fill_sizes(*_):
            h, w = size_of(area.get())
            labels.clear()
            for k in factors:
                if 64 <= max(h, w) * k <= 8192:
                    labels[f"x{k:g}   ({int(round(w * k))} x {int(round(h * k))} px)"] = k
            # default: the smallest factor that reaches 1080 px without passing 3840 px, else the largest below that
            good = [lab for lab, k in labels.items() if 1080 <= max(h, w) * k <= 3840]
            below = [lab for lab, k in labels.items() if max(h, w) * k <= 3840]
            size_box.configure(values=list(labels))
            size_var.set(good[0] if good else (below[-1] if below else next(iter(labels))))
        area.trace_add("write", fill_sizes)
        fill_sizes()

        b = head(5, "Speed")
        fps = tk.DoubleVar(value=self.fps_var.get())
        ttk.Spinbox(b, from_=0.5, to=60, increment=0.5, width=5, textvariable=fps).pack(side="left")
        ttk.Label(b, text="frames per second").pack(side="left", padx=4)

        b = head(6, "Time stamp")
        stamp = tk.StringVar(value=self.stamp_var.get())
        ttk.Combobox(b, textvariable=stamp, values=STAMP_MODES, state="readonly", width=11).pack(side="left")
        ttk.Label(b, text="top left; elapsed = since this image's first time point",
                  style="Muted.TLabel").pack(side="left", padx=8)

        b = head(7, "Scale bar")
        bar_var = tk.BooleanVar(value=bool(um))
        lab_var = tk.BooleanVar(value=True)
        cb = ttk.Checkbutton(b, text="burn in", variable=bar_var)
        cb.pack(side="left")
        ttk.Label(b, text="length µm").pack(side="left", padx=(10, 3))
        bar_len = tk.StringVar(value="auto")
        blen = ttk.Combobox(b, textvariable=bar_len, width=7,
                            values=["auto"] + [str(v) for v in video_export.NICE_UM if v >= 5])
        blen.pack(side="left")
        cbl = ttk.Checkbutton(b, text="with µm text", variable=lab_var)
        cbl.pack(side="left", padx=(10, 0))
        if not um:
            for wdg in (cb, blen, cbl):
                wdg.state(["disabled"])

        b = head(8, "Contrast")
        locked = [c for c in chans if c in self._ranges()]
        # 2026-11-27 (user: brightness that "dynamically adjusts" in videos): fixed stays the default; 'follow' gives
        # every frame its own low/high % (smoothed over neighbouring frames) and writes each frame's min/max to the .txt
        cmode = tk.StringVar(value="fixed")
        ttk.Radiobutton(b, value="fixed", variable=cmode, text=(
            "fixed for the whole video:  "
            + ("locked min/max (" + ", ".join(f"C{c}" for c in locked) + ")" if locked else "")
            + (("; " if locked else "") + "low/high % of its first, middle and last frame"
               if len(locked) < len(chans) else "") + "  (brightness comparable over time)")).pack(anchor="w")
        rf = ttk.Frame(b)
        rf.pack(anchor="w")
        ttk.Radiobutton(rf, value="follow", variable=cmode,
                        text=f"follows each frame: low {self.plow_var.get():g} % / high {self.phigh_var.get():g} %, "
                             "median over ±").pack(side="left")
        k_var = tk.IntVar(value=2)
        ttk.Spinbox(rf, from_=0, to=5, width=3, textvariable=k_var,
                    command=lambda: cmode.set("follow")).pack(side="left")
        ttk.Label(rf, text="frames").pack(side="left", padx=(3, 0))
        ttk.Label(b, text="   follow: bleaching / fading is hidden (each frame's min/max is listed in the .txt); "
                          "lock is not used", style="Muted.TLabel").pack(anchor="w")
        tt = tone_text(self.ch_tone, chans)
        clean_on = self._clean_now is not None
        vclean = tk.BooleanVar(value=clean_on)
        cc = ttk.Checkbutton(b, variable=vclean, text="clean (top-hat haze removal + unsharp; MIP of the in-focus planes, as on screen)"
                             + ("" if clean_on else ": switch 'clean' on in the main window first"))
        cc.pack(anchor="w")
        if not clean_on:
            cc.state(["disabled"])
        ttk.Label(b, text=(f"{tt} (as on screen; Min/Max/γ... changes it)" if tt
                           else "tone: linear (γ in the main window / Min/Max/γ... for gamma or asinh)"),
                  style="Muted.TLabel").pack(anchor="w")

        b = head(9, "Format")
        ffmpeg = video_export.find_ffmpeg()
        fmt = tk.StringVar(value="mp4" if ffmpeg else "tif")
        r_mp4 = ttk.Radiobutton(b, value="mp4", variable=fmt,
                                text="MP4 (H.264, high quality; plays in PowerPoint)" if ffmpeg else
                                     "MP4: no ffmpeg with H.264 found on this computer")
        r_mp4.pack(anchor="w")
        if not ffmpeg:
            r_mp4.state(["disabled"])
        ttk.Radiobutton(b, value="tif", variable=fmt,
                        text="TIFF time series (lossless; Fiji reads µm and frame interval)").pack(anchor="w")

        def do_save():
            try:
                a, z_, every = int(t_from.get()), int(t_to.get()), int(t_every.get())
                if not (1 <= a <= z_ <= len(times) and every >= 1):
                    raise ValueError(f"Time points must satisfy 1 <= from <= to <= {len(times)} and every >= 1.")
                use_t = times[a - 1:z_:every]
                mode = zmode.get()
                if mode == "plane":
                    zsel = ("plane", max(1, min(n_z, int(zplane.get()))) - 1)
                    ztxt = f"Z{zsel[1] + 1:02d}"
                elif mode == "range":
                    za, zb = int(z0v.get()), int(z1v.get())
                    if not (1 <= za <= zb <= n_z):
                        raise ValueError(f"Z range must satisfy 1 <= from <= to <= {n_z}.")
                    zsel = ("range", za - 1, zb - 1) if (za, zb) != (1, n_z) else ("all",)
                    ztxt = f"MIP_Z{za:02d}-{zb:02d}" if zsel[0] == "range" else "MIP"
                else:
                    zsel, ztxt = ("all",), "MIP"
                rate = float(fps.get())
                if not 0.1 <= rate <= 120:
                    raise ValueError("Frames per second must be between 0.1 and 120.")
                k_follow = int(k_var.get())
                if not 0 <= k_follow <= 5:
                    raise ValueError("Contrast 'follows each frame': the median window must be ±0 to ±5 frames.")
                factor = labels[size_var.get()]
                crop = region if area.get() == "zoom" and region else None
                h, w = size_of(area.get())
                bar_um = None
                if bar_var.get() and um:
                    bar_um = (video_export.nice_bar_um(w * um) if bar_len.get().strip() == "auto"
                              else float(bar_len.get()))
                    if not 0 < bar_um <= 0.9 * w * um:
                        raise ValueError(f"The scale bar must be shorter than the area ({w * um:.0f} µm wide).")
            except (tk.TclError, ValueError, KeyError) as e:
                messagebox.showerror("Save video", str(e) or "Please check the numbers.", parent=top)
                return
            kind = fmt.get()
            if kind == "mp4" and max(h, w) * factor > 4096 and not messagebox.askyesno(
                    "Save video", "Videos wider or taller than 4096 px often do not play (PowerPoint, many players).\n"
                                  "Save at this size anyway?", parent=top):
                return
            focus_note = None
            cs_now = self._clean_now
            if vclean.get() and cs_now is not None and cs_now.focus_planes > 0 and zsel == ("all",):
                # 'clean' MIP video = the in-focus planes, like the screen; ONE window for all frames (from the T on screen) so the
                # video does not flicker when the window would move between time points (cq1map session request, user 2026-11-27)
                t_now = times[min(self.t_var.get(), len(times) - 1)]
                self.status_var.set("Video: finding the in-focus planes of the time point on screen ...")
                self.root.update_idletasks()
                got = self._focus_planes(key, t_now, chans, self.index[key][t_now], cs_now.focus_planes)
                if got is not None:
                    za, zb, nzz = got[1]
                    zsel = ("range", za - 1, zb - 1)
                    ztxt = f"MIP_infocus_Z{za:02d}-{zb:02d}"
                    focus_note = (f"clean MIP: in-focus Z {za}-{zb} of {nzz} (fixed for all frames, chosen at T{t_now:04d}, "
                                  f"the time point on screen)")
            base = re.sub(r"\s+", "_", self._key_text(w_, f_))
            name = (f"{base}_T{use_t[0]:04d}-{use_t[-1]:04d}_{ztxt}_" + "+".join(f"C{c}" for c in chans)
                    + ("_zoom" if crop else "") + (f"_bar{bar_um:g}um" if bar_um and not lab_var.get() else "")
                    + (f"_follow{k_follow}" if cmode.get() == "follow" else "")
                    + ("_tone" if self._tones() else "") + ("_clean" if vclean.get() else ""))
            ext = "." + kind
            types = [("MP4 video", "*.mp4")] if kind == "mp4" else [("TIFF time series (Fiji)", "*.tif")]
            out = filedialog.asksaveasfilename(parent=top, defaultextension=ext, initialfile=name + ext,
                                               initialdir=self._export_dir, filetypes=types)
            if not out:
                return
            self._export_dir = os.path.dirname(out)
            frames, notes = self._video_frames(key, use_t, chans, zsel)
            if focus_note:
                notes.add(focus_note)
            if focus_note:
                notes.add(focus_note)
            job = dict(out=out, kind=kind, key=key, index=self.index, path=self._loaded_path, frames=frames,
                       notes=notes, chans=chans, colors={c: self.ch_colors[c] for c in chans},
                       ranges=self._ranges(), plow=self.plow_var.get(), phigh=self.phigh_var.get(), crop=crop,
                       factor=factor, smooth=smooth_var.get(), fps=rate, stamp=stamp.get(), um=um, bar_um=bar_um,
                       bar_label=lab_var.get(), ztxt=ztxt, what=self._key_text(w_, f_),
                       follow=cmode.get() == "follow", k=k_follow, tones=self._tones(), bfs=set(self._bf),
                       clean=self._clean_now if vclean.get() else None, ch_smooth=self._smoothing())
            top.destroy()
            self.status_var.set(f"Saving video {os.path.basename(out)} ...")
            self._export_cancel.clear()
            self._exporting = True
            self.video_btn.configure(text="Cancel video export", command=self._cancel_export)
            threading.Thread(target=self._video_work, args=(job,), daemon=True).start()

        btns = ttk.Frame(frm)
        btns.grid(row=10, column=0, columnspan=2, sticky="e", pady=(14, 0))
        ttk.Button(btns, text="Cancel", command=top.destroy).pack(side="right")
        ttk.Button(btns, text="Save...", style="Accent.TButton", command=do_save).pack(side="right", padx=(0, 6))
        top.bind("<Escape>", lambda e: top.destroy())
        _dark_title_bar(top)
        self._video_save = do_save    # for the smoke test
        self._video_vars = dict(top=top, t_from=t_from, t_to=t_to, zmode=zmode, area=area, size=size_var,
                                sizes=labels, fps=fps, stamp=stamp, bar=bar_var, bar_len=bar_len, fmt=fmt,
                                cmode=cmode, k=k_var, clean=vclean)
        try:
            top.wait_visibility()
            top.grab_set()
        except tk.TclError:
            pass
        return "break"

    def _video_work(self, job: dict) -> None:
        """Worker thread: read the frames (a few ahead), compose them with ONE contrast per channel, write them."""
        cancel, out = self._export_cancel, job["out"]
        chans, frames, crop = job["chans"], job["frames"], job["crop"]
        say = lambda text: self._results.put(("export", text))  # noqa: E731

        def check():
            if cancel.is_set():
                raise _ExportCancelled()

        follow, k_win = job.get("follow", False), int(job.get("k", 0))
        tones, clean_s = job.get("tones") or {}, job.get("clean")
        vbf = set(job.get("bfs") or ())   # brightfield channels: dim underlay in the merge

        def read(spec):
            planes = {}
            for c, s in spec.items():
                check()
                if s is None:
                    continue
                p = self.cache.get(s[1]) if s[0] == "plane" else self.cache.get_mip(s[1])
                p = smooth_plane(p, (job.get("ch_smooth") or {}).get(c))   # before cropping: same values as the screen
                planes[c] = p[crop[0]:crop[1], crop[2]:crop[3]] if crop else p
            if clean_s is not None:   # 'clean' on the video's own pixels (full resolution, before resizing)
                planes = clean_planes(planes, job["um"], clean_s)
            return planes

        def own_range(planes):   # 'follow': this frame's low/high % per channel (same subsample as composite)
            out = {}
            for c, p in planes.items():
                lo, hi = np.percentile(p[::4, ::4], [job["plow"], job["phigh"]])
                out[c] = (float(lo), float(max(hi, lo + 1)))
            return out

        used = []   # per written frame: {channel: (min, max)} -> the .txt
        job["frame_ranges"] = used
        writer = None
        try:
            stamps = None
            if job["stamp"] != "off":
                say("Saving video: reading the time points ...")
                stamps = time_points(job["path"], job["index"], job["key"])
                if stamps[0] is None:
                    job["notes"].add(f"no time stamp: {stamps[2]}")
            say("Saving video: setting the contrast from the first, middle and last frame ...")
            n = len(frames)
            samples = [read(frames[i][1]) for i in sorted({0, n // 2, n - 1})]
            check()
            shape = next((p.shape for s in samples for p in s.values()), None)
            if shape is None:
                raise ValueError("no image data in the first, middle and last frame")
            ranges = {}
            for c in chans:
                if c in job["ranges"] and not follow:
                    ranges[c] = job["ranges"][c]
                    continue
                data = [s[c][::4, ::4].ravel() for s in samples if c in s]
                lo, hi = np.percentile(np.concatenate(data), [job["plow"], job["phigh"]]) if data else (0, 1)
                ranges[c] = (float(lo), float(max(hi, lo + 1)))   # 'follow': only for channels missing everywhere near
            del samples

            def finish(t, planes, rng):
                stack = [planes[c] if c in planes else np.zeros(shape, np.float32) for c in chans]
                rgb = composite(stack, [job["colors"][c] for c in chans], job["plow"], job["phigh"], as_uint8=True,
                                ranges=[rng[c] for c in chans], tones=[tones.get(c) for c in chans],
                                underlay=[c in vbf for c in chans])
                text = self._stamp_text(stamps, t, job["stamp"]) if stamps else ""
                return video_export.prepare_frame(rgb, job["factor"], job["smooth"], job["um"], text, job["bar_um"],
                                                  job["bar_label"])

            size = video_export.prepare_frame(np.zeros(shape + (3,), np.uint8), job["factor"], job["smooth"],
                                              job["um"], "", None).shape[:2]
            started = time.time()

            def smoothed(i, own):
                """'follow': per channel the median of the frames' own min and max over frames i-k .. i+k."""
                out = {}
                for c in chans:
                    win = [own[j][c] for j in range(max(0, i - k_win), min(n, i + k_win + 1)) if c in own.get(j, {})]
                    if not win:
                        out[c] = ranges[c]
                        continue
                    lo = float(np.median([r[0] for r in win]))
                    out[c] = (lo, float(max(np.median([r[1] for r in win]), lo + 1)))
                return out

            def stream():
                # frames are read up to 6 ahead (and in 'follow' up to k ahead, to know the window's later frames)
                with ThreadPoolExecutor(max_workers=4) as ex:
                    futs, done, own = {}, {}, {}
                    nxt = 0
                    try:
                        for i in range(n):
                            need = min(n - 1, i + (k_win if follow else 0))
                            while nxt < n and nxt <= max(need, i + 5):
                                futs[nxt] = ex.submit(read, frames[nxt][1])
                                nxt += 1
                            for j in range(i, need + 1):
                                if j not in done:
                                    done[j] = futs.pop(j).result()
                                    check()
                                    if follow:
                                        own[j] = own_range(done[j])
                            planes = done.pop(i)
                            rng = smoothed(i, own) if follow else ranges
                            own.pop(i - k_win - 1, None)
                            used.append(dict(rng))
                            yield finish(frames[i][0], planes, rng)
                            left = (time.time() - started) / (i + 1) * (n - i - 1)
                            say(f"Saving video: frame {i + 1}/{n} (about {left:.0f} s left; 'Cancel video export' "
                                f"stops it)")
                    finally:
                        for fut in futs.values():
                            fut.cancel()

            step_s = None
            if stamps and stamps[0] and n > 1:
                have = [stamps[0][t] for t, _s in frames if t in stamps[0]]   # a T can lack a time
                step_s = float(np.median(np.diff(have))) if len(have) > 1 else None
            area = (f"x {crop[2]}-{crop[3]}, y {crop[0]}-{crop[1]} px (zoomed area)" if crop else "whole image")
            out_um = job["um"] / job["factor"] if job["um"] else None
            if follow:
                ctxt = (f" | contrast FOLLOWS each frame: low {job['plow']:g} % / high {job['phigh']:g} % per frame, median "
                        f"over ±{k_win} frames (brightness NOT comparable between frames; min/max per frame in the table)")
            else:
                ctxt = " | contrast fixed " + ", ".join(f"C{c} {ranges[c][0]:.0f}-{ranges[c][1]:.0f}" for c in chans)
            tt = tone_text(tones, chans)
            ctxt += (f" | {tt} (non-linear, applied after min/max)" if tt else "")
            if smooth_text(job.get("ch_smooth"), chans):
                ctxt += f" | {smooth_text(job.get('ch_smooth'), chans)}, display only"
            if clean_s is not None:
                ctxt += " | " + clean_legend(clean_s, bool(job["um"]), bool(tt))
            if any(c in vbf for c in chans) and any(c not in vbf for c in chans):
                ctxt += (f" | brightfield {'+'.join(f'C{c}' for c in chans if c in vbf)} as dim grey underlay "
                         f"({BF_UNDERLAY:g} of its range)")
            note = (f"{job['path']} | {job['what']} | {job['ztxt']} | " + "+".join(f"C{c}" for c in chans)
                    + ctxt + f" | {area} | x{job['factor']:g} {'smooth' if job['smooth'] else 'sharp'}")
            if job["kind"] == "mp4":
                writer = video_export.Mp4Writer(out, size[1], size[0], job["fps"], note)
                for frame in stream():
                    writer.write(frame)
                check()
                say("Saving video: finishing the MP4 ...")
                writer.close()
                writer = None
            else:
                video_export.write_tiff_series(out, stream(), n, size, out_um, step_s, job["fps"], note)
            self._write_video_notes(out, job, note, stamps, size, out_um)
            extra = f"   |   ⚠ {'; '.join(sorted(job['notes']))}" if job["notes"] else ""
            say(f"Saved video: {out}  ({n} frames, {size[1]} x {size[0]} px, {job['fps']:g} fps"
                + (f", scale bar {job['bar_um']:g} µm" if job["bar_um"] else "") + f")  + .txt with the details{extra}")
        except _ExportCancelled:
            say("Video export cancelled (nothing written).")
        except MemoryError:
            self._results.put(("error", "Video export failed: out of memory. Choose a smaller size or area."))
        except Exception as e:
            self._results.put(("error", f"Video export failed: {e}"))
        finally:
            if writer is not None:
                writer.abort()
            self._results.put(("export_done",))

    def _write_video_notes(self, out: str, job: dict, note: str, stamps, size, out_um) -> None:
        """`<video>.txt` beside the video: source, settings and every frame's time and first source file per channel."""
        lines = [f"video: {out}", f"source folder: {job['path']}", note,
                 f"size {size[1]} x {size[0]} px, {job['fps']:g} frames/s"
                 + (f", {out_um:.5g} µm/px (source {job['um']:.5g})" if out_um else ""),
                 f"scale bar: {job['bar_um']:g} µm" if job["bar_um"] else "scale bar: none",
                 f"time stamp: {job['stamp']}" + (f" (source: {stamps[2]})" if stamps else "")]
        lines += [f"note: {x}" for x in sorted(job["notes"])]
        rngs = job.get("frame_ranges") or []
        lines += ["", "frame\tT\telapsed_s\tacquired\tstamp\t"
                  + "\t".join(f"file_C{c}" for c in job["chans"])
                  + "".join(f"\tmin_C{c}\tmax_C{c}" for c in job["chans"])]
        for i, (t, spec) in enumerate(job["frames"], start=1):
            el = stamps[0].get(t, "") if stamps and stamps[0] else ""          # .get (a T can lack a time)
            clock = stamps[1][t].isoformat(sep=" ") if stamps and stamps[1] and t in stamps[1] else ""
            text = self._stamp_text(stamps, t, job["stamp"]) if stamps else ""
            files = []
            for c in job["chans"]:
                s = spec.get(c)
                ref = None if s is None else (s[1] if s[0] == "plane" else s[1][0])
                files.append("" if ref is None else ref if isinstance(ref, str) else f"{ref[0]} [page {ref[1]}]")
            r = rngs[i - 1] if i - 1 < len(rngs) else {}
            mm = [f"{r[c][j]:.6g}" if c in r else "" for c in job["chans"] for j in (0, 1)]
            lines.append("\t".join([str(i), str(t), f"{el:g}" if el != "" else "", clock, text] + files + mm))
        with open(os.path.splitext(out)[0] + ".txt", "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")

    def _confirm_marks(self, action: str) -> bool:
        """True if it is fine to drop the current marks (and the ones kept aside from another source of this run):
        none, already saved, saved now, or the user discards them."""
        cur = len(self.marks) if (self.marks and self.marks != self._saved_marks) else 0
        parked = sum(len(p["marks"]) for p in self._parked.values() if not p["saved"])
        if not cur and not parked:
            return True
        ans = messagebox.askyesnocancel(
            "Unsaved marks", f"You have {cur + parked} mark(s) that are not saved"
                             + (f" ({parked} of them from the other source of this run)" if parked else "") + ".\n\n"
                             f"Save them before {action}?\n\n"
                             f"Yes = save to a CSV first   ·   No = discard them   ·   Cancel = go back")
        if ans is None:
            return False
        return self._save_marks() if ans else True

    def _on_close(self) -> None:
        if (self._confirm_marks("closing") and self._confirm_crops("closing")
                and self._confirm_frames("closing")):
            self._export_cancel.set()
            self._walk_stop.set()
            self.root.destroy()

    # ---- montage frames (added 2026-11-27) ----
    # k keeps the view on screen for a montage (again on the same field, T and Z / MIP: removes it). A frame records the
    # zoomed area, the channels, their colours and the min / max each was shown with; "Save montage..." writes the CSV
    # (montage_frames.py). Marks and crop boxes are separate lists and stay as they are.
    def _shown_frame_id(self) -> Optional[tuple]:
        s = self._shown
        return None if s is None else (s["key"][0], s["key"][1], s["t"], s["z"])

    def _frame_of_shown(self) -> dict:
        s = self._shown
        key, chans = s["key"], s["chans"]
        full_h, full_w, _step = self._crop_geom
        region = self._view_region()
        y0, y1, x0, x1 = region if region else (0, full_h, 0, full_w)
        locked = all(s["ranges"].get(c) is not None for c in chans)
        ranges = {}
        for c in chans:                    # the min / max this channel is on screen with (same rule as composite)
            fixed = s["ranges"].get(c)
            lo, hi = fixed if fixed is not None else np.percentile(s["planes"][c][::4, ::4], [s["plow"], s["phigh"]])
            ranges[c] = (float(lo), float(hi))
        files = {c: [r if isinstance(r, str) else (r[0], r[1]) for r in refs] for c, refs in s["files"].items()}
        notes = [f"C{c} blank (only {n} z)" for c, n in sorted(s["short"].items())]
        bf_in = [c for c in s.get("bf", []) if c in chans]
        if bf_in and len(bf_in) < len(chans):   # same rule as composite(underlay=)
            notes.append("brightfield " + "+".join(f"C{c}" for c in bf_in) + f" drawn as dim grey underlay ({BF_UNDERLAY:g} x its range)")
        if s["ranges"] and not locked:
            notes.append("locked min/max only for " + "+".join(f"C{c}" for c in chans if c in s["ranges"]))
        self._frames_picked += 1
        # every time point is its own file in the zip; `sources` holds only the first one (T 1). The montage
        # CSV column "file" names the file of THIS time point (first shown channel that has planes).
        stack = self.sources.get((key[0], key[1]), "")
        first_ref = next((refs[0] for c, refs in files.items() if refs and isinstance(refs[0], str)), None)
        if first_ref:
            try:
                zp, mem, _pg = fd.parse_ref(first_ref)
                stack = f"{zp}::{mem}"
            except ValueError:
                pass
        return dict(dataset=self._loaded_path or self.path_var.get(), well=key[0], field=key[1], t=s["t"], z=s["z"],
                    n_z=s["n_z"], y0=y0, x0=x0, h=y1 - y0, w=x1 - x0, zoomed=bool(region),
                    um=self.voxel[2] if self.voxel else None, channels=list(chans),
                    names=[str(self.ch_names.get(c, "")) for c in chans], colors=list(s["colors"]), locked=locked,
                    ranges=ranges, plow=s["plow"], phigh=s["phigh"], files=files, tones=dict(s.get("tones", {})),
                    smooth=dict(s.get("smooth", {})), stack=stack, note="; ".join(notes), order=self._frames_picked)

    def _toggle_frame(self) -> str:
        if self._shown is None or self._crop_geom is None or self._im is None:
            self.status_var.set("Montage frames are picked on a single image (not in the channels, all-images or "
                                "stitched tile-scan view; Stacks\\ mosaics are single images).")
            return "break"
        if not self._picture_is_asked():
            return "break"
        ident = self._shown_frame_id()
        kept = [f for f in self.frames if montage_frames.identity(f) == ident]
        what = (f"{self._key_text(ident[0], ident[1])} T{ident[2]:04d} "
                f"{'MIP' if ident[3] == 0 else 'Z' + str(ident[3])}")
        if kept:
            self.frames.remove(kept[0])
            msg = f"Removed from the montage: {what} ({len(self.frames)} frame(s) left)."
        else:
            f = self._frame_of_shown()
            self.frames.append(f)
            warn = montage_frames.warnings(self.frames)
            msg = (f"Kept for the montage: {what}, {'zoomed area' if f['zoomed'] else 'whole image'} "
                   f"{f['w']} x {f['h']} px ({len(self.frames)} frame(s))."
                   + (f"   ⚠ {'; '.join(warn)}" if warn else "")
                   + ("   Press a (lock the contrast) before picking." if not f["locked"] else ""))
        self._draw_frames()
        self.canvas.draw_idle()
        self.status_var.set(msg)
        return "break"

    def _undo_frame(self) -> str:
        if self.frames:
            f = max(self.frames, key=lambda x: x["order"])
            self.frames.remove(f)
            self._draw_frames()
            self.canvas.draw_idle()
            self.status_var.set(f"Removed the last montage frame: {self._key_text(f['well'], f['field'])} "
                                f"T{f['t']:04d} ({len(self.frames)} left).")
        return "break"

    def _frame_label_update(self) -> None:
        if not self.frames:
            self.frame_label.configure(text="no montage frames")
            return
        here = sum(1 for f in self.frames if (f["well"], f["field"]) == self._current_key())
        self.frame_label.configure(text=f"{len(self.frames)} frame(s), {here} of this image"
                                        + ("" if self.frames != self._saved_frames else " (saved)"))

    def _draw_frames(self) -> None:
        """Badge "MONTAGE M2 of 5" (top right) on a kept view, and the outline of its area if it is not the whole
        image."""
        for a in self._frame_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._frame_artists = []
        self._frame_label_update()
        ident = self._shown_frame_id()
        if ident is None or self._im is None or self._crop_geom is None:
            return
        order = montage_frames.ordered(self.frames)
        hit = next(((i, f) for i, f in enumerate(order, 1) if montage_frames.identity(f) == ident), None)
        if hit is None:
            return
        i, f = hit
        col = "#7ee787"
        xl, yl = self.ax.get_xlim(), self.ax.get_ylim()   # adding artists must not move the zoom
        full_h, full_w, step = self._crop_geom
        self._frame_artists.append(self.ax.text(
            0.988, 0.985, f"MONTAGE M{i} of {len(order)}", transform=self.ax.transAxes, ha="right", va="top",
            color=col, fontsize=10, bbox=dict(boxstyle="round,pad=0.4", facecolor=T["image_bg"], alpha=0.7,
                                              edgecolor=col, linewidth=1)))
        if (f["w"], f["h"]) != (full_w, full_h):
            from matplotlib.patches import Rectangle
            self._frame_artists.append(self.ax.add_patch(Rectangle(
                (f["x0"] / step - 0.5, f["y0"] / step - 0.5), f["w"] / step, f["h"] / step, fill=False,
                edgecolor=col, linestyle=":", linewidth=1.5)))
        self.ax.set_xlim(xl)
        self.ax.set_ylim(yl)

    def _confirm_frames(self, action: str) -> bool:
        """True if it is fine to drop the montage frames: none, already saved, saved now, or the user discards them."""
        if not self.frames or self.frames == self._saved_frames:
            return True
        ans = messagebox.askyesnocancel(
            "Unsaved montage frames", f"You have {len(self.frames)} montage frame(s) that are not saved.\n\n"
                                      f"Save them before {action}?\n\n"
                                      f"Yes = save to a CSV first   ·   No = discard them   ·   Cancel = go back")
        if ans is None:
            return False
        return self._save_montage() if ans else True

    def _save_montage(self) -> bool:
        """Write the montage CSV (panel order: field, time, Z); True if written."""
        if not self.frames:
            messagebox.showinfo("No montage frames", "Nothing kept yet (press k on the view you want).")
            return False
        warn = montage_frames.warnings(self.frames)
        if warn and not messagebox.askyesno(
                "Montage frames", "These frames are not directly comparable:\n\n- " + "\n- ".join(warn)
                                  + "\n\nSave anyway? (the warning is written into the CSV)"):
            return False
        out = filedialog.asksaveasfilename(
            defaultextension=".csv", initialfile=f"montage_frames_{time.strftime('%Y-%m-%d_%H%M')}.csv",
            initialdir=self._save_dir(), filetypes=[("CSV", "*.csv")])
        if not out:
            return False
        times = {}
        for f in self.frames:
            key = (f["well"], f["field"])
            if key in times:
                continue
            info = self._times_info.get(key)
            if not isinstance(info, tuple):     # not read yet for the on-screen stamp
                self.status_var.set("Saving montage frames: reading the time stamps ...")
                self.root.update_idletasks()
                try:
                    info = time_points(self._loaded_path, self.index, key)
                except Exception as e:
                    info = (None, None, f"times could not be read: {e}")
                self._times_info[key] = info
            times[key] = info
        try:
            n = montage_frames.write_csv(out, self.frames, times)
        except OSError as e:
            messagebox.showerror("Montage frames", f"Could not write\n{out}\n\n{e}")
            return False
        self._saved_frames = [dict(f) for f in self.frames]
        self._frame_label_update()
        self.status_var.set(f"Saved {n} montage frame(s) to {out}")
        messagebox.showinfo("Saved", f"Saved {n} montage frame(s) to\n{out}\n\n"
                                     "Panels M1, M2 ... are in the order field, time, Z.")
        return True

    # ---- crop picker (added 2026-11-08) ----
    # Crop mode (key c): a left click on the single image puts a box of "box px" full-resolution pixels centred on the click
    # (kept inside the plane); a click inside a box removes it. Boxes are for the field and T on screen, take every Z plane,
    # and have a kind: positive (structure inside) or empty (none). They are a list of their own and "Save crops..." writes
    # their own CSV, so the marks (field + T + Z / MIP) and the marks CSV stay exactly as they were.
    def _crop_active(self) -> bool:
        return (bool(self.crop_var.get()) and self.view_var.get() == "single" and not self.overview_var.get()
                and self._crop_geom is not None and self._im is not None)

    def _toggle_crop_mode(self) -> str:
        self.crop_var.set(not self.crop_var.get())
        self._on_crop_mode()
        return "break"

    def _on_crop_mode(self) -> None:
        on = bool(self.crop_var.get())
        if on and self.view_var.get() != "single":
            self._set_view("single")
        self.canvas.get_tk_widget().configure(cursor="crosshair" if on else "")
        self._clear_crop_preview()
        self._draw_crops()
        self.canvas.draw_idle()
        if on:
            self.status_var.set("CROP MODE: click = put a box, click inside a box = remove it, u = undo last, "
                                "c = leave. Boxes belong to the field and T on screen and take all Z planes.")

    def _crop_um_per_px(self) -> Optional[float]:
        """Pixel size (µm) of the image / folder on screen, None = unknown."""
        v = self.voxel
        return float(v[2]) if v and v[2] else None

    def _crop_size(self) -> int:
        """Box side in full-resolution pixels: the µm value / pixel size; the px value where the pixel size is unknown."""
        um = self._crop_um_per_px()
        try:
            if um:
                side = float(self.crop_um.get().strip().replace(",", "."))
                if not side > 0:
                    raise ValueError("box side must be above 0")
                return max(16, int(round(side / um)))
            return max(16, int(self.crop_px.get()))
        except (tk.TclError, ValueError, OverflowError):
            return max(16, int(round(CROP_UM_DEFAULT / um))) if um else 512

    def _crop_size_widgets(self) -> None:
        """The box field in µm when the pixel size is known (with the side in px under it), in px for an image whose pixel
        size is unknown; says when the box is larger than the image."""
        if getattr(self, "crop_px_label", None) is None:
            return
        um = self._crop_um_per_px()
        if um or self._crop_geom is not None:   # nothing on screen and no pixel size yet: leave the field as it is
            mode = "um" if um else "px"
            if mode != self._crop_mode:
                self._crop_mode = mode
                if um:
                    self.crop_spin.configure(textvariable=self.crop_um, from_=5, to=2000, increment=5)
                else:
                    self.crop_spin.configure(textvariable=self.crop_px, from_=64, to=4096, increment=64)
                self.crop_unit.configure(text=mode.replace("um", "µm"))
        text = ""
        if um:
            text = f"= {self._crop_size()} px"
        elif self._crop_geom is not None:
            text = "pixel size unknown"
        if self._crop_geom is not None and self._crop_size() > min(self._crop_geom[:2]):
            text += f"; image is {min(self._crop_geom[:2])} px: whole side"
        self.crop_px_label.configure(text=text)

    def _crop_box(self, xd: float, yd: float) -> Tuple[int, int, int]:
        """(y0, x0, size) in full-resolution pixels of the box centred on display position (xd, yd), kept inside the plane.
        A display pixel i covers the full-resolution pixels [i * step, (i + 1) * step)."""
        h, w, step = self._crop_geom
        size = min(self._crop_size(), h, w)
        x0 = int(round((xd + 0.5) * step - size / 2))
        y0 = int(round((yd + 0.5) * step - size / 2))
        return min(max(y0, 0), h - size), min(max(x0, 0), w - size), size

    def _crops_here(self) -> List[dict]:
        key = self._current_key()
        if key is None or key not in self.index:
            return []
        t = self._times(key)[self.t_var.get()]
        return [c for c in self.crops if (c["well"], c["field"], c["t"]) == (key[0], key[1], t)]

    def _crop_click(self, event) -> None:
        if not self._picture_is_asked():
            return
        h, w, step = self._crop_geom
        px, py = (event.xdata + 0.5) * step, (event.ydata + 0.5) * step     # click in full-resolution pixels
        for c in self._crops_here():
            if c["x0"] <= px < c["x0"] + c["size"] and c["y0"] <= py < c["y0"] + c["size"]:
                self.crops.remove(c)
                self.status_var.set(f"Removed a {c['kind']} box ({len(self.crops)} left).")
                break
        else:
            key = self._current_key()
            t = self._times(key)[self.t_var.get()]
            cdict = self.index[key][t]
            chans = [c for c in self.channels if self.ch_vars[c].get() and c in cdict]
            y0, x0, size = self._crop_box(event.xdata, event.ydata)
            n_z = max((len(cdict[c]) for c in chans), default=1)
            # folder, pixel size, file and names are those of the picture the box was drawn on, not of the moment of saving
            ki_c = fd.key_info(self._loaded_path, (key[0], key[1]))
            mem = ki_c.members.get((t, min(ki_c.channels_at(t) or [0]))) if ki_c else ""
            self.crops.append(dict(well=key[0], field=key[1], t=t, y0=y0, x0=x0, size=size, kind=self.crop_kind.get(),
                                   n_z=n_z, chans="+".join(f"C{c}" for c in chans), ds=self._loaded_path,
                                   um=self._crop_um_per_px(), file=self.sources.get((key[0], key[1]), ""),
                                   image=ki_c.label if ki_c else "", member=mem or ""))
            um = f" = {size * self.voxel[2]:.0f} um" if self.voxel else ""
            if size < self._crop_size():
                um += f"; CUT to the image side, {self._crop_size()} px asked"
            self.status_var.set(f"{self.crop_kind.get()} box {len(self.crops)}: y {y0}:{y0 + size}, x {x0}:{x0 + size} "
                                f"({size} px{um}), all {n_z} Z planes."
                                + ("  WARNING: raw tile, these are coordinates of this tile, not of a stitched stack "
                                   "(open Stacks\\ for those)" if self.mode == "raw" else ""))
        self._clear_crop_preview()
        self._draw_crops()
        self.canvas.draw_idle()

    def _undo_crop(self) -> str:
        if self.crops:
            c = self.crops.pop()
            self.status_var.set(f"Removed the last box ({c['kind']}); {len(self.crops)} left.")
            self._draw_crops()
            self.canvas.draw_idle()
        return "break"

    def _clear_crop_preview(self) -> None:
        if self._crop_prev is not None:
            try:
                self._crop_prev.remove()
            except Exception:
                pass
            self._crop_prev = None

    def _crop_motion(self, e) -> None:
        """Dashed preview box that follows the mouse in crop mode (so the box can be judged against the structure)."""
        if not self._crop_active() or self._pan_moved or e.inaxes is not self.ax or e.xdata is None or e.ydata is None:
            if self._crop_prev is not None:
                self._clear_crop_preview()
                self.canvas.draw_idle()
            return
        now = time.monotonic()
        if now - self._crop_t < 0.03:   # at most ~30 redraws a second
            return
        self._crop_t = now
        from matplotlib.patches import Rectangle
        y0, x0, size = self._crop_box(e.xdata, e.ydata)
        step = self._crop_geom[2]
        xy, wh = (x0 / step - 0.5, y0 / step - 0.5), size / step
        if self._crop_prev is None:
            xl, yl = self.ax.get_xlim(), self.ax.get_ylim()
            self._crop_prev = self.ax.add_patch(Rectangle(xy, wh, wh, fill=False, edgecolor="white", linestyle="--",
                                                          linewidth=1.2))
            self.ax.set_xlim(xl)
            self.ax.set_ylim(yl)
        else:
            self._crop_prev.set_xy(xy)
            self._crop_prev.set_width(wh)
            self._crop_prev.set_height(wh)
        self.canvas.draw_idle()

    def _crop_name(self, c: dict) -> str:
        same = [x for x in self.crops if x["kind"] == c["kind"]]
        return ("P" if c["kind"] == "positive" else "E") + str(next(i for i, x in enumerate(same, 1) if x is c))

    def _crop_label_update(self) -> None:
        n_pos = sum(1 for c in self.crops if c["kind"] == "positive")
        n_emp = len(self.crops) - n_pos
        here = len(self._crops_here()) if self.keys else 0
        self.crop_label.configure(text=(f"{n_pos} positive, {n_emp} empty ({here} on this image)" if self.crops
                                        else "no crops picked"))

    def _draw_crops(self) -> None:
        """Boxes of the field and T on screen, named P1, P2 ... (positive) and E1 ... (empty) in the order they were put."""
        for a in self._crop_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._crop_artists = []
        self._crop_label_update()
        geom = self._crop_geom
        if geom is None or self._im is None or self.view_var.get() != "single" or self.overview_var.get():
            return
        from matplotlib.patches import Rectangle
        step = geom[2]
        xl, yl = self.ax.get_xlim(), self.ax.get_ylim()   # adding artists must not move the zoom
        for c in self._crops_here():
            col = T["mark"] if c["kind"] == "positive" else T["accent"]
            x, y, s = c["x0"] / step - 0.5, c["y0"] / step - 0.5, c["size"] / step
            self._crop_artists.append(self.ax.add_patch(Rectangle((x, y), s, s, fill=False, edgecolor=col, linewidth=2)))
            self._crop_artists.append(self.ax.text(x + s * 0.02, y + s * 0.02, self._crop_name(c), color=col, fontsize=10,
                                                   va="top", ha="left",
                                                   bbox=dict(boxstyle="round,pad=0.2", facecolor=T["image_bg"], alpha=0.65,
                                                             edgecolor="none")))
        self.ax.set_xlim(xl)
        self.ax.set_ylim(yl)

    # ---- orthogonal view (Confocal 2026-11-28; user: "add also orthogonal view ... it should work like ZEN") ----
    # As ZEN's Ortho view (ZEISS knowledge base "Orthogonal Projection" / Tomo3D "Ortho Display"; LSM 880 manual: the
    # XZ / YZ planes follow a crosshair in the XY image): XY plane at Z bottom left, XZ ABOVE it (first Z plane at its
    # top), YZ right of it (first Z plane at its left), as the manual's Ortho View and the VisiView viewer's; all at the
    # same um per pixel (Z stretched by z step / pixel size). Cut lines: red = x (the YZ plane), green = y (the XZ plane),
    # blue = z (the XY plane). Click or drag in any panel moves the cuts there; Left / Right = Z. "cut px" = thickness:
    # MIP over that many pixels around each cut (ZEN "Thickness"). Wheel = zoom the XY area (XZ / YZ follow), r = whole
    # image. Single planes only (MIP over Z is not used in this view). e = PNG / TIFF of the three panels.
    def _ortho_rgb(self, key, t, chans, cdict, colors, plow, phigh, rng, tones, bfs, zi, disp_px, thick, ki, gen,
                   store: bool = True, roi=None, clean=None, smooth=None):
        """roi = (x0, y0, x1, y1) full-resolution px of the XY area shown (zoom, 2026-11-28: user "when I zoom in the
        ortho disappears"; as in ZEN the XZ / YZ panels follow the zoomed XY area instead of the canvas being enlarged).
        A small area is enlarged by whole pixels (nearest), so the panels fill the canvas. Export (store=False): never
        enlarged, never reduced."""
        planes = {c: [fd._read_plane(r) for _z, r in cdict[c]] for c in chans}   # the file is decoded once (STORE)
        nz = max(len(v) for v in planes.values())
        H, W = planes[chans[0]][0].shape
        x0, y0, x1, y1 = roi if roi else (0, 0, W, H)
        x0, y0 = int(max(0, min(x0, W - 2))), int(max(0, min(y0, H - 2)))
        x1, y1 = int(max(x0 + 2, min(x1, W))), int(max(y0 + 2, min(y1, H)))
        target = max(300.0, disp_px * 0.7)
        rmax = max(x1 - x0, y1 - y0)
        if rmax > target:
            step, up = int(np.ceil(rmax / target)), 1
        else:
            step, up = 1, (max(1, int(target // rmax)) if store else 1)
        sc = step / up                       # full-resolution px per display px
        sm = {c: s for c, s in (smooth or {}).items() if c in chans}
        cleaned = None   # prepared planes at the display step: smoothed (full resolution) and / or 'clean'
        if clean is not None or sm:   # every XY plane prepared (whole, at the display step), sections cut from them
            x0, y0 = x0 - x0 % step, y0 - y0 % step
            um_s = ki.voxel[2] * step if ki is not None and ki.voxel and ki.voxel[2] else None
            sig = ortho_clean.signature(self._loaded_path, key, t, tuple(chans), step, repr(sorted(sm.items())), settings=clean)
            keeper = self._ortho_cleaner if store else ortho_clean.OrthoClean()   # export: a throwaway set

            def make(c, p):
                small = smooth_plane(p, sm.get(c))[::step, ::step].astype(np.float32)
                return clean_planes({c: small}, um_s, clean)[c]
            cleaned = keeper.volume(sig, planes, make)
            if cleaned is None:
                return None   # a newer picture was asked for
        vol = {}
        for c in chans:
            if cleaned is None:
                v = np.stack([p[y0:y1:step, x0:x1:step] for p in planes[c]]).astype(np.float32)
            else:
                nr, nc = len(range(y0, y1, step)), len(range(x0, x1, step))
                v = np.stack([a[y0 // step:y0 // step + nr, x0 // step:x0 // step + nc] for a in cleaned[c]])
            if v.shape[0] < nz:      # a channel with fewer planes: blank above its last one
                v = np.concatenate([v, np.zeros((nz - v.shape[0],) + v.shape[1:], np.float32)])
            if up > 1:
                v = v.repeat(up, axis=1).repeat(up, axis=2)
            vol[c] = v
        del planes
        h, w = vol[chans[0]].shape[1:]
        vx = ki.voxel if ki is not None and ki.voxel else None
        fz = (vx[0] / (vx[2] * sc)) if vx and vx[0] and vx[2] else float(up)
        zmap = np.minimum((np.arange(max(1, int(round(nz * fz)))) / fz).astype(int), nz - 1)
        nzs = len(zmap)
        xf, yf = self._ortho_xy or ((x0 + x1) // 2, (y0 + y1) // 2)
        xf, yf = int(min(max(xf, x0), x1 - 1)), int(min(max(yf, y0), y1 - 1))   # cuts stay inside the area shown
        xd, yd = min(int((xf - x0) / sc), w - 1), min(int((yf - y0) / sc), h - 1)
        half = max(0, int(round(thick / sc)) // 2)
        ylo, yhi = max(0, yd - half), min(h, yd + half + 1)
        xlo, xhi = max(0, xd - half), min(w, xd + half + 1)
        xy = {c: vol[c][zi] for c in chans}
        xz = {c: vol[c][:, ylo:yhi, :].max(axis=1)[zmap] for c in chans}            # (nzs, w)
        yz = {c: np.ascontiguousarray(vol[c][:, :, xlo:xhi].max(axis=2)[zmap].T) for c in chans}   # (h, nzs)
        # one range per channel for all three panels: the locked one, else ortho_range (XY and sections)
        ranges = [rng.get(c) or ortho_range(xy[c], xz[c], yz[c], plow, phigh) for c in chans]

        def comp(d):
            return composite([d[c] for c in chans], [colors[c] for c in chans], plow, phigh, as_uint8=True,
                             ranges=ranges, tones=[tones.get(c) for c in chans], underlay=[c in bfs for c in chans])
        gap = max(4, int(round(0.01 * max(h, w))))
        out = np.full((h + gap + nzs, w + gap + nzs, 3), 40, np.uint8)
        top = nzs + gap          # ZEN layout (LSM 880 manual, Ortho View): XZ ABOVE the XY image, YZ to its right
        out[:nzs, :w] = comp(xz)
        out[top:, :w] = comp(xy)
        out[top:, w + gap:] = comp(yz)
        zrow = int(zi * fz + fz / 2)
        # step = full px per display px (float when enlarged); ox / oy = top-left of the area shown, full px
        layout = dict(step=sc, fz=fz, h=h, w=w, nzs=nzs, gap=gap, H=H, W=W, nz=nz, xd=xd, yd=yd, ox=x0, oy=y0,
                      roi=(x0, y0, x1, y1), zrow=min(zrow, nzs - 1), zmap=zmap, gen=gen, xf=xf, yf=yf, ranges=ranges,
                      auto_xy=xy, auto_side={c: np.concatenate([xz[c].ravel(), yz[c].ravel()]).reshape(1, -1) for c in chans},
                      thick=thick)
        um = vx[2] * sc if vx else None
        labels = [(3, top + 3 + 0.04 * h, f"XY  Z {zi + 1}/{nz}"), (3, 3 + 0.04 * h, f"XZ  y {yf}"),
                  (w + gap + 2, top + 3 + 0.04 * h, f"YZ  x {xf}")]
        zoom_txt = "" if (x0, y0, x1, y1) == (0, 0, W, H) else f", zoomed to x {x0}-{x1} / y {y0}-{y1} px (r = whole)"
        note = (f"Ortho: XY at Z {zi + 1}, cuts x {xf} / y {yf} px, thickness {thick} px (MIP over it), Z stretched x"
                f"{fz * sc:.2f} to the pixel size" + ("" if vx else " (z step unknown: not stretched)") + zoom_txt
                + "; click or drag to move the cuts, wheel = zoom, ←/→ Z, e = PNG"
                + (f"; {smooth_text(sm, chans)}, XY planes smoothed, XZ / YZ cut from them; display only" if sm else "")
                + ("" if clean is None else "; clean: XY planes cleaned, XZ / YZ cut from them"
                   + ("" if ki is not None and ki.voxel and ki.voxel[2] else "; pixel size unknown: haze NOT removed")
                   + ": " + clean_legend(clean, bool(ki is not None and ki.voxel and ki.voxel[2]),
                                         any(tones.get(c) for c in chans))))
        return out, labels, um, note, layout      # runs in a worker thread: changes nothing in the window itself

    def _export_ortho(self) -> str:
        """e in the Ortho view: the three panels at FULL resolution (no display downsampling) as PNG, optionally with the
        cut lines and a scale bar (bottom right, in the empty corner); a .txt beside it lists file, Z, cuts, thickness,
        Z stretch, channels, colours and the contrast range used (= the one on screen)."""
        key = self._current_key()
        L0 = self._ortho_layout
        if key is None or L0 is None:
            return "break"
        times = self._times(key)
        t = times[min(self.t_var.get(), len(times) - 1)]
        cdict = self.index[key][t]
        chans = [c for c in self.channels if self.ch_vars[c].get() and c in cdict]
        if not chans:
            messagebox.showinfo("Save ortho PNG", "Tick at least one channel.")
            return "break"
        ans = messagebox.askyesnocancel("Save ortho PNG", "Draw the cut lines (red x, green y, blue Z) and a scale bar "
                                        "into the PNG?\n\nYes = with lines and bar   ·   No = image only   ·   Cancel")
        if ans is None:
            return "break"
        ki = fd.key_info(self._loaded_path, key)
        zi = self.z_var.get()
        base = re.sub(r'[\\/:*?"<>|]+', "_", ki.sample if ki else "ortho")[:80]
        name = f"{base}_ortho_Z{zi + 1:02d}_x{L0['xf']}_y{L0['yf']}_cut{L0['thick']}px" + ("_lines" if ans else "") + ".png"
        path = filedialog.asksaveasfilename(initialdir=self._save_dir() or os.path.expanduser("~"), initialfile=name,
                                            defaultextension=".png",
                                            filetypes=[("PNG", "*.png"), ("TIFF (Fiji reads the um pixel size)", "*.tif")],
                                            title="Save ortho view")
        if not path:
            return "break"
        colors = {c: self.ch_colors[c] for c in chans}
        plow, phigh = self.plow_var.get(), self.phigh_var.get()
        # the contrast on screen: the ranges the screen used (locked or the XY plane's percentiles at screen size)
        rng = {c: r for c, r in zip(chans, L0["ranges"])} if len(L0["ranges"]) == len(chans) else self._ranges()
        tones, bfs, thick = self._tones(), set(self._bf), L0["thick"]
        self.status_var.set("Saving the ortho view at full resolution ...")
        cs_x = self._clean_now   # 'clean' as on screen (read on the Tk thread)
        smooth = dict(self._smooth_now)

        def work():
            try:
                big = 10 ** 6       # no display downsampling: step 1
                out, _lab, um, note, L = self._ortho_rgb(key, t, chans, cdict, colors, plow, phigh, rng, tones, bfs, zi,
                                                          big, thick, ki, -1, store=False, roi=L0.get("roi"),
                                                          clean=cs_x, smooth=smooth)
                out = out.copy()
                h, w, g, n = L["h"], L["w"], L["gap"], L["nzs"]
                bar_txt = ""
                if ans:
                    red, green, blue = (255, 64, 64), (64, 255, 64), (112, 176, 255)
                    xd, yd, zr = L["xd"], L["yd"], L["zrow"]
                    top = n + g
                    out[:n, xd] = red                  # XZ
                    out[top:, xd] = red                # XY
                    out[top + yd, :w] = green          # XY
                    out[top + yd, w + g:] = green      # YZ
                    out[zr, :w] = blue                 # XZ
                    out[top:, w + g + zr] = blue       # YZ
                    if um:      # scale bar bottom right of the XY panel, 'nice' length about 1/5 of its width
                        target = w * um / 5
                        e10 = 10 ** np.floor(np.log10(target))
                        length = min((1, 2, 5, 10), key=lambda k: abs(k * e10 - target)) * e10
                        px = int(round(length / um))
                        bh = max(2, h // 150)
                        y0 = top + h - max(4, h // 25) - bh
                        x1 = w - max(4, w // 25)
                        out[y0:y0 + bh, max(0, x1 - px):x1] = 255
                        bar_txt = f"scale bar {length:g} µm (white, bottom right of the XY panel)"
                save_image(path, out, um, note)      # PNG, or an ImageJ TIFF with the um pixel size (.tif)
                lines = [f"Ortho view saved by the Zeiss LSM viewer {time.strftime('%Y-%m-%d %H:%M')}",
                         f"file: {fd.dataset(self._loaded_path).zip_path} :: {ki.member if ki else key}",
                         f"layout: XY (bottom left, Z {zi + 1} of {L['nz']}), XZ above (cut at y {L['yf']} px, first Z "
                         f"plane at its top), YZ right (first Z plane at its left) "
                         f"(cut at x {L['xf']} px); thickness {thick} px = maximum projection over it; Z stretched "
                         f"x{L['fz']:.3f} to the pixel size ({um:.4f} µm/px)" if um else "pixel size unknown",
                         f"full resolution: XY {w} x {h} px, Z panels {n} px, gap {g} px (grey); area x "
                         f"{L['roi'][0]}-{L['roi'][2]}, y {L['roi'][1]}-{L['roi'][3]} px of {L['W']} x {L['H']}",
                         "channels: " + "; ".join(f"C{c} {self.ch_names.get(c, '')} colour {colors[c]} range "
                                                  f"{L['ranges'][i][0]:.1f}-{L['ranges'][i][1]:.1f}"
                                                  for i, c in enumerate(chans)),
                         "cut lines: red x, green y, blue Z (1 px)" if ans else "no lines drawn",
                         bar_txt, note]
                with open(os.path.splitext(path)[0] + ".txt", "w", encoding="utf-8") as fh:
                    fh.write("\n".join(x for x in lines if x) + "\n")
                self._results.put(("export", f"Ortho PNG saved: {path}  ({out.shape[1]} x {out.shape[0]} px; "
                                             f"settings in the .txt beside it)"))
            except Exception as e:
                self._results.put(("error", f"ortho PNG: {type(e).__name__}: {e}"))
        threading.Thread(target=work, daemon=True).start()
        return "break"

    def _draw_ortho_lines(self) -> None:
        for a in self._ortho_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._ortho_artists = []
        L = self._ortho_layout
        if self.view_var.get() != "ortho" or L is None or self._im is None:   # L = the picture on screen: the lines
            return                                                            # stay while the next one is being made
        h, w, g, n, xd, yd, zr = L["h"], L["w"], L["gap"], L["nzs"], L["xd"], L["yd"], L["zrow"]
        red, green, blue = "#FF4040", "#40FF40", "#70B0FF"   # blue lightened: visible on DAPI (run 1 of the test)
        xl, yl = self.ax.get_xlim(), self.ax.get_ylim()
        kw = dict(linewidth=1.4, alpha=0.95)
        top = n + g
        for xs, ys, col in [((xd, xd), (top - 0.5, top + h - 0.5), red),                                  # XY
                            ((-0.5, w - 0.5), (top + yd, top + yd), green),
                            ((xd, xd), (-0.5, n - 0.5), red),                                              # XZ
                            ((-0.5, w - 0.5), (zr, zr), blue),
                            ((w + g - 0.5, w + g + n - 0.5), (top + yd, top + yd), green),                 # YZ
                            ((w + g + zr, w + g + zr), (top - 0.5, top + h - 0.5), blue)]:
            self._ortho_artists += self.ax.plot(xs, ys, color=col, **kw)
        self.ax.set_xlim(xl)
        self.ax.set_ylim(yl)

    def _ortho_panel(self, xdata, ydata) -> Optional[str]:
        """'xy' / 'xz' / 'yz' under display position (xdata, ydata) of the Ortho layout, else None."""
        L = self._ortho_layout
        if L is None:
            return None
        X, Y = xdata + 0.5, ydata + 0.5
        h, w, g, n = L["h"], L["w"], L["gap"], L["nzs"]
        top = n + g
        if 0 <= X < w and top <= Y < top + h:
            return "xy"
        if 0 <= X < w and 0 <= Y < n:
            return "xz"
        if w + g <= X < w + g + n and top <= Y < top + h:
            return "yz"
        return None

    def _ortho_move_to(self, xdata, ydata, render="now") -> None:
        """Move the cuts to a display position: XY sets x and y; XZ sets x and Z; YZ sets y and Z. The lines move at
        once; the panels are rebuilt now or (while dragging) debounced."""
        L = self._ortho_layout
        panel = self._ortho_panel(xdata, ydata)
        if L is None or panel is None:
            return
        X, Y = xdata + 0.5, ydata + 0.5
        h, w, g, s = L["h"], L["w"], L["gap"], L["step"]
        x, y = self._ortho_xy or (L["W"] // 2, L["H"] // 2)
        z = self.z_var.get()
        ox, oy = L.get("ox", 0), L.get("oy", 0)
        top = L["nzs"] + g
        if panel == "xy":
            x, y = int(ox + X * s), int(oy + (Y - top) * s)
        elif panel == "xz":
            x, z = int(ox + X * s), int(L["zmap"][int(Y)])
        else:
            y, z = int(oy + (Y - top) * s), int(L["zmap"][int(X - w - g)])
        rx0, ry0, rx1, ry1 = L.get("roi", (0, 0, L["W"], L["H"]))
        x, y = min(max(x, rx0), rx1 - 1), min(max(y, ry0), ry1 - 1)
        self._ortho_xy = (x, y)
        if z != self.z_var.get():
            self.z_var.set(z)
        L.update(xd=min(int((x - ox) / s), w - 1), yd=min(int((y - oy) / s), h - 1),
                 zrow=min(int(z * L["fz"] + L["fz"] / 2), L["nzs"] - 1))
        self._draw_ortho_lines()            # lines follow the mouse at once
        self.canvas.draw_idle()
        self._render(debounce=(render == "debounce"))

    def _ortho_zoom(self, xdata, ydata, k: float) -> None:
        """Wheel in the Ortho view: shrink (k < 1) or grow the XY area around the point under the mouse; XZ / YZ follow
        (they show the same x / y range). Whole image = no zoom. At least 24 px across."""
        L = self._ortho_layout
        panel = self._ortho_panel(xdata, ydata)
        if panel is None:
            return
        s, ox, oy = L["step"], L.get("ox", 0), L.get("oy", 0)
        x0, y0, x1, y1 = L.get("roi", (0, 0, L["W"], L["H"]))
        X, Y = xdata + 0.5, ydata + 0.5
        cx = ox + X * s if panel in ("xy", "xz") else (x0 + x1) / 2
        cy = oy + (Y - L["nzs"] - L["gap"]) * s if panel in ("xy", "yz") else (y0 + y1) / 2
        # size from the area already requested (fast wheel turns add up before the picture is rebuilt); the point under
        # the mouse from the picture on screen
        px0, py0, px1, py1 = self._ortho_roi or (0, 0, L["W"], L["H"])
        nw, nh = (px1 - px0) * k, (py1 - py0) * k
        if nw >= L["W"] and nh >= L["H"]:
            self._ortho_roi = None
        else:
            nw, nh = max(24.0, min(nw, L["W"])), max(24.0, min(nh, L["H"]))
            fx, fy = (cx - x0) / max(x1 - x0, 1), (cy - y0) / max(y1 - y0, 1)   # keep the point under the mouse
            nx0 = min(max(0.0, cx - fx * nw), L["W"] - nw)
            ny0 = min(max(0.0, cy - fy * nh), L["H"] - nh)
            self._ortho_roi = (int(nx0), int(ny0), int(nx0 + nw), int(ny0 + nh))
        self._render(debounce=True)

    def _click_ortho(self, event) -> bool:
        if self.view_var.get() != "ortho" or self._ortho_layout is None:
            return False
        self._ortho_move_to(event.xdata, event.ydata)
        return True

    # ---- close-ups drawn in Zen on the overview (Confocal 2026-11-28) ----
    # user 2026-11-28: "show the drawn rectangles in the browser first"; image matching "only as backup if they are
    # missing"; "does the program automatically detect ... low magnification ... and closeups ... make montage".
    # Links: closeups.folder_links (rules in its header). Checked: internal test
    def _start_links(self) -> None:
        self._links = None
        self._came_from = None
        spec = self._loaded_path

        def work():
            try:
                import closeups as cu
                links = cu.folder_links(spec)
            except Exception as e:
                links = dict(overviews={}, closeup_of={}, unpaired_labels=[], unpaired_closeups=[],
                             notes=[f"close-up links failed: {type(e).__name__}: {e}"])
            self._results.put(("links", spec, links))
        threading.Thread(target=work, daemon=True).start()

    def _member_of(self, key) -> Optional[str]:
        ki = fd.key_info(self._loaded_path, key) if key is not None else None
        return ki.member if ki else None

    def _keys_of_member(self, member: str) -> List[tuple]:
        return [k for k in self.keys if self._member_of(k) == member]

    def _select_key(self, key) -> None:
        if self.view_var.get() != "single" or self.overview_var.get():
            self._set_view("single", render=False)
        i = self.keys.index(key)
        self.listbox.selection_clear(0, "end")
        self.listbox.selection_set(i)
        self.listbox.see(i)
        self._render()

    def _boxes_here(self):
        """(boxes {label: (x0, y0, x1, y1) px}, style) for the single image on screen: 'drawn' (Zen rectangles),
        'guess' (image matching, backup), 'tiles' (drawn on a tile file: frame = stitched mosaic, not one tile)."""
        if not self._links or self.view_var.get() != "single" or self.overview_var.get():
            return {}, ""
        key = self._current_key()
        m = self._member_of(key)
        ov = self._links["overviews"].get(m)
        if ov is None:
            return {}, ""
        ki = fd.key_info(self._loaded_path, key)
        try:
            if fd.dims6(ki.header)[0] > 1:
                return {}, "tiles"
        except Exception:
            pass
        if ov["boxes"]:
            return ov["boxes"], "drawn"
        g = self._guesses.get(m)
        return (g, "guess") if g else ({}, "")

    def _draw_closeup_boxes(self) -> None:
        for a in self._box_artists:
            try:
                a.remove()
            except Exception:
                pass
        self._box_artists = []
        geom = self._crop_geom
        if not self._boxes_on or geom is None or self._im is None:
            return
        boxes, style = self._boxes_here()
        if not boxes:
            return
        from matplotlib.patches import Rectangle
        step = geom[2]
        col = "#FFD900" if style == "drawn" else "#FF7300"
        xl, yl = self.ax.get_xlim(), self.ax.get_ylim()   # adding artists must not move the zoom
        here = self._current_key()
        for lab, (x0, y0, x1, y1) in boxes.items():
            hl = self._came_from is not None and self._came_from[0] == here and self._came_from[1] == lab
            x, y = x0 / step - 0.5, y0 / step - 0.5
            self._box_artists.append(self.ax.add_patch(Rectangle(
                (x, y), (x1 - x0) / step, (y1 - y0) / step, fill=False, edgecolor=col,
                linewidth=3.0 if hl else 1.5, linestyle="-" if style == "drawn" else "--")))
            self._box_artists.append(self.ax.text(
                x, y - 1, (f"Z{lab}" if lab[:1].isdigit() else lab) + ("?" if style == "guess" else ""), color=col,
                fontsize=9, va="bottom", ha="left", fontweight="bold" if hl else "normal",
                bbox=dict(boxstyle="round,pad=0.15", facecolor=T["image_bg"], alpha=0.55, edgecolor="none")))
        self.ax.set_xlim(xl)
        self.ax.set_ylim(yl)

    def _missing_note(self) -> str:
        """Warning when the file of the entry on screen holds no image data for some planes (fd._blank_missing)."""
        if self.overview_var.get():
            return ""
        key = self._current_key()
        ki = fd.key_info(self._loaded_path, key) if key is not None else None
        ds = fd.dataset(self._loaded_path)
        if ki is None or ds is None:
            return ""
        m = fd.MISSING.get((ds.zip_path, ki.member))
        if not m:
            return ""
        return (f"⚠ INCOMPLETE FILE: image data stored for only {m[1] - m[0]} of {m[1]} planes; the others are not in "
                f"the file (shown black)")

    def _closeup_note(self) -> str:
        """Status-line text: what this file is in the overview <-> close-up links."""
        if not self._links or self.overview_var.get() or self.view_var.get() != "single":
            return ""
        L = self._links
        m = self._member_of(self._current_key())
        if m in L["overviews"]:
            ov = L["overviews"][m]
            labs = sorted(ov["boxes"], key=lambda s: (len(s), s))
            if ov["source"] == "drawn":
                s = f"    |    close-ups drawn in Zen: {', '.join('Z' + l for l in labs)}"
                if ov["drawn_on"] != m and not ov.get("frame_partner"):
                    s += f" (drawn on {os.path.basename(ov['drawn_on'])})"
                unp = [z for o, z in L["unpaired_labels"] if o == ov["drawn_on"]]
                if unp:
                    s += "; no file for " + ", ".join("Z" + z for z in unp)
                _b, style = self._boxes_here()
                if style == "tiles":
                    parts = ov.get("partners") or []
                    return s + ("; drawn on the whole tile scan: shown on " + " / ".join(os.path.basename(p) for p in parts)
                                + " (same frame) and in the montage (x)" if parts else
                                "; drawn on the whole tile scan: no mosaic of the same frame in this folder, not shown")
                if ov.get("frame_partner"):
                    s += " (drawn on the tile scan " + os.path.basename(ov["drawn_on"]) + "; this mosaic has its frame)"
                return s + ("; click a box to open it, b boxes on/off" if self._boxes_on else "; boxes hidden (b)") \
                    + ", x montage"
            n = sum(len(v) for v in ov["closeups"].values())
            return (f"    |    no rectangles drawn in Zen; {n} close-up file(s) by magnification: x = montage "
                    f"(optional image-matching guess, UNCONFIRMED: 7 of 165 right in the test)")
        if m in L["closeup_of"]:
            o, lab = L["closeup_of"][m][0]
            more = len(L["closeup_of"][m]) - 1
            if L["overviews"][o]["source"] != "drawn":
                return f"    |    close-up; overview(s) by magnification, no drawn position: w = go to {os.path.basename(o)}"
            return (f"    |    close-up Z{lab}, drawn on {os.path.basename(o)}"
                    + (f" (+{more} more: name unsure)" if more else "") + ": w = go there, x montage")
        return ""

    def _click_closeup_box(self, event) -> bool:
        if not self._boxes_on or self._crop_geom is None:
            return False
        boxes, _style = self._boxes_here()
        if not boxes:
            return False
        step = self._crop_geom[2]
        x, y = (event.xdata + 0.5) * step, (event.ydata + 0.5) * step
        hits = [(abs(x - (b[0] + b[2]) / 2) + abs(y - (b[1] + b[3]) / 2), lab) for lab, b in boxes.items()
                if b[0] <= x <= b[2] and b[1] <= y <= b[3]]
        if not hits:
            return False
        lab = min(hits)[1]
        here = self._current_key()
        ov = self._links["overviews"][self._member_of(here)]
        ms = ov["closeups"].get(lab)
        if not ms:
            self.status_var.set(f"Z{lab}: no close-up file with this number in this folder.")
            return True
        import closeups as cu
        ds = fd.dataset(self._loaded_path)
        kinds = {k.member: k.kind for k in ds.keys.values()} if ds else {}
        order = cu.preferred(ms, kinds)
        target = next((k for m in order for k in self._keys_of_member(m)), None)
        if target is None:
            return True
        self._came_from = (here, lab)
        self._select_key(target)
        if len(order) > 1:
            self.status_var.set(self.status_var.get() + f"    |    Z{lab} also in: "
                                + "; ".join(os.path.basename(m) for m in order[1:]))
        return True

    def _toggle_closeup_boxes(self) -> str:
        self._boxes_on = not self._boxes_on
        self._draw_closeup_boxes()
        self.canvas.draw_idle()
        self.status_var.set(("Close-up boxes shown" if self._boxes_on else "Close-up boxes hidden") + self._closeup_note())
        return "break"

    def _jump_closeup_overview(self) -> str:
        """w: from a close-up to the overview it was drawn on (its box highlighted); from that overview back to the
        close-up opened last."""
        if not self._links:
            self.status_var.set("Close-up links are still being read ...")
            return "break"
        key = self._current_key()
        m = self._member_of(key)
        L = self._links
        if m in L["closeup_of"]:
            pairs = L["closeup_of"][m]
            if self._came_from and self._member_of(self._came_from[0]) in [o for o, _l in pairs]:
                target = self._came_from[0]
                lab = next(l for o, l in pairs if o == self._member_of(target))
            else:
                o, lab = pairs[0]
                ks = self._keys_of_member(o)
                if not ks:
                    return "break"
                target = ks[0]
            self._came_from = (target, lab)
            self._back_to = key
            self._select_key(target)
        elif m in L["overviews"] and getattr(self, "_back_to", None) in self.keys:
            self._select_key(self._back_to)
        else:
            self.status_var.set("w: this file is not a close-up with a drawn position (and no close-up was opened from "
                                "here yet).")
        return "break"

    def _closeup_montage_dialog(self) -> str:
        """x: montage of the overview (drawn rectangles) + its close-ups as PNG (+ legend .txt), from the overview or
        from one of its close-ups. Without drawn rectangles, optionally with image-matching guesses (unconfirmed)."""
        L = self._links
        if not L:
            self.status_var.set("Close-up links are still being read ...")
            return "break"
        m = self._member_of(self._current_key())
        o = m if m in L["overviews"] else (L["closeup_of"][m][0][0] if m in L["closeup_of"] else None)
        if o is None or not L["overviews"][o]["closeups"]:
            self.status_var.set("x: no overview with close-ups for this file (needs drawn rectangles, or <= 20x "
                                "overview and >= 40x files in the folder).")
            return "break"
        ov = L["overviews"][o]
        guess = False
        if not ov["boxes"]:
            ans = messagebox.askyesnocancel(
                "No rectangles drawn in Zen",
                "This overview has no rectangles drawn in Zen.\n\nAdd image-matching GUESSES of where the close-ups lie?\n"
                "They are unconfirmed: only 7 of 165 close-ups landed in their drawn box in the test.\n\n"
                "Yes = montage with guesses (dashed, '?')   ·   No = montage without positions   ·   Cancel")
            if ans is None:
                return "break"
            guess = ans
        name = re.sub(r'[\\/:*?"<>|]+', "_", os.path.splitext(os.path.basename(o))[0])[:80] + "_closeups.png"
        path = filedialog.asksaveasfilename(initialdir=self._save_dir() or os.path.expanduser("~"), initialfile=name,
                                            defaultextension=".png", filetypes=[("PNG", "*.png")],
                                            title="Save close-up montage")
        if not path:
            return "break"
        spec, gen = self._loaded_path, self._gen
        self.status_var.set("Making the close-up montage (every close-up file is read whole; ~1 s per 100 MB) ...")

        def work():
            try:
                import closeups as cu
                g = None
                if guess:
                    g = cu.guess_positions(spec, o, L)
                    self._guesses[o] = g
                cu.make_montage(spec, o, L, path, guesses=g)
                if g:
                    self._results.put(("rerender", self._gen))   # draw the guesses on the overview too
                self._results.put(("export", f"Close-up montage saved: {path}   (legend: "
                                             f"{os.path.splitext(path)[0]}_legend.txt)"))
            except Exception as e:
                self._results.put(("error", f"close-up montage: {type(e).__name__}: {e}"))
        threading.Thread(target=work, daemon=True).start()
        return "break"

    def _confirm_crops(self, action: str) -> bool:
        """True if it is fine to drop the crop boxes: none, already saved, saved now, or the user discards them."""
        if not self.crops or self.crops == self._saved_crops:
            return True
        ans = messagebox.askyesnocancel(
            "Unsaved crops", f"You have {len(self.crops)} crop box(es) that are not saved.\n\n"
                             f"Save them before {action}?\n\n"
                             f"Yes = save to a CSV first   ·   No = discard them   ·   Cancel = go back")
        if ans is None:
            return False
        return self._save_crops() if ans else True

    def _save_crops(self) -> bool:
        """Write the crop CSV; True if written. crop_arg is the crop as text (0-based, end
        exclusive, z0:z1,y0:y1,x0:x1)."""
        if not self.crops:
            messagebox.showinfo("No crops", "Nothing picked yet (press c, then click on the image).")
            return False
        # the dialog opens in the folder that is loaded (user 2026-11-08: it opened somewhere else); the user can still move
        # date + time in the name (user 2026-11-08): picks are not reloaded at the next start, so accepting a fixed name would replace earlier picks
        out = filedialog.asksaveasfilename(defaultextension=".csv", initialfile=f"crop_picks_{time.strftime('%Y-%m-%d_%H%M')}.csv",
                                           initialdir=self._save_dir(),
                                           filetypes=[("CSV", "*.csv")])
        if not out:
            return False
        with open(out, "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh)
            wr.writerow(["dataset", "well", "field", "timepoint", "kind", "name", "y0", "x0", "size_px", "size_um",
                         "z0", "z1", "file", "shown_channels", "crop_arg", "image", "member_this_t"])   # +2 cols
            for c in self.crops:
                s, um = c["size"], c["um"]   # um: the pixel size of THAT image
                wr.writerow([c["ds"], c["well"], c["field"], c["t"], c["kind"],
                             self._crop_name(c), c["y0"], c["x0"], s, f"{s * um:.1f}" if um else "", 0, c["n_z"],
                             c["file"], c["chans"],
                             f"0:{c['n_z']},{c['y0']}:{c['y0'] + s},{c['x0']}:{c['x0'] + s}",
                             c["image"], c["member"]])
        self._saved_crops = [dict(c) for c in self.crops]
        messagebox.showinfo("Saved", f"Saved {len(self.crops)} crop box(es) to\n{out}\n\n"
                                     "crop_arg is the crop as z0:z1,y0:y1,x0:x1 (0-based, end exclusive).")
        return True

    def _save_marks(self) -> bool:
        """Write the marks CSV; True if written. Includes marks kept aside from another source of the same run (their
        own folder in the `dataset` column)."""
        n_parked = sum(len(p["marks"]) for p in self._parked.values())
        if not self.marks and not n_parked:
            messagebox.showinfo("No marks", "Nothing marked yet (press m on a field).")
            return False
        out = filedialog.asksaveasfilename(defaultextension=".csv", initialfile="marked_fields.csv",
                                           filetypes=[("CSV", "*.csv")])
        if not out:
            return False
        order = lambda kv: (kv[0][1], kv[0][0], kv[0][2], kv[0][3])  # noqa: E731
        with open(out, "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh)
            # + image (sample sg s) and the zip member of this T (first channel); well = acquisition, field = s
            wr.writerow(["dataset", "well", "field", "timepoint", "z", "view", "file", "image", "member_this_t"])
            groups = [(self._loaded_path or self.path_var.get(), self.marks, self.sources)] + \
                     [(p, d["marks"], d["sources"]) for p, d in self._parked.items()]
            for ds_path, marks, sources in groups:
                for (w, f, t, z), view in sorted(marks.items(), key=order):
                    ki_m = fd.key_info(ds_path, (w, f))
                    mem = ki_m.members.get((t, min(ki_m.channels_at(t) or [0]))) if ki_m else ""
                    wr.writerow([ds_path, w, f, t, z if z else "MIP", view, sources.get((w, f), ""),
                                 ki_m.label if ki_m else "", mem or ""])
        self._saved_marks = dict(self.marks)
        for d in self._parked.values():
            d["saved"] = True
        extra = f"\n(+ {n_parked} kept aside)" if n_parked else ""
        messagebox.showinfo("Saved", f"Saved {len(self.marks) + n_parked} mark(s) to\n{out}{extra}\n\n"
                                     "Columns 'image' and 'member_this_t' name the acquisition and the zip member.")
        return True


def main() -> None:
    root = tk.Tk()
    # without an argument the dataset picker of ZEISS_DATA_ROOT opens, if that is set (a zip, a folder of zips or of
    # image folders, or zip::folder)
    arg = sys.argv[1] if len(sys.argv) > 1 else (DATA_ROOT if os.path.isdir(DATA_ROOT) else "")
    StackBrowser(root, arg)
    root.mainloop()


if __name__ == "__main__":
    main()
