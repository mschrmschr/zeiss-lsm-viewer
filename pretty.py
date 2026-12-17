"""Clean, honest display of noisy fluorescence images + a figure style (vendored from the cq1map library 0.1.0).
numpy + Pillow only.

DISPLAY ONLY, never for measurements. The recipe follows the image-publication checklists (Schmied et al. 2024, image formatting, p. 5: linear per-channel adjustments; nonlinear adjustments,
filters and restoration only with care, the same for all compared images, stated in legend + methods):
  1. haze: morphological top-hat (grey opening of a block-averaged copy, radius bg_um, default 25 um),
     (objects narrower than ~2 x radius are kept);
  2. noise: Gaussian, sigma_px (default 1 px of the displayed image) - a Gaussian is preferred over a mean filter for ordinary
     fluorescence noise (Bankhead 2014, Filters, pp. 89-90);
  3. contrast: LINEAR per channel, 0 .. 99.8th percentile, the SAME for all panels that are compared (figure render_v3);
     no gamma, no CLAHE, no histogram equalisation;
  4. colours: figure stain colours (neuron / NF orange, MBP magenta, BCAS1 cyan, DAPI dim blue), additive blend.
legend_text() writes the sentence for figure legends / footers from the settings actually used.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

FC_COLORS = {"orange": (1.0, 150 / 255, 0.0), "magenta": (1.0, 0.0, 1.0), "cyan": (0.0, 230 / 255, 230 / 255),
             "dapi": (0.24, 0.35, 1.0), "grey": (1.0, 1.0, 1.0), "yellow": (1.0, 1.0, 0.0), "green": (0.0, 1.0, 0.0), "red": (1.0, 0.0, 0.0)}
DAPI_WEIGHT = 0.55   # "DAPI dim blue": DAPI is an underlay, not the main signal


@dataclass
class CleanSettings:
    """Defaults chosen by eye on test images ('in-focus + unsharp', DAPI off in merges); Gaussian 1 px on all planes looked fuzzy."""
    bg_um: float = 25.0          # top-hat radius in um (0 = off)
    sigma_px: float = 0.0        # Gaussian sigma in displayed pixels (0 = off)
    contrast_pct: float = 99.8   # upper limit = this percentile of the (cleaned) signal; lower limit 0
    sharpen: float = 0.6         # unsharp mask amount (0 = off): img + amount * (img - Gaussian(img, sharpen_sigma_px))
    sharpen_sigma_px: float = 2.0
    focus_planes: int = 11       # maximum projection over the N consecutive in-focus planes where raw planes exist (0 = all planes)
    hide_dapi: bool = True       # DAPI left out of merged images

    def as_dict(self) -> dict:
        return asdict(self)


# ---------------------------------------------------------------------------------------------------------------- filters
def box_blur(img: np.ndarray, r: int) -> np.ndarray:
    """Mean filter of size (2r+1)^2 via integral image (figure stitch_v3.box_blur)."""
    if r < 1:
        return img.astype(np.float32)
    p = np.pad(img.astype(np.float64), r + 1, mode="edge")
    c = p.cumsum(0).cumsum(1)
    k = 2 * r + 1
    out = c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]
    return (out[: img.shape[0], : img.shape[1]] / (k * k)).astype(np.float32)


def _sliding(a: np.ndarray, r: int, fn, axis: int) -> np.ndarray:
    pad = [(0, 0), (0, 0)]
    pad[axis] = (r, r)
    p = np.pad(a, pad, mode="edge")
    win = np.lib.stride_tricks.sliding_window_view(p, 2 * r + 1, axis=axis)
    return fn(win, axis=-1)


def subtract_background(img: np.ndarray, radius_px: float, k: int = 4) -> np.ndarray:
    """Top-hat haze removal, figure stitch_v3.subtract_background (copied 2026-11-27): background = grey opening (min then
    max filter, square of radius_px) of a lightly smoothed k-times block-averaged copy, smoothed, upsampled; result = image - background,
    clipped at 0. k is reduced for small images so that the opening keeps at least a few pixels."""
    from PIL import Image
    img = img.astype(np.float32)
    H, W = img.shape
    k = max(1, min(k, int(min(H, W) // 32) or 1))
    h, w = H // k, W // k
    c = img[:h * k, :w * k].reshape(h, k, w, k).mean(axis=(1, 3))
    c = box_blur(c, 1)
    r = max(1, int(round(radius_px / k)))
    m = _sliding(_sliding(c, r, np.min, 1), r, np.min, 0)
    o = _sliding(_sliding(m, r, np.max, 1), r, np.max, 0)
    bg = box_blur(o, r)
    bgf = np.asarray(Image.fromarray(bg.astype(np.float32)).resize((w * k, h * k), Image.BILINEAR))   # float32 -> mode F (mode= is deprecated in Pillow 13)
    full = np.empty_like(img)
    full[:h * k, :w * k] = bgf
    if h * k < H:
        full[h * k:, :w * k] = bgf[-1:, :]
    if w * k < W:
        full[:, w * k:] = full[:, w * k - 1:w * k]
    return np.clip(img - full, 0, None)


def gaussian(img: np.ndarray, sigma: float) -> np.ndarray:
    """Separable Gaussian (numpy only), kernel +-3 sigma, edges reflected."""
    if sigma <= 0:
        return img.astype(np.float32)
    r = max(1, int(np.ceil(3 * sigma)))
    x = np.arange(-r, r + 1, dtype=np.float32)
    g = np.exp(-x * x / (2 * sigma * sigma))
    g /= g.sum()
    a = np.pad(img.astype(np.float32), r, mode="reflect")
    a = sum(g[i] * a[:, i:i + a.shape[1] - 2 * r] for i in range(2 * r + 1))
    a = sum(g[i] * a[i:i + a.shape[0] - 2 * r, :] for i in range(2 * r + 1))
    return a.astype(np.float32)


def clean(img: np.ndarray, um_per_px: Optional[float], s: CleanSettings) -> np.ndarray:
    """Haze removal (needs the pixel size; skipped without it) then Gaussian. Display only."""
    out = img.astype(np.float32)
    if s.bg_um > 0 and um_per_px:
        out = subtract_background(out, s.bg_um / um_per_px)
    if s.sigma_px > 0:
        out = gaussian(out, s.sigma_px)
    if s.sharpen > 0:
        out = unsharp(out, s.sharpen_sigma_px, s.sharpen)
    return out


def unsharp(img: np.ndarray, sigma_px: float, amount: float) -> np.ndarray:
    """Unsharp mask (linear): img + amount * (img - Gaussian(img)), clipped at 0. Display only; must be named in the legend."""
    return np.clip(img + amount * (img - gaussian(img, sigma_px)), 0, None).astype(np.float32)


def focus_window(stack_hp_energy: np.ndarray, n_planes: int) -> Tuple[int, int]:
    """(first, last) plane index of the n consecutive planes with the highest summed high-pass energy (rule fixed 2026-11-27 before
    looking at the result: in-focus planes carry fine detail; a MIP over them avoids the blur of out-of-focus planes)."""
    e = np.asarray(stack_hp_energy, float)
    n = max(1, min(n_planes, len(e)))
    sums = np.convolve(e, np.ones(n), mode="valid")
    i = int(np.argmax(sums))
    return i, i + n - 1


def hp_energy(plane: np.ndarray, r: int = 3) -> float:
    """Fine-detail energy of a plane: mean squared difference to its (2r+1)^2 box blur."""
    p = plane.astype(np.float32)
    d = p - box_blur(p, r)
    return float(np.mean(d * d))


# ---------------------------------------------------------------------------------------------------------------- contrast, colour
def contrast_top(arrays: Iterable[np.ndarray], pct: float = 99.8, subsample: int = 7) -> float:
    """Shared upper display limit of one channel over several images (figure: 99.8th percentile; lower limit 0)."""
    vals = [a.ravel()[::subsample] for a in arrays if a is not None and a.size]
    if not vals:
        return 1.0
    return max(float(np.percentile(np.concatenate(vals), pct)), 1e-6)


def colour_for(name: str, used: list) -> Tuple[float, float, float]:
    """figure stain colours by stain NAME (never by channel number)."""
    n = (name or "").lower()
    if any(k in n for k in ("dapi", "dna", "hoechst", "nucle")):
        return tuple(DAPI_WEIGHT * v for v in FC_COLORS["dapi"])
    if any(k in n for k in ("nfh", "nf", "neuron", "axon", "tuj", "map2")):
        return FC_COLORS["orange"]
    if any(k in n for k in ("mbp", "myelin", "plp")):
        return FC_COLORS["magenta"]
    if "bcas" in n:
        return FC_COLORS["cyan"]
    order = ["yellow", "green", "red", "grey"]
    c = FC_COLORS[order[len(used) % len(order)]]
    used.append(c)
    return c


def merge(channels: Dict[int, np.ndarray], tops: Dict[int, float], colours: Dict[int, Tuple[float, float, float]]) -> np.ndarray:
    """Additive RGB blend, linear 0..top per channel -> float RGB 0..1."""
    first = next(iter(channels.values()))
    rgb = np.zeros(first.shape + (3,), np.float32)
    for c, v in channels.items():
        rgb += np.clip(v / tops[c], 0, 1)[..., None] * np.asarray(colours[c], np.float32)
    return np.clip(rgb, 0, 1)


def is_dapi(name: str) -> bool:
    return any(k in (name or "").lower() for k in ("dapi", "dna", "hoechst", "nucle"))


def focus_mip(plane_paths: Dict[int, List], signal_chans: List[int], n_planes: int, block: int = 1, threads: int = 8):
    """In-focus maximum projection from raw planes. plane_paths = {channel: [path of plane z1, z2, ...]} (same z order for every channel).
    Each plane is read once and block-averaged (block x block); the window of n_planes consecutive planes with the highest summed high-pass
    energy of the signal channels (rule fixed 2026-11-27, see focus_window) is max-projected. -> ({channel: image}, (z_first, z_last) 1-based)."""
    import tifffile
    from concurrent.futures import ThreadPoolExecutor

    def rd(p):
        a = tifffile.imread(p).astype(np.float32)
        if block > 1:
            h, w = (a.shape[0] // block) * block, (a.shape[1] // block) * block
            a = a[:h, :w].reshape(h // block, block, w // block, block).mean(axis=(1, 3))
        return a

    with ThreadPoolExecutor(threads) as ex:
        stacks = {c: np.stack(list(ex.map(rd, ps))) for c, ps in plane_paths.items() if ps}
    nz = min(len(v) for v in stacks.values())
    energy = np.zeros(nz)
    for c in (signal_chans or list(stacks)):
        if c in stacks:
            k = max(1, 4 // block)   # energy on ~4 x 4 block means, as in compare_crisp.py
            energy += np.array([hp_energy(stacks[c][z][::k, ::k]) for z in range(nz)])
    z0, z1 = focus_window(energy, n_planes) if n_planes > 0 else (0, nz - 1)
    return {c: v[z0:z1 + 1].max(axis=0) for c, v in stacks.items()}, (z0 + 1, z1 + 1)


def legend_text(s: CleanSettings, haze: bool = True, focus: Optional[Tuple[int, int]] = None) -> str:
    parts = []
    if focus and s.focus_planes > 0:
        parts.append(f"maximum projection of the {s.focus_planes} consecutive in-focus planes (highest fine-detail energy of the marker channels)")
    if haze and s.bg_um > 0:
        parts.append(f"background (haze) subtracted with a morphological top-hat of {s.bg_um:g} um radius")
    if s.sigma_px > 0:
        parts.append(f"Gaussian smoothing (sigma {s.sigma_px:g} px of the displayed image)")
    if s.sharpen > 0:
        parts.append(f"unsharp mask (amount {s.sharpen:g}, sigma {s.sharpen_sigma_px:g} px)")
    parts.append(f"linear contrast per channel, 0 to the {s.contrast_pct:g}th percentile, the same for all panels of the figure")
    return ("For display: " + "; ".join(parts) + "; no gamma or local contrast" + ("; DAPI not shown in the merge." if s.hide_dapi else "."))


# ---------------------------------------------------------------------------------------------------------------- figure style (figure)
STYLE = dict(panel_bg="black", label_color="white", tag_face="white", tag_text="black", font="Arial", title_weight="bold")


def nice_bar_um(width_um: float) -> float:
    """A round scale-bar length of about a fifth of the panel width."""
    nice = [1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]
    return min(nice, key=lambda v: abs(v - width_um / 5))


def scale_bar(ax, x0: float, x1: float, y0: float, y1: float, color: str = "white", fontsize: float = 7) -> float:
    """White scale bar with 'N um' label, bottom right of a panel whose axes are in um (y down). Returns its length."""
    w, h = x1 - x0, abs(y1 - y0)
    L = nice_bar_um(w)
    ybot = max(y0, y1)
    xr = x1 - 0.05 * w
    yb = ybot - 0.06 * h
    import matplotlib.patheffects as pe
    halo = [pe.withStroke(linewidth=3.2, foreground="black")]   # readable on bright (brightfield-like Map) and dark backgrounds
    ax.plot([xr - L, xr], [yb, yb], color=color, lw=2.5, solid_capstyle="butt", zorder=10,
            path_effects=[pe.Stroke(linewidth=4.0, foreground="black"), pe.Normal()])
    ax.text(xr - L / 2, yb - 0.02 * h, f"{L:g} µm", color=color, fontsize=fontsize, ha="center", va="bottom", zorder=10, path_effects=halo)
    return L


def tag(ax, text: str, fontsize: float = 8) -> None:
    """White square tag with black bold text, top left of a panel (figure panel numbers)."""
    ax.text(0.02, 0.98, text, transform=ax.transAxes, ha="left", va="top", fontsize=fontsize, fontweight="bold", color=STYLE["tag_text"],
            zorder=11, bbox=dict(boxstyle="square,pad=0.25", facecolor=STYLE["tag_face"], edgecolor="none"))


def label(ax, text: str, fontsize: float = 7) -> None:
    """White label top left (channel names in figure)."""
    ax.text(0.02, 0.98, text, transform=ax.transAxes, ha="left", va="top", fontsize=fontsize, color=STYLE["label_color"], zorder=11)
