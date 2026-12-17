# file: video_export.py
"""Frames and writers for time-course videos of the CQ1 Stack Browser (no GUI imports).

* `prepare_frame`: enlarge a composed RGB image, burn in time stamp and scale bar, pad to even size (H.264 needs it);
* `Mp4Writer`: H.264 MP4 through an ffmpeg program found on this computer (normally the one of the package
  imageio-ffmpeg in the CQ1 env, installed 2026-11-27; this module only runs it);
* `write_tiff_series`: lossless ImageJ / Fiji time series with µm pixel size and frame interval.
"""
from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
import tempfile
from typing import Iterable, Optional, Tuple

import numpy as np

NICE_UM = [1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000, 10000]


def nice_bar_um(width_um: float) -> float:
    """Scale-bar length closest to a fifth of the image width."""
    return min(NICE_UM, key=lambda v: abs(v - width_um / 5))


def bar_text(um: float) -> str:
    return f"{um:g} µm" if um < 1000 else f"{um / 1000:g} mm"


def upscale(rgb: np.ndarray, factor: float, smooth: bool = False) -> np.ndarray:
    """Resize a uint8 RGB image by `factor`. Whole factors without `smooth` repeat pixels (no new values invented);
    `smooth` interpolates (bicubic). Factors below 1 average."""
    if factor == 1:
        return rgb
    from PIL import Image
    h, w = rgb.shape[:2]
    if factor > 1 and not smooth and float(factor).is_integer():
        k = int(factor)
        return np.repeat(np.repeat(rgb, k, axis=0), k, axis=1)
    size = (max(1, int(round(w * factor))), max(1, int(round(h * factor))))
    how = Image.Resampling.BOX if factor < 1 else (Image.Resampling.BICUBIC if smooth else Image.Resampling.NEAREST)
    return np.asarray(Image.fromarray(rgb).resize(size, how))


def _font(px: int):
    from PIL import ImageFont
    try:
        return ImageFont.truetype("arial.ttf", px)
    except OSError:
        return ImageFont.load_default()


def annotate(rgb: np.ndarray, um_per_px: Optional[float] = None, stamp: str = "", bar_um: Optional[float] = None,
             bar_label: bool = True) -> np.ndarray:
    """Burn the time stamp (top left) and a scale bar (bottom right, `bar_um` long at `um_per_px`) into an RGB image:
    white with a thin black outline, text height 4.5 % of the image's shorter side (at least 12 px)."""
    from PIL import Image, ImageDraw
    pil = Image.fromarray(rgb)
    d = ImageDraw.Draw(pil)
    h, w = rgb.shape[:2]
    fs = max(12, int(round(min(h, w) * 0.045)))
    margin = max(4, int(round(min(h, w) * 0.025)))
    outline = max(1, fs // 14)
    font = _font(fs)
    style = dict(font=font, fill=(255, 255, 255), stroke_width=outline, stroke_fill=(0, 0, 0))
    if stamp:
        d.text((margin, margin), stamp, **style)
    if bar_um and um_per_px:
        px = bar_um / um_per_px
        thick = max(3, fs // 4)
        x1, y1 = w - margin, h - margin
        x0, y0 = x1 - px, y1 - thick
        d.rectangle([x0 - outline, y0 - outline, x1 + outline, y1 + outline], fill=(0, 0, 0))
        d.rectangle([x0, y0, x1, y1], fill=(255, 255, 255))
        if bar_label:
            text = bar_text(bar_um)
            left, top, right, bottom = d.textbbox((0, 0), text, font=font, stroke_width=outline)
            tx = min((x0 + x1) / 2 - (right - left) / 2, w - margin - (right - left)) - left
            d.text((tx, y0 - bottom - outline - max(2, fs // 5)), text, **style)
    return np.asarray(pil)


def pad_even(rgb: np.ndarray) -> np.ndarray:
    h, w = rgb.shape[:2]
    return np.pad(rgb, ((0, h % 2), (0, w % 2), (0, 0))) if (h % 2 or w % 2) else rgb


def prepare_frame(rgb: np.ndarray, factor: float, smooth: bool, um_per_px: Optional[float], stamp: str,
                  bar_um: Optional[float], bar_label: bool = True) -> np.ndarray:
    """One finished frame: enlarge first, then draw (so text and bar are sharp at the output size). `um_per_px` is the
    pixel size of the INPUT image."""
    big = upscale(rgb, factor, smooth)
    out_um = um_per_px / (big.shape[1] / rgb.shape[1]) if um_per_px else None
    return pad_even(annotate(big, out_um, stamp, bar_um, bar_label))


# ----------------------------
# MP4 through ffmpeg
# ----------------------------

_FFMPEG: list = []   # cache of find_ffmpeg: [result]


def _env_for(exe: str) -> dict:
    """A conda ffmpeg needs its environment's DLL folders on PATH."""
    d = os.path.dirname(exe)
    extra = [d]
    if os.path.basename(d).lower() == "bin" and os.path.basename(os.path.dirname(d)).lower() == "library":
        extra.append(os.path.dirname(os.path.dirname(d)))
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join(extra + [env.get("PATH", "")])
    return env


def _candidates():
    if os.environ.get("ZEISS_FFMPEG"):
        yield os.environ["ZEISS_FFMPEG"]
    if shutil.which("ffmpeg"):
        yield shutil.which("ffmpeg")
    prefixes = [sys.prefix]
    parent = os.path.dirname(sys.prefix)
    if os.path.basename(parent).lower() == "envs":
        prefixes += sorted(glob.glob(os.path.join(parent, "*")))
    # self-contained binaries (imageio-ffmpeg) first, then conda ffmpeg programs
    for p in prefixes:
        yield from sorted(glob.glob(os.path.join(p, "Lib", "site-packages", "imageio_ffmpeg", "binaries", "ffmpeg*.exe")))
    for p in prefixes:
        exe = os.path.join(p, "Library", "bin", "ffmpeg.exe")
        if os.path.isfile(exe):
            yield exe


def find_ffmpeg() -> Optional[str]:
    """Path of an ffmpeg with the libx264 encoder, or None. Searched: %ZEISS_FFMPEG%, PATH, this and the other conda
    environments (their programs are only run, never changed)."""
    if _FFMPEG:
        return _FFMPEG[0]
    for exe in _candidates():
        try:
            r = subprocess.run([exe, "-hide_banner", "-encoders"], capture_output=True, env=_env_for(exe), timeout=30,
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        except (OSError, subprocess.TimeoutExpired):
            continue
        if r.returncode == 0 and b"libx264" in r.stdout:
            _FFMPEG.append(exe)
            return exe
    return None


class Mp4Writer:
    """H.264 (yuv420p, BT.709, crf 16: visually lossless for most images, plays in PowerPoint) from RGB uint8 frames.
    Writes `<path>.part.mp4` and renames it on `close()`; `abort()` removes it."""

    def __init__(self, path: str, width: int, height: int, fps: float, comment: str = "", crf: int = 16):
        exe = find_ffmpeg()
        if exe is None:
            raise RuntimeError("no ffmpeg with libx264 found (set ZEISS_FFMPEG, or save as TIFF series)")
        self.exe, self.path, self.size = exe, path, (height, width, 3)
        self.part = path + ".part.mp4"
        self._log = tempfile.TemporaryFile()
        cmd = [exe, "-y", "-hide_banner", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
               "-s", f"{width}x{height}", "-r", f"{fps:g}", "-i", "-", "-an",
               "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p",
               "-c:v", "libx264", "-preset", "slow", "-crf", str(crf),
               "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709",
               "-movflags", "+faststart", "-metadata", f"comment={comment}", self.part]
        self.proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=self._log,
                                     env=_env_for(exe), creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

    def _error(self) -> str:
        self._log.seek(0)
        return self._log.read().decode("utf-8", "replace").strip()[-600:]

    def write(self, frame: np.ndarray) -> None:
        if frame.shape != self.size or frame.dtype != np.uint8:
            raise ValueError(f"frame is {frame.shape} {frame.dtype}, the video is {self.size} uint8")
        try:
            self.proc.stdin.write(np.ascontiguousarray(frame).tobytes())
        except OSError as e:
            self.proc.wait()
            raise RuntimeError(f"ffmpeg stopped: {self._error() or e}") from e

    def close(self) -> None:
        self.proc.stdin.close()
        code = self.proc.wait()
        if code != 0:
            msg = self._error()
            self.abort()
            raise RuntimeError(f"ffmpeg failed (code {code}): {msg}")
        self._log.close()
        os.replace(self.part, self.path)

    def abort(self) -> None:
        if self.proc.poll() is None:
            self.proc.kill()
            self.proc.wait()
        try:
            self.proc.stdin.close()
        except OSError:
            pass
        self._log.close()
        if os.path.isfile(self.part):
            os.remove(self.part)


def write_tiff_series(path: str, frames: Iterable[np.ndarray], n: int, shape: Tuple[int, int],
                      um_per_px: Optional[float], interval_s: Optional[float], fps: float, info: str) -> None:
    """Lossless ImageJ hyperstack (T, Y, X, RGB), written frame by frame; Fiji reads pixel size, interval and fps.
    Written to `<path>.part` and renamed when complete."""
    import tifffile
    h, w = shape
    meta = {"axes": "TYXS", "unit": "micron" if um_per_px else "pixel", "fps": float(fps), "Info": info}
    if interval_s:
        meta.update(finterval=float(interval_s), tunit="s")
    kw = {"resolution": (1.0 / um_per_px, 1.0 / um_per_px)} if um_per_px else {}
    part = path + ".part"
    try:
        tifffile.imwrite(part, (f for f in frames), shape=(n, h, w, 3), dtype=np.uint8, imagej=True,
                         photometric="rgb", metadata=meta, **kw)
        os.replace(part, path)
    finally:
        if os.path.isfile(part):
            os.remove(part)
