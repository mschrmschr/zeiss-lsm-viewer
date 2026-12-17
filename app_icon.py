# file: app_icon.py
"""Window icon of the CQ1 Stack Browsers, generated in code (no image file): three overlapping channel-coloured discs
(blue, magenta, cyan, blended additively like the viewer does) on a dark rounded square. Only numpy + the standard
library, so tkinter (PhotoImage) and Qt (QPixmap.loadFromData) can both use `png_bytes()`."""
import os
import struct
import zlib

import numpy as np


_ASSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets")


def png_bytes(size: int = 64) -> bytes:
    """RGBA PNG of the window icon at (about) `size` px: the microscope logo (assets\\logo_<n>.png):
    the smallest rendered size >= `size`, else the largest. Falls back to the generated discs below
    if the assets are missing."""
    try:
        sizes = sorted(int(f[5:-4]) for f in os.listdir(_ASSETS) if f.startswith("logo_") and f.endswith(".png"))
        pick = next((s for s in sizes if s >= size), sizes[-1])
        with open(os.path.join(_ASSETS, f"logo_{pick}.png"), "rb") as fh:
            return fh.read()
    except Exception:
        return _generated_png(size)


def _generated_png(size: int = 64) -> bytes:
    """Fallback icon: three overlapping channel-coloured discs, generated in code."""
    y, x = np.mgrid[0:size, 0:size].astype(np.float32)
    x, y = (x + 0.5) / size, (y + 0.5) / size
    # rounded-square background
    r = 0.18
    dx, dy = np.maximum(np.abs(x - 0.5) - (0.5 - r), 0), np.maximum(np.abs(y - 0.5) - (0.5 - r), 0)
    alpha = np.clip((r - np.hypot(dx, dy)) * size + 0.5, 0, 1)
    rgb = np.zeros((size, size, 3), np.float32) + np.array([0.055, 0.055, 0.075], np.float32)
    rad = 0.255
    for (cx, cy), col in (((0.37, 0.40), (0.25, 0.45, 1.00)),     # blue
                          ((0.63, 0.40), (1.00, 0.20, 0.95)),     # magenta
                          ((0.50, 0.64), (0.10, 0.95, 1.00))):    # cyan
        m = np.clip((rad - np.hypot(x - cx, y - cy)) * size + 0.5, 0, 1)[..., None] * 0.9
        rgb = rgb + m * np.array(col, np.float32)                  # additive, like the channel blending
    rgba = np.dstack([np.clip(rgb, 0, 1), alpha])
    raw = b"".join(b"\x00" + (rgba[i] * 255 + 0.5).astype(np.uint8).tobytes() for i in range(size))

    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", size, size, 8, 6, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))
