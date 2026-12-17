"""'clean' (haze removal) in the Ortho view (2026-11-29, user: "can we apply clean pretty also for the ortho").

Rule: every XY plane is cleaned with the browser's own clean_planes (filters in XY, where pixels are square), XY is such a
plane and XZ / YZ are CUT from the cleaned planes; the sections are never filtered as pictures. On screen the planes are
first block-averaged to the display step (as the single image does) and kept in memory, so moving the cuts is immediate.
Zoomed in, the region shown (plus a margin) is cleaned at the zoom's resolution and kept separately from the whole
field's planes, so going back (r) is immediate. A PNG export (step 1) cleans at full resolution, one plane at a time. With MIP, XY = the in-focus maximum projection as in
the single image, then cleaned. Display only.

The same file lies in the CQ1 viewer, VisiView viewer (both use build) and Zeiss LSM viewer (OrthoClean and
signature only). Since 2026-11-30 all three browsers smooth per channel (settings.pre_smooth, sb.smooth_plane).
"""
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np

THREADS = 8


def signature(*parts, settings=None) -> tuple:
    """What the kept cleaned planes belong to (the per-channel sigma / smoothing / skip attributes are not in repr(settings))."""
    return parts + (repr(settings), repr(sorted((getattr(settings, "sigma_ch", None) or {}).items())),
                    repr(sorted((getattr(settings, "pre_smooth", None) or {}).items())),
                    repr(sorted(getattr(settings, "skip_ch", None) or ())))


class OrthoClean:
    """The cleaned planes of ONE picture state. volume() computes them once; a second request for the same state waits and
    gets them; a request for another state makes a running computation stop."""

    def __init__(self):
        self._lock = threading.Lock()
        self._wanted = None
        self.sig = None
        self._vol = None
        self.mips = {}          # cleaned MIP planes of the kept state
        self._zoomed = None     # second keeper for a zoomed region

    def zoomed(self) -> "OrthoClean":
        """The keeper of the zoomed region's planes (the whole field's stay, so that zooming out is immediate)."""
        if self._zoomed is None:
            self._zoomed = OrthoClean()
        return self._zoomed

    def clear(self) -> None:
        """Free the kept planes (clean unticked, other view, other folder); a running computation stops."""
        self._wanted = None
        self.sig, self._vol, self.mips = None, None, {}
        if self._zoomed is not None:
            self._zoomed.clear()

    def has(self, sig) -> bool:
        return self.sig == sig

    def volume(self, sig, pages: dict, make):
        """{channel: [make(channel, plane) for every plane]} or None when another state was asked for meanwhile."""
        self._wanted = sig
        with self._lock:
            if self.sig == sig:
                return self._vol
            if self._wanted != sig:
                return None
            self.sig, self._vol, self.mips = None, None, {}   # free the previous one first
            jobs = [(c, z) for c in pages for z in range(len(pages[c]))]

            def one(job):
                return None if self._wanted != sig else make(job[0], pages[job[0]][job[1]])

            with ThreadPoolExecutor(THREADS) as ex:
                done = list(ex.map(one, jobs))
            if any(a is None for a in done) or self._wanted != sig:
                return None
            vol = {c: [] for c in pages}
            for (c, _z), a in zip(jobs, done):
                vol[c].append(a)
            self.sig, self._vol = sig, vol
            return vol


def stream_sections(pages: dict, make, x: int, y: int, half: int, zi: int):
    """Full-resolution export: clean plane by plane and keep only the cut rows / columns (and the XY plane zi).
    -> ({c: xz (n_z, W)}, {c: yz (H, n_z)}, {c: plane zi or None})"""
    xz, yz, keep = {}, {}, {}
    for c, planes in pages.items():
        h, w = planes[0].shape
        y0, y1 = max(0, y - half), min(h, y + half + 1)
        x0, x1 = max(0, x - half), min(w, x + half + 1)

        def one(z, c=c, planes=planes):
            a = make(c, planes[z])
            return a[y0:y1].max(axis=0), a[:, x0:x1].max(axis=1), (a if z == zi else None)

        with ThreadPoolExecutor(THREADS) as ex:
            res = list(ex.map(one, range(len(planes))))
        xz[c] = np.stack([r[0] for r in res])
        yz[c] = np.stack([r[1] for r in res], axis=1)
        keep[c] = next((r[2] for r in res if r[2] is not None), None)
    return xz, yz, keep


def build(app, sb, key, t, chans, cdict, colors, plow, phigh, rng, tones, bfs, mip, zi, x, y, half, pages, n_z, step,
          disp_px, gen, box, settings):
    """The 'clean' branch of the browser's _ortho_build (`app` = the browser, `sb` = its stack_browser module).
    step 1 = PNG export. box = zoomed XY region (x0, y0, x1, y1) full-res px, None = whole image. Zoomed in far enough
    that the view shows more detail than the whole field, only the region (plus a margin of three haze radii, so the
    picture equals that of a whole-plane cleaning) is cleaned, at the zoom's own resolution; the cuts are then kept inside
    the region. -> (rgb, layout, note, um per display px) or None if superseded."""
    H, W = pages[chans[0]][0].shape
    z_info = app._ortho_z(key)
    ratio, z_note = z_info[0], z_info[1]
    px = (z_info[2] if len(z_info) > 2 else None) or (app.voxel[2] if app.voxel else None)
    export = step == 1

    def display_step(size):
        return max(1, int(round((size + n_z * ratio + sb.ORTHO_GAP) / (sb.DISPLAY_OVERSAMPLE * max(400, disp_px or 900)))))

    full_s = display_step(max(H, W))
    bx0, by0, bx1, by1 = box if box else (0, 0, W, H)
    bx0, by0 = max(0, int(bx0)), max(0, int(by0))
    bx1, by1 = min(W, max(int(bx1), bx0 + 1)), min(H, max(int(by1), by0 + 1))
    zoom_s = 1 if export else (min(full_s, display_step(max(bx1 - bx0, by1 - by0))) if box else full_s)
    region = bool(box) and (export or zoom_s < full_s)   # clean the region itself (else: crop the whole-field planes)
    s = zoom_s if (region or export) else full_s
    um_s = px * s if px else None
    bx0, by0 = bx0 // s * s, by0 // s * s                 # on the display grid
    bx1, by1 = min(W, max(bx1, bx0 + s)), min(H, max(by1, by0 + s))
    nh, nw = max(1, (by1 - by0) // s), max(1, (bx1 - bx0) // s)
    bx1, by1 = bx0 + nw * s, by0 + nh * s
    moved = False
    if region:
        grid = 4 * s                                      # the haze removal block-averages 4 x 4 displayed px
        # reach of pretty.subtract_background: the opening (2 radii) plus the smoothing of the background (1 more radius)
        # and a few blocks (2026-11-29: a margin of 2 radii left 7 % of pixels differing from a whole-plane cleaning)
        margin = (int(np.ceil(3 * settings.bg_um / px / grid)) + 4 if px else 4) * grid
        smooth_reach = 3 * max((getattr(settings, "pre_smooth", None) or {}).values(), default=0)   # per-channel smoothing
        margin += int(np.ceil(smooth_reach / grid)) * grid
        ax0, ay0 = max(0, (bx0 - margin) // grid * grid), max(0, (by0 - margin) // grid * grid)
        ax1, ay1 = min(W, -(-(bx1 + margin) // grid) * grid), min(H, -(-(by1 + margin) // grid) * grid)
        ox, oy = (bx0 - ax0) // s, (by0 - ay0) // s
        cx, cy = min(max(x, bx0), bx1 - 1), min(max(y, by0), by1 - 1)   # cuts stay inside the area shown
        moved, x, y = (cx, cy) != (x, y), cx, cy

    def make(c, plane):
        part = plane[ay0:ay1, ax0:ax1] if region else plane
        sigma = (getattr(settings, "pre_smooth", None) or {}).get(c)
        if sigma:                                          # CQ1: per-channel smoothing, before block-averaging and cleaning
            part = sb.smooth_plane(part, sigma)
        small = sb.tile_scan.downsample(part, s) if s > 1 else part.astype(np.float32)
        out = sb.clean_planes({c: small}, um_s, settings)[c]
        return out[oy:oy + nh, ox:ox + nw].copy() if region else out

    # the planes `make` returns cover the region, or the whole field (then rows / cols cut the shown part out)
    rows = slice(0, nh) if region else slice(by0 // s, by0 // s + nh)
    cols = slice(0, nw) if region else slice(bx0 // s, bx0 // s + nw)
    x_in, y_in = ((x - bx0, y - by0) if region else (x, y))
    mine = {c: pages[c] for c in chans}
    sig, keeper = None, None
    if export:
        xz, yz, planes_z = stream_sections(mine, make, x_in, y_in, half, zi)
    else:
        keeper = app._ortho_cleaner.zoomed() if region else app._ortho_cleaner
        sig = signature(app._loaded_path, key, t, tuple(chans), s, (bx0, by0, bx1, by1) if region else None,
                        settings=settings)
        vol = keeper.volume(sig, mine, make)
        if vol is None:
            return None
        h, w = vol[chans[0]][0].shape
        xs, ys = min(x_in // s, w - 1), min(y_in // s, h - 1)
        xz, yz, planes_z = {}, {}, {}
        for c in chans:
            xz[c], yz[c] = sb.ortho_sections(vol[c], xs, ys, int(round(half / s)))
            planes_z[c] = vol[c][zi] if zi < len(vol[c]) else None
    if gen is not None and gen != app._gen:
        return None
    short = []
    for c in chans:
        a, b = xz[c], yz[c]
        if a.shape[0] < n_z:    # this channel's stack ends earlier: its missing planes are blank (as in the Z view)
            short.append(c)
            a = np.concatenate([a, np.zeros((n_z - a.shape[0], a.shape[1]), a.dtype)])
            b = np.concatenate([b, np.zeros((b.shape[0], n_z - b.shape[1]), b.dtype)], axis=1)
        xz[c], yz[c] = a[:, cols], b[rows, :]
    xy, focus = {}, None
    if mip:
        n = getattr(settings, "focus_planes", 0)
        focus = app._focus_planes(key, t, chans, cdict, n, gen) if n > 0 else None
    for c in chans:
        if mip:
            mkey = (sig, c, focus[1] if focus else None)
            kept = None if keeper is None else keeper.mips.get(mkey)
            if kept is None:
                raw = focus[0][c] if focus and c in focus[0] else app._mip_plane(key, t, c, cdict[c])
                kept = make(c, raw)
                if keeper is not None:
                    keeper.mips[mkey] = kept
            a = kept
        else:
            a = planes_z[c]
        blank = (yz[chans[0]].shape[0], xz[chans[0]].shape[1])          # a channel without this Z plane
        xy[c] = a[rows, cols] if a is not None else np.zeros(blank, np.float32)
    if gen is not None and gen != app._gen:
        return None
    rgb, lay = sb.ortho_figure(xy, xz, yz, chans, colors, plow, phigh, rng, tones, bfs, 1, ratio / s, sb.T["image_bg"])
    lay.update(x=x, y=y, z=zi, half=half, H=H, W=W, key=key, mip=mip, shape=rgb.shape[:2], ox=bx0, oy=by0,
               box=(bx0, by0, bx1, by1) if box else None, step=s)
    band = 2 * half + 1
    xy_txt = f"Z {zi + 1}/{n_z}"
    if mip:
        xy_txt = f"MIP of in-focus Z {focus[1][0]}-{focus[1][1]}" if focus else "MIP"
    note = (f"ORTHO  XY {xy_txt}  |  XZ at y={y} (green)  |  YZ at x={x} (red)  |  "
            + ("" if mip else f"blue = Z {zi + 1}  |  ") + f"thickness {band} px" + (" (MIP over the band)" if band > 1 else "")
            + (f"  |  zoom: x {bx0}-{bx1}, y {by0}-{by1} (r = whole image)" if box else "")
            + ("  |  cuts moved into the zoomed area" if moved else "")
            + f"  |  clean: XY planes cleaned, XZ / YZ cut from them" + (" (zoomed area at its own resolution)" if region else "")
            + ("" if px else "; pixel size unknown: haze NOT removed")
            + f"  |  {z_note}"
            + (f"  |  C{', C'.join(map(str, short))}: shorter stack, missing planes blank" if short else ""))
    return rgb, lay, note, um_s
