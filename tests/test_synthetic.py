"""Smoke test on made-up ZEN TIFF exports (no real data needed).

    python tests/test_synthetic.py

Writes, into a temporary folder, one image folder `acq1` with
  - a Z stack saved from ZEN as ImageJ TIFF, `sample1 63x GFAP 488 NF 633 CNP 546.tif` (5 Z, 3 channels, 0.2 um/px),
  - an RGB display export `sample1 63x RGB.tif` (8-bit, 3 samples),
once as plain files and once inside `data.zip`. Then checks:
  1. both copies are listed and every plane is read back unchanged; the RGB export is recognised as such; pixel size;
  2. stains are read from the file name (name_channels.stains_from_name, the examples of its docstring);
  3. the window icon and the vendored pretty.py are the ones in this repository;
  4. (if a display is available) the window opens the zip, shows an image, switches MIP, channels, Ortho, all images,
     single, 'clean' and the next file without an error, and closes. Windows are placed off-screen.
NOT covered here: .lsm and .czi files (no writer for either format exists in Python; tifffile and czifile only read them),
so the laser-per-channel rule, ZEN tile files and the drawn close-up rectangles are not tested by this script.
Nothing is written outside the temporary folder (ZEISS_LOCAL_CACHE=off). Ends with "synthetic test ok".
"""
import os
import re
import shutil
import sys
import tempfile
import time
import zipfile

os.environ["ZEISS_LOCAL_CACHE"] = "off"
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)

import numpy as np  # noqa: E402
import tifffile  # noqa: E402

SIZE, N_Z, N_C, PX = 96, 5, 3, 0.2
FOLDER = "acq1"
STACK = "sample1 63x GFAP 488 NF 633 CNP 546.tif"
RGB = "sample1 63x RGB.tif"


def _stack():
    rng = np.random.default_rng(1)
    yy, xx = np.mgrid[:SIZE, :SIZE]
    a = np.zeros((N_Z, N_C, SIZE, SIZE), np.uint16)
    for z in range(N_Z):
        for c in range(N_C):
            blob = np.exp(-((yy - 30 - 5 * z) ** 2 + (xx - 25 - 15 * c) ** 2) / 80.0)
            a[z, c] = (200 + 100 * c + 3000 * blob + rng.normal(0, 20, blob.shape)).clip(0, 65535)
    return a


def make_folder(root):
    """-> {basename: array as written} of every .tif written into root/acq1."""
    d = os.path.join(root, FOLDER)
    os.makedirs(d)
    st = _stack()
    tifffile.imwrite(os.path.join(d, STACK), st, imagej=True, resolution=(1 / PX, 1 / PX),
                     metadata={"axes": "ZCYX", "unit": "micron", "spacing": 0.5})   # ZEN writes unit=micron
    rgb = np.zeros((SIZE, SIZE, 3), np.uint8)
    rgb[..., 0] = np.arange(SIZE, dtype=np.uint8)[None, :]
    rgb[..., 1] = np.arange(SIZE, dtype=np.uint8)[:, None]
    rgb[20:40, 20:40, 2] = 200
    tifffile.imwrite(os.path.join(d, RGB), rgb, photometric="rgb")
    with open(os.path.join(d, "notes.txt"), "w", encoding="utf-8") as f:
        f.write("made-up test folder\n")
    return {STACK: st, RGB: rgb}


def make_zip(root, zpath):
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(os.listdir(os.path.join(root, FOLDER))):
            zf.write(os.path.join(root, FOLDER, f), f"{FOLDER}/{f}")


def check_data_layer(source, written):
    import lsm_data as fd
    listed = [spec for spec, _ in fd.list_datasets(source) if spec]
    assert len(listed) == 1, listed
    spec = listed[0]
    index, ch_names, _sources, _mode, _proj = fd.build_source(spec)
    assert len(index) == 2, sorted(index)   # one field per file
    n, kinds = 0, set()
    for key, tdict in index.items():
        ki = fd.key_info(spec, key)
        kinds.add(ki.kind)
        for t, cdict in tdict.items():
            for c, zlist in cdict.items():
                for z, ref in zlist:
                    _src, member, flat = fd.parse_ref(ref)   # flat = ((m * nT + t) * nZ + z) * nC + c, 0-based
                    a = fd._read_plane(ref)
                    w = written[os.path.basename(member)]
                    if w.ndim == 3:          # RGB export: one plane per sample, nZ = 1
                        assert np.array_equal(a, w[..., flat % 3]), ref
                    else:                    # stack ZCYX
                        assert np.array_equal(a, w[(flat // N_C) % N_Z, flat % N_C]), ref
                        assert ki.voxel and abs(ki.voxel[2] - PX) < 1e-3, (key, ki.voxel)
                    n += 1
    assert n == N_Z * N_C + 3, (n, N_Z * N_C + 3)
    assert "RGB export" in kinds and "stack" in kinds, kinds
    print(f"data layer ok ({'zip' if source.endswith('.zip') else 'folder'}): {n} planes, kinds {sorted(kinds)}, "
          f"channels {sorted(ch_names.values())}")
    return spec


def check_names():
    import name_channels as nc
    assert nc.stains_from_name("63x GFAP 488 NF 633 CNP 546 1")[0] == {488: "GFAP", 633: "NF", 561: "CNP"}
    assert nc.stains_from_name("d30 NF488 O1 633 Olig2 546 40x 2")[0] == {488: "NF", 633: "O1", 561: "OLIG2"}
    assert nc.stains_from_name("1_500 iba1 633 s100b 546 10x")[0] == {633: "IBA1", 561: "S100B"}
    assert nc.stains_from_name("2 CNP NF OLIG2")[0] == {}
    print("stains from names ok")


def check_repo_files():
    import pretty
    assert os.path.normcase(os.path.dirname(os.path.abspath(pretty.__file__))) == os.path.normcase(REPO), pretty.__file__
    import app_icon
    with open(os.path.join(REPO, "assets", "logo_32.png"), "rb") as f:
        assert app_icon.png_bytes(32) == f.read(), "window icon is not assets/logo_32.png"
    print("vendored pretty.py + icon ok")


def check_window(spec):
    import tkinter as tk
    try:
        root = tk.Tk()
    except tk.TclError as e:
        print("no display, window test skipped:", e)
        return
    geometry = tk.Wm.wm_geometry

    def away(self, new=None):   # every window off-screen
        if new is None:
            return geometry(self)
        return geometry(self, re.sub(r"[+-]-?\d+[+-]-?\d+$", "", new) + "+4000+4000")
    tk.Wm.wm_geometry = tk.Wm.geometry = away
    root.geometry("+4000+4000")

    import stack_browser as sb
    assert not hasattr(sb.StackBrowser, "_open_napari") and not hasattr(sb.StackBrowser, "_open_cq1map")
    errors = []
    root.report_callback_exception = lambda *a: errors.append(a)
    app = sb.StackBrowser(root, spec)

    def pump(timeout=60):
        t0 = time.time()
        while time.time() - t0 < timeout:
            root.update()
            if getattr(app, "_im", None) is not None and "oading" not in app.status_var.get():
                return
            time.sleep(0.02)
        raise SystemExit(f"timeout, status: {app.status_var.get()}")

    pump()
    steps = [("MIP", lambda: (app.mip_var.set(True), app._render())),
             ("channels", lambda: app._set_view("channels")),
             ("Ortho", lambda: (app.mip_var.set(False), app._set_view("ortho"))),
             ("all images", lambda: app._set_view("all")),
             ("single", lambda: app._set_view("single")),
             ("clean", lambda: (app.clean_var.set(True), app._render())),
             ("next file", lambda: app._step_list(1))]
    for label, action in steps:
        action()
        pump()
        print(f"  {label:12} | {app.status_var.get()[:100]}")
    root.destroy()
    assert not errors, errors
    print("window ok")


def main():
    tmp = tempfile.mkdtemp(prefix="zeiss_lsm_viewer_test_")
    try:
        folder_root = os.path.join(tmp, "unzipped")
        written = make_folder(folder_root)
        zpath = os.path.join(tmp, "data.zip")
        make_zip(folder_root, zpath)
        check_repo_files()
        check_names()
        check_data_layer(folder_root, written)
        spec = check_data_layer(zpath, written)
        check_window(spec)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("synthetic test ok")


if __name__ == "__main__":
    main()
