# For developers

[Back to the README](../README.md)

## Code map

| File | Role |
|---|---|
| `stack_browser.py` | the main window (port of the CQ1 viewer's window) |
| `lsm_data.py` | reading ZEN data in zips or folders: dataset list, LSM / CZI / TIFF headers (read from the zip stream where the format allows it), laser per channel, stains from names, ZEN tile positions, the drawn LSM vector overlay, whole-file RAM cache, thumbnails, stitch placements. No GUI imports. Same `Index` / `PlaneCache` interface as `cq1_data.py` of the CQ1 viewer |
| `closeups.py` | close-ups on their overview: drawn rectangles + labels (`markup_boxes`), overview ↔ close-up links of a folder (`folder_links`, rules in its header), the montage (`make_montage`), image-matching guesses (`locate_v2`; unconfirmed) |
| `tile_scan.py` | stitching (stored positions, then measured placement per join, middle blend, optional even tiles) |
| `name_channels.py` | stains from file / folder names (`stains_from_name`) |
| `ortho_clean.py`, `pretty.py` | 'clean' in the Ortho view; the clean display (vendored from the cq1map library) |
| `video_export.py`, `montage_frames.py` | videos, montage CSV |
| `ui_layout.py`, `app_icon.py`, `assets\` | window style and icon |

Dataset spec: `"<zip>::<folder inside it>"` or a plain folder. Plane reference: `"<zip or folder>::<member> [plane <n>]"`
with `n = ((m * nT + t) * nZ + z) * nC + c` (all 0-based, `c` = stored channel, `m` = tile). Index:
`{(well, field): {T: {C: [(Z, ref), ...]}}}` with well = 1 (one folder), field = one file (or one tile of a ZEN tile file),
C = laser slot (C1 405, C2 488, C3 561, C4 633, C5-C8 laser not known, C9 transmitted light, C11-C13 RGB).

## Laser per channel ("track rule", `lsm_data.laser_assignment`)

ZEN stores the channels of an LSM in acquisition order, which differs between files, and the channel's emission window
alone does not identify its laser (spectral `ChS` channels of a 633 + 405 track can sit at 553-583 nm). So, per scan
track: every fluorescence channel gets a different laser of **its own track** that lies below the start of its window;
exactly one such assignment = that one; several = the one with the smallest total gap if it is unique; else "laser ?"
with the reason. An empty window = transmitted light. Stored wavelengths are rounded to the nearest of 405 / 488 / 561 /
633. CZI files: the same rule from the channel name (`-T<n>`), detection range and the light sources of the track
(`czi_channels`, `czi_assignment`), else the excitation entry.

LSM fields used (via tifffile's `lsm_metadata`): `ScanInformation/Tracks/IlluminationChannels` (laser wavelength,
acquire flag), `ChannelWavelength` (emission window), `ChannelColors` (names `ChS1-T1` …, ZEN colours), `VoxelSizeX/Z`,
`TilePositions`, `Objective`, notes. Drawn shapes: the vector overlay at `OffsetVectorOverlay` of `CZ_LSMINFO`
(`lsm_data.parse_overlay`, own implementation after Bio-Formats' `ZeissLSMReader.parseOverlays`).

## Test

```
python tests/test_synthetic.py
```

Writes made-up ZEN TIFF exports (an ImageJ Z stack with 3 channels and a pixel size, an RGB export) twice, as a folder and
as a zip, into a temporary folder, and checks:
1. both are listed and every plane is read back unchanged, the RGB export is recognised, the pixel size is read;
2. stains from names (the examples in `name_channels.py`);
3. the window icon and the vendored `pretty.py` are the ones in this repository;
4. (with a display) the window opens the zip and switches MIP, channels, Ortho, all images, single, clean and the next file
   without an error. Windows are placed off-screen.

Ends with `synthetic test ok`. **Not covered by this test:** `.lsm` and `.czi` files (Python has no writer for either
format), so the laser rule, ZEN tile files and the drawn close-up rectangles are not exercised here; they were checked on
real files before publishing (identical planes, laser texts, pixel sizes and close-up links as the in-house version).
