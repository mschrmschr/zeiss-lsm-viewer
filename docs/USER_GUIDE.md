# Zeiss LSM viewer: user guide

[Back to the README](../README.md)

Look through Zeiss confocal data saved by ZEN (`.lsm`, `.czi`, ZEN `.tif` exports) **without extracting anything**: zips
are read in place, plain folders directly. Raw data are only read.

## Contents

1. [Quick start](#1-quick-start)
2. [Opening data](#2-opening-data)
3. [The window](#3-the-window)
4. [Keys and mouse](#4-keys-and-mouse)
5. [Looking at images](#5-looking-at-images)
6. [Channels: laser, stain, colour](#6-channels-laser-stain-colour)
7. [Contrast, tone, smoothing and clean](#7-contrast-tone-smoothing-and-clean)
8. [Views: channels, all images, stitched tile scan](#8-views-channels-all-images-stitched-tile-scan)
9. [Orthogonal view](#9-orthogonal-view)
10. [Close-ups on their overview](#10-close-ups-on-their-overview)
11. [Close-up montage](#11-close-up-montage)
12. [Notes panel](#12-notes-panel)
13. [Marks](#13-marks)
14. [Crop picker](#14-crop-picker)
15. [Montage frames](#15-montage-frames)
16. [Saving PNG or TIFF](#16-saving-png-or-tiff)
17. [Incomplete files](#17-incomplete-files)
18. [Files it writes](#18-files-it-writes)
19. [Settings](#19-settings)
20. [If something looks wrong](#20-if-something-looks-wrong)
21. [Limits](#21-limits)

## 1. Quick start

1. Double-click `start_viewer.bat` and choose a folder with zips or with image folders.
2. In the folder list, double-click a folder.
3. **Click the image once**, so that the keys work.
4. ↑ / ↓ = other file, ← / → = other Z plane, **Space** = maximum projection (MIP) on / off, mouse wheel = zoom,
   **r** = whole image.
5. Tick channel boxes at the top right to show them together; press **a** for automatic contrast.

## 2. Opening data

| Way | What to do |
|---|---|
| folder list at start | double-click a line, or select it and press Return. It lists every folder with `.lsm` / `.czi` / `.tif` files in the chosen place: inside every zip of a folder, or plain folders |
| **Other folder...** (left) | the same list again (of `ZEISS_DATA_ROOT` if set, else it asks for a folder) |
| **Browse...** (top) | pick a zip file, then a folder inside it |
| path field (top) + **Load** | type or paste a *folder spec*: `<zip>::<folder inside the zip>`, a plain folder path, or a zip / a folder of zips (then the list opens) |
| command line | `start_viewer.bat "<folder spec>"` or `python stack_browser.py "<folder spec>"` |

Example of a folder spec: `<path of the zip>\stainings.zip::stainings/sample1/63x` (the part after `::` is the folder
inside the zip, with `/`).

Opening another folder, or closing the window, asks first whether to save unsaved marks, crop boxes and montage frames.

## 3. The window

```
 Dataset (zip::folder): [ path .............................................. ] [Browse...] [Load]
+----------------------+------------------------------------------------+-----------------------------+
| Fields (* = marked)  |  [notes text, when switched on]                | Channels                    |
|  file list           |                                                |  row: chip, smooth σ px     |
| Mark and crop        |                    image                       |  grey panels, merge panel   |
|  Mark, Save marks    |                                                | Brightness and contrast     |
|  Pick crops ...      |                                                |  low %, high %, Auto, lock  |
| Montage and export   +------------------------------------------------+  Min/Max/γ, γ               |
|  Montage frame ...   | View: Single, Channels, Ortho (y), All images, | Image enhancement           |
|  Save PNG, video     |       Stitched; cut px; Notes (d)              |  clean, haze size           |
| Open                 | Z and time: MIP over Z, Z, T, Play, fps, loop  |  scale bar, even tiles,     |
|  Other folder...     |                                                |  time stamp                 |
+----------------------+------------------------------------------------+-----------------------------+
 status line
```

**The file list**: one line per file in name order (upper / lower case ignored). A ZEN tile file has one line per tile.

| Tag | What it is |
|---|---|
| `[stack]` | a Z stack (raw data) |
| `[image]` | one plane (raw data) |
| `[MIP export]` | a maximum projection saved in ZEN. The viewer makes its own MIP from the stack, so you rarely need these |
| `[mosaic]` | a tile scan stitched in ZEN |
| `[tiles]` | the raw tiles of a ZEN tile scan (`tile 3/6`); `s` stitches them |
| `[RGB export]` | a coloured picture saved from ZEN (8-bit RGB `.tif`): **a display copy, not raw data** |
| `[CZI]` | a ZEN `.czi` file |
| `[cannot be read]` | a broken file |

`*` in front of a line = marked; `(2)` after it = two marked views of it.

**While another image loads:** if the next file, view or the all-images sheet is not drawn after a quarter second, the old
picture disappears and "Loading ... please wait" is shown, with the name. Clicks, marks and crop boxes do nothing until
the new picture is there. If the read fails, the previous picture comes back and the status line says `ERROR: ...`.

**The status line** shows, for what is on screen: the file, T and Z (or MIP), each shown channel's laser and stain with
their sources, warnings (incomplete file, 8-bit / 16-bit lock, short stack), contrast lock, clean and tone, memory use,
number of marks, and the file's role among overview and close-ups.

## 4. Keys and mouse

Click the image first.

| Key / mouse | Action |
|---|---|
| ↑ / ↓ | previous / next file (tile) |
| ← / →, or Ctrl + wheel | Z −1 / +1 |
| PgUp / PgDn | T −1 / +1 (files with several time points) |
| Space | single plane ↔ MIP over Z |
| z / t | play / stop through Z (switches MIP off) / through T |
| mouse wheel | zoom at the pointer (Ortho view: zoom the XY area) |
| drag | move the zoomed image (left button when zoomed in; right or middle button always) |
| r | whole image again |
| a | auto contrast from what is on screen ([section 7](#7-contrast-tone-smoothing-and-clean)), and lock it |
| g | channels view on / off |
| o | all images of the folder on / off |
| s | stitched tile scan on / off |
| v | next view: single → channels → all images → stitched (not Ortho) |
| y | Ortho view on / off |
| click a yellow box | open that close-up |
| b | close-up boxes on / off |
| w | close-up → its overview, and back |
| x | save the close-up montage |
| m | mark / unmark what is on screen |
| c / u | crop mode on / off, undo the last box |
| k / j | keep / remove a montage frame, undo the last one |
| d | notes panel on / off |
| e | save PNG or TIFF (Ortho view: the three panels) |
| f | save a video of a time course |

## 5. Looking at images

- A folder opens on the **middle Z plane** of its first file, MIP off, with the first channel ticked (transmitted light is
  not ticked). The next files keep the plane number (or their last plane).
- **Z slider** (readout `24/47` = plane / number of planes; **T** likewise). **Play Z** (`z`) runs through the planes; set
  **frames/s**; **loop** restarts at the end.
- **MIP over Z** (Space): the maximum over all planes, computed here from the raw stack. All views except Ortho follow it.
- **Zoom**: wheel; drag to move; `r` resets. The zoom stays while you step through Z.
- **Scale bar** (box in the View row): bottom right, adjusts with the zoom. No bar in the all-images sheet, or when a
  file's pixel size is unknown or impossible.
- A channel with fewer planes than the others is shown **blank** past its last plane, and the status line says so.

## 6. Channels: laser, stain, colour

Channel numbers mean the **same laser in every file and folder**, whatever order ZEN stored the channels in:

| | Laser | Default colour |
|---|---|---|
| C1 | 405 nm | blue `#3D59FF` |
| C2 | 488 nm | green |
| C3 | 561 nm (often called "546" or "555" in file names, after the dye) | magenta |
| C4 | 633 nm (also 635 / 640 / 647) | cyan `#00E6E6` |
| C5-C8 | laser **not known** (stored channel 1-4) | grey |
| C9 | transmitted light | white |
| C11-C13 | R, G, B of an RGB export | red, green, blue |

So with the contrast locked, a 405 range is never applied to another file's 633 channel.

- **The laser comes from the file** (the "track rule"): the lasers switched on in the channel's scan track, together with
  its detection window. If the file does not settle it, the channel reads "laser ?" with the reason; nothing is guessed.
  The rule "laser from the emission window alone" often gives two channels of one file the same laser and is not used.
- **CZI files** use the same rule (channel name `-T<n>`, detection range, light sources of the track); a channel without
  them falls back to the excitation entry, transmitted light is recognised from the contrast method.
- **The stain is not stored in the files.** It is read from the file name, else from the folder name: a stain word
  directly before or glued to a wavelength (`NF 633`, `NF633`; `MBP 546 Olig2 633 NF 488 DAPI` → C2 NF, C3 MBP,
  C4 OLIG2). Names without wavelengths give no stain. The source (file or folder name) is shown; it is **not checked
  against a staining protocol**. A channel box reading `mixed` means files of the folder name different stains for that
  laser.
- **Show / hide** a channel with its box. Ticked channels are added up in the merged picture.
- **Colour**: click the colour chip. Choices include gray, `gray_r` (bright signal dark on white; use it for one channel),
  basic colours, figure stain colours (orange, magenta, cyan, blue) and **custom...**. A chosen colour is kept for
  channels of the same name in the next folder.

## 7. Contrast, tone, smoothing and clean

| Control | What it does |
|---|---|
| **low % / high %** | default (1.0 / 99.8): **each image is scaled by its own percentiles**, so brightness cannot be compared between images |
| **Auto (a)** | per channel from the image on screen, then **lock**. Fluorescence: minimum = the **25th percentile** (darker background; **the dimmest quarter of the pixels turns black**), maximum with 0.175 % saturated. Transmitted light: its low % / high % |
| **lock** | the same min / max for every Z, file and folder. The % sliders are greyed out meanwhile. Opening a folder where a channel number means something else drops that channel's lock (status line says so) |
| **Min/Max/γ...** | a window with min and max sliders and a **tone** curve per channel; moving a slider locks. Buttons: *Auto from image*, *Unlock: per-image %* |
| **γ** field | gamma for all channels (0.05-10; 1 = linear; below 1 lifts faint structures). Shows `mix` when channels differ |
| tone (in the window) | `linear`, `gamma` (starts at 0.6) or `asinh` (starts at 10; 5 mild, 50 strong: bright cells and faint processes both visible) |
| **smooth σ px** (box on each channel row) | display only: Gaussian smoothing of that channel. Type e.g. `1` and press Enter; 0 = off; 0.3-10 |
| **clean** + `µm` | display only: removes haze (top-hat, radius in µm, default 25) and sharpens (unsharp mask). **With MIP on, only the 11 consecutive planes with most fine detail are projected** (a channel is left out of that choice only if its name says DAPI / Hoechst) |

- To **compare images**, lock the contrast first.
- **Auto on dense, dim stacks:** the 25th percentile can be well above the background, and dim tissue signal turns black.
  Lower the minimum in **Min/Max/γ...** if you need it.
- **smooth σ** is in **image pixels**, applied to the full-resolution plane (after a MIP) before it is scaled to the screen
  and before clean. It never applies to transmitted light. It applies to single, channels, stitched and Ortho views,
  Auto, PNG / TIFF, Ortho PNG and montage frames, and their notes name it; **not** to the all-images sheet or the
  close-up montage `x`.
- Folders can mix 8-bit and 16-bit files. A range locked on a 16-bit file makes an 8-bit file look black, and the other
  way round; the status line warns. Lock again, or untick lock.
- Tone, smoothing and clean change the picture, not the data. Say so in a figure legend; the status line and the export
  notes name them.

## 8. Views: channels, all images, stitched tile scan

**Channels of this image (`g`):** one panel per channel of the file, plus a **merge panel** of the ticked channels (when
two or more are ticked; box *merge panel*). *grey channel panels* shows the single channels in grey.

**All images in folder (`o`):** one small picture per file, with the ticked channels. **Click a tile** to open it. `m`
marks the tile under the mouse. Each tile is scaled on its own unless the contrast is locked.

**Stitched tile scan (`s`):** on a `[tiles]` entry, all tiles of that file in one picture. Tiles are placed by the
positions stored in the file, then corrected by measuring the overlaps (the status line reports it). **Click a tile** to
open it alone.

- **even tiles** (off by default): evens out shading / bleaching between tiles for display. It can over-correct where
  tiles differ in content: check at 1:1.
- ZEN's own mosaics (`[mosaic]`) place the tiles at the stored positions without correction.

## 9. Orthogonal view

Press `y` (or **View: Ortho (y)**) on a stack. As ZEN's Ortho view:

| Panel | Shows |
|---|---|
| bottom left, **XY** | the plane at the current Z |
| **above** it, **XZ** | the cut along the green line (one y); first Z plane at the top |
| to its **right**, **YZ** | the cut along the red line (one x); first Z plane at the left |

- Lines: **red** = x cut, **green** = y cut, **blue** = the Z of the XY plane.
- **Click or drag** (left button): in XY it moves both cuts; in XZ it sets x and Z; in YZ it sets y and Z. ←/→ step Z.
- **Wheel**: zooms the XY area around the pointer; XZ and YZ follow, so all three panels stay on screen. **r** = whole
  image.
- **cut px** = thickness (ZEN "Thickness"): each cut is the maximum projection over that many pixels around its line.
- Same µm per pixel in all panels: Z is stretched by z step / pixel size. A file without a z step is not stretched, and
  the status line says so.
- One contrast for all panels: the locked one, else the XY plane's percentiles, with the maximum raised to that of XZ +
  YZ when theirs is higher. `a` in the Ortho view locks by the same rule.
- **clean** works here: every XY plane is cleaned and XZ / YZ are cut from the cleaned planes (the first picture of a
  stack takes longer). It never filters transmitted light.
- **e** saves the three panels as PNG or TIFF: the area on screen at **full resolution**, optionally with the cut lines
  and a scale bar, plus a `.txt` with file, Z, cut positions, thickness, Z stretch, area, channels, colours and contrast.

## 10. Close-ups on their overview

Numbered rectangles drawn in ZEN on an overview (2.5x / 10x / 20x) are stored in that `.lsm` (its vector overlay). The
viewer reads them and links them to the 40x / 63x close-up files by itself.

1. Select the overview: the rectangles appear in **yellow** with their labels (Z1, Z2 …). The status line lists them and
   names labels without a close-up file.
2. **Click inside a box**: its close-up opens (the raw stack first; other copies are named in the status line).
3. **w**: back to the overview, that box drawn thicker. **w** again: back to the close-up.
4. On any close-up the status line says on which overview it was drawn.
5. **b**: boxes off / on. Boxes are never burned into an exported image by `e`.

**How files are linked**

| | Rule |
|---|---|
| overview | a file with drawn, labelled rectangles |
| close-up | a file of the same folder whose name has the number (`Z3`, `z3`, `Closeup 3`, `Closeup_3`, `Close up 3`) and a stronger objective |
| several overviews in a folder | words that tell them apart (e.g. `A2` / `B2`, `CNP` / `PLP`) decide; `O2` is never linked to `O9` |
| same scan | the stack beside its "_Maximum intensity projection", "_markups" or "_LABELLED" copy shows the same boxes |
| label drawn twice | the second is `3 (2nd box)` |
| empty rectangles (click without dragging) | ignored |
| boxes drawn on a raw tile file | they belong to the whole scan and are shown on ZEN's stitched mosaic of the same folder, if there is one (status line names it) |

- Whether a box sits exactly on the close-up's tissue can only be judged by eye. Close-ups are **not rotated** to match
  the overview (the orientation is not stored in the files).
- **Folders without drawn rectangles:** overview (≤ 20x) and close-ups (≥ 40x) are recognised by magnification, but their
  positions are unknown (the files store no usable stage position). `x` can add **image-matching guesses** (dashed orange,
  `Z3?`) on request. They are **unconfirmed** and were mostly wrong in a test: a hint at best.

## 11. Close-up montage

`x` on an overview or one of its close-ups saves one PNG: **a** = overview with the boxes, **b, c, …** = the close-ups in
label order, each with a scale bar bottom right; the legend is in the picture and in `<name>_legend.txt`.

- Projections are computed from the **raw stacks**; a ZEN MIP export is used only if the folder has no raw file (the
  legend says so). A complete copy of a scan is preferred over an [incomplete](#17-incomplete-files) one.
- Display: each channel stretched 0.5-99.95 % on its own, channels combined by maximum. It does **not** use the contrast
  on screen, so brightness is not comparable between panels.

## 12. Notes panel

`d` (or **Notes (d)**) shows a text you can select and copy:

- notes kept in the folder (`.txt` files; an **empty** file's name is the note), and how many other files are there,
- files where the emission-window laser rule would give another laser,
- for every file: axes, size, bit depth, objective, pixel size, z step, each channel's laser and stain with sources, and
  notes typed in ZEN.

## 13. Marks

Remember good images.

- `m` marks **exactly what is on screen**: the file and the Z plane, or the MIP. Each is its own mark.
- In the all-images sheet `m` marks the tile under the mouse (else the selected file, outlined). In the stitched view it
  marks all tiles of the scan.
- **Save marks...** writes a CSV: `dataset, well, field, timepoint, z` (plane number or `MIP`), `view, file, image,
  member_this_t`. Here `field` is the entry's number in the list and `image` / `member_this_t` name the file.

## 14. Crop picker

Mark **where** on an image a crop should go (for example boxes to trace or to count in).

| Control | Action |
|---|---|
| `c` / **Pick crops** | crop mode on / off (single view). A dashed box follows the mouse |
| click | put a box centred there; a click **inside a box removes it** |
| **box ... µm** | side length in **µm** (default 83 µm); under it the side in pixels of this file. Larger than the image: the whole side. Pixel size unknown: the field is in **px** |
| **positive / empty** | kind of box: with structure (gold, P1, P2 …) or without (blue, E1 …) |
| `u` | remove the last box |
| **Save crops...** | CSV, name `crop_picks_<date>_<time>.csv` |

A box, a mark (`m`) and a montage frame (`k`) are taken only when the picture of what is selected is on screen; otherwise
the status line says "Not done". A box belongs to the file on screen and takes **all its Z planes**. CSV columns:
`dataset, well, field, timepoint, kind, name, y0, x0, size_px, size_um, z0, z1, file, shown_channels, crop_arg, image,
member_this_t`; `crop_arg` = `z0:z1,y0:y1,x0:x1` (counted from 0, end not included).

## 15. Montage frames

Pick views for a figure and save them as a list. (This does **not** draw a figure; the drawn close-up montage is `x`.)

1. Tick channels, press `a` (lock the contrast), zoom to the area.
2. Press `k` on each view you want (file, Z or MIP). `k` again removes it, `j` removes the last one.
3. **Save...** under "Montage frame" writes `montage_frames_<date>_<time>.csv`.

A kept view shows **MONTAGE M2 of 5** and a dotted outline of the area. You are warned when frames are not comparable
(contrast not locked or different, other channels, colours, tone, smoothing, area size or pixel size); the warning is
written into the CSV. Frames can only be picked in the single view.

## 16. Saving PNG or TIFF

`e` (**Save PNG...**) in the single, channels or stitched view (for the Ortho view see [section 9](#9-orthogonal-view)):

| Setting | Choice |
|---|---|
| Z | selected plane · MIP of all Z · MIP of a Z range |
| Size | full resolution, 1/2, 1/4, 1/8 (the memory needed is shown, orange if too much) |
| burn in scale bar | bar only; its length goes into the file name (`_bar50um`) |
| with µm text | adds the length as text |
| also save each channel as its own grey image | `<name>_C1.png`, … |
| Format | **PNG**, or **TIFF** that Fiji opens with the µm pixel size (Fiji ignores it in a PNG) |

The ticked channels are saved with your colours, contrast, tone, smoothing and clean setting; the file's description
records the folder, file, channels, contrast and size. A running export can be stopped with **Cancel PNG export**. An
`[RGB export]` is a ZEN display copy: export the raw stack where there is one.

## 17. Incomplete files

Some `.lsm` files hold image data for **only their first planes (or tiles)**; the rest is not in the file (seen as 8
stored planes = 2 planes × 4 channels in otherwise large stacks). The viewer shows the missing planes **black** and starts
the status line with **⚠ INCOMPLETE FILE: image data stored for only n of m planes**. Other programs may show noise in
those planes.

## 18. Files it writes

Nothing is written beside the data.

| File | When | Where |
|---|---|---|
| marks, crop and montage-frame CSVs | when you save | where you choose |
| PNG / TIFF, Ortho images (+ `.txt`), close-up montages (+ `_legend.txt`), videos | when you export | where you choose |
| file headers, thumbnails, stitch placements | automatically | `%LOCALAPPDATA%\zeiss-lsm-viewer\`; safe to delete |

## 19. Settings

Environment variables, set before starting (for example `set ZEISS_LITE=1` in the same command window, then run the
`.bat`):

| Variable | Effect |
|---|---|
| `ZEISS_DATA_ROOT=<folder>` | start folder of the folder list and of **Other folder...** |
| `ZEISS_PYTHON=<python.exe>` | the Python that `start_viewer.bat` uses |
| `ZEISS_LITE=1` | force the lighter profile (2 read threads, at most 2 GB for opened files); used by itself on computers with less than 8 GB RAM or at most 2 cores |
| `ZEISS_STORE_MB=<MB>` | memory for opened files (default 30 % of free RAM, 1-16 GB) |
| `ZEISS_THUMB_MB=<MB>` | disk space for thumbnails (default 2000) |
| `ZEISS_LOCAL_CACHE=off` | keep nothing on this computer |
| `ZEISS_FFMPEG=<ffmpeg.exe>` | ffmpeg for MP4 videos, if not the one of imageio-ffmpeg |

## 20. If something looks wrong

| What you see | Reason / what to do |
|---|---|
| Keys do nothing | click the image once |
| The window closes at once, no message | start it with `start_viewer.bat` |
| "Nothing found" | the folder has no `.lsm` / `.czi` / `.tif` files; use **Other folder...** |
| An 8-bit file looks black (or white) | the locked range comes from a file of the other bit depth: lock again or untick lock |
| Images differ in brightness | lock the contrast |
| A channel looks like noise | its own percentiles stretch a weak signal: set Min / Max |
| A channel says "laser ?" | the file does not tell which laser; the status line gives the reason |
| A channel is blank at high Z | it has fewer planes (status line) |
| Black planes or tiles, `⚠ INCOMPLETE FILE` | see [Incomplete files](#17-incomplete-files) |
| No yellow boxes | none drawn in ZEN; or drawn on the raw tile file (see its status line); or off (`b`); or still being read |
| A box opens nothing | no file with that number in the folder |
| Close-up looks turned against the overview | the orientation is not stored |
| Dashed orange boxes with `?` | unconfirmed image-matching guesses |
| Ortho looks squashed in Z | the file has no z step |
| Buttons at the right edge are missing | make the window wider (the keys work anyway) |
| No scale bar | pixel size unknown or impossible in that file, or the box is unticked |

## 21. Limits

- Made for single-time-point confocal stacks and tile scans; time courses and videos work but were hardly used.
- The laser rule was developed on files with 405 / 488 / 561 / 633 nm lasers; other lines are mapped to the nearest slot
  by the same rule or read "laser ?".
- Stains come from names only.
- Close-up guesses by image matching are unconfirmed (see [section 10](#10-close-ups-on-their-overview)).
