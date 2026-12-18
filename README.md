# <img src="assets/logo_64.png" height="40" align="top" alt=""> Zeiss LSM viewer

Fast, read-only viewer for Zeiss confocal data saved by **ZEN**: `.lsm`, `.czi` and ZEN `.tif` exports. Browse folders,
files, Z planes and channels straight from zip archives (nothing is extracted) or from plain folders, with the **laser of
every channel read from the file**, the stain read from the file or folder name, stitching of ZEN tile files, the
**close-up rectangles drawn in ZEN** shown on their overview (click one to open that close-up), an **orthogonal view as in
ZEN**, and figure / montage export. Raw data are never changed.

Developed on `.lsm` and `.czi` files of a Zeiss LSM confocal saved by ZEN, with 405 / 488 / 561 / 633 nm lasers. Files of
other ZEN versions or systems may carry other metadata entries.

![The viewer with a DAPI channel](docs/images/screenshot_dapi.png)

## Install

### Windows program (no Python needed)

1. Open the [latest release](https://github.com/mschrmschr/zeiss-lsm-viewer/releases/latest) and, under **Assets**,
   download `zeiss-lsm-viewer-windows-<version>.zip` (about 90 MB; not "Source code").
2. Right-click the zip → **Extract All...**, e.g. into `%USERPROFILE%\Programs\`. Do not start it from inside the zip.
3. In the extracted folder `zeiss-lsm-viewer`, double-click **`zeiss-lsm-viewer.exe`** (first start 10-20 s).
4. If Windows shows "Windows protected your PC": **More info** → **Run anyway** (the program is not signed with a paid
   certificate).

Shortcut: right-click the `.exe` → **Send to** → **Desktop (create shortcut)**. Update: delete the folder, extract the
new zip. Nothing is installed; keep all files in the folder together.

### With Python (any system)

Download the ZIP (green **Code** button) or `git clone https://github.com/mschrmschr/zeiss-lsm-viewer.git`, then in the
Anaconda Prompt, in that folder:

```
conda env create -f environment.yml
```

Step by step, updating and removing: [install guide](docs/INSTALL.md).

## Start

- **Windows program:** double-click `zeiss-lsm-viewer.exe`, or drag a zip or a data folder onto it.
- **Windows with Python:** double-click `start_viewer.bat`, or drag a zip or a data folder onto it.
- **Any system:** `python stack_browser.py ["<zip or folder>"]`

Then pick an image folder from the list (a zip, a folder of zips, or a folder of image folders).

## More

- [Install guide](docs/INSTALL.md): get it, install, update, remove
- [User guide](docs/USER_GUIDE.md): what you can open, keys, channels and lasers, views, close-ups, exports, settings
- [For developers](docs/DEVELOPER.md): code map, how channels get their laser, test

Sibling of the [Yokogawa CQ1 viewer](https://github.com/mschrmschr/yokogawa-cq1-viewer) and the
[Visitron VisiView viewer](https://github.com/mschrmschr/visitron-visiview-viewer). Tested on Windows 10 with Python 3.10.

## License

MIT, see [LICENSE](LICENSE).
