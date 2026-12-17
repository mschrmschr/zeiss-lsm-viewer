# Install and update

[Back to the README](../README.md)

Step by step for Windows. You need no admin rights. Takes about 10 minutes the first time.

## 1. Get Python (once)

Install **Miniconda** (small) or **Anaconda** from <https://www.anaconda.com/download>, "Just me" is fine.
If one of them is already on your computer, skip this step.

## 2. Get the viewer

**Option A, without git (simplest):**

1. On <https://github.com/mschrmschr/zeiss-lsm-viewer> click the green **Code** button → **Download ZIP**.
2. Unzip it where you keep programs, e.g. `%USERPROFILE%\Programs\`. The folder is called `zeiss-lsm-viewer-main`;
   rename it to `zeiss-lsm-viewer` if you like (the steps below use that name). Keep all files together.

**Option B, with git** (makes updating one command):

```
cd %USERPROFILE%\Programs
git clone https://github.com/mschrmschr/zeiss-lsm-viewer.git
```

## 3. Create the Python environment (once)

1. Open **Anaconda Prompt** (Start menu).
2. Go to the viewer folder and create the environment `zeiss-lsm-viewer`:

```
cd %USERPROFILE%\Programs\zeiss-lsm-viewer
conda env create -f environment.yml
```

This downloads the packages (numpy, tifffile, imagecodecs, matplotlib, Pillow, czifile, imageio-ffmpeg) and takes a few
minutes.

Without conda: with Python 3.10 or newer, `python -m venv .venv`, `.venv\Scripts\activate`, `pip install -r requirements.txt`,
then set `ZEISS_PYTHON` to `<folder>\.venv\Scripts\python.exe` (or start with `python stack_browser.py` in the activated venv).

## 4. Start

- Double-click **`start_viewer.bat`** in the viewer folder (it finds the `zeiss-lsm-viewer` environment by itself), or drag
  a zip or a data folder onto it.
- Tip: right-click `start_viewer.bat` → **Send to** → **Desktop (create shortcut)**.
- Other systems, or from the Anaconda Prompt: `conda activate zeiss-lsm-viewer`, then `python stack_browser.py`.

Then pick an image folder, see the [user guide](USER_GUIDE.md).

## 5. Check that it works (optional)

In the Anaconda Prompt, in the viewer folder:

```
conda activate zeiss-lsm-viewer
python tests/test_synthetic.py
```

It ends with `synthetic test ok` (a small window may flash off-screen).

## Update to a newer version

- **Option A (ZIP):** download the ZIP again and replace the folder.
- **Option B (git):** in the viewer folder: `git pull`.
- If `environment.yml` changed: `conda env update -f environment.yml --prune` (in the Anaconda Prompt, in the viewer folder).

Your saved files are not in the viewer folder (see "Files it writes" in the [user guide](USER_GUIDE.md#18-files-it-writes)),
so replacing the folder loses nothing.

## Remove

1. `conda env remove -n zeiss-lsm-viewer` (Anaconda Prompt).
2. Delete the viewer folder.
3. Optional: delete `%LOCALAPPDATA%\zeiss-lsm-viewer\` (file headers, thumbnails, stitch placements).

## Problems

| What you see | What to do |
|---|---|
| `conda` is not recognised | use the **Anaconda Prompt**, not the normal command window |
| Double-click on `start_viewer.bat` shows "Could not start ..." | the environment is missing or has another name: do step 3, or set `ZEISS_PYTHON` to the `python.exe` of your environment |
| The window closes at once without a message | start with `start_viewer.bat` (it sets up the DLL folders), not the env's `python.exe` directly |
| Windows asks whether to run the `.bat` | it is a plain text file: right-click → Edit shows what it does |
