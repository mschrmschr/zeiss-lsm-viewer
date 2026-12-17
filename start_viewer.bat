@echo off
rem Starts the Zeiss LSM viewer. Optional: drag a zip or a data folder onto this file to open it directly.
rem Python is looked for in this order:
rem   1. the variable ZEISS_PYTHON (full path of a python.exe), if set
rem   2. a conda env named zeiss-lsm-viewer in the usual Anaconda / Miniconda folders
rem   3. "python" on PATH (for example an active conda env or a venv)
setlocal
set "PY="
set "PYTHONIOENCODING=utf-8"
if defined ZEISS_PYTHON set "PY=%ZEISS_PYTHON%"
if not defined PY for %%R in ("%USERPROFILE%\anaconda3" "%USERPROFILE%\miniconda3" "%LOCALAPPDATA%\anaconda3" "%LOCALAPPDATA%\miniconda3" "%ProgramData%\anaconda3" "%ProgramData%\miniconda3") do (
    if not defined PY if exist "%%~R\envs\zeiss-lsm-viewer\python.exe" set "PY=%%~R\envs\zeiss-lsm-viewer\python.exe"
)
if not defined PY goto run
rem A conda env's python.exe needs the env's DLL folders on PATH when the env is not activated.
for %%P in ("%PY%") do set "ENV=%%~dpP"
set "PATH=%ENV%;%ENV%Library\mingw-w64\bin;%ENV%Library\usr\bin;%ENV%Library\bin;%ENV%Scripts;%ENV%bin;%PATH%"
:run
if not defined PY set "PY=python"
"%PY%" "%~dp0stack_browser.py" %*
if errorlevel 1 (
    echo.
    echo Could not start with "%PY%". Create the env first: conda env create -f environment.yml
    echo or set ZEISS_PYTHON to the python.exe that has the packages of requirements.txt. See README.md.
    pause
)
