@echo off
rem Update from GitHub, then start rf_viewer. Double-click, or drag a result file onto this file.
cd /d "%~dp0"
echo Updating from GitHub...
git pull
if errorlevel 1 (
    echo.
    echo WARNING: git pull failed - starting the local version.
    timeout /t 5
)
python rf_viewer.py %*
if errorlevel 1 pause
