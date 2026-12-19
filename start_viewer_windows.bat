@echo off
rem Double-click to start (open or build a mesh in the page), drag a fort.14, .grd, .gr3 or .2dm file onto this file,
rem or run:  start_viewer_windows.bat mesh.14 --dt 2
cd /d "%~dp0"
if "%~1"=="" (
  python -m oceanmeshstudio gui
) else (
  python -m oceanmeshstudio gui "%~1" %2 %3 %4 %5 %6 %7 %8 %9
)
if errorlevel 1 pause
