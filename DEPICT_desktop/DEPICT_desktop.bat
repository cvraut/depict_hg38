@echo off
rem Start the DEPICT desktop app (GRCh38). See README.md.
rem First a quick check with the console Python, so that a failure stays on screen instead of vanishing.
title DEPICT desktop
echo Starting DEPICT desktop: checking the setup (the first start on a computer can take a few minutes)...
"%~dp0python\python.exe" -E -s "%~dp0app\DEPICT_desktop.pyw" --check
if errorlevel 1 (
  echo.
  echo DEPICT desktop could not start. Please send a screenshot of this window to whoever maintains DEPICT.
  pause
  exit /b 1
)
start "" "%~dp0python\pythonw.exe" -E -s "%~dp0app\DEPICT_desktop.pyw"
