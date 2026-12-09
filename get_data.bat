@echo off
rem Download the DEPICT-GRCh38 runtime and data from Zenodo into this folder and run setup (see get_data.ps1).
rem Examples:  get_data.bat    get_data.bat -Maf 0.01,0.001 -SelfTest    get_data.bat -Source D:\zips
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0get_data.ps1" %*
exit /b %ERRORLEVEL%
