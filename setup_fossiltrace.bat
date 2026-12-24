@echo off
rem FOSSILTRACE Windows setup launcher.
rem Double-click this file to create the Python environment and install pinned dependencies.
cd /d "%~dp0"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0launchers\setup.ps1" %*
set RC=%ERRORLEVEL%
if not "%RC%"=="0" (
  echo.
  echo FOSSILTRACE setup reported a problem ^(exit code %RC%^). Read the messages above.
  pause
)
exit /b %RC%
