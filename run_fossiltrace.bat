@echo off
rem FOSSILTRACE Windows run launcher.
rem Double-click this file to start the dashboard in your browser (127.0.0.1:8501).
cd /d "%~dp0"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0launchers\run.ps1" %*
set RC=%ERRORLEVEL%
if not "%RC%"=="0" (
  echo.
  echo FOSSILTRACE did not start ^(exit code %RC%^). Read the messages above.
  pause
)
exit /b %RC%
