@echo off
setlocal
chcp 65001 >nul
cd /d "%~dp0.."

echo [1/2] Rendering preview pages...
python preview\build.py
if errorlevel 1 goto :failed

echo.
echo [2/2] Starting local preview server...
python preview\serve.py %*
goto :eof

:failed
echo.
echo Preview build failed. Read the messages above.
pause
