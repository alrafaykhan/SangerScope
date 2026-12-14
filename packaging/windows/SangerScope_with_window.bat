@echo off
rem Starts SangerScope with a window that shows its messages (for troubleshooting).
rem Keep the window open while you work; close it to stop SangerScope.
title SangerScope
cd /d "%~dp0"
"%~dp0python\python.exe" -m sangerscope app
if errorlevel 1 (
    echo.
    echo SangerScope stopped with an error. The message above says why.
    pause
)
