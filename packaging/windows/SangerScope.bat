@echo off
rem Starts SangerScope without a window: it opens in your web browser and stops by itself
rem about a minute after its last browser tab is closed. If it does not start, use
rem "SangerScope (with window).bat" to see the messages.
cd /d "%~dp0"
start "" "%~dp0python\pythonw.exe" -m sangerscope app --exit-when-closed
