@echo off
rem Starts SangerScope (portable version). It opens in your web browser; the first start also
rem puts a SangerScope icon on your desktop. SangerScope stops by itself about a minute after
rem its last browser tab is closed.
cd /d "%~dp0files"
start "" "%~dp0files\python\pythonw.exe" -m sangerscope app --exit-when-closed --create-shortcut
