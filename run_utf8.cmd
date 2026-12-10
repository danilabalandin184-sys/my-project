@echo off
chcp 65001 >nul
for %%F in ("%~dp0x64\Debug\*.exe") do if exist "%%~fF" "%%~fF"
pause
