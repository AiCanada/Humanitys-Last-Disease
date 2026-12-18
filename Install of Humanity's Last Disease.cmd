@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "installer=%~dp0scripts\Install-Human.ps1"
if not exist "%installer%" (
    echo The installer needs the complete project folder. Extract all files and run it again. 1>&2
    set "result=1"
    goto finish
)

"%SystemRoot%\System32\WindowsPowerShell\v1.0\powershell.exe" -NoLogo -NoProfile -ExecutionPolicy Bypass -File "%installer%" %*
set "result=%errorlevel%"

:finish
rem Keep setup and restart instructions visible when opened from Explorer.
if "%~1"=="" pause
exit /b %result%
