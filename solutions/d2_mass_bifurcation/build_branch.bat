@echo off
rem Double-double branch driver. Nothing outside this folder is written.
setlocal
cd /d "%~dp0"
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
set "PATH=%PATH%;%ProgramFiles(x86)%\Microsoft Visual Studio\Installer"
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
set "FLAGS=/nologo /std:c++17 /O2 /arch:AVX2 /fp:precise /EHsc"
cl %FLAGS% src\branch_dd.cpp /Fo:bin\ /Fe:bin\branch_dd.exe || exit /b 1
