@echo off
rem Builds build_d2\search_d2.exe only; build.bat and build\ are not touched.
setlocal
cd /d "%~dp0.."
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
set "PATH=%PATH%;%ProgramFiles(x86)%\Microsoft Visual Studio\Installer"
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
cl /nologo /std:c++17 /O2 /arch:AVX2 /fp:precise /EHsc /W3 src\search_d2.cpp /Fo:build_d2\ /Fe:build_d2\search_d2.exe
exit /b %errorlevel%
