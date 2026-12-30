@echo off
setlocal
cd /d "%~dp0"

set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
set "VSDIR="
if exist "%VSWHERE%" for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR (
    echo ERROR: MSVC Build Tools not found by vswhere.
    exit /b 1
)

rem vcvars64 itself calls vswhere.exe by name.
set "PATH=%PATH%;%ProgramFiles(x86)%\Microsoft Visual Studio\Installer"
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 (
    echo ERROR: vcvars64.bat failed.
    exit /b 1
)

if not exist build mkdir build
cl /nologo /std:c++17 /O2 /arch:AVX2 /fp:precise /EHsc /openmp:llvm src\search_c2.cpp /Fo:build\ /Fe:build\search_c2.exe
if errorlevel 1 exit /b 1
cl /nologo /std:c++17 /O2 /arch:AVX2 /fp:precise /EHsc src\continue_4body.cpp /Fo:build\ /Fe:build\continue_4body.exe
if errorlevel 1 exit /b 1
cl /nologo /std:c++17 /O2 /arch:AVX2 /fp:precise /EHsc src\polish_dd.cpp /Fo:build\ /Fe:build\polish_dd.exe
if errorlevel 1 exit /b 1
cl /nologo /std:c++17 /O2 /arch:AVX2 /fp:precise /EHsc src\monodromy_dd.cpp /Fo:build\ /Fe:build\monodromy_dd.exe
if errorlevel 1 exit /b 1

rem The LLVM OpenMP runtime is not on PATH outside a VS prompt: ship it next to the exe.
set "OMPDLL="
for /f "delims=" %%i in ('where libomp140.x86_64.dll 2^>nul') do if not defined OMPDLL set "OMPDLL=%%i"
if not defined OMPDLL for /f "delims=" %%i in ('dir /b /s "%VSDIR%\VC\Redist\MSVC\libomp140.x86_64.dll" 2^>nul ^| findstr /i "x64"') do if not defined OMPDLL set "OMPDLL=%%i"
if defined OMPDLL (copy /y "%OMPDLL%" build\ >nul) else echo WARNING: libomp140.x86_64.dll not found.

echo Built build\search_c2.exe build\continue_4body.exe build\polish_dd.exe build\monodromy_dd.exe
endlocal
