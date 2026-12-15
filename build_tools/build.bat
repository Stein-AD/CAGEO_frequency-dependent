@echo off
setlocal
set "preset=release"
if /i "%~1"=="debug" set "preset=debug"
if /i not "%~1"=="%preset%" if not "%~1"=="" (
    echo Usage: build.bat [debug^|release]
    exit /b 2
)
pushd "%~dp0.." || exit /b 1
"build_tools\cmake\bin\cmake.exe" --preset "%preset%" || goto failed
"build_tools\cmake\bin\cmake.exe" --build --preset "%preset%" --parallel 4 || goto failed
popd
exit /b 0

:failed
popd
exit /b 1
