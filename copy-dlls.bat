@echo off
:: fallback: copies G4 DLLs next to executables if the CMake post-build step didn't run

set G4BIN=C:\Program Files\Geant4-11.4\bin
set DEBUG_OUT=%~dp0out\build\x64-Debug
set RELEASE_OUT=%~dp0out\build\x64-Release

if exist "%DEBUG_OUT%" (
    xcopy /y /q "%G4BIN%\*.dll" "%DEBUG_OUT%\"
    echo Copied to x64-Debug
)
if exist "%RELEASE_OUT%" (
    xcopy /y /q "%G4BIN%\*.dll" "%RELEASE_OUT%\"
    echo Copied to x64-Release
)
echo Done.
