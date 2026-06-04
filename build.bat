@echo off
setlocal

set G4DIR=C:\Program Files\Geant4-11.4
set BUILD_DIR=%~dp0out\build\x64-Release

set PATH=%G4DIR%\bin;%PATH%

cmake -S "%~dp0" -B "%BUILD_DIR%" ^
    -G Ninja ^
    -DCMAKE_BUILD_TYPE=Release ^
    -DGeant4_DIR="%G4DIR%\lib\cmake\Geant4"

if errorlevel 1 goto :fail

cmake --build "%BUILD_DIR%"

if errorlevel 1 goto :fail

echo.
echo Done. Executables in %BUILD_DIR%
goto :end

:fail
echo Build failed.
exit /b 1

:end
endlocal
