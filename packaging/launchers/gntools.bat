@echo off
setlocal
set "ROOT=%~dp0"
if "%ROOT:~-1%"=="\" set "ROOT=%ROOT:~0,-1%"
if not exist "%ROOT%\.gntools-unpacked" (
    if exist "%ROOT%\Scripts\conda-unpack.exe" (
        "%ROOT%\Scripts\conda-unpack.exe"
        if errorlevel 1 echo Warning: conda-unpack failed. Extract the package to a writable folder. 1>&2
    )
    echo.>"%ROOT%\.gntools-unpacked"
)
if exist "%ROOT%\Scripts\activate.bat" call "%ROOT%\Scripts\activate.bat"
set "PATH=%ROOT%;%ROOT%\Library\mingw-w64\bin;%ROOT%\Library\usr\bin;%ROOT%\Library\bin;%ROOT%\Scripts;%PATH%"
"%ROOT%\Scripts\python.exe" "%ROOT%\Scripts\gntools-launcher.py" %*
