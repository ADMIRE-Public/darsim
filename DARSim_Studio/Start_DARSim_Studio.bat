@echo off
rem Windows: double-click this file to start DARSim Studio.
title DARSim Studio
cd /d "%~dp0"

rem 1) the Python launcher "py" (installed by the python.org installer)
where py >nul 2>nul
if %errorlevel%==0 (
  py -3 -c "import sys; sys.exit(sys.version_info < (3, 9))" >nul 2>nul
  if not errorlevel 1 (
    py -3 darsim_server.py %*
    goto end
  )
)
rem 2) "python" on the PATH (the Microsoft Store stub fails this test and is skipped)
python -c "import sys; sys.exit(sys.version_info < (3, 9))" >nul 2>nul
if %errorlevel%==0 (
  python darsim_server.py %*
  goto end
)
rem 3) a per-user python.org install that is not on the PATH
for /d %%D in ("%LOCALAPPDATA%\Programs\Python\Python3*") do (
  if exist "%%D\python.exe" (
    "%%D\python.exe" darsim_server.py %*
    goto end
  )
)

echo.
echo  Python 3.9 or newer was not found on this computer.
echo.
where winget >nul 2>nul
if errorlevel 1 goto manual
set ANS=N
set /p ANS="Install Python 3.12 now with winget (about 30 MB)? [Y/N] "
if /i not "%ANS%"=="Y" goto manual
winget install -e --id Python.Python.3.12 --scope user --accept-source-agreements --accept-package-agreements
echo.
echo  Done. Double-click Start_DARSim_Studio.bat again to start DARSim Studio.
goto end
:manual
echo  Install Python from https://www.python.org/downloads/
echo  and tick "Add python.exe to PATH" in the installer. Then double-click this file again.
:end
echo.
pause
