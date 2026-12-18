@echo off
setlocal
pushd "%~dp0"
set "R_EXE="
for %%i in (Rscript.exe) do set "R_EXE=%%~$PATH:i"
if not defined R_EXE if exist "%R_HOME%\bin\Rscript.exe" set "R_EXE=%R_HOME%\bin\Rscript.exe"
for %%k in (HKCU HKLM) do (
  if not defined R_EXE for /f "tokens=2,*" %%a in ('reg query "%%k\SOFTWARE\R-core\R" /v InstallPath 2^>nul') do (
    if exist "%%b\bin\Rscript.exe" set "R_EXE=%%b\bin\Rscript.exe"
  )
)
if not defined R_EXE (
  echo Install R or set R_HOME to the R installation folder.
  set "RC=1"
  goto finish
)
"%R_EXE%" --vanilla run_all.R
set "RC=%errorlevel%"
:finish
popd
if /i not "%~1"=="--no-pause" pause
exit /b %RC%
