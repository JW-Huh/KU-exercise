@echo off
setlocal
cd /d "%~dp0"
set "RS="
for /d %%D in ("%ProgramFiles%\R\R-*") do set "RS=%%D\bin\Rscript.exe"
if not exist "%RS%" for /f "delims=" %%P in ('where Rscript 2^>nul') do set "RS=%%P"
if not exist "%RS%" (
  echo Rscript.exe was not found. Open run_stage3.R in RStudio and press Source.
  pause
  exit /b 1
)
echo Using %RS%
"%RS%" run_stage3.R
echo.
echo Log: logs\stage3_log.txt   Check: logs\stage3_check.txt
pause
