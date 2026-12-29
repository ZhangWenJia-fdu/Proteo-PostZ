@echo off
setlocal EnableExtensions DisableDelayedExpansion
echo ProteoPostZ V2.3.1 - UniProt Annotation Table Generator
set "tool=%~dp0fetch_uniprot_annotations_v2.3.1.R"
if not exist "%tool%" goto missing
set "root="
if not "%~1"=="" (
  set "root=%~f1"
  goto portable
)
for /f "tokens=2,*" %%A in ('%SystemRoot%\System32\reg.exe query "HKLM\SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\{FA63A50E-0769-454C-AB61-352E1868B497}_is1" /v InstallLocation /reg:64 2^>nul') do if /i "%%A"=="REG_SZ" set "root=%%B"
if defined root goto portable
set "root=%ProgramFiles%\ProteoPostZ"
if exist "%root%\portable\R-4.5.1\bin\x64\Rscript.exe" goto portable
for %%I in (Rscript.exe) do set "runner=%%~$PATH:I"
if not defined runner goto noruntime
echo Using standalone R from PATH.
goto run
:portable
for %%I in ("%root%\portable") do set "base=%%~fI"
set "runner=%base%\R-4.5.1\bin\x64\Rscript.exe"
if not exist "%runner%" goto noruntime
if not exist "%base%\Rlibs\" goto noruntime
set "R_HOME="
set "R_LIBS=%base%\Rlibs"
set "R_LIBS_USER=%base%\Rlibs"
set "R_LIBS_SITE=%base%\Rlibs"
echo Using ProteoPostZ Portable R.
:run
echo Runtime: "%runner%"
"%runner%" --vanilla "%tool%" --interactive
set "result=%errorlevel%"
goto done
:missing
echo Keep fetch_uniprot_annotations_v2.3.1.R next to this launcher.
goto fail
:noruntime
echo Cannot locate a usable R runtime. Drag the ProteoPostZ installation folder onto this CMD.
echo Alternatively, install R 4.1 or later with data.table, httr and Peptides and add Rscript to PATH.
:fail
set "result=1"
:done
pause
exit /b %result%
