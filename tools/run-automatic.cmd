@echo off
setlocal EnableExtensions DisableDelayedExpansion
rem Use beside BESLE.nml and run-this-simulation.cmd in a trusted BESLE project.
rem Keep the standard solver and let OpenBLAS choose its own kernel for this run.
pushd "%~dp0" || exit /b 2
if not exist ".\BESLE.nml" goto :missing
if not exist ".\run-this-simulation.cmd" goto :missing
if defined OPENBLAS_CORETYPE echo Ignoring the inherited OpenBLAS kernel for this run only.
set "OPENBLAS_CORETYPE="
echo BESLE - Standard mode with automatic OpenBLAS selection
call ".\run-this-simulation.cmd"
set "BESLE_AUTO_EXIT=%ERRORLEVEL%"
popd
exit /b %BESLE_AUTO_EXIT%

:missing
echo Place run-automatic.cmd beside BESLE.nml and run-this-simulation.cmd.
popd
pause
exit /b 2
