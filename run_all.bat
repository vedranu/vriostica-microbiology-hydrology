@echo off
rem Reproduce all tables, figures and numerical results from the raw workbooks. Requires Python 3.11 and requirements.txt.
cd /d "%~dp0"
python scripts\01_prepare_data.py || exit /b 1
python scripts\02_analysis.py > outputs\analysis_log.txt || exit /b 1
python scripts\05_sensitivity.py > nul || exit /b 1
echo done
