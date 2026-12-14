@echo off
set "HERE=%~dp0"
set "ENV_DIR=%HERE%env"

:: 1. Add DLL and binary directories of the local environment to PATH
set "PATH=%ENV_DIR%;%ENV_DIR%\Library\mingw-w64\bin;%ENV_DIR%\Library\usr\bin;%ENV_DIR%\Library\bin;%ENV_DIR%\Scripts;%PATH%"

:: 2. Set core Conda and Qt variables (replaces conda activate)
set "CONDA_PREFIX=%ENV_DIR%"
set "QT_PLUGIN_PATH=%ENV_DIR%\Library\lib\qt6\plugins"
set "QML2_IMPORT_PATH=%ENV_DIR%\Library\lib\qt6\qml"

:: 3. Switch to the application directory and launch (redirecting output to log)
cd /d "%HERE%OrbVista"
"%ENV_DIR%\python.exe" "main.py" %* > "%HERE%orbvista.log" 2>&1

