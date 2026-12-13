#!/bin/bash
# MoleculeSuite Installer (MolVista & OrbVista)

APP_DIR="$(cd "$(dirname "$0")" && pwd)"
BIN_DIR="$HOME/.local/share/applications"
#BIN_DIR="/usr/share/applications"

echo "Setting up MoleculeSuite in $APP_DIR..."

# 1. Extract env.tar.xz automatically if 'env' folder does not exist yet
if [ ! -d "$APP_DIR/env" ] && [ -f "$APP_DIR/env.tar.xz" ]; then
    echo "Extracting Python environment (this may take a moment)..."
    mkdir -p "$APP_DIR/env"
    tar -xJf "$APP_DIR/env.tar.xz" -C "$APP_DIR/env"
fi

# 2. Finalize conda-pack paths (if conda-unpack is present)
if [ -f "$APP_DIR/env/bin/conda-unpack" ]; then
    echo "Configuring environment paths..."
    "$APP_DIR/env/bin/conda-unpack"
fi

# 3. Ensure launcher scripts are executable
chmod +x "$APP_DIR/MolVista_run" "$APP_DIR/OrbVista_run" 2>/dev/null

# 4. Create desktop launchers
mkdir -p "$BIN_DIR"
echo "Installing MoleculeSuite Shortcuts..."

create_launcher() {
    local name=$1
    local exec_file=$2
    local icon_path=$3
    local desktop_file="$BIN_DIR/${name,,}.desktop"

    cat <<EOF > "$desktop_file"
[Desktop Entry]
Version=1.3
Type=Application
Name=$name
Exec="$APP_DIR/$exec_file"
Icon=$APP_DIR/$icon_path
Terminal=false
Categories=Science;Visualization;
EOF
    chmod +x "$desktop_file"
}

# MolVista
create_launcher "MolVista" "MolVista_run" "MolVista/modules/icon.png"

# OrbVista
create_launcher "OrbVista" "OrbVista_run" "OrbVista/modules/icon.png"

update-desktop-database "$BIN_DIR"/ 2>/dev/null
echo "Done! Both apps are now available in your application menu."
