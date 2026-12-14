# MoleculeSuite for Linux (x86_64 & ARM64) and Windows (x64)

This repository provides standalone, pre-packaged bundles of **MolVista** and **OrbVista** for Linux and Windows systems. These bundles include a fully isolated Python environment to ensure stability across different distributions (Fedora, Ubuntu, etc.) and architectures.

## Included Tools
* **MolVista:** 3D Molecule and Trajectory Viewer.
* **OrbVista:** Quantum Chemistry Orbital & Isosurface Visualizer (powered by PySCF).

For detailed documentation, tutorials, and example datasets—as well as **macOS releases**—please visit the main repositories:
* **MolVista:** https://github.com/ts-quantum/MolVista
* **OrbVista:** https://github.com/ts-quantum/OrbVista

## Repository Contents
```text
.
├── MolVista/           # main.py and ./modules
├── OrbVista/           # main.py and ./modules
├── Win/                # Windows launchers (.bat, .vbs) and icons (.ico)
├── MolVista_run        # Linux launcher script for MolVista
├── OrbVista_run        # Linux launcher script for OrbVista
├── setup_all.sh        # Linux setup & desktop menu integration script
├── environment.yml     # Conda/Mamba environment specification
├── CREDITS.txt         # Third-party libraries and license overview
├── LICENSE             # MIT License
└── README.txt          # Documentation
```

---

## System Requirements (Linux)

Even when using the provided Python environment, ensure your host system has the necessary X11/XCB libraries installed. On Debian-based systems (Ubuntu, Mint, etc.), run:

```bash
sudo apt update
sudo apt install libxcb-cursor0 libx11-xcb1 libxcb-icccm4 libxcb-image0 libxcb-keysyms1 libxcb-render-util0 libxcb-xinerama0 libxcb-xkb1 libxkbcommon-x11-0 libdbus-1-3
```

---

## Installation

### 1. Download the Archive
Download the appropriate archive for your architecture from the [Releases](https://github.com/ts-quantum/MolSuite) page:
* `MolSuite_Linux_x86_64.tar.xz` (Standard PCs: Intel/AMD)
* `MolSuite_Linux_ARM64.tar.xz` (ARM64 devices: Apple Silicon / Asahi Linux, Raspberry Pi, Pinebook, Fedora ARM)
* `MolSuite_Win.7z` (Windows x64 PCs: Intel/AMD)

### 2. Extract the Archive

**Linux:**
```bash
tar -xJvf MolSuite_Linux_ARCH.tar.xz
cd MolSuite_Linux_ARCH
```

**Windows:**
1. Extract `MolSuite_Win.7z` (e.g., using 7-Zip).
2. Inside the extracted folder, extract `env.zip` into a subfolder named `env` (so that `./env`, `./MolVista`, `./OrbVista`, and the `.vbs`/`.bat`/`.ico` files sit in the same root folder).

### 3. Run the Setup (Linux)
*(Optional)* Open `setup_all.sh` and adjust `BIN_DIR` if your system uses a non-standard path for application menu entries (default is `/usr/share/applications` or `~/.local/share/applications`).

Run the setup script to unpack the bundled Python environment, configure internal paths, and register both apps in your application menu:
```bash
bash setup_all.sh
```

---

## Usage

### Linux
* **From Application Menu:** Launch **MolVista** or **OrbVista** directly from your desktop environment's application menu / launcher *(optional: pin or add a desktop shortcut from there)*.
* **From Terminal:**
  ```bash
  ./MolVista_run
  ./OrbVista_run
  ```

### Windows
* Double-click **`molvista.vbs`** or **`orbvista.vbs`** to launch the applications silently without a background console window *(Note: initial startup may take 1–2 seconds)*.
* *(Optional)* Right-click the `.vbs` files → **Create shortcut**, move them to your Desktop, and assign `molvista.ico` / `orbvista.ico` via **Properties → Change Icon**.

---

## Troubleshooting (Linux Remote / Legacy Graphics)

If you are using a Remote Desktop (VNC/RDP) or encounter OpenGL graphics issues, you can force software rendering before launch:

```bash
export LIBGL_ALWAYS_SOFTWARE=1
./MolVista_run
```

---

## Alternative Option: Manual Setup (Lightweight Option)

If you want to avoid downloading the full pre-packaged bundle (~600 MB), you can let Conda/Mamba handle the dependencies locally:

1. Install **Miniforge3** or **Miniconda3** and open a new terminal session.
2. Create the environment from the provided `environment.yml` file:
   ```bash
   mamba env create --prefix ./env -f environment.yml
   ```
3. Run the application:
   * **Option A – Inside the active environment:**
     ```bash
     conda activate ./env
     # On Windows only (if Qt platform plugins are not found automatically):
     # set "QT_PLUGIN_PATH=%CONDA_PREFIX%\Library\lib\qt6\plugins"
     
     cd OrbVista   # or cd MolVista
     python main.py
     ```
   * **Option B – Outside the environment (using the launcher scripts):**
     Run `./MolVista_run` / `./OrbVista_run` on Linux, or double-click `molvista.vbs` / `orbvista.vbs` on Windows.

4. *(Optional)* **Package for portability (requires `conda-pack`):**
   ```bash
   conda install -c conda-forge conda-pack
   conda-pack -p ./env -o "your_env.tar.gz"
   ```

---

## Credits & License

These tools are built using an open-source stack including **PySide6**, **PyVista**, **VTK**, and **PySCF**. The pre-packaged suites are bundled using **conda-forge** and **PyPI** packages to ensure reproducible scientific environments.

* **MolSuite** is licensed under the **MIT License** (see the `LICENSE` file for details).
* For detailed license information for all bundled third-party libraries, see **`CREDITS.txt`** or the `env/conda-meta/` and `env/share/licenses/` directories.
