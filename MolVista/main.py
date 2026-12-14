import sys, platform
from pathlib import Path
import os, re, io, sys
import shutil

sys_platform = platform.system()

if sys_platform == "Darwin":
    os.environ["QT_API"] = "pyside6"
    os.environ["PYVISTA_QT_API"] = "pyside6"
    import warnings
    import pyvista as pv
    from pyvista import PyVistaDeprecationWarning
    warnings.filterwarnings("ignore", category=PyVistaDeprecationWarning)

elif sys_platform == "Linux":
    # 1. Define the path to the local conda environment (relative to script location)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    env_path = os.path.abspath(os.path.join(script_dir, "..", "env"))

    # 2. Locate pip-installed PySide6 Qt directories dynamically
    py_ver = f"python{sys.version_info.major}.{sys.version_info.minor}"
    pip_qt_dir = os.path.join(env_path, "lib", py_ver, "site-packages", "PySide6", "Qt")
    pip_qt_lib = os.path.join(pip_qt_dir, "lib")

    # 3. Ensure bundled PySide6 Qt libraries take precedence over system/conda Qt libs
    # Must happen BEFORE importing PySide6!
    if os.path.isdir(pip_qt_lib):
        current_ld = os.environ.get("LD_LIBRARY_PATH", "")
        if not current_ld.startswith(pip_qt_lib):
            os.environ["LD_LIBRARY_PATH"] = f"{pip_qt_lib}:{current_ld}".strip(":")
            os.execv(sys.executable, [sys.executable] + sys.argv)

    # 4. Dynamically locate the Qt plugin directory
    qt_plugin_candidates = [
        os.path.join(pip_qt_dir, "plugins"),
        os.path.join(env_path, "lib", "qt6", "plugins"),
        os.path.join(env_path, "lib", "qt", "plugins"),
    ]
    qt_plugin_path = next((p for p in qt_plugin_candidates if os.path.exists(p)), "")

    # 5. Configure environment variables for Qt (X11/xcb), PyVista, and silent logging
    os.environ.update({
        "QT_QPA_PLATFORM": "xcb",
        "QT_API": "pyside6",
        "PYVISTA_QT_API": "pyside6",
        "MESA_DEBUG": "silent",
        "LIBGL_DEBUG": "quiet",
        "VTK_SILENT": "1",
    })

    if qt_plugin_path:
        os.environ["QT_PLUGIN_PATH"] = qt_plugin_path
        os.environ["QT_QPA_PLATFORM_PLUGIN_PATH"] = os.path.join(qt_plugin_path, "platforms")

    # 6. Configure OpenGL context sharing, Double-Buffering & VSync for Linux/X11
    from PySide6 import QtCore, QtGui
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.ApplicationAttribute.AA_UseDesktopOpenGL)

    fmt = QtGui.QSurfaceFormat()
    fmt.setSwapBehavior(QtGui.QSurfaceFormat.SwapBehavior.DoubleBuffer)
    fmt.setSwapInterval(1)
    QtGui.QSurfaceFormat.setDefaultFormat(fmt)

    import warnings
    import vtk
    import pyvista as pv
    pv.global_theme.multi_samples = 0
    vtk.vtkObject.GlobalWarningDisplayOff()
    vtk.vtkLogger.SetStderrVerbosity(vtk.vtkLogger.VERBOSITY_OFF)
    pv.global_theme.allow_empty_mesh = True
    from pyvista import PyVistaDeprecationWarning
    warnings.filterwarnings("ignore", category=PyVistaDeprecationWarning)

elif sys_platform == "Windows":
    os.environ.update({
        "QT_API": "pyside6",
        "PYVISTA_QT_API": "pyside6",
        "VTK_SILENT": "1",
    })
    import pyvista as pv
    import warnings
    import vtk
    vtk.vtkObject.GlobalWarningDisplayOff()
    vtk.vtkLogger.SetStderrVerbosity(vtk.vtkLogger.VERBOSITY_OFF)
    pv.global_theme.allow_empty_mesh = True
    from pyvista import PyVistaDeprecationWarning
    warnings.filterwarnings("ignore", category=PyVistaDeprecationWarning)

from pyvistaqt import QtInteractor
from PySide6 import QtWidgets, QtCore, QtGui
from PySide6.QtWidgets import (QApplication, QColorDialog, QFileDialog, 
                             QMessageBox, QDialog, QTextEdit, QVBoxLayout)
from PySide6.QtGui import QColor
from PySide6.QtCore import QStringListModel 

from collections import defaultdict
import matplotlib
matplotlib.use('QtAgg')
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib.ticker import ScalarFormatter

import numpy as np
import pyperclip

from modules.window import Ui_MainWindow
from modules.modules import draw_mol, align_structures, get_euler_angles, find_best_flip_strategy
from modules.modules import (find_mapping, transform_trajectory, create_smooth_transition, 
                             transform_trajectory_masked, bridge_segments)
from modules.modules import export_pov_header, export_pov_mol, create_split_nw, create_split_orca, create_split_psi4
from modules.modules import generate_blender_script_multi, generate_blender_script_one
from modules.modules import ExportWorker, OneFileExportWorker
from modules.settings import Ui_Settings

# Atomic Symbol to Atomic Number Mapping
SYMBOL_TO_Z = {
            'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10,
            'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17, 'Ar': 18,
            'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22, 'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26,
            'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Ga': 31, 'Ge': 32, 'As': 33, 'Se': 34,
            'Br': 35, 'Kr': 36, 'Rb': 37, 'Sr': 38, 'Y': 39, 'Zr': 40, 'Nb': 41, 'Mo': 42,
            'Tc': 43, 'Ru': 44, 'Rh': 45, 'Pd': 46, 'Ag': 47, 'Cd': 48, 'In': 49, 'Sn': 50,
            'Sb': 51, 'Te': 52, 'I': 53, 'Xe': 54, 'Cs': 55, 'Ba': 56, 'La': 57, 'Ce': 58,
            'Pr': 59, 'Nd': 60, 'Pm': 61, 'Sm': 62, 'Eu': 63, 'Gd': 64, 'Tb': 65, 'Dy': 66,
            'Ho': 67, 'Er': 68, 'Tm': 69, 'Yb': 70, 'Lu': 71, 'Hf': 72, 'Ta': 73, 'W': 74,
            'Re': 75, 'Os': 76, 'Ir': 77, 'Pt': 78, 'Au': 79, 'Hg': 80, 'Tl': 81, 'Pb': 82,
            'Bi': 83, 'Po': 84, 'At': 85, 'Rn': 86, 'Fr': 87, 'Ra': 88, 'Ac': 89, 'Th': 90,
            'Pa': 91, 'U': 92, 'Np': 93, 'Pu': 94, 'Am': 95, 'Cm': 96, 'Bk': 97, 'Cf': 98,
            'Es': 99, 'Fm': 100, 'Md': 101, 'No': 102, 'Lr': 103, 'Rf': 104, 'Db': 105,
            'Sg': 106, 'Bh': 107, 'Hs': 108, 'Mt': 109, 'Ds': 110, 'Rg': 111, 'Cn': 112,
            'Nh': 113, 'Fl': 114, 'Mc': 115, 'Lv': 116, 'Ts': 117, 'Og': 118
        }
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}
class MoleculeData:
    def __init__(self, *, name=None, atom_points=None, atom_types=None, energies=None, is_gpaw=False):
        self.name = name
        self.atom_points = atom_points # set of coordinates per frame
        self.atom_types = atom_types # set of types per frame
        self.energies = energies or [] # energy per frame
        self.is_gpaw = is_gpaw

    @classmethod
    def from_xyz(cls, filepath):
        base = os.path.basename(filepath)
        atom_types = []
        atom_points = []
        energies = []
        
        with open(filepath, 'r') as f:
            lines = f.readlines()

        cursor = 0
        while cursor < len(lines):
            line = lines[cursor].strip()
            if not line:
                cursor += 1
                continue
                
            try:
                num_atoms = int(line)
                # --- Extract Energy from second line
                comment = lines[cursor + 1].strip()
                # Searches for float number also for scientific notation "E"
                energy_match = re.search(r"[-+]?\d*\.\d+([eE][-+]?\d+)?", comment)
                energy_val = float(energy_match.group(0)) if energy_match else None
                energies.append(energy_val)

                # Read Atoms and Coordinates
                block = lines[cursor + 2 : cursor + 2 + num_atoms]
                types = []
                coords = []
                for entry in block:
                    parts = entry.split()
                    if len(parts) < 4: continue
                    symbol = parts[0].capitalize()
                    at_num = SYMBOL_TO_Z.get(symbol, 0)
                    types.append(at_num) 
                    coords.append([float(x) for x in parts[1:4]])
                
                atom_types.append(np.array(types))
                atom_points.append(np.array(coords))
                cursor += num_atoms + 2

                np_types = np.array(types)
                c_count = np.sum(np_types == 6)
                h_count = np.sum(np_types == 1)
                org_frac = (c_count + h_count) / num_atoms
                has_heavy_metal = np.any(np_types > 20)
                
                if org_frac < 0.2 and (num_atoms >= 32 or has_heavy_metal):
                    is_gpaw = True
                else:
                    is_gpaw = False

            except (ValueError, IndexError):
                break

        return cls(name=base, atom_types=atom_types, atom_points=atom_points, energies=energies, is_gpaw=is_gpaw)

class MplCanvas(FigureCanvas):
    def __init__(self, parent=None, width=5, height=4, dpi=100):
        # Dark Background
        fig = Figure(figsize=(width, height), dpi=dpi, facecolor='#19135B') 
        self.axes = fig.add_subplot(111)
        
        # Styling for dark themes
        self.axes.set_facecolor('#19135B')
        self.axes.tick_params(colors='white', labelsize=8)
        for spine in self.axes.spines.values():
            spine.set_color('white')
            
        super().__init__(fig)

class HelpWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("MolVista Help & Manual")
        self.resize(600, 400)
        layout = QVBoxLayout(self)
        
        self.text_area = QTextEdit()
        self.text_area.setReadOnly(True)

        help_text_html = self.load_help_content()
        self.text_area.setHtml(help_text_html) 
        layout.addWidget(self.text_area)

    def load_help_content(self):
        file_path = os.path.join(os.path.dirname(__file__), "./modules/manual.html")
        if os.path.exists(file_path):
            with open(file_path, "r", encoding="utf-8") as f:
                return f.read()
        return "<h1>Manual file not found.</h1>"
    
class CreditsWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("MolVista Credits")
        self.resize(600, 400)
        layout = QVBoxLayout(self)
        
        self.text_area = QTextEdit()
        self.text_area.setReadOnly(True)

        help_text_html = self.load_help_content()
        self.text_area.setHtml(help_text_html) 
        layout.addWidget(self.text_area)

    def load_help_content(self):
        file_path = os.path.join(os.path.dirname(__file__), "./modules/credits.html")
        if os.path.exists(file_path):
            with open(file_path, "r", encoding="utf-8") as f:
                return f.read()
        return "<h1>Credits file not found.</h1>"
    
class SettingsDialog(QtWidgets.QDialog, Ui_Settings):
    def __init__(self, parent, is_bridging, rmsd_thr, n_bridgin_pts, is_splicing, n_splicing_pts, fps, qual):
        super().__init__(parent)
        self.setupUi(self) 
        valid_locale = QtCore.QLocale(QtCore.QLocale.Language.English)
        double_validator = QtGui.QDoubleValidator(0.0, 100.0, 4, self)
        double_validator.setNotation(QtGui.QDoubleValidator.Notation.StandardNotation)
        double_validator.setLocale(valid_locale)
        self.edit_rmsd.setValidator(double_validator)
        int_validator = QtGui.QIntValidator(0, 9999, self) 
        self.bridging_pts.setValidator(int_validator)
        self.splicing_pts.setValidator(int_validator)

        # current values from main app are written to UI fields
        self.edit_rmsd.setText(str(rmsd_thr))
        self.bridging_pts.setText(str(n_bridgin_pts))
        self.splicing_pts.setText(str(n_splicing_pts))
        self.bridging.setChecked(is_bridging)
        self.splicing.setChecked(is_splicing)
        self.frame_rate.setValue(fps)
        self.quality.setValue(qual)
       
        # connect events and define signals ("Accept" returns 'Accepted')
        self.Apply.clicked.connect(self.validate_and_accept)
        self.Cancel.clicked.connect(self.reject)

        self.bridging.clicked.connect(self.bridging_clicked)
        self.splicing.clicked.connect(self.splicing_clicked)

        self.bridging_clicked()
        self.splicing_clicked()

    def bridging_clicked(self):
        if self.bridging.isChecked():
            self.bridging_pts.setEnabled(True)
        else:
            self.bridging_pts.setEnabled(False)
    
    def splicing_clicked(self):
        if self.splicing.isChecked():
            self.splicing_pts.setEnabled(True)
        else:
            self.splicing_pts.setEnabled(False)

    def validate_and_accept(self):
        """ check entered values """
        # always check RMSD 
        if not self.edit_rmsd.hasAcceptableInput() or self.edit_rmsd.text() == "":
            QtWidgets.QMessageBox.warning(self, "Error", "Please enter a valid RMSD threshold.")
            return

        # only check when active
        if self.bridging.isChecked():
            if not self.bridging_pts.hasAcceptableInput() or self.bridging_pts.text() == "":
                QtWidgets.QMessageBox.warning(self, "Error", "Please enter bridging points.")
                return

        if self.splicing.isChecked():
            if not self.splicing_pts.hasAcceptableInput() or self.splicing_pts.text() == "":
                QtWidgets.QMessageBox.warning(self, "Error", "Please enter splicing points.")
                return

        self.accept()

    def get_values(self):
        # return values (from UI fields)
        return (
                self.bridging.isChecked(),
                float(self.edit_rmsd.text() or "0.0"),
                int(self.bridging_pts.text() or "0"),
                self.splicing.isChecked(),
                int(self.splicing_pts.text() or "0"),
                self.frame_rate.value(),
                self.quality.value()
            )
        
class MoleculeApp(QtWidgets.QMainWindow, Ui_MainWindow):
    def __init__(self):
        super().__init__()
        self.setupUi(self)
        self.menuBar().setNativeMenuBar(False)
        
        # prepare drag and drop for data processing
        def enable_dnd_for_plotter(plotter, tab_index, callback_func):
            # only for geo_plotter 0 and 1
            if tab_index not in [0, 1]:
                return
            target_widget = plotter.interactor
            target_widget.setAcceptDrops(True)
            # Event-Handler for PySide6
            def dragEnterEvent(event):
                # Accept Drop from File List
                event.acceptProposedAction()
            # important for "plus" symbol 
            def dragMoveEvent(event: QtGui.QDragMoveEvent):
                event.acceptProposedAction()
            def dropEvent(event):
                # call procedure and hand over tab_index as input
                callback_func(tab_index)
                event.acceptProposedAction()
            # Interactor Methods
            target_widget.dragEnterEvent = dragEnterEvent
            target_widget.dragMoveEvent = dragMoveEvent
            target_widget.dropEvent = dropEvent

        # Plotter Lists
        self.geo_widgets = [self.geo_view_0, self.geo_view_1, self.geo_view_2, self.geo_view_3]
        self.profile_widgets = [self.profile_view_0, self.profile_view_1, self.profile_view_2]
        
        self.geo_plotters = []
        self.profile_canvases = []

        # 1. 3D-Plotter (PyVista/VTK)
        for i, widget in enumerate(self.geo_widgets):
            plt = QtInteractor(widget)
            # Prevents Qt from deleting the background during re-rendering
            if sys.platform.startswith("linux"):
                plt.setAttribute(QtCore.Qt.WidgetAttribute.WA_OpaquePaintEvent, True)
                plt.setAttribute(QtCore.Qt.WidgetAttribute.WA_NoSystemBackground, True)
                self.make_plotter_flicker_free(plt)
            plt.set_background("#19135B") # Background
            plt.add_axes()
            if widget.layout() is None:
                layout = QtWidgets.QVBoxLayout(widget)
                layout.setContentsMargins(0, 0, 0, 0)
                widget.setLayout(layout)
            widget.layout().addWidget(plt.interactor)
            enable_dnd_for_plotter(plt, i, self.on_file_dropped)
            self.geo_plotters.append(plt)

        for i, plt in enumerate(self.geo_plotters):
            interactor = plt.interactor
            interactor.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
            interactor.customContextMenuRequested.connect(self.show_geo_menu)
            
            if i in [0, 1]: plt.enable_mesh_picking(
                callback=lambda mesh, idx=i: self.on_atom_picked(mesh, idx),
                show_message=False,
                show = False,
                left_clicking=True # Atom picking (masking) by left click
            )

        # 2. 2D-Profile (Matplotlib)
        for widget in self.profile_widgets:
            canvas = MplCanvas(widget)

            ax = canvas.axes
            # Y-axis:  offset
            y_fmt = ScalarFormatter(useOffset=True)
            y_fmt.set_scientific(True)
            y_fmt.set_powerlimits((0, 0)) 
            ax.yaxis.set_major_formatter(y_fmt)
            
            # X-axis: no offset
            x_fmt = ScalarFormatter(useOffset=False)
            x_fmt.set_scientific(False)
            ax.xaxis.set_major_formatter(x_fmt)

            if widget.layout() is None:
                layout = QtWidgets.QVBoxLayout(widget)
                layout.setContentsMargins(5, 5, 5, 5) 
                widget.setLayout(layout)
            widget.layout().addWidget(canvas)
            canvas.mpl_connect('pick_event', self.on_plot_picked)
            self.profile_canvases.append(canvas)
        
        for canvas in self.profile_canvases:
            canvas.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
            canvas.customContextMenuRequested.connect(self.show_profile_menu)

        # explicit plotter references
        self.plotter_0, self.plotter_1, self.plotter_2, self.plotter_3 = self.geo_plotters
        self.canvas_0, self.canvas_1, self.canvas_2 = self.profile_canvases

        #Event connector
        self.actionQuit.triggered.connect(QApplication.instance().quit)
        self.actionLoad_trj.triggered.connect(self.load_trj)
        self.actionAlign.triggered.connect(self.align)
        self.actionAlign_masked.triggered.connect(self.align_masked)
        self.actionSettings.triggered.connect(self.show_settings)
        self.actionHelp.triggered.connect(self.help)
        self.actionCredits.triggered.connect(self.credits)

        self.button_toggle_0.clicked.connect(self.toggle_0)
        self.button_toggle_1.clicked.connect(self.toggle_1)
        self.button_toggle_2.clicked.connect(self.toggle_2)

        self.cancel_export.clicked.connect(self.request_stop_worker)
        self.cancel_export.hide()
        self.progressBar.hide()

        #Timer for Animation
        self.animation_timer_0 = QtCore.QTimer()
        self.animation_timer_0.timeout.connect(self.next_animation_frame_0)
        self.is_playing_0 = False
        #
        self.animation_timer_1 = QtCore.QTimer()
        self.animation_timer_1.timeout.connect(self.next_animation_frame_1)
        self.is_playing_1 = False
        #
        self.animation_timer_2 = QtCore.QTimer()
        self.animation_timer_2.timeout.connect(self.next_animation_frame_2)
        self.is_playing_2 = False

        #file_list
        self.file_view.setDragEnabled(True)
        self.file_view.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.file_view.setDefaultDropAction(QtCore.Qt.CopyAction)
        self.list_model = QStringListModel()
        self.file_view.setModel(self.list_model)
        self.file_view.doubleClicked.connect(self.remove_item)

        #atom_types list
        self.types_list = [self.list_0, self.list_1]
        self.types_model = [QStringListModel() for _ in range(len(self.types_list))]
        for view, model in zip(self.types_list, self.types_model):
            view.setModel(model)
            view.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.MultiSelection)
            view.setFont(QtGui.QFont("Courier New", 9))
            view.selectionModel().selectionChanged.connect(self.on_atom_selection_changed)

        self.dataset_dict = {} # initialize dictionary for molecule files
        self.data_attached = {}
        self.pl1 = [[] for _ in range(len(self.profile_widgets))]

        #log widget
        self.log_widget.setReadOnly(True)
        self.log_widget.setMaximumBlockCount(1000) 
        self.log_widget.setFont(QtGui.QFont("Courier New", 9))

        #setup dialog for split script
        self._setup_split_dialog()

        # Atom Colors
        self.cpk_colors = defaultdict(lambda: "magenta")
        self.cpk_colors.update({
            # --- 0. Dummy / Ghost / Special Atoms ---
            -3: "#DBF568F7", # Gh
            -2: "#B4C287F7", # Da
            -1: "#E9778AF7", # X
            0: "#15FBFBF7", # Bq

            # --- Period 1 ---
            1: "white",       # H
            2: "#D9FFFF",     # He (Helium - light blue/whitish)

            # --- Period 2 ---
            3: "#CC80FF",     # Li (Lithium - violet)
            4: "#C2FF00",     # Be (Beryllium - light green)
            5: "pink",        # B
            6: "gray",        # C
            7: "blue",        # N
            8: "red",         # O
            9: "orange",      # F
            10: "#B3E3F5",     # Ne (Neon - light blue)

            # --- Period 3 ---
            11: "#DEE219B0",   # Na
            12: "darkgreen",   # Mg
            13: "#BFA6A6",     # Al (Aluminium - silver-pink)
            14: "darkgrey",    # Si
            15: "brown",       # P
            16: "yellow",      # S
            17: "green",       # Cl
            18: "#80E1E6",     # Ar (Argon)

            # --- Period 4 (including transition metals) ---
            19: "#8F40D4",     # K (Potassium - violet)
            20: "#3DFF00",     # Ca (Calcium - light green)
            21: "#E6E6E6",     # Sc (Scandium)
            22: "gray",        # Ti (Titanium)
            23: "#A6A6AB",     # V (Vanadium)
            24: "darkcyan",    # Cr
            25: "#9C7AC7",     # Mn (Manganese)
            26: "darkorange",  # Fe
            27: "royalblue",   # Co
            28: "silver",      # Ni
            29: "chocolate",   # Cu
            30: "#7D80B2",     # Zn (Zinc)
            31: "#C28F8F",     # Ga (Gallium)
            32: "#668F8F",     # Ge (Germanium)
            33: "#BD80E3",     # As (Arsenic)
            34: "#FFA100",     # Se (Selenium)
            35: "darkred",     # Br
            36: "#5CB8D1",     # Kr (Krypton)

            # --- Period 5 ---
            37: "#702EB0",     # Rb (Rubidium)
            38: "#00FF00",     # Sr (Strontium)
            39: "#94FFFF",     # Y (Yttrium)
            40: "cadetblue",   # Zr
            41: "#73C2C9",     # Nb (Niobium)
            42: "#54B5B5",     # Mo (Molybdenum)
            43: "#3B9E9E",     # Tc (Technetium)
            44: "teal",        # Ru
            45: "deeppink",    # Rh
            46: "#006985",     # Pd (Palladium)
            47: "#E6E6E6",     # Ag (Silver)
            48: "#FFD98F",     # Cd (Cadmium)
            49: "#A67573",     # In (Indium)
            50: "#668080",     # Sn (Tin)
            51: "#9E51BA",     # Sb (Antimony)
            52: "#D47A00",     # Te (Tellurium)
            53: "darkviolet",  # I
            54: "#429EB0",     # Xe (Xenon)

            # --- Period 6 (including lanthanides & heavy metals) ---
            55: "#57178F",     # Cs (Caesium)
            56: "#00C200",     # Ba (Barium)
            57: "#70D4FF",     # La (Lanthanum)
            58: "#ffffc7",     # Ce (Cerium)
            59: "#d9ffc7",     # Pr (Praseodymium)
            60: "#c7ffc7",     # Nd (Neodymium)
            61: "#c7ffab",     # Pm (Promethium)
            62: "#c7ff8f",     # Sm (Samarium)
            63: "#c7ff66",     # Eu (Europium)
            64: "#c7ff3d",     # Gd (Gadolinium)
            65: "#c7ff17",     # Tb (Terbium)
            66: "#a3ff00",     # Dy (Dysprosium)
            67: "#b3e300",     # Ho (Holmium)
            68: "#00d900",     # Er (Erbium)
            69: "#00b500",     # Tm (Thulium)
            70: "#009c00",     # Yb (Ytterbium)
            71: "#008200",     # Lu (Lutetium)
            72: "#4dc2ff",     # Hf (Hafnium)
            73: "#4da6ff",     # Ta (Tantalum)
            74: "#0B0846CD",   # W
            75: "#2677ff",     # Re (Rhenium)
            76: "#2645ff",     # Os (Osmium)
            77: "#1715d4",     # Ir (Iridium)
            78: "lightgrey",   # Pt
            79: "#ffd123",     # Au (Gold)
            80: "#b8b8d1",     # Hg (Mercury)
            81: "#a6544d",     # Tl (Thallium)
            82: "#575961",     # Pb (Lead)
            83: "#9e4fb5",     # Bi (Bismuth)
            84: "#ab5c00",     # Po (Polonium)
            85: "#754f45",     # At (Astatine)
            86: "#428296",     # Rn (Radon)

            # --- Period 7 (actinides to uranium) ---
            87: "#420066",     # Fr (Francium)
            88: "#007d00",     # Ra (Radium)
            89: "#70abfa",     # Ac (Actinium)
            90: "#00baFF",     # Th (Thorium)
            91: "#00a1ff",     # Pa (Protactinium)
            92: "#008fff"      # U (Uranium)
        })

        # Bond Parameters (Covalent Radii in Angstroms)
        self.cov_radii = {
            # --- Special / Dummy / Ghost Atoms ---
            -4: 1.00,  # XX
            -3: 1.00,  # Gh (Ghost atom)
            -2: 1.00,  # Da (Dummy atom)
            -1: 1.00,  # X (Extra point/axis)
            0: 0.00,  # Bq (Bucky-quark / Ghost for NICS)

            # --- Period 1 ---
            1: 0.31,  # H (Hydrogen)
            2: 0.28,  # He (Helium)

            # --- Period 2 ---
            3: 1.28,  # Li (Lithium)
            4: 0.96,  # Be (Beryllium)
            5: 0.82,  # B (Boron)
            6: 0.76,  # C (Carbon)
            7: 0.71,  # N (Nitrogen)
            8: 0.66,  # O (Oxygen)
            9: 0.57,  # F (Fluorine)
            10: 0.58,  # Ne (Neon)

            # --- Period 3 ---
            11: 1.66,  # Na (Sodium)
            12: 1.41,  # Mg (Magnesium)
            13: 1.21,  # Al (Aluminium)
            14: 1.11,  # Si (Silicon)
            15: 1.06,  # P (Phosphorus)
            16: 1.05,  # S (Sulfur)
            17: 1.02,  # Cl (Chlorine)
            18: 1.06,  # Ar (Argon)

            # --- Period 4 (including transition metals) ---
            19: 2.03,  # K (Potassium)
            20: 1.76,  # Ca (Calcium)
            21: 1.70,  # Sc (Scandium)
            22: 1.60,  # Ti (Titanium)
            23: 1.53,  # V (Vanadium)
            24: 1.39,  # Cr (Chromium)
            25: 1.39,  # Mn (Manganese)
            26: 1.32,  # Fe (Iron)
            27: 1.26,  # Co (Cobalt)
            28: 1.21,  # Ni (Nickel)
            29: 1.32,  # Cu (Copper)
            30: 1.22,  # Zn (Zinc)
            31: 1.22,  # Ga (Gallium)
            32: 1.20,  # Ge (Germanium)
            33: 1.19,  # As (Arsenic)
            34: 1.20,  # Se (Selenium)
            35: 1.20,  # Br (Bromine)
            36: 1.16,  # Kr (Krypton)

            # --- Period 5 ---
            37: 2.20,  # Rb (Rubidium)
            38: 1.95,  # Sr (Strontium)
            39: 1.90,  # Y (Yttrium)
            40: 1.48,  # Zr (Zirconium)
            41: 1.47,  # Nb (Niobium)
            42: 1.46,  # Mo (Molybdenum)
            43: 1.43,  # Tc (Technetium)
            44: 1.26,  # Ru (Ruthenium)
            45: 1.35,  # Rh (Rhodium)
            46: 1.39,  # Pd (Palladium)
            47: 1.45,  # Ag (Silver)
            48: 1.44,  # Cd (Cadmium)
            49: 1.42,  # In (Indium)
            50: 1.39,  # Sn (Tin)
            51: 1.39,  # Sb (Antimony)
            52: 1.38,  # Te (Tellurium)
            53: 1.39,  # I (Iodine)
            54: 1.40,  # Xe (Xenon)

            # --- Period 6 (including lanthanides & heavy metals) ---
            55: 2.44,  # Cs (Caesium)
            56: 2.15,  # Ba (Barium)
            57: 2.07,  # La (Lanthanum)
            58: 2.04,  # Ce (Cerium)
            59: 2.03,  # Pr (Praseodymium)
            60: 2.01,  # Nd (Neodymium)
            61: 1.99,  # Pm (Promethium)
            62: 1.98,  # Sm (Samarium)
            63: 1.98,  # Eu (Europium)
            64: 1.96,  # Gd (Gadolinium)
            65: 1.94,  # Tb (Terbium)
            66: 1.92,  # Dy (Dysprosium)
            67: 1.92,  # Ho (Holmium)
            68: 1.89,  # Er (Erbium)
            69: 1.90,  # Tm (Thulium)
            70: 1.87,  # Yb (Ytterbium)
            71: 1.87,  # Lu (Lutetium)
            72: 1.75,  # Hf (Hafnium)
            73: 1.70,  # Ta (Tantalum)
            74: 1.62,  # W (Tungsten)
            75: 1.51,  # Re (Rhenium)
            76: 1.44,  # Os (Osmium)
            77: 1.41,  # Ir (Iridium)
            78: 1.28,  # Pt (Platinum)
            79: 1.36,  # Au (Gold)
            80: 1.32,  # Hg (Mercury)
            81: 1.45,  # Tl (Thallium)
            82: 1.46,  # Pb (Lead)
            83: 1.48,  # Bi (Bismuth)
            84: 1.40,  # Po (Polonium)
            85: 1.50,  # At (Astatine)
            86: 1.50,  # Rn (Radon)

            # --- Period 7 (actinides to uranium) ---
            87: 2.60,  # Fr (Francium)
            88: 2.21,  # Ra (Radium)
            89: 2.15,  # Ac (Actinium)
            90: 2.06,  # Th (Thorium)
            91: 2.00,  # Pa (Protactinium)
            92: 1.96   # U (Uranium)
        }
        # Standard Radius for unknown elements
        self.default_radius = 1.0

        #init Settings
        self.bridging = True
        self.splicing = True
        self.bridging_pts = 10
        self.splicing_pts = 30
        self.rmsd_thr = 0.2
        self.fps = 15
        self.qual = 5

    def make_plotter_flicker_free(self, plotter):
        """Bundles multiple render/update calls within one event cycle into a single frame."""
        original_render = plotter.render
        original_add_mesh = plotter.add_mesh
        original_clear_actors = plotter.clear_actors

        # Bind timer to 'self' (MainWindow) to ensure reliable execution in the Qt event loop
        render_timer = QtCore.QTimer(self)
        render_timer.setSingleShot(True)
        render_timer.setInterval(0)

        def execute_render():
            plotter.suppress_rendering = False
            original_render()
            plotter.update()  # Force QOpenGLWidget buffer swap on Linux/X11

        render_timer.timeout.connect(execute_render)

        def deferred_render(*args, **kwargs):
            force = kwargs.pop("force", False)
            # Render synchronously if a video export is active or force=True is passed
            if force or getattr(plotter, "mwriter", None) is not None:
                return original_render(*args, **kwargs)
            if not render_timer.isActive():
                render_timer.start()

        def deferred_add_mesh(*args, **kwargs):
            # Immer render=False erzwingen (sowohl live als auch beim Video-Export)
            kwargs["render"] = False
            res = original_add_mesh(*args, **kwargs)
            deferred_render()
            return res

        def deferred_clear_actors(*args, **kwargs):
            was_suppressed = plotter.suppress_rendering
            plotter.suppress_rendering = True
            try:
                res = original_clear_actors(*args, **kwargs)
            finally:
                plotter.suppress_rendering = was_suppressed
            deferred_render()
            return res

        plotter.render = deferred_render
        plotter.add_mesh = deferred_add_mesh
        plotter.clear_actors = deferred_clear_actors

    def _setup_split_dialog(self):
        self.split_dialog = QMessageBox(self)
        self.split_dialog.setWindowTitle("IRC Batch Processing")
        self.split_dialog.setText("<b>Generate Python Split-Script</b>")
        self.split_dialog.setInformativeText(
        "Create single-point input files from IRC trajectory for properties (e.g. ESP/HOMO) via BatchMol."
        )
        # Define Buttons
        self.btn_orca = self.split_dialog.addButton("ORCA", QMessageBox.ActionRole)
        self.btn_nwchem = self.split_dialog.addButton("NWChem", QMessageBox.ActionRole)
        self.btn_psi4 = self.split_dialog.addButton("Psi4", QMessageBox.ActionRole)
        btn_cancel = self.split_dialog.addButton(QMessageBox.Cancel)
        self.split_dialog.setDefaultButton(btn_cancel)

    # Action Log procedure
    def log(self, message, category="info"):
        # add time stamp
        time_str = QtCore.QDateTime.currentDateTime().toString("hh:mm:ss")
        
        # define colors
        color = "black"
        if category == "success": color = "#05731D" # 
        elif category == "error": color = "#FF5555" # 
        elif category == "warning": color = "#FFB700" #
        
        # HTML formatting for widget
        html_message = f"<span style='color:gray;'>[{time_str}]</span> " \
                    f"<span style='color:{color};'>{message}</span>"
        
        self.log_widget.appendHtml(html_message)
        
        # scroll to last line
        self.log_widget.ensureCursorVisible()

    #File List Actions
    def remove_item(self,index): # double click on file in "file_view"
        if not index.isValid():
            return
        item_name= index.data()
        if item_name in self.dataset_dict:
            del self.dataset_dict[item_name]
        self.file_view.model().removeRow(index.row())
        if item_name in self.data_attached.values():
            idx = None
            for plt_idx, name in self.data_attached.items():
                if name == item_name:
                    idx = plt_idx
            if idx is not None and idx < len(self.geo_plotters):
                plt = self.geo_plotters[idx]
                plt.clear_actors()
                if idx == 2: self.geo_plotters[3].clear_actors()
                ax = self.profile_canvases[idx].axes 
                ax.clear()
                self.profile_canvases[idx].draw()
                del self.data_attached[idx]
        self.log(f"{item_name} deleted", "warning")
            
    #drag and drop
    def init(self, idx, data_):
        n = len(data_.energies)
        x = range(n)
        y = data_.energies
        self.energy_profile(x,y,idx)
        id = 0  # plot first point by default
        self.draw_point(id, data_.energies[id], id, idx, data_)

    def on_file_dropped(self, idx):
        index = self.file_view.selectedIndexes()
        if not index:
            return
        name = index[0].data()
        data_ = self.dataset_dict.get(name)
        self.data_attached[idx]=data_.name
        self.init(idx, data_) # invokes drawing
        self.plot_picked(idx, 0)
        self.log(f"{name} added to plotter {idx}", "info")
            
    #Energy Profile Procedures
    def energy_profile(self,x,y,tab):
        ax = self.profile_canvases[tab].axes 
        canvas = self.profile_canvases[tab]
        ax.clear()
        ax.plot(x,y,'o', color='#00FFCC', markersize=4, picker=True, pickradius=5)
        # keep offset (y-axis) consistent
        bg_color_rgba = canvas.figure.get_facecolor()
        current_qcolor = QColor.fromRgbF(*bg_color_rgba)
        text_color = "black" if self.is_color_light(current_qcolor) else "white"
        ax.yaxis.get_offset_text().set_color(text_color)

        self.profile_canvases[tab].draw()

    def update_point(self, x, y, tab):
        # MatPlotLib Canvas (Energy Profile)
        ax = self.profile_canvases[tab].axes
        canvas = self.profile_canvases[tab]
        # remove previous point (if available) 
        if self.pl1[tab]:
            try:
                line = self.pl1[tab].pop(0) # Calls 2D Line Object
                line.remove()               # deletes it from MatPlotLib Canvas
            except (ValueError, IndexError, Exception):
                pass
        # Draw new point and save to self.pl1[tab]; tab - Plotter ID
        new_point_list = ax.plot(x, y, 'o', color="#FF0000", markersize=6, zorder=5)
        self.pl1[tab] = new_point_list 
        # keep offset (y-axis) consistent
        bg_color_rgba = canvas.figure.get_facecolor()
        current_qcolor = QColor.fromRgbF(*bg_color_rgba)
        text_color = "black" if self.is_color_light(current_qcolor) else "white"
        ax.yaxis.get_offset_text().set_color(text_color)
        # Refresh Plot Area
        self.profile_canvases[tab].draw()

    def draw_point(self, x, y, id, tab, data_):
        self.update_point(x,y,tab)
        try:
            plotter = self.geo_plotters[tab]
            plotter.clear_actors() # clear PyVista Plotter 
            #plotter.enable_anti_aliasing() 
            visual_objects = draw_mol(data_.atom_points[id], data_.atom_types[id], 
                        self.cpk_colors,self.cov_radii, self.default_radius, is_gpaw=data_.is_gpaw)
            for mesh, args in visual_objects:
                    if tab == 2: 
                        plotter.add_mesh(mesh, reset_camera=False, smooth_shading=True, **args)
                        if not hasattr(self, 'camera_initialized'):
                            plotter.reset_camera()
                            plotter.camera.zoom(0.7)
                            self.camera_initialized = True
                            self.first_load_done = True
                    else: 
                        plotter.add_mesh(mesh, smooth_shading=True, **args)
            plotter.render()
        except:
            None

    def plot_picked(self, tab, idx):  # select point in Energy Profile
        name = self.data_attached[tab] # dataset connected to Plotter ID [tab]
        data_ = self.dataset_dict.get(name) # retrieve dataset from dict
        x = idx
        y = data_.energies[idx]
        self.draw_point(x, y, idx, tab, data_)

        atom_ids = data_.atom_types[idx]
        symbols = [Z_TO_SYMBOL.get(aid, "X") for aid in atom_ids]
        types = []
        for i in range(len(symbols)):
            label = f"{i:3d}: {symbols[i]}"
            types.append(label)
        if tab < 2:
            self.types_model[tab].setStringList(types) # write Atom List to Listbox

    def on_plot_picked(self, event):  # event procedure
        clicked_canvas = event.canvas
        tab = self.profile_canvases.index(clicked_canvas)
        idx = event.ind[0]
        self.plot_picked(tab, idx)
        
    def on_atom_selection_changed(self): # select Atom in Atom_List
        # retrieve active sender that emitted the signal
        sender_model = self.sender() 
        # get corresponding plotter ID
        tab = 0 if sender_model == self.types_list[0].selectionModel() else 1
        
        # get all currently selected lines (Atom_List)
        selected_rows = [idx.row() for idx in self.types_list[tab].selectedIndexes()]

        # refresh geo_plotter and highlight selected atoms
        self.update_single_viewer(tab, highlight_ids=selected_rows)

    def update_single_viewer(self, tab, highlight_ids):  # refresh and highlight atoms after click on atom 
        # get dataset name connected to the selected plotter
        name = self.data_attached.get(tab)
        if not name: return # error handler
        data_ = self.dataset_dict.get(name) # get dataset from dict
        
        # get currently selected point from Energy Profile
        curr_frame = int(self.pl1[tab][0].get_xdata()[0])

        # Empty plotter 
        plotter = self.geo_plotters[tab]
        plotter.clear_actors()
        
        # Redraw structure
        visual_objects = draw_mol(
            data_.atom_points[curr_frame], 
            data_.atom_types[curr_frame], 
            self.cpk_colors, 
            self.cov_radii, 
            self.default_radius,
            highlight_ids=highlight_ids, 
            is_gpaw=data_.is_gpaw
        )
        
        for mesh, args in visual_objects:
            plotter.add_mesh(mesh, smooth_shading=True, **args)
        plotter.render()

    def on_atom_picked(self, mesh, tab):  # select Atom for masking in geo_plotter
        plotter = self.geo_plotters[tab]
        
        # use true coordinates 
        picker = plotter.interactor.GetRenderWindow().GetInteractor().GetPicker()
        click_pos = np.array(picker.GetPickPosition())[:3]

        # get corresponding dataset
        name = self.data_attached.get(tab)
        data_ = self.dataset_dict.get(name)
        curr_frame = int(self.pl1[tab][0].get_xdata()[0])
        all_coords = np.array(data_.atom_points[curr_frame])

        # distance Check
        diff = all_coords - click_pos
        dist_sq = np.sum(diff**2, axis=1)
        picked_atom_idx = np.argmin(dist_sq)
        
        # Select Line in Atom_List (invokes drawing as above, bi-directional)
        model_index = self.types_model[tab].index(picked_atom_idx, 0)
        command = QtCore.QItemSelectionModel.Toggle | QtCore.QItemSelectionModel.Select
        self.types_list[tab].selectionModel().select(model_index, command)

    def next_frame(self, idx):  # used for Animation
        if self.pl1[idx]:
            # get_xdata() provides array, [0] retrieves first value
            line = self.pl1[idx][0]
            current_row = int(line.get_xdata()[0])
        else:
            current_row = 0
        name = self.data_attached[idx]
        if not name:
            return
        data_ = self.dataset_dict.get(name)
        if not data_:
            return
        max_rows = len(data_.energies)
        next_row = current_row + 1
        # Infinite Loop:
        if next_row >= max_rows:
            next_row = 0  
        # index in energy list (Energy Profile) -> triggers on_step_selected
        y = data_.energies[next_row]
        self.draw_point(next_row, y, next_row, idx, data_)

    def toggle_0(self): # Play/Pause geo_plotter 0
        if not self.data_attached.get(0):
            self.log("no data available", "warning")
            return
        if self.is_playing_0:
            self.animation_timer_0.stop()
            self.is_playing_0 = False
        else:
            self.animation_timer_0.start(50)
            self.is_playing_0 = True
    def next_animation_frame_0(self):
        self.next_frame(0)
    #
    def toggle_1(self):
        if not self.data_attached.get(1):
            self.log("no data available", "warning")
            return
        if self.is_playing_1:
            self.animation_timer_1.stop()
            self.is_playing_1 = False
        else:
            self.animation_timer_1.start(50)
            self.is_playing_1 = True
    def next_animation_frame_1(self):
        self.next_frame(1)
    #
    def toggle_2(self):
        if not self.data_attached.get(2):
            self.log("no data available", "warning")
            return
        if self.is_playing_2:
            self.animation_timer_2.stop()
            self.is_playing_2 = False
        else:
            self.animation_timer_2.start(50)
            self.is_playing_2 = True
    def next_animation_frame_2(self):
        self.next_frame(2)
    
    # Menu Options
    def load_trj(self):  # Main Menu load trj. Files
        filters = "Trajectory files (*.xyz *.fxyz *.bxyz);; All Files (*.*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
        self, "Load Trajectory", "", filters)
        if files:
            current=self.list_model.stringList()
            for name in files:
                fname=os.path.basename(name)
                if fname not in current:
                    new_data = MoleculeData.from_xyz(name)
                    self.dataset_dict[fname]=new_data
                    current.append(fname)
                self.log(f"{fname} imported", "success")
            self.list_model.setStringList(current)

    def align(self):
        if not self.data_attached.get(0) or not self.data_attached.get(1):
            self.log("at least one trajectory missing", "error")
            return
        
        data_ = [self.dataset_dict[self.data_attached[i]] for i in range(2)]
        
        lengths = [
            len(data_[0].atom_types[0]),
            len(data_[0].atom_types[-1]),
            len(data_[1].atom_types[0]),
            len(data_[1].atom_types[-1])
        ]

        if len(set(lengths)) != 1:
            self.log(
                f"Automatic flipping failed: Boundary structures have inconsistent atom counts {lengths}. "
                "This happens if fragments leave the system. "
                "Please use 'Alignment masked' to manually connect specific endpoints.", 
                "error"
            )
            return
        
        # Determine the correct flip and the required atom mapping simultaneously
        best_case, mapping, best_rmsd = find_best_flip_strategy(data_[0], data_[1])
        self.log(f"Best alignment strategy: {best_case} (RMSD: {best_rmsd:.4f} Å)", "info")

        # mapping is the result from find_mapping
        # We create a reference array [0, 1, 2, ..., N-1]
        identity_mapping = np.arange(len(mapping))

        # Check if the found mapping deviates from the original order
        if not np.array_equal(mapping, identity_mapping):
            # Count how many atoms actually switched positions
            swapped_count = np.sum(mapping != identity_mapping)
            self.log(f"Atom re-ordering detected: {swapped_count} atoms rearranged to match reference.", "info")
        else:
            self.log("Atom order is already consistent between segments.", "success")

        match best_case:
            case "flip_1":
                data_[1] = self.reverse(data_[1])
            case "flip_0":
                data_[0] = self.reverse(data_[0])
            case "flip_both":
                data_[0] = self.reverse(data_[0])
                data_[1] = self.reverse(data_[1])
        # case: no flip:
        coords1 = data_[0].atom_points[-1] # Reference
        coords2 = data_[1].atom_points[0] # Target
        types = data_[0].atom_types[0]
        self.init(0,data_[0])
        self.init(1,data_[1])
        
        # Compute the final rotation matrix using the mapped coordinates
        # Note: mapping is applied to coords2 to align correct atom pairs
        aligned_coords2, R, centroid_ref, centroid_target, rmsd = align_structures(coords1, coords2[mapping])
        angles = get_euler_angles(R)
        if rmsd < self.rmsd_thr:
            self.log(f"Kabsch Alignment RMSD: {rmsd:.4f} - excellent fit", "success")
        elif rmsd >= self.rmsd_thr:
            self.log(f"Kabsch Alignment RMSD: {rmsd:.4f} - poor fit", "warning")
            if self.bridging == True:
                self.log(f"{self.bridging_pts} extra points for smooth transition at junction will be added", "warning")
        self.log(f"Kabsch Alignment rotation: X={angles[0]:.2f}°, Y={angles[1]:.2f}°, Z={angles[2]:.2f}°", "info")
        self.log(f"Kabsch ref. translation x={centroid_ref[0]:.2f} y={centroid_ref[1]:.2f} z={centroid_ref[2]:.2f}", "info")
        self.log(f"Kabsch target translation x={centroid_target[0]:.2f} y={centroid_target[1]:.2f} z={centroid_target[2]:.2f}", "info")

        # 3. draw overlay in Plotter_3
        self.plotter_3.clear()
        
        # Original Structure
        obj1 = draw_mol(coords1, types, self.cpk_colors, self.cov_radii, self.default_radius, is_gpaw=data_[0].is_gpaw)
        for mesh, args in obj1:
            self.plotter_3.add_mesh(mesh, opacity=0.5, **args) # Leicht transparent

        # Rotated Structure 2
        obj2 = draw_mol(aligned_coords2, types, self.cpk_colors, self.cov_radii, self.default_radius, is_gpaw=data_[1].is_gpaw)
        for mesh, args in obj2:
            # copy **args and add "yellow"
            highlight_args = {**args, "color": "yellow"} 
            self.plotter_3.add_mesh(mesh, **highlight_args)

        self.plotter_3.render()

        # Transform the entire trajectory of segment 2 using the computed matrix
        # This aligns the whole path without changing the original atom indices
        aligned_traj2_coords = transform_trajectory(data_[1].atom_points, R,
                                                         centroid_ref, centroid_target)
        
        trans_pts = []
        trans_tps = []
        if rmsd >= self.rmsd_thr and self.bridging == True:
            # bridge segments in case of high rmsd
            trans_pts, trans_tps = bridge_segments(coords1, aligned_coords2, types, steps=self.bridging_pts) 

        combined_points = np.array(list(data_[0].atom_points) + list(trans_pts) + list(aligned_traj2_coords[1:]))
        combined_types = data_[0].atom_types + list(trans_tps) + data_[1].atom_types[1:]

        # Energy Offset Calculation
        # first energy of Segment 1 must match last energy of Segment 0
        energy_offset = data_[0].energies[-1] - data_[1].energies[0]
        adjusted_energies1 = [e + energy_offset for e in data_[1].energies]

        # merge using the adjusted energies
        combined_energies = (list(data_[0].energies) + 
                            [energy_offset+data_[1].energies[0]] * len(trans_pts) +
                            list(adjusted_energies1[1:]))
        
        #combined_energies = data_[0].energies + data_[1].energies[1:]

        name=f"{data_[0].name}_{data_[1].name}"
        if name in self.dataset_dict:
            del self.dataset_dict[name]
    
        combined_data = MoleculeData(
            name=name,
            atom_points=combined_points,
            atom_types=combined_types,
            energies=combined_energies
        )
        self.dataset_dict[name]=combined_data
        current=self.list_model.stringList()
        if name not in current: 
            current.append(name)
            self.list_model.setStringList(current)
        self.init(2, combined_data)
        self.data_attached[2] = name
        self.log(f"new aligned dataset {name} created from {data_[0].name} and {data_[1].name}", "success")

    def get_alignment_mask(self, tab, total_atoms):
        # get masked atoms from Atoms_List
        excluded = [idx.row() for idx in self.types_list[tab].selectedIndexes()]
        if not excluded:
            # provide Info for user
            self.log(f"Viewer {tab}: No atoms masked, using full system", "warning")
        else:
            self.log(f"Viewer {tab}: {len(excluded)} atoms masked", "info")

        # all other atoms are active for alignment
        return [i for i in range(total_atoms) if i not in excluded]

    def align_masked(self):
        if not self.data_attached.get(0) or not self.data_attached.get(1):
            self.log("at least one trajectory missing", "error")
            return
        # get datasets
        data_ = [self.dataset_dict[self.data_attached[i]] for i in range(2)]
        id = [int(self.pl1[i][0].get_xdata()[0]) for i in range(2)]

        # 1. extract rigid backbone
        indices0 = self.get_alignment_mask(0, len(data_[0].atom_types[id[0]]))
        indices1 = self.get_alignment_mask(1, len(data_[1].atom_types[id[1]]))
        
        if len(indices0) != len(indices1):
            self.log(f"Backbones are not matching: {len(indices0)} vs {len(indices1)}", "error")
            return

        # 2. Mapping & Alignment
        coords_ref = data_[0].atom_points[id[0]][indices0]
        coords_target = data_[1].atom_points[id[1]][indices1]
        
        # IMPORTANT: Prepare type vectors for the mapper
        types_ref_all = np.array(data_[0].atom_types[id[0]])
        types_target_all = np.array(data_[1].atom_types[id[1]])

        types_ref = types_ref_all[indices0]
        types_target = types_target_all[indices1]

        # Find Mapping
        mapping = find_mapping(coords_ref, coords_target, types_ref, types_target)
        indices1_arr = np.array(indices1)
        sorted_indices1 = indices1_arr[mapping] # now parallel to indices0!

        # mapping is the result from find_mapping
        # create a reference array [0, 1, 2, ..., N-1]
        identity_mapping = np.arange(len(mapping))

        # Check if the found mapping deviates from the original order
        if not np.array_equal(mapping, identity_mapping):
            # Count how many atoms actually switched positions
            swapped_count = np.sum(mapping != identity_mapping)
            self.log(f"Atom re-ordering detected: {swapped_count} atoms rearranged to match reference.", "info")
        else:
            self.log("Atom order is already consistent between segments.", "success")

        # Apply Kabsch only on rigid backbone
        coords1_rigid = data_[0].atom_points[id[0]][indices0]
        coords2_rigid = data_[1].atom_points[id[1]][sorted_indices1]
        
        aligned_coords2, R, centroid_ref, centroid_target, rmsd = align_structures(coords1_rigid, coords2_rigid)
        angles = get_euler_angles(R)
        if rmsd < self.rmsd_thr:
            self.log(f"Kabsch Alignment RMSD: {rmsd:.4f} - excellent fit", "success")
        elif rmsd > self.rmsd_thr:
            self.log(f"Kabsch Alignment RMSD: {rmsd:.4f} - poor fit", "warning")
            if self.bridging == True:
                self.log(f"{self.bridging_pts} extra points for smooth transition at junction will be added", "warning")
        self.log(f"Kabsch Alignment rotation: X={angles[0]:.2f}°, Y={angles[1]:.2f}°, Z={angles[2]:.2f}°", "info")
        self.log(f"Kabsch ref. translation x={centroid_ref[0]:.2f} y={centroid_ref[1]:.2f} z={centroid_ref[2]:.2f}", "info")
        self.log(f"Kabsch target translation x={centroid_target[0]:.2f} y={centroid_target[1]:.2f} z={centroid_target[2]:.2f}", "info")

        # overlay plot on geo_plotter_3
        self.plotter_3.clear()
        
        # (Original = Ref)
        obj1 = draw_mol(coords1_rigid, types_ref, self.cpk_colors, self.cov_radii, self.default_radius, is_gpaw=data_[0].is_gpaw)
        for mesh, args in obj1:
            self.plotter_3.add_mesh(mesh, opacity=0.5, **args) # Leicht transparent

        # (Aligned = TARGET)
        obj2 = draw_mol(aligned_coords2, types_target, self.cpk_colors, self.cov_radii, self.default_radius, is_gpaw=data_[1].is_gpaw)
        for mesh, args in obj2:
            # creates copy and highlights in yellow
            highlight_args = {**args, "color": "yellow"} 
            self.plotter_3.add_mesh(mesh, **highlight_args)

        self.plotter_3.render()

        # 3. Transform/Rotate Trajectory (whole molecule masked and un-masked atoms)
        aligned_traj2_coords = transform_trajectory_masked(data_[1].atom_points, R, 
                                                         centroid_ref, centroid_target)

        # 4. Resolve splicing issue:
        # 'common_indices' must be a mapping pair so that create_smooth_transition
        # knows which index in Segment 0 corresponds to which index in Segment 1.
        # We pass the parallel lists:
        mapping_pair = (indices0, sorted_indices1)

        if self.splicing == True:
            # The function must now internally interpolate mapping_pair[0][i] with mapping_pair[1][i]
            trans_pts, trans_tps = create_smooth_transition(
                data_[0].atom_points[id[0]], 
                aligned_traj2_coords[id[1]], 
                data_[0].atom_types[id[0]], # Original Types Segment 0
                data_[1].atom_types[id[1]],# Original Types Segment 1
                mapping_pair,        # Mapping-Paar
                rmsd,
                coords1_rigid, aligned_coords2, types_ref,
                rmsd_thr=self.rmsd_thr,
                bridging_pts=self.bridging_pts,
                is_brigding=self.bridging,
                steps=self.splicing_pts
            )
        else:
            trans_pts, trans_tps = [], []
            self.log("splicing NOT active, NO additional segments for fragment " \
            "phase in and out will be inserted", "warning") 
            # bridge segments in case of high rmsd
            if rmsd >= self.rmsd_thr and self.bridging == True:
                trans_pts, trans_tps = bridge_segments(coords1_rigid, aligned_coords2, types_ref, 
                                                   steps = self.bridging_pts)
        
        # 5. Combine datasets
        # Since Segment 0 and 1 may have different atoms, 
        # 'combined_types' will follow the types of Segment 1 from the splicing point onwards.
        points0 = data_[0].atom_points[:id[0]+1]
        types0 = data_[0].atom_types[:id[0]+1] # remains constant for first part
        energies0_cut = data_[0].energies[:id[0]+1] 

        points1 = aligned_traj2_coords[id[1]:]
        types1 = data_[1].atom_types[id[1]:] # past junction point
        energies1_cut = data_[1].energies[id[1]:]

        combined_points = list(points0) + list(trans_pts) + list(points1[1:])
        combined_types = list(types0) + list(trans_tps) + list(types1[1:])

        # Energy Offset Calculation
        # first energy of Segment 1 must match last energy of Segment 0
        energy_offset = energies0_cut[-1] - energies1_cut[0]
        adjusted_energies1 = [e + energy_offset for e in energies1_cut]


        # merge using the adjusted energies
        last_energy_val = energies0_cut[-1]
        combined_energies = (list(energies0_cut) + 
                            [last_energy_val] * len(trans_pts) + 
                            list(adjusted_energies1[1:]))

        self.log(f"Energy aligned: Offset of {energy_offset:.6f} applied to second segment.", "info")

        name=f"{data_[0].name}_{data_[1].name}"
        if name in self.dataset_dict:
            del self.dataset_dict[name]
    
        combined_data = MoleculeData(
            name=name,
            atom_points=combined_points,
            atom_types=combined_types,
            energies=combined_energies
        )

        self.dataset_dict[name]=combined_data
        current=self.list_model.stringList()
        if name not in current: 
            current.append(name)
            self.list_model.setStringList(current)
        self.init(2, combined_data)
        self.data_attached[2] = name
        self.log(f"new aligned dataset {name} created from {data_[0].name} and {data_[1].name}, using masked coordinates", "success")
     
    def help(self):
        if not hasattr(self, 'help_win'):
            self.help_win = HelpWindow(self)
        self.help_win.show()
        self.help_win.raise_()

    def credits(self):
        if not hasattr(self, 'credits_win'):
            self.credits_win = CreditsWindow(self)
        self.credits_win.show()
        self.credits_win.raise_()

    def show_settings(self):
        # current values in main app are handed over to grid_settings dialog
        dialog = SettingsDialog(self, self.bridging, self.rmsd_thr, self.bridging_pts,  self.splicing, self.splicing_pts, self.fps, self.qual)
        # User clicks 'Apply':
        if dialog.exec_() == QtWidgets.QDialog.Accepted:
            new_data = dialog.get_values()
            if new_data:
                # new values are handed over to main app
                self.bridging, self.rmsd_thr, self.bridging_pts,  self.splicing, self.splicing_pts, self.fps, self.qual = new_data

    # geo_plotter drop-down 
    def show_geo_menu(self, pos):
        widget = self.sender()
        plotter_idx = [p.interactor for p in self.geo_plotters].index(widget)
        plotter = self.geo_plotters[plotter_idx]
        # --- SAFETY FIX ---
        # 1. Stop all active VTK mouse events
        plotter.interactor.GetRenderWindow().GetInteractor().ExitCallback()
        # 2. Briefly release focus on the Qt side to ensure the menu takes priority
        widget.clearFocus()
        # ------------------

        menu = QtWidgets.QMenu(self)
        
        # 1. Define menu structure
        if plotter_idx == 3:  
            actions = {
                "Change Bkgr Color": self.handle_change_bkgr,
                "Save PNG": self.handle_save_png,
                "Copy Image to Clipboard": self.handle_copy_img
                }
        else:
            # Easily extendable here
            actions = {
                "Change Bkgr Color": self.handle_change_bkgr,
                "Reverse Order": self.handle_reverse,
                "Save XYZ": self.handle_save_xyz,
                "Save PNG": self.handle_save_png,
                "Copy Image to Clipboard": self.handle_copy_img,
                "Export Video": self.handle_export_video,
                "Export POV-Ray inc": self.handle_povray,
                "Export Blender mult": self.handle_blender_mult,
                "Export Blender one": self.handle_blender_one
            }

        # 2. Dynamically add actions
        for label, func in actions.items():
            action = menu.addAction(label)
            # Store the function directly in the action object via lambda
            action.triggered.connect(lambda checked=False, f=func, idx=plotter_idx: f(idx))

        # 3. Validation (Gray out)
        if len(plotter.renderer.actors) <= 1:
            menu.setEnabled(False)

        menu.exec_(widget.mapToGlobal(pos))

        # --- THE CRITICAL FOCUS & INPUT UNBLOCKING CHAIN ---
        # 1. Force the internal VTK state machine to exit any active dolly operations immediately
        if hasattr(plotter.iren, 'RightButtonReleaseEvent'):
            self.plotter.iren.RightButtonReleaseEvent()
        
        iren_style = plotter.iren.get_interactor_style()
        if iren_style is not None:
            if hasattr(iren_style, 'EndDolly'):
                iren_style.EndDolly()
            if hasattr(iren_style, 'EndInteraction'):
                iren_style.EndInteraction()
        
        # 3. Re-initialize and sync the core VTK interactor pipeline
        plotter.iren.initialize()
        if hasattr(plotter.iren, 'InvokeEvent'):
            plotter.iren.InvokeEvent("MouseMoveEvent")
        
        # 4. Force OS window handles to release focus constraints back to main process
        if hasattr(plotter.iren, 'ForceFocus'):
            self.plotter.iren.ForceFocus()
        
        self.activateWindow()

        # Execute clean screen buffer redraw
        plotter.render()

    def handle_change_bkgr(self, idx):
        plotter = self.geo_plotters[idx]
        
        # Select Main color
        bg_color = pv.Color(plotter.background_color).name
        color_bottom = QColorDialog.getColor(QColor(bg_color), self, "Wähle Boden-Farbe (oder Hauptfarbe)")
        
        if not color_bottom.isValid():
            return

        # Optional: select second color 
        msg = QMessageBox()
        msg.setWindowTitle("Background Style")
        msg.setText("Select second color for gradient?")
        msg.setStandardButtons(QMessageBox.Yes | QMessageBox.No)
        msg.setDefaultButton(QMessageBox.No)
        
        if msg.exec() == QMessageBox.Yes:
            color_top = QColorDialog.getColor(QColor("white"), self, "Select top color for gradient")
            if color_top.isValid():
                # linear color gradient color_bottom zu color_top 
                plotter.set_background(color_bottom.name(), top=color_top.name())
        else:
            # no gradient
            plotter.set_background(color_bottom.name())
        self.log("background changed", "info")
        plotter.render()

    def reverse(self, data_):
        data_.atom_types = data_.atom_types[::-1]
        data_.atom_points = data_.atom_points[::-1]
        data_.energies = data_.energies[::-1]
        return data_
    def handle_reverse(self, idx):
        obj = self.data_attached[idx]
        data_ = self.dataset_dict.get(obj)
        if data_ is None:return
        data_ = self.reverse(data_)
        self.dataset_dict[data_.name]=data_
        self.init(idx, data_)

    def handle_save_xyz(self, idx):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export Trajectory", 
                    f'combined_trj.xyz', 
                    "XYZ (*.xyz)"
                    )
        if not path: # no file selected ("exit")
            return
        
        obj = self.data_attached[idx]
        data_ = self.dataset_dict.get(obj)
        if data_ is None: return

        new_name=os.path.splitext(os.path.basename(path))[0]

        #Update Dictionary
        if obj != new_name:
            self.dataset_dict[new_name] = self.dataset_dict.pop(obj)
            data_.name = new_name
            self.data_attached[idx] = new_name
        
        #Update ListBox
        current_list = self.list_model.stringList()
        if obj in current_list:
            l_idx = current_list.index(obj)
            current_list[l_idx] = new_name
            self.list_model.setStringList(current_list)

        #write xyz
        n_steps = len(data_.energies)
        with open(path, 'w') as f:
            for j in range(n_steps):
                try:
                    n_atoms = len(data_.atom_types[j])
                    f.write(f"{n_atoms}\n")
                    energy = data_.energies[j] if data_.energies[j] is not None else 0.0
                    f.write(f"Energy: {energy:16.10f}\n")
                    for i in range(n_atoms):
                        atom_coord = data_.atom_points[j][i]
                        at_num = data_.atom_types[j][i]
                        symbol = Z_TO_SYMBOL.get(at_num, "X") 
                        f.write(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")
                except Exception as e:
                    self.log(f"Error in Frame {j}: {e}", "error")
                    continue
        self.log(f"xyz data {data_.name} written as: {os.path.basename(path)}", "success")

        # Create split script
        self.split_dialog.exec_()
        clicked = self.split_dialog.clickedButton()
        script_map = {
            self.btn_orca: ("ORCA", create_split_orca),
            self.btn_nwchem: ("NWChem", create_split_nw),
            self.btn_psi4: ("Psi4", create_split_psi4)
        }

        if clicked in script_map:
            name, func = script_map[clicked]
            try: 
                # Führt die zugehörige Funktion direkt aus
                script_name = func(path)
                self.log(f"{name} batch template created: {os.path.basename(script_name)}", "success")
            except Exception as e:
                self.log(f"Failed to create {name} template: {str(e)}", "error")
    
    def handle_save_png(self, idx):
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image.png", "Image (*.png)")
        if path:
            self.geo_plotters[idx].screenshot(path)
            self.log(f"image saved, {os.path.basename(path)}", "success")

    def handle_copy_img(self, idx):
        plotter = self.geo_plotters[idx]

        try:
            # 2. Capture the current view as an RGB numpy array
            # 'return_img=True' prevents saving to a file on disk
            img_array = plotter.screenshot(None, return_img=True)
            
            # 3. FIX: Ensure the array is C-contiguous to avoid 'BufferError' in QImage
            img_array = np.ascontiguousarray(img_array)
            
            # 4. Create QImage from the numpy buffer
            height, width, _ = img_array.shape
            bytes_per_line = 3 * width
            
            # Using .copy() ensures the clipboard data persists after the function ends
            q_image = QtGui.QImage(
                img_array.data, 
                width, 
                height, 
                bytes_per_line, 
                QtGui.QImage.Format_RGB888
            ).copy()
            
            # 5. Push the image to the system clipboard
            QtWidgets.QApplication.clipboard().setImage(q_image)
            self.log(f"3D View {idx} (without axes) copied to clipboard", "success")

        except Exception as e:
            self.log(f"Failed to copy image: {str(e)}", "error")

    def handle_export_video(self, idx):
        # Load FFmpeg plugin and point imageio to the bundled binary across all platforms
        try:
            import imageio.plugins.ffmpeg
            import imageio_ffmpeg
            os.environ["IMAGEIO_FFMPEG_EXE"] = imageio_ffmpeg.get_ffmpeg_exe()
        except Exception:
            if platform.system() == "Darwin":
                QMessageBox.critical(self, "Export Error", "FFmpeg not found.")
                return

        # 1. Define target file (use your save_file_dialog wrapper if defined)
        path, _ = QFileDialog.getSaveFileName(self, "Save Video", "animation.mp4", "Video (*.mp4);;GIF (*.gif)")
        if not path:
            return

        # 2. Get data
        name = self.data_attached.get(idx)
        data_ = self.dataset_dict.get(name)
        if not data_:
            return

        plotter = self.geo_plotters[idx]
        length = len(data_.atom_points)
        sys_platform = platform.system()
        is_linux = (sys_platform == "Linux")

        # 3. Start Movie-Writer
        qual = self.qual
        if sys_platform == "Darwin":
            plotter.open_movie(path, framerate=self.fps, quality=self.qual, macro_block_size=1)
        else:
            if self.qual > 8:
                qual = 8
                self.log("⚠️ Quality parameter temporarily reduced to '8' for cross-platform compatibility", "warning")

            # Activate OpenGL context after menu click & render synchronously
            plotter.render_window.MakeCurrent()
            plotter.render_window.Render()
            h, w, _ = plotter.image.shape
            w_target, h_target = w // 2 * 2, h // 2 * 2
            plotter.open_movie(
                path,
                framerate=self.fps,
                quality=qual,
                macro_block_size=None,
            )

        # ProgressBar
        self.progressBar.setFormat("Video Export started... %p%")
        self.progressBar.setRange(0, length)
        self.progressBar.show()
        self.cancel_export.show()
        self.abort_export = False

        # Block Zoom
        plotter.enable_terrain_style(mouse_wheel_zooms=False)

        if is_linux:
            plotter.setUpdatesEnabled(False)

        try:
            # 4. Iterate through frames
            for i in range(length):
                if is_linux:
                    plotter.suppress_rendering = True
                try:
                    plotter.clear_actors()

                    # === THE SYNCHRONOUS SAFETY NET ===
                    if getattr(self, 'abort_export', False):
                        if hasattr(plotter, 'mwriter') and plotter.mwriter is not None:
                            try:
                                plotter.mwriter.close()
                            except Exception as e:
                                print(f"Safe movie closure warning: {e}")

                        if path and os.path.exists(path):
                            try:
                                os.remove(path)
                                self.log(f"Unfinished animation file safely deleted: {os.path.basename(path)}", "warning")
                            except Exception as e:
                                self.log(f"Could not delete temporary MP4 file: {e}")

                        self.progressBar.setRange(0, 100)
                        self.progressBar.setValue(0)
                        self.progressBar.hide()
                        self.cancel_export.hide()
                        self.cancel_export.setEnabled(True)
                        self.plot_picked(idx, i)
                        plotter.enable_terrain_style(mouse_wheel_zooms=True)
                        self.log("MP4 Export aborted by user.", "warning")
                        return

                    # Draw molecules
                    visual_objects = draw_mol(
                        data_.atom_points[i],
                        data_.atom_types[i],
                        self.cpk_colors,
                        self.cov_radii,
                        self.default_radius,
                        is_gpaw=data_.is_gpaw
                    )

                    for mesh, args in visual_objects:
                        plotter.add_mesh(
                            mesh,
                            reset_camera=False,
                            smooth_shading=True,
                            render=not is_linux,
                            **args
                        )
                finally:
                    if is_linux:
                        plotter.suppress_rendering = False

                if sys_platform == "Darwin":
                    plotter.write_frame()
                else:
                    plotter.render_window.MakeCurrent()
                    plotter.render_window.Render()
                    current_img = plotter.image
                    current_img = current_img[:h_target, :w_target]
                    plotter.mwriter.append_data(current_img)

                # Energy profile update
                y = data_.energies[i]
                x = i
                self.update_point(x, y, idx)

                # GUI Update
                self.progressBar.setValue(i + 1)
                QtWidgets.QApplication.processEvents()

        finally:
            if is_linux:
                plotter.setUpdatesEnabled(True)
                plotter.update()

        # 5. Finish
        plotter.enable_terrain_style(mouse_wheel_zooms=True)

        try:
            if hasattr(plotter, 'mwriter') and plotter.mwriter:
                plotter.mwriter.close()
            else:
                plotter.close()
                plotter.render()
        except Exception as e:
            self.log(f"error: {e}", "error")
        finally:
                # Important: reset mwriter to reactivate make_flicker_free
                plotter.mwriter = None

        self.progressBar.hide()
        self.cancel_export.hide()
        self.log(f"video export complete, {os.path.basename(path)}", "success")

    def handle_povray(self, idx):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export POV-Ray inc", 
                    f'combined.inc', 
                    "INC (*.inc)"
                    )
        if not path: # Cancel
            return
        
        obj = self.data_attached[idx]
        data_ = self.dataset_dict.get(obj)
        if data_ is None: return
        length = int(len(data_.energies))
        object=os.path.splitext(os.path.basename(path))[0]
        export_pov_header(length,path,object)
        for i in range(length):
            export_pov_mol(np.array(data_.atom_points[i]),data_.atom_types[i],self.cov_radii,
                           self.default_radius,self.cpk_colors,path,object,i+1, is_gpaw=data_.is_gpaw)
        self.log(f"POV-Ray *.inc written: {os.path.basename(path)}", "success")

    ### Blender MULTI File:
    def on_export_finished(self, success, folder, script_name):
        self.progressBar.setFormat(f"")
        self.progressBar.hide()
        self.cancel_export.hide()
        self.cancel_export.setEnabled(True)
        if success:
            generate_blender_script_multi(folder, script_name)
            self.log(f"Blender multi file export done to {os.path.basename(folder)}", "success")
            self.log(f"Blender Import and Animate Script written to {os.path.basename(script_name)}", "success")
        else:
            self.log(f"Export canceled", "warning")
            if os.path.exists(folder):
                reply = QMessageBox.question(
                    self,
                    "Delete Directory?",
                    f"The export was canceled or finished.\nDo you want to permanently delete the folder:\n'{os.path.basename(folder)}'?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.No  # Set 'No' as default safety fallback
                )
                if reply == QMessageBox.StandardButton.Yes:
                    try:
                        # The lambda catches the error, forces write permissions, and re-runs the deletion
                        shutil.rmtree(folder, onexc=lambda f, p, e: (os.chmod(p, 0o777), f(p)))
                        self.log(f"Cleared directory: {os.path.basename(folder)}", "warning")
                    except Exception as e:
                        self.log(f"Failed to clear directory: {str(e)}", "error")
                else:
                    self.log(f"Directory preserved at user request: {os.path.basename(folder)}", "warning")

    def request_stop_worker(self):
        if hasattr(self, 'worker'):
            self.worker.stop()
            self.cancel_export.setEnabled(False) # prevents double click
        if hasattr(self, 'one_worker'):  # Blender One
            self.one_worker.stop()
            self.cancel_export.setEnabled(False) # prevents double click
        self.abort_export = True # non worker export, mp4
        
    def update_progress(self, val):
        self.progressBar.setValue(val)
        if val > 0:
            self.progressBar.setFormat(f"writing frames {val}% ...")

    def handle_blender_mult(self, idx):
        # Select Folder
        folder = QFileDialog.getExistingDirectory(None, "Select Export Directory")
        if not folder:
            return
        
        obj = self.data_attached[idx]
        data_ = self.dataset_dict.get(obj)
        if data_ is None: return
    
        base_name = "trj_step" # For the file: trj_step_001.glb
        obj_prefix = "mol" # For the object inside: mol_001
        script_name = "import_and_animate.py" # blender Script

        raw_points = [np.array(p) for p in data_.atom_points]
        raw_types = list(data_.atom_types)
        pure_cpk = dict(self.cpk_colors) 
        pure_radii = dict(self.cov_radii)
        def_rad = self.default_radius
        is_gpaw = data_.is_gpaw

        # 2. Create the list of tasks for EVERY frame
        # This is the list the executor will iterate over later
        tasks = [
            (i, raw_points[i], raw_types[i], pure_cpk, pure_radii, def_rad, folder, base_name, obj_prefix, is_gpaw)
            for i in range(len(raw_points))
        ]

        self.progressBar.setFormat("Bld Export started... %p%")
        self.progressBar.show()
        self.cancel_export.show()

        self.worker = ExportWorker(tasks, folder, base_name, obj_prefix, script_name, is_gpaw)
        self.worker.progress.connect(self.update_progress)
        self.worker.finished.connect(self.on_export_finished)
        self.worker.start()

    ### Blender ONE File :
    def on_one_file_finished(self, success, path, result):
        self.progressBar.hide()
        self.progressBar.setRange(0, 100) # reset progressbar
        self.cancel_export.hide()
        self.cancel_export.setEnabled(True)
        if success:
            if result == '':
                result = "script.py"
            # generate blender script
            generate_blender_script_one(result)
            self.log(f"Blender One File export complete, file written: {os.path.basename(path)}", "success")
            self.log(f"Blender Import and Animate Script written to: {os.path.basename(result)}", "success")
        else:
            if result == 'canceled':  # see self.request_stop_worker() from Blender Multi
                self.log(f"Blender One File export canceled by user request", "warning")
            else:
                self.log(f"Blender One File export Error: {result}", "error")
    def handle_blender_one(self, idx):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export Blender glb", 
                    "combined.glb", 
                    "GLB (*.glb)"
                    )
        if not path:
            return
        
        obj = self.data_attached[idx]
        data_ = self.dataset_dict.get(obj)
        if data_ is None: return
        
        obj_prefix = "mol" # For the object inside: mol_001

        path_obj = Path(path)
        script_base = f"{path_obj.stem}_import_and_animate.py"
        script_name = path_obj.with_name(script_base)

        self.progressBar.setRange(0, 0) 
        self.progressBar.setTextVisible(True)
        self.progressBar.show()
        self.cancel_export.show()
        self.one_worker = OneFileExportWorker(data_, path, obj_prefix, script_name, self.cpk_colors, 
                                          self.cov_radii, self.default_radius, is_gpaw=data_.is_gpaw)
        self.one_worker.export_finished.connect(self.on_one_file_finished)
        self.one_worker.start()

    def is_color_light(self, qcolor):
            # RGB-Werte (0-255) holen
            r, g, b = qcolor.red(), qcolor.green(), qcolor.blue()
            
            # HSP-Luminanz-Formel (Berücksichtigt die menschliche Wahrnehmung)
            # Werte > 127.5 gelten als "hell"
            brightness = (0.299 * r + 0.587 * g + 0.114 * b)
            return brightness > 127.5
    
    # energy profile plotter drop-down
    def show_profile_menu(self, pos):
        canvas = self.sender()
        canvas_idx = self.profile_canvases.index(canvas)
        
        menu = QtWidgets.QMenu()
        change_bkgr = menu.addAction("Change Background")
        save_png = menu.addAction("Save Graph as PNG")
        save_txt = menu.addAction("Sava Data as TXT")
        copy_data = menu.addAction("Copy Data to Clipboard")
        copy_img = menu.addAction("Copy Image to Clipboard")

        if not canvas.axes.get_lines():
            menu.setEnabled(False)

        action = menu.exec_(canvas.mapToGlobal(pos))
        if action == change_bkgr:
            color = QColorDialog.getColor(QColor("white"), self, "Select color")
            if color.isValid():
                canvas = self.profile_canvases[canvas_idx]
                ax = canvas.axes
                text_color = "black" if self.is_color_light(color) else "white"
                
                # change color
                canvas.figure.set_facecolor(color.name())
                ax.set_facecolor(color.name())
                ax.tick_params(colors=text_color)
                
                # Y-Offset
                ax.yaxis.get_offset_text().set_color(text_color)

                # Frame
                for spine in ax.spines.values():
                    spine.set_edgecolor(text_color)
                
                canvas.draw()


        if action == save_png:
            path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image.png", "Image (*.png)")
            if path:
                self.profile_canvases[canvas_idx].axes.figure.savefig(path)
                self.log(f"Image saved to {os.path.basename(path)}", "success")
        if action == save_txt:
            path, _ = QFileDialog.getSaveFileName(None, "Save Data", "text.txt", "text (*.txt)")
            if path:
                obj = self.data_attached[canvas_idx]
                data_ = self.dataset_dict.get(obj)
                if data_ is None:return
                n = len(data_.energies)
                with open(path, 'w') as f:
                    f.write(f"Step   Energy  IRC Name: {data_.name}\n")
                    for i in range(n):
                        f.write(f"{i}      {data_.energies[i]:16.10f}\n")
                self.log(f"Energy profile {data_.name} saved to: {os.path.basename(path)}", "success")
        if action == copy_data:
            obj = self.data_attached[canvas_idx]
            data_ = self.dataset_dict.get(obj)
            lines = ["\tEnergies"] # Header
            for i, energy in enumerate(data_.energies):
                lines.append(f"{i}\t{energy}")
            
            output = "\n".join(lines)
            pyperclip.copy(output)
            self.log(f"{data_.name} copied to clipboard", "success")
        if action == copy_img:
            canvas = self.profile_canvases[canvas_idx]
            # In Puffer speichern
            buffer = io.BytesIO()
            canvas.figure.savefig(buffer, format='png', bbox_inches='tight')
            
            # In QImage umwandeln und in Clipboard laden
            image = QtGui.QImage.fromData(buffer.getvalue())
            QtWidgets.QApplication.clipboard().setImage(image)
            self.log("Graph image copied to clipboard", "success")

if __name__ == '__main__':
    app = QtWidgets.QApplication(sys.argv)    
    window = MoleculeApp()
    window.show() 
    if platform.system() == "Darwin":
        # macOS Fokus-Fix
        window.raise_()
        window.activateWindow()
    
    sys.exit(app.exec())