import os, sys, subprocess
from PySide6.QtWidgets import QDialog, QVBoxLayout, QTextEdit

if not sys.platform.startswith("linux"):
    from PySide6.QtWebEngineWidgets import QWebEngineView

from PySide6.QtCore import QUrl

os.environ["QT_LOGGING_RULES"] = "*.warning=false"

import os
import sys
import webbrowser
from pathlib import Path
from PySide6.QtWidgets import QDialog, QVBoxLayout, QMessageBox
from PySide6.QtCore import QUrl

# WebEngine-Module nur unter macOS / Windows laden
if not sys.platform.startswith("linux"):
    from PySide6.QtWebEngineWidgets import QWebEngineView
    from PySide6.QtWebEngineCore import QWebEngineSettings

os.environ["QT_LOGGING_RULES"] = "*.warning=false"


class HelpWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)

        # determine path to index.html (all OS)
        aktueller_ordner = os.path.dirname(os.path.abspath(__file__))
        manual_ordner = os.path.join(aktueller_ordner, "manual")
        self.startseiten_pfad = os.path.abspath(os.path.join(manual_ordner, "index.html"))

        # Do not build QtWebEngine-Widget under linux
        if sys.platform.startswith("linux"):
            return

        # --- from here macOS / Windows ---
        self.setWindowTitle("OrbVista Help & Manual")
        self.resize(900, 600)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.browser = QWebEngineView()
        layout.addWidget(self.browser)

        if os.path.exists(self.startseiten_pfad):
            ziel_url = QUrl.fromLocalFile(self.startseiten_pfad)
            self.browser.setUrl(ziel_url)
        else:
            self.browser.setHtml(
                f"<h1>Manual file not found at:<br>{self.startseiten_pfad}</h1>"
            )

    def show(self):
        if sys.platform.startswith("linux"):
            if os.path.exists(self.startseiten_pfad):
                url = Path(self.startseiten_pfad).as_uri()
                
                # secure environment for system-browser
                clean_env = os.environ.copy()
                clean_env.pop("LD_LIBRARY_PATH", None)
                
                # open standard browser vie xdg-open w/o KDE/Qt conflict
                subprocess.Popen(["xdg-open", url], env=clean_env)
            else:
                QMessageBox.warning(
                    self.parent(),
                    "Manual not found",
                    f"Manual file not found at:\n{self.startseiten_pfad}",
                )
            return

        super().show()

    def raise_(self):
        # prevents raising of an empty dialog under Linux
        if sys.platform.startswith("linux"):
            return
        super().raise_()

class CreditsWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("OrbVista Credits")
        self.resize(600, 400)
        layout = QVBoxLayout(self)
        
        self.text_area = QTextEdit()
        self.text_area.setReadOnly(True)

        help_text_html = self.load_help_content()
        self.text_area.setHtml(help_text_html) 
        layout.addWidget(self.text_area)

    def load_help_content(self):
        file_path = os.path.join(os.path.dirname(__file__), "./credits.html")
        if os.path.exists(file_path):
            with open(file_path, "r", encoding="utf-8") as f:
                return f.read()
        return "<h1>Credits file not found.</h1>"