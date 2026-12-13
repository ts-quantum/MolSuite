import os
import sys
import subprocess
from pathlib import Path

from PySide6.QtWidgets import QDialog, QVBoxLayout, QMessageBox, QTextEdit
from PySide6.QtCore import QUrl

# Load WebEngine modules only on macOS and Windows
if not sys.platform.startswith("linux"):
    from PySide6.QtWebEngineWidgets import QWebEngineView
    from PySide6.QtWebEngineCore import QWebEngineSettings

os.environ["QT_LOGGING_RULES"] = "*.warning=false"


class HelpWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)

        # Determine path to index.html across all platforms
        current_dir = os.path.dirname(os.path.abspath(__file__))
        manual_dir = os.path.join(current_dir, "manual")
        self.start_page_path = os.path.abspath(os.path.join(manual_dir, "index.html"))

        # Do not initialize QtWebEngineView under Linux
        if sys.platform.startswith("linux"):
            return

        # --- macOS & Windows internal browser window ---
        self.setWindowTitle("OrbVista Help & Manual")
        self.resize(900, 600)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.browser = QWebEngineView()
        layout.addWidget(self.browser)

        if os.path.exists(self.start_page_path):
            target_url = QUrl.fromLocalFile(self.start_page_path)
            self.browser.setUrl(target_url)
        else:
            self.browser.setHtml(
                f"<h1>Manual file not found at:<br>{self.start_page_path}</h1>"
            )

    def show(self):
        if sys.platform.startswith("linux"):
            if os.path.exists(self.start_page_path):
                url = Path(self.start_page_path).as_uri()

                # Create a clean environment without PySide6 LD_LIBRARY_PATH to prevent KDE/Qt conflicts
                clean_env = os.environ.copy()
                clean_env.pop("LD_LIBRARY_PATH", None)

                # Open default system browser via xdg-open
                subprocess.Popen(["xdg-open", url], env=clean_env)
            else:
                QMessageBox.warning(
                    self.parent(),
                    "Manual not found",
                    f"Manual file not found at:\n{self.start_page_path}",
                )
            return

        super().show()

    def raise_(self):
        # Prevent raising an empty, hidden dialog under Linux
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