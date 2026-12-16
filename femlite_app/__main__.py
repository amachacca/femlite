"""Launch with python -m femlite_app --json models/muros_acoplados.json."""
import argparse
from pathlib import Path
from .document import read_document


def main():
    parser = argparse.ArgumentParser(description="FEMLite: aplicación de análisis 2D")
    parser.add_argument("--json", type=Path, help="Modelo geométrico JSON")
    args = parser.parse_args()
    from PySide6.QtWidgets import QApplication, QFileDialog
    from .window import Application
    app = QApplication.instance() or QApplication([])
    default = Path.cwd() / "models" / "muros_acoplados.json"
    path = args.json or (default if default.is_file() else None)
    if path is None:
        selected, _ = QFileDialog.getOpenFileName(None, "Abrir modelo", "", "Modelo JSON (*.json)")
        if not selected:
            return
        path = Path(selected)
    try:
        doc = read_document(path)
    except Exception as exc:
        parser.error(str(exc))
    window = Application(doc)
    window.show()
    app.exec()


if __name__ == "__main__":
    main()
