"""Launch with python -m femlite_app --json models/muros_acoplados.json."""
import argparse
from pathlib import Path
from .document import read_document


def main():
    parser=argparse.ArgumentParser(description="FEMLite: aplicación de análisis 2D")
    parser.add_argument("--json",type=Path,help="Modelo geométrico JSON")
    args=parser.parse_args()
    import tkinter as tk
    from tkinter import filedialog
    from .window import Application
    root=tk.Tk()
    root.withdraw()
    default=Path.cwd()/"models"/"muros_acoplados.json"
    path=args.json or (default if default.is_file() else None)
    if path is None:
        selected=filedialog.askopenfilename(filetypes=[("Modelo JSON","*.json")],parent=root)
        if not selected:
            root.destroy()
            return
        path=Path(selected)
    try:
        doc=read_document(path)
    except Exception as exc:
        root.destroy()
        parser.error(str(exc))
    Application(doc,root)
    root.deiconify()
    root.mainloop()


if __name__=="__main__":
    main()
