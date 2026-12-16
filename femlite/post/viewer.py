"""Lightweight Tk desktop viewer with one embedded Matplotlib canvas."""
from .session import PlotSession, LABELS


class ResultViewer:
    def __init__(self, model, *, scale=1., cmap="viridis", **kwargs):
        import tkinter as tk
        from tkinter import ttk
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        self.session = PlotSession(model, scale=scale, cmap=cmap, **kwargs)
        try:
            self.root = tk.Tk()
        except tk.TclError as exc:
            raise RuntimeError("No se pudo abrir una ventana Tk. Usa --no-show --output resultados en un entorno sin pantalla.") from exc
        self.root.title("FemLite | Postprocesamiento")
        self.root.geometry("1120x800")
        self.root.minsize(800, 550)
        outer = ttk.Frame(self.root, padding=10)
        outer.pack(fill="both", expand=True)
        panel = ttk.Frame(outer)
        panel.pack(side="left", fill="y")
        scroll = tk.Canvas(panel, width=265, highlightthickness=0)
        scrollbar = ttk.Scrollbar(panel, orient="vertical", command=scroll.yview)
        scroll.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        scroll.pack(side="left", fill="y", expand=True)
        sidebar = ttk.Frame(scroll, padding=(0, 0, 12, 0))
        window = scroll.create_window((0, 0), window=sidebar, anchor="nw")
        sidebar.bind("<Configure>", lambda event: scroll.configure(scrollregion=scroll.bbox("all")))
        scroll.bind("<Configure>", lambda event: scroll.itemconfigure(window, width=event.width))
        canvas_frame = ttk.Frame(outer)
        canvas_frame.pack(side="right", fill="both", expand=True)
        ttk.Label(sidebar, text="Modelo y resultados", font=("TkDefaultFont", 13, "bold")).pack(anchor="w", pady=(0, 10))
        self.model_visible = tk.BooleanVar(value=True)
        ttk.Checkbutton(sidebar, text="Modelo (malla, apoyos, cargas)",
                        variable=self.model_visible, command=self.refresh).pack(anchor="w")
        ttk.Separator(sidebar).pack(fill="x", pady=8)
        ttk.Label(sidebar, text="Un resultado a la vez").pack(anchor="w", pady=(0, 5))
        self.checks = {}
        self.selected = None
        for q in self.session.options:
            var = tk.BooleanVar()
            self.checks[q] = var
            ttk.Checkbutton(sidebar, text=LABELS.get(q, " ".join(p for p in q if p)),
                            variable=var, command=lambda key=q: self.choose(key)).pack(anchor="w", pady=1)
        ttk.Separator(sidebar).pack(fill="x", pady=8)
        self.scale = tk.StringVar(value=f"{scale:.6g}")
        ttk.Label(sidebar, text="Escala de deformada").pack(anchor="w")
        entry = ttk.Entry(sidebar, textvariable=self.scale, width=15)
        entry.pack(anchor="w", pady=3)
        ttk.Button(sidebar, text="Aplicar escala", command=self.refresh).pack(anchor="w")
        ttk.Button(sidebar, text="Guardar vista PNG", command=self.save).pack(anchor="w", pady=6)
        self.status = tk.StringVar()
        ttk.Label(canvas_frame, textvariable=self.status).pack(side="bottom", fill="x")
        self.canvas = FigureCanvasTkAgg(self.session.figure, master=canvas_frame)
        toolbar = NavigationToolbar2Tk(self.canvas, canvas_frame, pack_toolbar=False)
        toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.toolbar = toolbar
        self.root.protocol("WM_DELETE_WINDOW", self.root.destroy)
        self.refresh()

    def choose(self, key):
        self.selected = key if self.checks[key].get() else None
        for q, var in self.checks.items():
            var.set(q == self.selected)
        self.refresh()

    def refresh(self):
        import math
        try:
            factor = float(self.scale.get())
            if not math.isfinite(factor):
                raise ValueError("La escala debe ser finita.")
            self.session.scale = factor
            self.session.render(self.selected, self.model_visible.get())
            self.toolbar.update()
            self.canvas.draw_idle()
            self.status.set(f"{len(self.session.model.nodes)} nodos | "
                            f"{len(self.session.model.elements)} elementos | "
                            + (LABELS.get(self.selected, "Modelo") if self.selected else "Modelo"))
        except Exception as exc:
            self.status.set(str(exc))

    def save(self):
        from tkinter import filedialog
        path = filedialog.asksaveasfilename(defaultextension=".png",
                                           filetypes=[("PNG", "*.png")])
        if path:
            self.session.figure.savefig(path, dpi=150)

    def run(self):
        self.root.mainloop()


def view(model, *, show=True, **kwargs):
    viewer = ResultViewer(model, **kwargs)
    if show:
        viewer.run()
    return viewer
