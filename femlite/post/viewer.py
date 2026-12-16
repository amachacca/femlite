"""Light desktop viewer with a collapsible sidebar and full Cartesian canvas."""
from .session import PlotSession, LABELS
from .viewport import Navigation


class ResultViewer:
    def __init__(self, model, *, scale=1., cmap="viridis", **kwargs):
        import tkinter as tk
        from tkinter import ttk
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

        self.session = PlotSession(model, scale=scale, cmap=cmap, **kwargs)
        try:
            self.root = tk.Tk()
        except tk.TclError as exc:
            raise RuntimeError("No se pudo abrir una ventana Tk. Usa --no-show --output resultados en un entorno sin pantalla.") from exc
        self.root.title("FemLite | Postprocesamiento")
        self.root.geometry("1200x820")
        self.root.minsize(640, 440)
        self.root.configure(bg="#ffffff")
        style = ttk.Style(self.root)
        style.theme_use("clam")
        style.configure("TFrame", background="#f5f7fa")
        style.configure("TLabel", background="#f5f7fa", foreground="#243247")
        style.configure("TCheckbutton", background="#f5f7fa", foreground="#243247", padding=3)
        style.configure("TButton", padding=(9, 5))
        style.configure("Header.TFrame", background="#ffffff")
        style.configure("Header.TLabel", background="#ffffff", foreground="#172b4d")
        style.configure("Sidebar.TLabel", font=("TkDefaultFont", 11, "bold"))
        self.root.grid_columnconfigure(1, weight=1)
        self.root.grid_rowconfigure(1, weight=1)
        header = ttk.Frame(self.root, style="Header.TFrame", padding=(8, 5))
        header.grid(row=0, column=0, columnspan=2, sticky="ew")
        self.toggle = ttk.Button(header, text="☰  Contraer", command=self.toggle_sidebar)
        self.toggle.pack(side="left")
        self.heading = tk.StringVar(value="Modelo")
        ttk.Label(header, textvariable=self.heading, style="Header.TLabel",
                  font=("TkDefaultFont", 12, "bold")).pack(side="left", padx=12)
        ttk.Button(header, text="Ajustar vista", command=lambda: self.navigation.fit()).pack(side="right")

        self.panel = ttk.Frame(self.root)
        self.panel.grid(row=1, column=0, sticky="ns")
        self.sidebar_visible = True
        scroll = tk.Canvas(self.panel, width=255, highlightthickness=0, bg="#f5f7fa", bd=0)
        scrollbar = ttk.Scrollbar(self.panel, orient="vertical", command=scroll.yview)
        scroll.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        scroll.pack(side="left", fill="y", expand=True)
        sidebar = ttk.Frame(scroll, padding=(10, 10, 8, 8))
        window = scroll.create_window((0, 0), window=sidebar, anchor="nw")
        sidebar.bind("<Configure>", lambda event: scroll.configure(scrollregion=scroll.bbox("all")))
        scroll.bind("<Configure>", lambda event: scroll.itemconfigure(window, width=event.width))

        ttk.Label(sidebar, text="Modelo", style="Sidebar.TLabel").pack(anchor="w")
        self.model_visible = tk.BooleanVar(value=True)
        ttk.Checkbutton(sidebar, text="Malla, apoyos y cargas", variable=self.model_visible,
                        command=self.refresh).pack(anchor="w", pady=(3, 6))
        ttk.Separator(sidebar).pack(fill="x", pady=6)
        self.checks = {}
        self.selected = None
        groups = [
            ("Desplazamientos", ("deformed", "displacement")),
            ("Esfuerzos", ("stress", "von_mises")),
            ("Deformaciones", ("strain",)),
            ("Fuerzas y energía", ("reaction", "internal_force", "end_force", "energy")),
        ]
        remaining = list(self.session.options)
        for title, kinds in groups + [("Otros resultados", ())]:
            options = [q for q in remaining if not kinds or q[0] in kinds]
            if not options:
                continue
            ttk.Label(sidebar, text=title, style="Sidebar.TLabel").pack(anchor="w", pady=(8, 2))
            for q in options:
                var = tk.BooleanVar()
                self.checks[q] = var
                ttk.Checkbutton(sidebar, text=LABELS.get(q, " ".join(p for p in q if p)),
                                variable=var, command=lambda key=q: self.choose(key)).pack(anchor="w")
                remaining.remove(q)
        ttk.Separator(sidebar).pack(fill="x", pady=8)
        self.scale = tk.StringVar(value=f"{scale:.6g}")
        ttk.Label(sidebar, text="Escala de deformada").pack(anchor="w")
        entry = ttk.Entry(sidebar, textvariable=self.scale, width=16)
        entry.pack(anchor="w", pady=3)
        entry.bind("<Return>", lambda event: self.refresh())
        ttk.Button(sidebar, text="Aplicar escala", command=self.refresh).pack(anchor="w")

        canvas_frame = ttk.Frame(self.root, style="Header.TFrame")
        canvas_frame.grid(row=1, column=1, sticky="nsew")
        self.canvas = FigureCanvasTkAgg(self.session.figure, master=canvas_frame)
        self.canvas.get_tk_widget().configure(highlightthickness=0, borderwidth=0, cursor="crosshair")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

        # Status bar spans the entire window, outside the graphical viewport.
        statusbar = tk.Frame(self.root, bg="#e5edf6", padx=9, pady=4)
        statusbar.grid(row=2, column=0, columnspan=2, sticky="ew")
        self.status = tk.StringVar()
        self.coords = tk.StringVar(value="X: —   Y: —")
        tk.Label(statusbar, textvariable=self.status, bg="#e5edf6", fg="#25364c").pack(side="left")
        tk.Label(statusbar, textvariable=self.coords, bg="#e5edf6", fg="#25364c").pack(side="right")
        tk.Label(statusbar, text="Rueda: zoom  ·  Arrastre: pan  ·  Doble clic: ajustar",
                 bg="#e5edf6", fg="#52667d").pack(side="right", padx=16)
        self.navigation = Navigation(self.canvas, self.update_coordinates)
        self.root.protocol("WM_DELETE_WINDOW", self.root.destroy)
        self.refresh()
        self.root.after_idle(self.navigation.resize)

    def update_coordinates(self, x, y):
        self.coords.set("X: —   Y: —" if x is None else f"X: {x:.5g}   Y: {y:.5g}")

    def toggle_sidebar(self):
        self.sidebar_visible = not self.sidebar_visible
        if self.sidebar_visible:
            self.panel.grid()
            self.toggle.configure(text="☰  Contraer")
        else:
            self.panel.grid_remove()
            self.toggle.configure(text="☰  Expandir")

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
            view = self.navigation.snapshot()
            _, ax = self.session.render(self.selected, self.model_visible.get())
            if hasattr(ax, "_femlite_bounds"):
                ax.set_position([0, .12, 1, .88])
            self.navigation.attach(ax, view=view)
            label = LABELS.get(self.selected, "Modelo") if self.selected else (
                "Modelo" if self.model_visible.get() else "Sin selección")
            self.heading.set(label)
            self.status.set(f"{len(self.session.model.nodes)} nodos  |  "
                            f"{len(self.session.model.elements)} elementos  |  {label}")
            self.canvas.draw_idle()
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


