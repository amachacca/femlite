"""Desktop application. Geometry / mesh first, results after a valid analysis."""
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from femlite.post.session import PlotSession, LABELS
from femlite.post.viewport import Navigation
from .controller import Controller
from .document import read_document
from .elements import OPTIONS
from .meshing import MeshConfig, ALGORITHMS
from .preview import draw_preview


class Application:
    def __init__(self, doc, root=None):
        self.root = root or tk.Tk()
        self.controller = Controller(doc)
        self.session = None
        self.busy = False
        self.root.title("FEMLite · " + doc.get("name","Análisis"))
        self.root.geometry("1250x820")
        self.root.minsize(760,480)
        self.root.configure(background="white")
        style = ttk.Style(self.root)
        style.theme_use("clam")
        style.configure("TFrame", background="#f4f6f9")
        style.configure("TLabel", background="#f4f6f9", foreground="#243247")
        style.configure("TRadiobutton", background="#f4f6f9", padding=3)
        style.configure("TCheckbutton", background="#f4f6f9", padding=3)
        style.configure("Header.TFrame",background="white")
        style.configure("Header.TLabel",background="white",foreground="#172b4d")
        style.configure("Accent.TButton", background="#2563eb", foreground="white", padding=(12,7))
        style.map("Accent.TButton", background=[("disabled","#cbd5e1"),("active","#1d4ed8")],
                  foreground=[("disabled","#64748b")])
        self.root.grid_columnconfigure(1,weight=1)
        self.root.grid_rowconfigure(1,weight=1)
        header = ttk.Frame(self.root,style="Header.TFrame",padding=(8,6))
        header.grid(row=0,column=0,columnspan=2,sticky="ew")
        self.toggle = ttk.Button(header,text="☰  Contraer",command=self.toggle_panel)
        self.toggle.pack(side="left")
        self.caption = tk.StringVar(value=doc.get("name","Modelo"))
        ttk.Label(header,textvariable=self.caption,style="Header.TLabel",
                  font=("TkDefaultFont",12,"bold")).pack(side="left",padx=12)
        self.run_button = ttk.Button(header,text="▶  Ejecutar análisis",style="Accent.TButton",command=self.run)
        self.run_button.pack(side="right")
        self.panel = ttk.Frame(self.root,width=300)
        self.panel.grid(row=1,column=0,sticky="ns")
        self.panel.pack_propagate(False)
        self.panel_visible = True
        self.tabs = ttk.Notebook(self.panel)
        self.tabs.pack(fill="both",expand=True)
        self.model_tab = ttk.Frame(self.tabs,padding=12)
        self.result_tab = ttk.Frame(self.tabs,padding=10)
        self.tabs.add(self.model_tab,text="Modelo")
        self.tabs.add(self.result_tab,text="Resultados",state="disabled")
        self.tabs.bind("<<NotebookTabChanged>>", self.tab_changed)
        self.build_model_controls()
        figure = Figure(figsize=(8,6))
        self.figure = figure
        canvas_area = ttk.Frame(self.root,style="Header.TFrame")
        canvas_area.grid(row=1,column=1,sticky="nsew")
        self.canvas = FigureCanvasTkAgg(figure,master=canvas_area)
        self.canvas.get_tk_widget().configure(highlightthickness=0,borderwidth=0,cursor="crosshair")
        self.canvas.get_tk_widget().pack(fill="both",expand=True)
        bar = tk.Frame(self.root,bg="#e5edf6",padx=9,pady=4)
        bar.grid(row=2,column=0,columnspan=2,sticky="ew")
        self.status = tk.StringVar()
        self.coords = tk.StringVar(value="X: —   Y: —")
        tk.Label(bar,textvariable=self.status,bg="#e5edf6",fg="#25364c").pack(side="left")
        tk.Label(bar,textvariable=self.coords,bg="#e5edf6",fg="#25364c").pack(side="right")
        self.navigation = Navigation(self.canvas,self.coordinates)
        self.family_changed()
        self.root.after_idle(self.navigation.resize)

    def build_model_controls(self):
        scroll = tk.Canvas(self.model_tab, highlightthickness=0, bg="#f4f6f9")
        bar = ttk.Scrollbar(self.model_tab, orient="vertical", command=scroll.yview)
        scroll.configure(yscrollcommand=bar.set)
        bar.pack(side="right", fill="y")
        scroll.pack(side="left", fill="both", expand=True)
        p = ttk.Frame(scroll)
        win = scroll.create_window((0,0), window=p, anchor="nw")
        p.bind("<Configure>", lambda e: scroll.configure(scrollregion=scroll.bbox("all")))
        scroll.bind("<Configure>", lambda e: scroll.itemconfigure(win, width=e.width))
        ttk.Label(p,text="Geometría y cargas",font=("TkDefaultFont",11,"bold")).pack(anchor="w")
        ttk.Button(p,text="Abrir modelo JSON…",command=self.open_json).pack(fill="x",pady=(5,12))
        ttk.Separator(p).pack(fill="x",pady=5)
        ttk.Label(p,text="Familia de malla",font=("TkDefaultFont",11,"bold")).pack(anchor="w")
        self.family = tk.StringVar(value="triangle")
        for key,text in (("triangle","Triangular"),("quad","Cuadrilateral")):
            ttk.Radiobutton(p,text=text,value=key,variable=self.family,command=self.family_changed).pack(anchor="w")
        self.algorithm = tk.StringVar()
        ttk.Label(p,text="Algoritmo Gmsh").pack(anchor="w",pady=(8,2))
        self.algorithm_box = ttk.Combobox(p,textvariable=self.algorithm,state="readonly")
        self.algorithm_box.pack(fill="x")
        self.algorithm_box.bind("<<ComboboxSelected>>",lambda e:self.invalidate())
        self.size_min = tk.StringVar(value="0.15")
        self.size_max = tk.StringVar(value="0.25")
        self.smoothing = tk.StringVar(value="5")
        for text,var in (("Tamaño mínimo",self.size_min),("Tamaño máximo",self.size_max),
                         ("Iteraciones de suavizado",self.smoothing)):
            ttk.Label(p,text=text).pack(anchor="w",pady=(7,1))
            ttk.Entry(p,textvariable=var).pack(fill="x")
            var.trace_add("write",lambda *args:self.invalidate())
        self.mesh_hint = tk.StringVar()
        ttk.Label(p,textvariable=self.mesh_hint,wraplength=262).pack(anchor="w",pady=5)
        ttk.Separator(p).pack(fill="x",pady=7)
        ttk.Label(p,text="Elemento finito",font=("TkDefaultFont",11,"bold")).pack(anchor="w")
        self.element = tk.StringVar()
        self.radios = {}
        for option in OPTIONS:
            radio = ttk.Radiobutton(p,text=option.label + ("" if option.available else " · pendiente"),
                                    variable=self.element,value=option.key,command=self.invalidate)
            radio.pack(anchor="w")
            self.radios[option.key] = radio
        self.mesh_button = ttk.Button(p,text="Generar malla",command=self.generate_mesh)
        self.mesh_button.pack(fill="x",pady=(10,4))
        ttk.Label(p,text="Rueda: zoom · Arrastre: pan\nDoble clic: ajustar vista",wraplength=260).pack(anchor="w",pady=4)

    def option(self):
        return next((o for o in OPTIONS if o.key==self.element.get()),None)

    def family_changed(self):
        family = self.family.get()
        choices = tuple(ALGORITHMS[family])
        self.algorithm_box.configure(values=choices)
        self.algorithm.set(choices[0])
        allowed = [o for o in OPTIONS if o.family==family and o.available]
        self.element.set(allowed[0].key if allowed else "")
        for o in OPTIONS:
            self.radios[o.key].configure(state="normal" if o in allowed else "disabled")
        self.mesh_hint.set("Malla lineal; el orden sigue el elemento elegido." if family=="triangle" else
                           "Recombinación y subdivisión a cuadriláteros. El tamaño es orientativo.")
        self.invalidate()

    def invalidate(self):
        if not hasattr(self,"canvas"):
            return
        self.controller.invalidate()
        self.session = None
        self.tabs.tab(self.result_tab,state="disabled")
        self.tabs.select(self.model_tab)
        self.preview()
        self.update_run()

    def update_run(self):
        self.run_button.configure(state="normal" if not self.busy and self.controller.can_solve(self.option()) else "disabled")

    def preview(self):
        ax = draw_preview(self.figure,self.controller.document,self.controller.mesh)
        self.navigation.attach(ax)
        self.caption.set(self.controller.document.get("name","Modelo"))
        mesh = self.controller.mesh
        self.status.set(f"{len(mesh.nodes)} nodos | {len(mesh.cells)} elementos" if mesh else
                        "Geometría cargada · Genera la malla")
        self.canvas.draw_idle()

    def generate_mesh(self):
        if self.busy:
            return
        self.busy = True
        self.invalidate()
        self.mesh_button.configure(state="disabled")
        self.status.set("Generando malla con Gmsh…")
        self.root.update_idletasks()
        try:
            config = MeshConfig(self.family.get(),float(self.size_min.get()),float(self.size_max.get()),
                                self.algorithm.get(),int(self.smoothing.get()))
            self.controller.mesh_model(config,self.option())
            self.preview()
            if not self.controller.can_solve(self.option()):
                self.status.set(self.status.get()+" | Sin elemento de cálculo compatible")
        except Exception as exc:
            messagebox.showerror("Mallado",str(exc),parent=self.root)
            self.preview()
        finally:
            self.busy = False
            self.mesh_button.configure(state="normal")
            self.update_run()

    def run(self):
        if not self.controller.can_solve(self.option()) or self.busy:
            return
        self.busy=True
        self.update_run()
        self.mesh_button.configure(state="disabled")
        self.tabs.tab(self.result_tab,state="disabled")
        self.tabs.select(self.model_tab)
        self.session=None
        self.status.set("Ensamblando y resolviendo…")
        self.root.update_idletasks()
        try:
            model=self.controller.run(self.option())
            span=max(np.ptp(np.array(list(model.nodes.values())),axis=0).max(),1e-12)
            umax=np.linalg.norm(model.U.reshape(-1,2),axis=1).max()
            self.session=PlotSession(model,figure=self.figure,scale=.05*span/umax if umax else 1.)
            self.build_results()
            self.tabs.tab(self.result_tab,state="normal")
            self.tabs.select(self.result_tab)
            self.render_result()
        except Exception as exc:
            self.session=None
            self.tabs.tab(self.result_tab,state="disabled")
            messagebox.showerror("Análisis",str(exc),parent=self.root)
            self.preview()
        finally:
            self.busy=False
            self.mesh_button.configure(state="normal")
            self.update_run()

    def build_results(self):
        for w in self.result_tab.winfo_children():
            w.destroy()
        scroll=tk.Canvas(self.result_tab,highlightthickness=0,bg="#f4f6f9")
        bar=ttk.Scrollbar(self.result_tab,orient="vertical",command=scroll.yview)
        scroll.configure(yscrollcommand=bar.set)
        bar.pack(side="right",fill="y")
        scroll.pack(side="left",fill="both",expand=True)
        p=ttk.Frame(scroll)
        win=scroll.create_window((0,0),window=p,anchor="nw")
        p.bind("<Configure>",lambda e:scroll.configure(scrollregion=scroll.bbox("all")))
        scroll.bind("<Configure>",lambda e:scroll.itemconfigure(win,width=e.width))
        self.overlay=tk.BooleanVar(value=True)
        ttk.Checkbutton(p,text="Modelo: malla, apoyos y cargas",variable=self.overlay,
                        command=self.render_result).pack(anchor="w")
        ttk.Separator(p).pack(fill="x",pady=8)
        self.result=tk.StringVar(value="model")
        self.result_options={"model":None}
        ttk.Radiobutton(p,text="Solo modelo",value="model",variable=self.result,command=self.render_result).pack(anchor="w")
        for i,q in enumerate(self.session.options):
            key=str(i)
            self.result_options[key]=q
            ttk.Radiobutton(p,text=LABELS.get(q," ".join(v for v in q if v)),
                            value=key,variable=self.result,command=self.render_result).pack(anchor="w")
        ttk.Label(p,text="Escala de deformada").pack(anchor="w",pady=(8,2))
        self.scale=tk.StringVar(value=f"{self.session.scale:.6g}")
        entry=ttk.Entry(p,textvariable=self.scale)
        entry.pack(fill="x")
        entry.bind("<Return>",lambda e:self.render_result())
        ttk.Button(p,text="Aplicar escala",command=self.render_result).pack(anchor="w",pady=4)

    def render_result(self):
        if self.session is None:
            return
        try:
            factor=float(self.scale.get())
            if not np.isfinite(factor):
                raise ValueError("Escala no finita.")
            self.session.scale=factor
            q=self.result_options[self.result.get()]
            _,ax=self.session.render(q,self.overlay.get())
            self.navigation.attach(ax)
            name=LABELS.get(q,"Modelo" if self.overlay.get() else "Sin selección")
            self.caption.set(name)
            m=self.session.model
            self.status.set(f"{len(m.nodes)} nodos | {len(m.elements)} elementos | {m.solver_used} | {name}")
            self.canvas.draw_idle()
        except Exception as exc:
            self.status.set(str(exc))

    def tab_changed(self,event=None):
        if not hasattr(self,"canvas") or self.busy:
            return
        if self.tabs.select()==str(self.result_tab) and self.session:
            self.render_result()
        elif self.tabs.select()==str(self.model_tab):
            self.preview()

    def open_json(self):
        if self.busy:
            return
        path=filedialog.askopenfilename(filetypes=[("Modelo JSON","*.json")],parent=self.root)
        if path:
            try:
                self.controller=Controller(read_document(path))
                self.invalidate()
                self.root.title("FEMLite · "+self.controller.document.get("name","Modelo"))
            except Exception as exc:
                messagebox.showerror("Modelo JSON",str(exc),parent=self.root)

    def toggle_panel(self):
        self.panel_visible=not self.panel_visible
        if self.panel_visible:
            self.panel.grid()
        else:
            self.panel.grid_remove()
        self.toggle.configure(text="☰  Contraer" if self.panel_visible else "☰  Expandir")

    def coordinates(self,x,y):
        self.coords.set("X: —   Y: —" if x is None else f"X: {x:.5g}   Y: {y:.5g}")

    def mainloop(self):
        self.root.mainloop()
