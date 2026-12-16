"""GUI-independent rendering session. Maintains exactly one figure."""
from pathlib import Path
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from . import plot_registry


LABELS = {
    ("deformed", None): "Forma deformada",
    ("displacement", "x"): "Desplazamiento Ux",
    ("displacement", "y"): "Desplazamiento Uy",
    ("stress", "xx"): "Esfuerzo σx",
    ("stress", "yy"): "Esfuerzo σy",
    ("stress", "xy"): "Esfuerzo τxy",
    ("stress", "zz"): "Esfuerzo σz",
    ("strain", "xx"): "Deformación εx",
    ("strain", "yy"): "Deformación εy",
    ("strain", "xy"): "Deformación γxy",
    ("strain", "zz"): "Deformación εz",
    ("von_mises", None): "Von Mises",
    ("energy", None): "Energía de deformación",
    ("energy_density", None): "Densidad de energía",
    ("reaction", None): "Reacciones",
    ("internal_force", None): "Fuerzas internas nodales",
    ("end_force", None): "Fuerzas de extremo",
}


class PlotSession:
    def __init__(self, model, *, scale=1., cmap="viridis", figure=None, **kwargs):
        model._require_solution()
        self.model = model
        self.solution = model.U
        self.draw, quantities = plot_registry.resolve_draw(model)
        self.options = tuple(q for q in quantities if q[0] not in
                             ("mesh", "model", "forces", "equivalent_load"))
        self.figure = figure if figure is not None else Figure(figsize=(8, 6))
        if figure is None:
            FigureCanvasAgg(self.figure)
        self.cache = {}
        self.scale = scale
        self.cmap = cmap
        self.kwargs = kwargs
        self.selected = None
        self.model_visible = True

    def render(self, selected=None, model_visible=True, *, deform=None):
        if self.model.U is not self.solution:
            raise RuntimeError("El modelo cambió. Resuelve y abre de nuevo el visualizador.")
        if selected is not None and selected not in self.options:
            raise ValueError("Resultado no disponible.")
        self.selected, self.model_visible = selected, model_visible
        if selected is None and not model_visible:
            self.figure.clear()
            ax = self.figure.add_axes([0, 0, 1, 1])
            ax.set_axis_off()
            ax.text(.5, .5, "Selecciona un resultado o activa Modelo",
                    ha="center", va="center", transform=ax.transAxes)
            return self.figure, ax
        what, comp = selected or ("model", None)
        opts = dict(self.kwargs)
        opts.update(scale=self.scale, cmap=self.cmap, edges=False,
                    model_overlay=model_visible, cache=self.cache)
        if deform is not None:
            opts["deform"] = bool(deform)
        return self.draw(self.model, self.figure, what, comp, **opts)

    def export(self, directory):
        folder = Path(directory)
        folder.mkdir(parents=True, exist_ok=True)
        paths = {}
        for q in (None, *self.options):
            name = "model" if q is None else "_".join(p for p in q if p)
            self.render(q, model_visible=q is None)
            path = folder / (name+".png")
            self.figure.savefig(path, dpi=130)
            paths[name] = path
        return paths



