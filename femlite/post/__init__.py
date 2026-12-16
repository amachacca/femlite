"""Public postprocessing API."""
from .registry import PlotRegistry
from .cst import plot as plot_cst, draw as draw_cst
from ..elements import CST

plot_registry = PlotRegistry()
CST_QUANTITIES = (
    ("mesh", None), ("deformed", None),
    ("displacement", "x"), ("displacement", "y"),
    ("stress", "xx"), ("stress", "yy"), ("stress", "xy"), ("stress", "zz"),
    ("strain", "xx"), ("strain", "yy"), ("strain", "xy"), ("strain", "zz"),
    ("von_mises", None), ("energy", None), ("forces", None),
    ("reaction", None), ("internal_force", None), ("end_force", None),
    ("equivalent_load", None),
)
plot_registry.register(CST, plot_cst, CST_QUANTITIES, draw=draw_cst)


def plot(model, what="mesh", component=None, **kwargs):
    if not model.elements:
        raise ValueError("No elements to plot.")
    renderer, _ = plot_registry.resolve(model)
    return renderer(model, what, component, **kwargs)


def view(model, **kwargs):
    """Open the single-window interactive viewer."""
    from .viewer import view as open_viewer
    return open_viewer(model, **kwargs)


def plot_all(model, *, show=True, **kwargs):
    """Compatibility alias: use one viewer, never create all figures."""
    return view(model, show=show, **kwargs)


def export(model, directory, **kwargs):
    """Save all results sequentially using one headless Figure."""
    from .session import PlotSession
    session = PlotSession(model, **kwargs)
    return session.export(directory)
