"""Dispatch plots to the appropriate element-family renderer."""
from .registry import PlotRegistry
from .cst import plot as plot_cst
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
plot_registry.register(CST, plot_cst, CST_QUANTITIES)


def plot(model, what="mesh", component=None, **kwargs):
    if "ax" in kwargs:
        raise TypeError("Each plot creates its own figure; ax is no longer accepted.")
    if not model.elements:
        raise ValueError("No elements to plot.")
    renderer, _ = plot_registry.resolve(model)
    return renderer(model, what, component, **kwargs)


def plot_all(model, *, show=False, **kwargs):
    """Create an independent figure for every supported result.

    show=True displays all figures together (one window per figure on GUI
    backends) and blocks until the windows are closed.
    """
    import matplotlib.pyplot as plt
    model._require_solution()
    _, quantities = plot_registry.resolve(model)
    figures = {}
    for what, component in quantities:
        key = what if component is None else f"{what}_{component}"
        figures[key] = plot(model, what, component, show=False, **kwargs)
    if show:
        plt.show()
    return figures
