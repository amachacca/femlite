"""Common planar model overlay: original geometry, mesh, supports and loads."""
import numpy as np
from matplotlib.lines import Line2D


def draw_model(ax, model, tags, index, xy, tri):
    ax.triplot(tri, color="#64748b", linewidth=0.45, alpha=.8, zorder=3)
    # Each boundary edge belongs to exactly one triangle.
    triangles = tri.triangles
    edges = np.sort(np.concatenate((triangles[:, [0, 1]],
                                    triangles[:, [1, 2]],
                                    triangles[:, [2, 0]])), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    from matplotlib.collections import LineCollection
    ax.add_collection(LineCollection(xy[unique[counts == 1]], colors="#172b4d",
                                    linewidths=1.5, zorder=4))
    handles = [Line2D([], [], color="#172b4d", label="Geometría y malla")]
    masks = {}
    for node, dof in model._prescribed:
        if dof < 2:
            masks.setdefault(node, set()).add(dof)
    for dofs, marker, label in (({0, 1}, "s", "Ux = Uy restringidos"),
                                ({0}, ">", "Ux restringido"),
                                ({1}, "^", "Uy restringido")):
        ids = [index[n] for n, ds in masks.items() if ds == dofs]
        if ids:
            ax.scatter(*xy[ids].T, marker=marker, s=18, c="#16a34a",
                       edgecolors="white", linewidths=.4, zorder=6)
            handles.append(Line2D([], [], color="#16a34a", marker=marker,
                                  linestyle="none", label=label))
    # Concentrated loads and equivalent distributed loads separately.
    direct = np.zeros_like(xy)
    for n, f in model._loads.items():
        direct[index[n]] = f[:2]
    distributed = np.zeros_like(xy)
    for tag, elem in model.elements.items():
        for (n, d), f in zip(elem.dof_keys, model._element_loads[tag]):
            if d < 2:
                distributed[index[n], d] += f
    span = max(np.ptp(xy, axis=0).max(), 1e-12)
    maximum = max(np.linalg.norm(direct, axis=1).max(),
                  np.linalg.norm(distributed, axis=1).max())
    if maximum > 0:
        for values, color, label in (
                (direct, "#dc2626", "Cargas nodales"),
                (distributed, "#d97706", "Cargas distribuidas equivalentes")):
            active = np.linalg.norm(values, axis=1) > 0
            if active.any():
                factor = (.10 if label == "Cargas nodales" else .035)*span / np.linalg.norm(values, axis=1).max()
                # Separate horizontal/vertical components for readability.
                for d in range(2):
                    ids = np.flatnonzero(active & (values[:, d] != 0))
                    if len(ids):
                        v = np.zeros((len(ids), 2))
                        v[:, d] = values[ids, d]*factor
                        ax.quiver(*xy[ids].T, *v.T, color=color, angles="xy",
                                  scale_units="xy", scale=1, width=.003,
                                  zorder=5, clip_on=False)
                handles.append(Line2D([], [], color=color, marker=">",
                                      linestyle="none", label=label+" (escala propia)"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, -.12),
              fontsize=7, ncol=2, frameon=False)
    ax.margins(.12)
