"""CST postprocessing: direct element fields, no nodal recovery or smoothing."""
import numpy as np
import matplotlib.tri as mtri
from matplotlib.collections import PolyCollection
from .viewport import fit_bounds, draw_boundary



def displacement_samples(model, xy, index, subdivisions=6):
    """Sample each CST at subtriangle centroids using its own Cartesian N.

    Subtriangles are display patches only: they introduce no FE nodes or
    unknowns. Coordinates may be exaggerated/deformed; field evaluation
    always uses the original Cartesian element coordinates.
    """
    if not isinstance(subdivisions, int) or subdivisions < 1:
        raise ValueError("subdivisions must be a positive integer")
    # Reference barycentric vertices for a uniform subdivision.
    patches = []
    def bary(i, j):
        return np.array([subdivisions-i-j, i, j], dtype=float)/subdivisions
    for i in range(subdivisions):
        for j in range(subdivisions-i):
            patches.append([bary(i,j), bary(i+1,j), bary(i,j+1)])
            if i+j < subdivisions-1:
                patches.append([bary(i+1,j), bary(i+1,j+1), bary(i,j+1)])
    weights = np.asarray(patches)
    centers = weights.mean(axis=1)
    polygons, values = [], []
    for element in model.elements.values():
        d = np.array([model.disp(n) for n in element.nodes])
        points = centers @ element.xy
        values.append(element.displacement(points[:,0], points[:,1], d))
        polygons.append(weights @ xy[[index[n] for n in element.nodes]])
    return np.concatenate(polygons), np.concatenate(values)



def draw(model, figure, what="mesh", component=None, *, deform=False, scale=1.0,
         cmap="viridis", edges=True, colorbar=True, model_overlay=False, cache=None,
         displacement_subdivisions=6):
    """Plot mesh, displacement, stress, strain, von_mises or force vectors.

    Stress/strain use flat face colors; displacement uses the CST linear field.
    'forces' plots applied equivalent nodal forces; 'internal_force' plots
    each element's own internal nodal forces. 'reaction' plots constrained reactions.
    Returns (figure, axes).
    """
    aliases = {"stresses": "stress", "strains": "strain", "displacements": "displacement",
               "force": "forces", "reactions": "reaction", "deformed": "deformed"}
    what = aliases.get(what, what)
    if not model.elements:
        raise ValueError("No elements to plot.")
    if what not in ("mesh", "model") or deform:
        model._require_solution()
    tags = list(model.nodes)
    index = {n: i for i, n in enumerate(tags)}
    xy = np.array([model.nodes[n] for n in tags])
    triangles = np.array([[index[n] for n in e.nodes] for e in model.elements.values()])
    # Matplotlib expects anticlockwise triangles. Keep element order unchanged.
    a, b = xy[triangles[:, 1]]-xy[triangles[:, 0]], xy[triangles[:, 2]]-xy[triangles[:, 0]]
    cw = a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0] < 0
    triangles[cw] = triangles[cw][:, [0, 2, 1]]
    original_xy = xy.copy()
    if deform or what == "deformed":
        if not np.isfinite(scale):
            raise ValueError("Invalid deformation scale.")
        xy = xy + scale*np.array([model.disp(n)[:2] for n in tags])
    # Reorient plotting triangles after exaggerated deformation as needed.
    plot_triangles = triangles.copy()
    a,b = xy[plot_triangles[:,1]]-xy[plot_triangles[:,0]], xy[plot_triangles[:,2]]-xy[plot_triangles[:,0]]
    flipped = a[:,0]*b[:,1]-a[:,1]*b[:,0] < 0
    plot_triangles[flipped] = plot_triangles[flipped][:,[0,2,1]]
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1], plot_triangles)
    fig = figure
    fig.clear()
    ax = fig.add_axes([0, 0, 1, 1])
    fig.set_facecolor("white")
    ax.set_axis_off()

    title, artist = what, None
    if what in ("mesh", "model", "deformed"):
        if what != "model":
            ax.triplot(tri, color="0.25", linewidth=0.8)
    elif what in ("stress", "strain", "von_mises", "energy"):
        results = element_results(model, cache)
        if what == "stress":
            component = component or "xx"
            keys = {"xx": 0, "yy": 1, "xy": 2, "sigma_x": 0, "sigma_y": 1, "tau_xy": 2}
            if component in ("von_mises", "vm"):
                values = [r["von_mises"] for r in results]
            elif component in ("zz", "sigma_z"):
                values = [r["sigma_z"] for r in results]
            elif component in keys:
                values = [r["stress"][keys[component]] for r in results]
            else:
                raise ValueError("Stress component: xx, yy, xy, zz, von_mises.")
        elif what == "strain":
            component = component or "xx"
            keys = {"xx": 0, "yy": 1, "xy": 2, "epsilon_x": 0, "epsilon_y": 1, "gamma_xy": 2}
            if component in ("zz", "epsilon_z"):
                values = [r["epsilon_z"] for r in results]
            elif component in keys:
                values = [r["strain"][keys[component]] for r in results]
            else:
                raise ValueError("Strain component: xx, yy, xy, zz.")
        else:
            values = [r[what] for r in results]
        title = what + (" " + component if component else "")
        # IMPORTANT: one scalar per triangle, never interpolated or smoothed.
        artist = ax.tripcolor(tri, facecolors=np.asarray(values), shading="flat",
                              cmap=cmap, edgecolors="0.25" if edges else "none", linewidth=0.6)
    elif what == "displacement":
        component = component or "x"
        u = np.array([model.disp(n)[:2] for n in tags])
        keys = {"x": 0, "y": 1, "ux": 0, "uy": 1}
        if component not in keys:
            raise ValueError("Displacement component: x or y (linear CST component).")
        polygons, values = displacement_samples(model, xy, index, displacement_subdivisions)
        k = keys[component]
        artist = PolyCollection(polygons, array=values[:, k], cmap=cmap,
                                edgecolors="none", antialiased=False)
        artist.set_clim(u[:, k].min(), u[:, k].max())
        ax.add_collection(artist)
        if edges:
            ax.triplot(tri, color="0.3", linewidth=0.5)
        title = "displacement " + component
    elif what in ("forces", "reaction", "internal_force", "end_force", "equivalent_load"):
        if edges:
            ax.triplot(tri, color="0.6", linewidth=0.7)
        if what == "forces":
            v = model.F.reshape(-1, model.ndf)[:, :2]
            points = xy
        elif what == "reaction":
            v = np.zeros_like(xy)
            for n, d in model._prescribed:
                if d < 2:
                    v[index[n], d] = model.reaction(n)[d]
            points = xy
        else:
            points, v = [], []
            for e, result in zip(model.elements.values(), element_results(model, cache)):
                verts = xy[[index[n] for n in e.nodes]]
                # Move each arrow slightly towards its own element centroid.
                points.extend(0.85*verts + 0.15*verts.mean(axis=0))
                v.extend(result[what].reshape(3, 2))
            points, v = np.asarray(points), np.asarray(v)
        # Keep the structural domain visible even if only base reactions exist.
        if not model_overlay and not edges:
            draw_boundary(ax, xy, triangles)
        mag = np.linalg.norm(v, axis=1)
        active = mag > 0
        if active.any():
            # Arrow length uses a common graphic scale for this force result.
            span = max(np.ptp(xy, axis=0).max(), 1e-12)
            arrows = v[active] * (.10*span / mag[active].max())
            artist = ax.quiver(points[active, 0], points[active, 1],
                               arrows[:, 0], arrows[:, 1], mag[active],
                               cmap=cmap, angles="xy", scale_units="xy", scale=1,
                               width=.004, zorder=5)
            xy = np.vstack((xy, points[active]+arrows))
        title = {"forces": "Applied equivalent nodal forces", "reaction": "Support reactions",
                 "internal_force": "Element internal nodal forces",
                 "end_force": "Element end forces (internal - distributed loads)",
                 "equivalent_load": "Element equivalent distributed loads"}[what]
    else:
        raise ValueError("Unknown plot quantity.")
    bounds = xy
    if model_overlay or what == "model":
        from .model_layer import draw_model
        overlay_xy = xy if what == "model" and deform else original_xy
        overlay_tri = tri if what == "model" and deform else mtri.Triangulation(original_xy[:, 0], original_xy[:, 1], triangles)
        overlay_bounds = draw_model(ax, model, tags, index, overlay_xy, overlay_tri)
        bounds = np.vstack((bounds, overlay_bounds))
    from .session import LABELS
    title = "Modelo" if what == "model" else LABELS.get((what, component), title)
    if artist is not None and colorbar:
        # Dedicated full-width horizontal scale. No axes frames or legend box.
        ax.set_position([0, .12, 1, .88])
        cax = fig.add_axes([.035, .025, .93, .027])
        from matplotlib.ticker import FuncFormatter, MaxNLocator
        bar = fig.colorbar(artist, cax=cax, orientation="horizontal", ticklocation="top",
                           format=FuncFormatter(lambda value, pos: f"{value:.4g}"),
                           ticks=MaxNLocator(nbins=6))
        bar.outline.set_visible(False)
        for spine in cax.spines.values():
            spine.set_visible(False)
        cax.tick_params(axis="x", length=0, pad=3, labelsize=9)
        cax.xaxis.get_offset_text().set_fontsize(8)
    ax._femlite_bounds = bounds
    ax.set_aspect("auto")
    fit_bounds(ax, ax._femlite_bounds)
    # Status/header displays the name in the desktop viewer.
    ax._femlite_title = title
    return fig, ax



def element_results(model, cache=None):
    """Only recover elemental results once per unchanged viewer session."""
    if cache is None:
        return [model.result(e) for e in model.elements]
    if "elements" not in cache:
        cache["elements"] = [model.result(e) for e in model.elements]
    return cache["elements"]


def plot(model, what="mesh", component=None, *, show=False, **kwargs):
    """Standalone figure for programmatic use."""
    import matplotlib.pyplot as plt
    fig = plt.figure()
    try:
        draw(model, fig, what, component, **kwargs)
    except Exception:
        plt.close(fig)
        raise
    if show:
        plt.show(block=False)
    return fig, fig.axes[0]


