"""Draw the geometric document or a mesh before analysis."""
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from femlite.post.viewport import fit_bounds


def draw_preview(figure, doc, mesh=None):
    figure.clear()
    ax = figure.add_axes([0, 0, 1, 1])
    figure.set_facecolor("white")
    ax.set_axis_off()
    points = {k: np.asarray(v, dtype=float) for k,v in doc["points"].items()}
    edges = doc["edges"]
    bounds = list(points.values())

    # Closed polygon with holes; opposite winding ensures the opening is empty.
    loops = [doc["surface"]["outer"], *doc["surface"].get("holes", [])]
    vertices, codes = [], []
    for i, loop in enumerate(loops):
        p = np.array([points[edges[e][0]] for e in loop])
        area = np.sum(p[:,0]*np.roll(p[:,1],-1)-p[:,1]*np.roll(p[:,0],-1))
        if (area > 0) != (i == 0):
            p = p[::-1]
        vertices.extend([*p, p[0]])
        codes.extend([Path.MOVETO] + [Path.LINETO]*(len(p)-1) + [Path.CLOSEPOLY])
    ax.add_patch(PathPatch(Path(vertices,codes), facecolor="#dce9f6",
                           edgecolor="#456d91", linewidth=1.2))
    if mesh is not None:
        polygons = []
        for _, typ, row in mesh.cells:
            count = 3 if typ in (2,9) else 4
            if typ == 9:
                from femlite.post.t6 import edge_paths
                from types import SimpleNamespace
                xy = np.array([mesh.nodes[n] for n in row])
                paths,_ = edge_paths([SimpleNamespace(nodes=row)],xy,{n:i for i,n in enumerate(row)})
                polygons.append(np.concatenate([path[:-1] for path in paths]))
            else:
                polygons.append([mesh.nodes[n] for n in row[:count]])
        ax.add_collection(PolyCollection(polygons, facecolors="none",
                                          edgecolors="#69849e", linewidths=.45))
    for support in doc.get("supports", []):
        for edge in support["edges"]:
            a,b = (points[k] for k in edges[edge])
            ax.plot(*np.array([a,b]).T, color="#16834f", linewidth=4,
                    solid_capstyle="butt", zorder=4)
            if mesh is not None:
                ids = sorted({n for row in mesh.edges[edge] for n in row})
                ax.scatter(*np.array([mesh.nodes[n] for n in ids]).T,
                           s=13, marker="s", c="#16834f", zorder=5)
    span = max(np.ptp(np.asarray(bounds),axis=0).max(), 1e-12)
    loads = doc.get("loads", {}).get("edge_resultants", [])
    largest = max((np.linalg.norm(l["force"]) for l in loads), default=0)
    if largest:
        factor = .11*span/largest
        for load in loads:
            a,b = (points[k] for k in edges[load["edge"]])
            locations = np.linspace(a,b, max(2, min(8, int(np.linalg.norm(b-a)/(.16*span))+2)))
            force = np.asarray(load["force"])
            for d in range(2):
                if force[d] == 0:
                    continue
                v = np.zeros((len(locations),2))
                v[:,d] = force[d]*factor
                ax.quiver(*locations.T, *v.T, angles="xy", scale_units="xy",
                          scale=1, color="#d94841", width=.004,zorder=6)
                bounds.extend(locations+v)
            mid = (a+b)/2
            ax.annotate(f"Fx={force[0]:g} · Fy={force[1]:g}", mid,
                        xytext=(0,10), textcoords="offset points",
                        ha="center", fontsize=8, color="#a12723")
    body = doc.get("loads",{}).get("body",[0,0])
    ax.text(.015,.98,f"Verde: apoyos · Rojo: cargas de borde\nFuerza volumétrica: {body[0]:g}, {body[1]:g}",
            transform=ax.transAxes, va="top", fontsize=9, color="#334155")
    ax._femlite_bounds = np.array(bounds)
    fit_bounds(ax, ax._femlite_bounds)
    return ax

