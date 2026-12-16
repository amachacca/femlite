"""T6 renderer: sample the actual isoparametric fields, never average nodes."""
from functools import lru_cache
import numpy as np
from matplotlib.collections import PolyCollection, LineCollection
from .viewport import fit_bounds
from .model_layer import draw_model
from .cst import element_results


@lru_cache(maxsize=8)
def reference_patches(n):
    if not isinstance(n,int) or n<1:
        raise ValueError("subdivisions must be a positive integer.")
    patches=[]
    for i in range(n):
        for j in range(n-i):
            patches.append([(i,j),(i+1,j),(i,j+1)])
            if i+j<n-1:
                patches.append([(i+1,j),(i+1,j+1),(i,j+1)])
    return np.asarray(patches,float)/n


def edge_paths(elements, xy, index, subdivisions=12):
    """Unique quadratic element edges and external boundary (Gmsh ordering)."""
    t = np.linspace(0.,1.,subdivisions+1)
    N = np.stack(((1-t)*(1-2*t),t*(2*t-1),4*t*(1-t)),axis=-1)
    edges = {}
    for e in elements:
        for i,j,m in ((0,1,3),(1,2,4),(2,0,5)):
            ids = (e.nodes[i],e.nodes[j],e.nodes[m])
            key = frozenset(ids)
            if key in edges:
                edges[key][1]+=1
            else:
                edges[key]=[N@xy[[index[k] for k in ids]],1]
    return [v[0] for v in edges.values()], [v[0] for v in edges.values() if v[1]==1]


def sample_fields(model, xy, index, subdivisions, cache):
    patches = reference_patches(subdivisions)
    centers = patches.mean(axis=1)
    from ..elements import T6
    weights = T6.shape(patches[...,0],patches[...,1])
    polygons = np.concatenate([weights@xy[[index[n] for n in e.nodes]]
                               for e in model.elements.values()])
    key = ("t6_fields",subdivisions)
    if cache is not None and key in cache:
        return polygons,cache[key]
    fields = [model.field(tag,*centers.T) for tag in model.elements]
    values = {k:np.concatenate([v[k] for v in fields]) for k in fields[0]}
    if cache is not None: cache[key]=values
    return polygons,values


def draw(model,figure,what="mesh",component=None,*,deform=False,scale=1.,
         cmap="viridis",edges=True,colorbar=True,model_overlay=False,cache=None,
         displacement_subdivisions=8):
    aliases = {"stresses":"stress","strains":"strain","displacements":"displacement",
               "force":"forces","reactions":"reaction"}
    what = aliases.get(what,what)
    solved = what not in ("mesh","model") or deform
    if solved: model._require_solution()
    tags = list(model.nodes)
    index = {n:i for i,n in enumerate(tags)}
    original = np.array([model.nodes[n] for n in tags])
    xy = original.copy()
    if deform or what=="deformed":
        if not np.isfinite(scale): raise ValueError("Invalid deformation scale.")
        xy += scale*np.array([model.disp(n)[:2] for n in tags])
    paths,boundary = edge_paths(model.elements.values(),xy,index)
    bounds = [xy,*paths]
    figure.clear()
    figure.set_facecolor("white")
    ax = figure.add_axes([0,0,1,1])
    ax.set_axis_off()
    artist = None

    def mesh_layer(ax,paths=paths,boundary=boundary):
        ax.add_collection(LineCollection(paths,colors="#64748b",linewidths=.45,zorder=3))
        ax.add_collection(LineCollection(boundary,colors="#172b4d",linewidths=1.2,zorder=4))

    if what in ("mesh","model","deformed"):
        if what!="model": mesh_layer(ax)
    elif what in ("displacement","stress","strain","von_mises","energy","energy_density"):
        polygons,fields = sample_fields(model,xy,index,displacement_subdivisions,cache)
        if what=="displacement":
            component = component or "x"
            values = fields[what][:,{"x":0,"y":1,"ux":0,"uy":1}[component]]
        elif what in ("stress","strain"):
            component = component or "xx"
            if component in ("zz","sigma_z","epsilon_z"):
                values = fields["sigma_z" if what=="stress" else "epsilon_z"]
            elif what=="stress" and component in ("von_mises","vm"):
                values = fields["von_mises"]
            else:
                keys={"xx":0,"yy":1,"xy":2,"sigma_x":0,"sigma_y":1,"tau_xy":2,
                      "epsilon_x":0,"epsilon_y":1,"gamma_xy":2}
                values = fields[what][:,keys[component]]
        elif what=="energy":
            values = np.repeat([r["energy"] for r in element_results(model,cache)],
                               displacement_subdivisions**2)
        else:
            values = fields[what]
        artist = PolyCollection(polygons,array=values,cmap=cmap,edgecolors="none",antialiased=False)
        ax.add_collection(artist)
        bounds.append(polygons.reshape(-1,2))
        if edges: mesh_layer(ax)
    elif what in ("forces","reaction","internal_force","end_force","equivalent_load"):
        if edges: mesh_layer(ax)
        else: ax.add_collection(LineCollection(boundary,colors="#94a3b8",linewidths=.8))
        if what=="forces":
            points,v = xy,model.F.reshape(-1,model.ndf)[:,:2]
        elif what=="reaction":
            points,v = xy,np.zeros_like(xy)
            for n,d in model._prescribed:
                if d<2: v[index[n],d]=model.reaction(n)[d]
        else:
            points,v=[],[]
            for e,result in zip(model.elements.values(),element_results(model,cache)):
                verts=xy[[index[n] for n in e.nodes]]
                points.extend(.85*verts+.15*verts.mean(axis=0))
                v.extend(result[what].reshape(6,2))
            points,v=np.asarray(points),np.asarray(v)
        mag=np.linalg.norm(v,axis=1)
        active=mag>0
        if active.any():
            arrows=v[active]*(.10*max(np.ptp(xy,axis=0).max(),1e-12)/mag[active].max())
            artist=ax.quiver(*points[active].T,*arrows.T,mag[active],cmap=cmap,
                             angles="xy",scale_units="xy",scale=1,width=.004,zorder=5)
            bounds.append(points[active]+arrows)
    else:
        raise ValueError("Unknown T6 plot quantity.")
    if model_overlay or what=="model":
        overlay=xy if what=="model" and deform else original
        p,b=edge_paths(model.elements.values(),overlay,index)
        bounds.append(draw_model(ax,model,tags,index,overlay,
                      mesh_layer=lambda ax:mesh_layer(ax,p,b)))
        bounds.extend(p)
    if artist is not None and colorbar:
        from matplotlib.ticker import FuncFormatter, MaxNLocator
        ax.set_position([0,.12,1,.88])
        cax=figure.add_axes([.035,.025,.93,.027])
        bar=figure.colorbar(artist,cax=cax,orientation="horizontal",ticklocation="top",
                           format=FuncFormatter(lambda v,p:f"{v:.4g}"),ticks=MaxNLocator(nbins=6))
        bar.outline.set_visible(False)
        for spine in cax.spines.values(): spine.set_visible(False)
        cax.tick_params(axis="x",length=0,pad=3,labelsize=9)
    ax._femlite_bounds=np.vstack(bounds)
    from .session import LABELS
    ax._femlite_title=LABELS.get((what,component),what)
    fit_bounds(ax,ax._femlite_bounds)
    return figure,ax


def plot(model,what="mesh",component=None,*,show=False,**kwargs):
    import matplotlib.pyplot as plt
    fig=plt.figure()
    try: draw(model,fig,what,component,**kwargs)
    except Exception:
        plt.close(fig)
        raise
    if show: plt.show(block=False)
    return fig,fig.axes[0]
