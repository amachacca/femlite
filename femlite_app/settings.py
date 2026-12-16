"""Mesh size heuristics derived from the geometry, independent of the UI."""
import numpy as np


def mesh_sizes(doc):
    points=np.asarray(list(doc["points"].values()),dtype=float)
    spans=np.ptp(points,axis=0)
    characteristic=float(max(spans))
    if not np.isfinite(characteristic) or characteristic<=0:
        raise ValueError("El modelo no tiene dimensiones válidas.")
    lengths=[np.linalg.norm(np.asarray(doc["points"][a])-np.asarray(doc["points"][b]))
             for a,b in doc["edges"].values()]
    # Include widths of openings / coupling beams for rectilinear geometry.
    gaps=[d for axis in range(2) for d in np.diff(np.unique(points[:,axis]))
          if d>characteristic*1e-9]
    feature=min([*lengths,*gaps]) if gaps else min(lengths)
    maximum=min(characteristic/24,feature/3)
    minimum=maximum*.5
    return minimum,maximum,maximum/10,maximum*5
