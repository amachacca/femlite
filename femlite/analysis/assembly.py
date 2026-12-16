"""Generic sparse assembly. Supports arbitrary element matrix sizes."""
import numpy as np
from scipy.sparse import coo_matrix
from .dofs import DofMap


def assemble(nodes, elements, ndf, loads, element_loads):
    if not elements:
        raise ValueError("Model has no elements.")
    dofs = DofMap(nodes, ndf)
    F = np.zeros(dofs.size)
    rows, cols, vals = [], [], []
    for tag, e in elements.items():
        ids = dofs.element(e)
        n = len(ids)
        k = np.asarray(e.getK(), dtype=float)
        if k.shape != (n, n) or not np.isfinite(k).all():
            raise ValueError(f"Invalid local stiffness for element {tag}.")
        if not np.allclose(k, k.T, rtol=1e-10, atol=1e-12*np.max(np.abs(k))):
            raise ValueError(f"Element {tag} stiffness is not symmetric.")
        rows.extend(np.repeat(ids, n))
        cols.extend(np.tile(ids, n))
        vals.extend(k.ravel())
        np.add.at(F, ids, element_loads[tag])
    for tag, f in loads.items():
        F[dofs.node(tag)] += f
    coo = coo_matrix((vals, (rows, cols)), shape=(dofs.size, dofs.size))
    K = coo.tocsc()
    K.sum_duplicates()
    K.eliminate_zeros()
    return dofs, coo, K, F
