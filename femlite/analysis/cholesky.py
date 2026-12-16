"""CSC Cholesky. Optional CHOLMOD and a portable sparse LL^T implementation."""
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import spsolve_triangular


def sparse_cholesky(A):
    """Return L in CSC and permutation p so A[p,p] = L L.T.

    Right-looking elimination on the lower triangle. No dense matrix is formed.
    Intended for small/medium teaching models; CHOLMOD is preferred at scale.
    """
    A = csc_matrix(A, dtype=float)
    A.sum_duplicates()
    A.sort_indices()
    n, m = A.shape
    if n != m:
        raise ValueError("Expected square matrix.")
    p = reverse_cuthill_mckee(A, symmetric_mode=True)
    P = A[p, :][:, p].tocsc()
    cols = []
    for j in range(n):
        lo, hi = P.indptr[j:j+2]
        cols.append({int(i): float(v) for i, v in
                     zip(P.indices[lo:hi], P.data[lo:hi]) if i >= j and v != 0})
    diag = P.diagonal()
    rows, data, ptr = [], [], [0]
    for k in range(n):
        col = cols[k]
        pivot = col.get(k, 0.0)
        tol = 32*np.finfo(float).eps*abs(diag[k])
        if not np.isfinite(pivot) or pivot <= tol:
            raise np.linalg.LinAlgError("Stiffness is not positive definite; check supports, mechanisms or conditioning.")
        root = np.sqrt(pivot)
        neighbors = sorted((i, v/root) for i, v in col.items() if i > k and v != 0)
        rows.append(k)
        data.append(root)
        for i, v in neighbors:
            rows.append(i)
            data.append(v)
        ptr.append(len(rows))
        for pos, (j, lj) in enumerate(neighbors):
            target = cols[j]
            for i, li in neighbors[pos:]:
                val = target.get(i, 0.0) - li*lj
                if val != 0:
                    target[i] = val
                else:
                    target.pop(i, None)
        cols[k] = {}
    return csc_matrix((data, rows, ptr), shape=(n, n)), p


def solve_spd(A, b, backend="auto"):
    """Solve a symmetric positive definite system using sparse Cholesky."""
    if backend not in ("auto", "cholmod", "python"):
        raise ValueError("backend must be auto, cholmod or python.")
    A = csc_matrix(A, dtype=float)
    A.sum_duplicates()
    if not np.isfinite(A.data).all() or not np.isfinite(b).all():
        raise ValueError("Non-finite system.")
    if A.shape[0] == 0:
        return np.empty(0), "none"
    # Symmetrize rounding-level asymmetry from element products only.
    A = ((A + A.T)*0.5).tocsc()
    if backend != "python":
        try:
            from sksparse import cholmod
        except ImportError:
            if backend == "cholmod":
                raise ImportError("Install scikit-sparse with SuiteSparse/CHOLMOD.") from None
        else:
            # scikit-sparse 0.4.x API. The optional dependency is pinned accordingly.
            try:
                factor = cholmod.cholesky(A)
                return np.asarray(factor(b)).reshape(-1), "cholmod"
            except cholmod.CholmodNotPositiveDefiniteError as exc:
                raise np.linalg.LinAlgError("Stiffness is not positive definite; check supports.") from exc
    L, p = sparse_cholesky(A)
    y = spsolve_triangular(L, np.asarray(b)[p], lower=True)
    z = spsolve_triangular(L.T.tocsc(), y, lower=False)
    x = np.empty_like(z)
    x[p] = z
    return x, "python"
