"""Linear static analysis and prescribed displacement elimination."""
import numpy as np
from .cholesky import solve_spd


def solve_static(K, F, dofs, prescribed, backend="auto"):
    fixed = np.array(sorted(dofs.equation(n, d) for n, d in prescribed), dtype=int)
    mask = np.ones(dofs.size, dtype=bool)
    mask[fixed] = False
    free = np.flatnonzero(mask)
    u = np.zeros(dofs.size)
    for (n, d), value in prescribed.items():
        u[dofs.equation(n, d)] = value
    rhs = F[free] - K[free, :][:, fixed] @ u[fixed]
    u[free], used = solve_spd(K[free, :][:, free].tocsc(), rhs, backend)
    return u, K @ u-F, used
