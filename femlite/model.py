"""Minimal stateful finite element modelling API."""
import numpy as np
from .elements import registry
from .analysis import assemble, solve_static


class Model:
    def __init__(self, ndm=2, ndf=2):
        self.new(ndm, ndf)

    def new(self, ndm=2, ndf=2):
        if ndm not in (1, 2, 3) or not isinstance(ndf, int) or ndf < 1:
            raise ValueError("Expected ndm=1, 2 or 3 and positive integer ndf.")
        self.ndm, self.ndf = ndm, ndf
        self.nodes, self.elements = {}, {}
        self._loads, self._element_loads, self._prescribed = {}, {}, {}
        self._invalidate()
        return self

    def _invalidate(self):
        self.K = self.F = self.U = self.R = None
        self.K_coo = None
        self.solver_used = None

    def node(self, tag, *coords, **named):
        if named:
            if coords or set(named) != set("xyz"[:self.ndm]):
                raise TypeError("Supply coordinate components once.")
            coords = tuple(named[k] for k in "xyz"[:self.ndm])
        if tag in self.nodes:
            raise ValueError(f"Duplicate node {tag}.")
        point = np.asarray(coords, dtype=float)
        if point.shape != (self.ndm,) or not np.isfinite(point).all():
            raise ValueError("Node coordinates must be finite.")
        self.nodes[tag] = point
        self._invalidate()
        return self

    def cst(self, tag, n1, n2, n3, E, nu, t=1.0, mode="plane_stress"):
        return self.add("cst", tag, (n1, n2, n3), E, nu, t, mode)

    def t6(self, tag, n1, n2, n3, n4, n5, n6, E, nu, t=1., mode="plane_stress", **kwargs):
        return self.add("t6", tag, (n1,n2,n3,n4,n5,n6), E, nu, t, mode, **kwargs)

    def field(self, tag, xi, eta):
        """Direct pointwise field of an isoparametric element."""
        self._require_solution()
        e = self.elements[tag]
        return e.field(xi, eta, self.U[self._dofmap.element(e)])

    def add(self, kind, tag, nodes, *args, **kwargs):
        """Generic factory, e.g. add("cst", 1, (1,2,3), E, nu)."""
        cls = registry.get(kind)
        ids = tuple(nodes)
        if tag in self.elements:
            raise ValueError(f"Duplicate element {tag}.")
        if self.ndm != cls.ndm or self.ndf < cls.ndf:
            raise ValueError("Element incompatible with model dimensions/DOFs.")
        if len(ids) != cls.node_count or len(set(ids)) != len(ids) or any(n not in self.nodes for n in ids):
            raise ValueError("Invalid element connectivity.")
        e = cls(tag, ids, [self.nodes[n] for n in ids], *args, **kwargs)
        keys = tuple(e.dof_keys)
        if not keys or len(set(keys)) != len(keys) or any(n not in ids or not 0 <= d < self.ndf for n,d in keys):
            raise ValueError("Invalid element DOF map.")
        self.elements[tag] = e
        self._element_loads[tag] = np.zeros(len(keys))
        self._invalidate()
        return self

    def fix(self, tag, *flags, **named):
        """1 fixes the DOF at zero, 0 releases it. DOF order: x, y."""
        self._check_node(tag)
        if named:
            if flags or self.ndf != 2 or set(named)-{"ux", "uy"}:
                raise TypeError("Invalid named fix flags.")
            flags = (named.get("ux", 0), named.get("uy", 0))
        if not flags:
            flags = (0,)*self.ndf
        elif self.ndf == 2 and len(flags) == 1:
            flags = (*flags, 0)
        if len(flags) != self.ndf or any(f not in (0, 1) for f in flags):
            raise ValueError("fix flags must be 0 or 1; use sp for prescribed values.")
        for dof, flag in enumerate(flags):
            if flag:
                self._prescribed[tag, dof] = 0.0
            else:
                self._prescribed.pop((tag, dof), None)
        self._invalidate()
        return self

    def sp(self, tag, dof, value):
        """Prescribed displacement; 1=x, 2=y."""
        self._check_node(tag)
        if dof not in range(1, self.ndf+1) or not np.isfinite(value):
            raise ValueError("Invalid DOF or displacement.")
        self._prescribed[tag, dof-1] = float(value)
        self._invalidate()
        return self

    def _check_node(self, tag):
        if tag not in self.nodes:
            raise KeyError(f"Unknown node {tag}.")

    def load(self, tag, *forces, **named):
        self._check_node(tag)
        if named:
            if forces or self.ndf != 2 or set(named)-{"fx", "fy"}:
                raise TypeError("Invalid named forces.")
            forces = (named.get("fx", 0), named.get("fy", 0))
        if not forces:
            forces = (0,)*self.ndf
        elif self.ndf == 2 and len(forces) == 1:
            forces = (*forces, 0.0)
        f = np.asarray(forces, dtype=float)
        if f.shape != (self.ndf,) or not np.isfinite(f).all():
            raise ValueError("Invalid nodal force.")
        self._loads[tag] = self._loads.get(tag, np.zeros(self.ndf)) + f
        self._invalidate()
        return self

    def element_load(self, tag, vector):
        """Add an equivalent element load in element.dof_keys order."""
        v = np.asarray(vector, dtype=float)
        if v.shape != self._element_loads[tag].shape or not np.isfinite(v).all():
            raise ValueError("Invalid equivalent element load.")
        self._element_loads[tag] += v
        self._invalidate()
        return self

    def body(self, tag, *args, **kwargs):
        return self.element_load(tag, self.elements[tag].body(*args, **kwargs))

    def traction(self, tag, *args, **kwargs):
        return self.element_load(tag, self.elements[tag].traction(*args, **kwargs))

    def assemble(self):
        self._dofmap, self.K_coo, self.K, self.F = assemble(
            self.nodes, self.elements, self.ndf, self._loads, self._element_loads)
        return self.K, self.F

    def solve(self, backend="auto"):
        self.U = self.R = self.solver_used = None
        K, F = self.assemble()
        self.U, self.R, self.solver_used = solve_static(
            K, F, self._dofmap, self._prescribed, backend)
        return self.U.copy()

    def _require_solution(self):
        if self.U is None:
            raise RuntimeError("Call solve() after defining or modifying the model.")

    def disp(self, tag):
        self._require_solution()
        return self.U[self._dofmap.node(tag)].copy()

    def nodal_force(self, tag):
        """Assembled external nodal force, including equivalent loads."""
        self._require_solution()
        return self.F[self._dofmap.node(tag)].copy()

    def reaction(self, tag):
        self._require_solution()
        return self.R[self._dofmap.node(tag)].copy()

    def result(self, tag):
        self._require_solution()
        elem = self.elements[tag]
        ans = elem.response(self.U[self._dofmap.element(elem)])
        ans["equivalent_load"] = self._element_loads[tag].copy()
        ans["end_force"] = ans["internal_force"] - ans["equivalent_load"]
        return ans

    @staticmethod
    def show():
        """Display all independent figure windows until closed."""
        import matplotlib.pyplot as plt
        plt.show()

    def view(self, **kwargs):
        from .post import view
        return view(self, **kwargs)

    def export_plots(self, directory, **kwargs):
        from .post import export
        return export(self, directory, **kwargs)

    def plot_all(self, **kwargs):
        from .post import plot_all
        return plot_all(self, **kwargs)

    def plot(self, what="mesh", component=None, **kwargs):
        from .post import plot
        return plot(self, what, component, **kwargs)


