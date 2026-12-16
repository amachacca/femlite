"""Three-node Cartesian constant-strain triangle (small-strain elasticity)."""
from dataclasses import dataclass, field
import numpy as np
from typing import ClassVar
from .base import Element
from ..materials import ElasticPlane


@dataclass
class CST(Element):
    ndm: ClassVar[int] = 2
    ndf: ClassVar[int] = 2
    node_count: ClassVar[int] = 3
    tag: int
    nodes: tuple
    xy: np.ndarray
    E: float
    nu: float
    t: float = 1.0
    mode: str = "plane_stress"
    material: ElasticPlane = field(init=False, repr=False)
    A: float = field(init=False)
    B: np.ndarray = field(init=False, repr=False)
    D: np.ndarray = field(init=False, repr=False)
    _Ncoef: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        self.xy = np.asarray(self.xy, dtype=float).copy()
        self.E, self.nu, self.t = map(float, (self.E, self.nu, self.t))
        if self.xy.shape != (3, 2) or not np.isfinite(self.xy).all():
            raise ValueError("CST requires three finite Cartesian points.")
        if not np.isfinite([self.E, self.nu, self.t]).all() or not (
            self.E > 0 and self.t > 0 and -1 < self.nu < 0.5
        ):
            raise ValueError("Require E > 0, t > 0, -1 < nu < 0.5.")
        if self.mode not in ("plane_stress", "plane_strain"):
            raise ValueError("mode must be 'plane_stress' or 'plane_strain'.")

        # Translation-invariant geometry; signed determinant handles either orientation.
        p = self.xy - self.xy[0]
        x, y = p.T
        det = x[1]*y[2] - x[2]*y[1]
        l2 = max(np.dot(p[1], p[1]), np.dot(p[2], p[2]),
                 np.dot(p[2]-p[1], p[2]-p[1]))
        if l2 == 0 or abs(det) <= 32*np.finfo(float).eps*l2:
            raise ValueError(f"CST {self.tag}: degenerate triangle.")
        self.A = abs(det)/2
        a = np.roll(x, -1)*np.roll(y, -2) - np.roll(x, -2)*np.roll(y, -1)
        b = np.roll(y, -1) - np.roll(y, -2)
        c = np.roll(x, -2) - np.roll(x, -1)
        self._Ncoef = np.vstack((a, b, c))/det
        self.B = np.zeros((3, 6))
        self.B[0, 0::2] = self.B[2, 1::2] = b/det
        self.B[1, 1::2] = self.B[2, 0::2] = c/det

        self.material = ElasticPlane(self.E, self.nu, self.mode)
        self.D = self.material.getD()

    def shape(self, x, y):
        """Cartesian N1, N2, N3 at a point or broadcast array of points."""
        x, y = np.broadcast_arrays(x, y)
        return np.stack((np.ones_like(x), x-self.xy[0, 0], y-self.xy[0, 1]),
                        axis=-1) @ self._Ncoef

    def displacement(self, x, y, d):
        """Evaluate the CST displacement field u(x,y) = N(x,y) d."""
        return self.shape(x, y) @ np.asarray(d, dtype=float).reshape(3, 2)

    def getN(self, x, y):
        N = self.shape(x, y)
        a = np.zeros((2, 6))
        a[0, 0::2] = a[1, 1::2] = N
        return a

    def getB(self):
        return self.B.copy()

    def getD(self):
        return self.D.copy()

    def getK(self):
        return self.t*self.A*(self.B.T @ self.D @ self.B)

    def body(self, bx=0.0, by=0.0):
        """Constant body force per unit volume; consistent nodal vector."""
        return self.t*self.A/3*np.tile([bx, by], 3)

    def traction(self, n1, n2, tx=0.0, ty=0.0, end=None):
        """Traction per unit area, constant or linearly varying between edge nodes."""
        if n1 == n2 or n1 not in self.nodes or n2 not in self.nodes:
            raise ValueError("Traction requires two distinct nodes of the element.")
        i, j = self.nodes.index(n1), self.nodes.index(n2)
        L = np.linalg.norm(self.xy[j]-self.xy[i])
        q1 = np.asarray([tx, ty], dtype=float)
        q2 = q1 if end is None else np.asarray(end, dtype=float)
        if q2.shape != (2,) or not np.isfinite([q1, q2]).all():
            raise ValueError("Invalid traction.")
        f = np.zeros((3, 2))
        f[i] = self.t*L/6*(2*q1+q2)
        f[j] = self.t*L/6*(q1+2*q2)
        return f.ravel()

    def response(self, d):
        """Engineering shear strain gamma_xy; stress/strain ordered xx, yy, xy."""
        d = np.asarray(d, dtype=float).reshape(6)
        ans = self.material.response(self.B @ d)
        ans["internal_force"] = self.t*self.A*(self.B.T @ ans["stress"])
        ans["energy"] = float(0.5*d @ self.getK() @ d)
        return ans

