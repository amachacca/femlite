"""Reusable isotropic linear elastic plane material."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class ElasticPlane:
    E: float
    nu: float
    mode: str = "plane_stress"

    def __post_init__(self):
        if not np.isfinite([self.E, self.nu]).all() or not (
                self.E > 0 and -1 < self.nu < .5):
            raise ValueError("Require E > 0 and -1 < nu < 0.5.")
        if self.mode not in ("plane_stress", "plane_strain"):
            raise ValueError("Expected plane_stress or plane_strain.")

    def getD(self):
        E, nu = self.E, self.nu
        if self.mode == "plane_stress":
            return E/(1-nu**2)*np.array([
                [1, nu, 0], [nu, 1, 0], [0, 0, (1-nu)/2]])
        return E/((1+nu)*(1-2*nu))*np.array([
            [1-nu, nu, 0], [nu, 1-nu, 0], [0, 0, (1-2*nu)/2]])

    def response(self, strain):
        stress = self.getD() @ strain
        sx, sy, tau = stress
        sz = 0.0 if self.mode == "plane_stress" else self.nu*(sx+sy)
        ez = -self.nu/self.E*(sx+sy) if self.mode == "plane_stress" else 0.0
        vm = np.sqrt(((sx-sy)**2+(sy-sz)**2+(sz-sx)**2)/2+3*tau*tau)
        return dict(strain=np.asarray(strain), stress=stress, sigma_z=sz,
                    epsilon_z=ez, von_mises=vm)
