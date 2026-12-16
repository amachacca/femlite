"""Contract for a finite element; DOF indices are zero-based."""
from abc import ABC, abstractmethod
from typing import ClassVar


class Element(ABC):
    ndm: ClassVar[int]
    ndf: ClassVar[int]
    node_count: ClassVar[int]
    tag: int
    nodes: tuple

    @property
    def dof_keys(self):
        """Local matrix/vector order as (node tag, zero-based DOF) pairs.

        Override for elements which use a subset of the model's nodal DOFs.
        """
        return tuple((n, d) for n in self.nodes for d in range(self.ndf))

    @abstractmethod
    def getK(self):
        """Local stiffness matrix in dof_keys order."""

    @abstractmethod
    def response(self, d):
        """Return element-specific results including internal_force."""

    def body(self, *args, **kwargs):
        raise NotImplementedError("Body loads are not implemented for this element.")

    def traction(self, *args, **kwargs):
        raise NotImplementedError("Traction loads are not implemented for this element.")
