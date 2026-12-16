"""Global equation numbering, independent of element type."""
import numpy as np


class DofMap:
    def __init__(self, nodes, ndf):
        self.ndf = ndf
        self.index = {tag: i for i, tag in enumerate(nodes)}
        self.size = len(self.index)*ndf

    def equation(self, node, dof):
        if not 0 <= dof < self.ndf:
            raise ValueError(f"Invalid degree of freedom {dof} at node {node}")
        return self.index[node]*self.ndf + dof

    def node(self, tag):
        return np.arange(self.equation(tag, 0), self.equation(tag, 0)+self.ndf)

    def element(self, element):
        return np.array([self.equation(n, d) for n, d in element.dof_keys], dtype=int)
