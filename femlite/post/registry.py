"""Plot adapters registered by element class.

An adapter handles one homogeneous family (or an explicitly registered mixed
family). New element types never silently use CST field interpolation.
"""
class PlotRegistry:
    def __init__(self):
        self._adapters = {}

    def register(self, element_types, renderer, quantities):
        if isinstance(element_types, type):
            element_types = (element_types,)
        key = frozenset(element_types)
        if key in self._adapters:
            raise ValueError("Plot adapter already registered.")
        self._adapters[key] = (renderer, tuple(quantities))

    def resolve(self, model):
        key = frozenset(type(e) for e in model.elements.values())
        try:
            return self._adapters[key]
        except KeyError:
            raise NotImplementedError("No plot adapter for these element types.") from None
