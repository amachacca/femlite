"""Register renderers by element family, independently of the GUI."""
class PlotRegistry:
    def __init__(self):
        self._adapters = {}

    def register(self, element_types, renderer, quantities, *, draw=None):
        if isinstance(element_types, type):
            element_types = (element_types,)
        key = frozenset(element_types)
        if key in self._adapters:
            raise ValueError("Plot adapter already registered.")
        self._adapters[key] = (renderer, tuple(quantities), draw)

    def _get(self, model):
        key = frozenset(type(e) for e in model.elements.values())
        try:
            return self._adapters[key]
        except KeyError:
            raise NotImplementedError("No plot adapter for these element types.") from None

    def resolve(self, model):
        renderer, quantities, _ = self._get(model)
        return renderer, quantities

    def has_draw(self, element_type):
        adapter = self._adapters.get(frozenset((element_type,)))
        return adapter is not None and adapter[2] is not None

    def resolve_draw(self, model):
        _, quantities, draw = self._get(model)
        if draw is None:
            raise NotImplementedError("This element needs an embedded draw adapter.")
        return draw, quantities

