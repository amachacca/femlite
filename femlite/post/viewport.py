"""Cartesian viewport with equal physical scale along both axes."""
import numpy as np


def fit_bounds(ax, points, margin=.08):
    """Fit the whole domain to the available axes, preserving aspect ratio."""
    points = np.asarray(points)
    lo, hi = points.min(axis=0), points.max(axis=0)
    center = (lo + hi)/2
    span = np.maximum(hi-lo, max(float(np.max(hi-lo)), 1e-12)*.001)
    ratio = max(ax.bbox.width, 1)/max(ax.bbox.height, 1)
    width = max(span[0], span[1]*ratio)*(1+2*margin)
    height = width/ratio
    ax.set_xlim(center[0]-width/2, center[0]+width/2)
    ax.set_ylim(center[1]-height/2, center[1]+height/2)


def draw_boundary(ax, xy, triangles, *, color="#94a3b8", linewidth=.8, zorder=1):
    from matplotlib.collections import LineCollection
    edges = np.sort(np.concatenate((triangles[:, [0, 1]],
                                    triangles[:, [1, 2]],
                                    triangles[:, [2, 0]])), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    boundary = LineCollection(xy[unique[counts == 1]], colors=color,
                              linewidths=linewidth, zorder=zorder)
    ax.add_collection(boundary)
    return boundary


class Navigation:
    """Native Matplotlib events: wheel zoom at cursor, left/middle drag pan."""
    def __init__(self, canvas, coordinates=lambda x, y: None):
        self.canvas = canvas
        self.coordinates = coordinates
        self.ax = None
        self.drag = None
        self.fitted = True
        self._size = None
        for name, handler in (
            ("scroll_event", self.zoom), ("button_press_event", self.press),
            ("button_release_event", self.release), ("motion_notify_event", self.motion),
            ("resize_event", self.resize), ("figure_leave_event", self.leave),
        ):
            canvas.mpl_connect(name, handler)

    def snapshot(self):
        """Capture the actual viewport before clearing/rebuilding the figure."""
        if self.ax is None or not hasattr(self.ax, "_femlite_bounds"):
            return None
        x, y = self.ax.get_xlim(), self.ax.get_ylim()
        return ((sum(x)/2, sum(y)/2),
                (x[1]-x[0])/max(self.ax.bbox.width, 1), self.fitted)

    def attach(self, ax, *, view=None):
        self.ax, self.drag = ax, None
        self._size = (max(ax.bbox.width, 1), max(ax.bbox.height, 1))
        if view is not None and hasattr(ax, "_femlite_bounds"):
            center, scale, self.fitted = view
            self._center_scale(center, scale)
        else:
            self.fit()

    def _center_scale(self, center, scale):
        w, h = max(self.ax.bbox.width, 1), max(self.ax.bbox.height, 1)
        x, y = center
        self.ax.set_xlim(x-w*scale/2, x+w*scale/2)
        self.ax.set_ylim(y-h*scale/2, y+h*scale/2)

    def fit(self):
        if self.ax is not None and hasattr(self.ax, "_femlite_bounds"):
            fit_bounds(self.ax, self.ax._femlite_bounds)
            self.fitted = True
            self._size = (max(self.ax.bbox.width, 1), max(self.ax.bbox.height, 1))
            self.canvas.draw_idle()

    def zoom(self, event):
        if self.ax is None or event.inaxes is not self.ax or event.xdata is None:
            return
        if not hasattr(self.ax, "_femlite_bounds"):
            return
        factor = 1.18**(-event.step)
        x, y = event.xdata, event.ydata
        xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
        self.ax.set_xlim(*(x+(v-x)*factor for v in xlim))
        self.ax.set_ylim(*(y+(v-y)*factor for v in ylim))
        self.fitted = False
        self.canvas.draw_idle()

    def press(self, event):
        if self.ax is None or event.inaxes is not self.ax or event.button not in (1, 2):
            return
        if not hasattr(self.ax, "_femlite_bounds"):
            return
        if event.dblclick:
            self.fit()
            return
        self.drag = (event.x, event.y, self.ax.get_xlim(), self.ax.get_ylim(),
                     max(self.ax.bbox.width, 1), max(self.ax.bbox.height, 1))

    def release(self, event):
        self.drag = None

    def leave(self, event):
        self.drag = None
        self.coordinates(None, None)

    def motion(self, event):
        if self.ax is None:
            return
        if self.drag is not None and event.x is not None:
            px, py, xlim, ylim, w, h = self.drag
            dx = (event.x-px)*(xlim[1]-xlim[0])/w
            dy = (event.y-py)*(ylim[1]-ylim[0])/h
            self.ax.set_xlim(*(v-dx for v in xlim))
            self.ax.set_ylim(*(v-dy for v in ylim))
            self.fitted = False
            self.canvas.draw_idle()
        if event.inaxes is self.ax and hasattr(self.ax, "_femlite_bounds"):
            x, y = self.ax.transData.inverted().transform((event.x, event.y))
            self.coordinates(x, y)
        else:
            self.coordinates(None, None)

    def resize(self, event=None):
        if self.ax is None or not hasattr(self.ax, "_femlite_bounds"):
            return
        if self.fitted or self._size is None:
            self.fit()
        else:
            x, y = self.ax.get_xlim(), self.ax.get_ylim()
            self._center_scale((sum(x)/2, sum(y)/2), (x[1]-x[0])/self._size[0])
            self._size = (max(self.ax.bbox.width, 1), max(self.ax.bbox.height, 1))
            self.canvas.draw_idle()

