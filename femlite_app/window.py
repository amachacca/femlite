"""Qt desktop application; one canvas and a serial background computation worker."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QIcon
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QLabel,
    QPushButton, QTabWidget, QRadioButton, QButtonGroup, QCheckBox, QFileDialog, QMessageBox,
)
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from femlite.post.session import PlotSession, LABELS
from femlite.post.viewport import Navigation
from .controller import Controller
from .document import read_document
from .elements import OPTIONS
from .meshing import MeshConfig, ALGORITHMS
from .preview import draw_preview
from .controls import apply_theme, SilentScroll, SizeControl, ComboBox, IntegerControl, DoubleSpinBox
from .settings import mesh_sizes


def panel_body(scroll):
    body = QWidget(objectName="scrollBody")
    layout = QVBoxLayout(body)
    layout.setContentsMargins(15, 14, 15, 14)
    layout.setSpacing(7)
    scroll.setWidget(body)
    return layout


def label(layout, value, name=None):
    widget = QLabel(value)
    if name:
        widget.setObjectName(name)
    widget.setWordWrap(True)
    layout.addWidget(widget)
    return widget


class Application(QMainWindow):
    """The document, discretization, and solution have independent lifetimes."""
    def __init__(self, doc):
        super().__init__()
        apply_theme(QApplication.instance())
        self.logo = QIcon(str(Path(__file__).with_name("logo.svg")))
        self.setWindowIcon(self.logo)
        QApplication.instance().setWindowIcon(self.logo)
        self.controller = Controller(doc)
        self.session = None
        self._revision = 0
        self._future = None
        self._pending = False
        self._executor = ThreadPoolExecutor(max_workers=1)
        self._debounce = QTimer(self, singleShot=True, interval=300)
        self._debounce.timeout.connect(self.generate_mesh)
        self._poll = QTimer(self, interval=40)
        self._poll.timeout.connect(self._finish_job)
        self.resize(1250, 820)
        self.setMinimumSize(760, 480)

        central = QWidget()
        self.setCentralWidget(central)
        main = QVBoxLayout(central)
        main.setContentsMargins(0, 0, 0, 0)
        main.setSpacing(0)
        header = QWidget(objectName="header")
        top = QHBoxLayout(header)
        top.setContentsMargins(12, 8, 12, 8)
        self.toggle = QPushButton("☰  Contraer")
        self.toggle.clicked.connect(self.toggle_panel)
        top.addWidget(self.toggle)
        logo = QLabel()
        logo.setPixmap(self.logo.pixmap(28, 28))
        logo.setToolTip("FEMLite")
        top.addWidget(logo)
        self.caption = QLabel(objectName="title")
        top.addWidget(self.caption, 1)
        self.run_button = QPushButton("Ejecutar análisis", objectName="primary")
        self.run_button.clicked.connect(self.run)
        top.addWidget(self.run_button)
        main.addWidget(header)

        middle = QHBoxLayout()
        middle.setSpacing(0)
        self.panel = QWidget(objectName="side")
        self.panel.setFixedWidth(323)
        side = QVBoxLayout(self.panel)
        side.setContentsMargins(0, 0, 0, 0)
        self.tabs = QTabWidget()
        side.addWidget(self.tabs)
        self.model_tab, self.result_tab = SilentScroll(), SilentScroll()
        self.tabs.addTab(self.model_tab, "Modelo")
        self.tabs.addTab(self.result_tab, "Resultados")
        self.tabs.setTabEnabled(1, False)
        middle.addWidget(self.panel)

        self.figure = Figure(figsize=(8, 6), facecolor="white")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setCursor(Qt.CursorShape.CrossCursor)
        middle.addWidget(self.canvas, 1)
        main.addLayout(middle, 1)
        status = QWidget(objectName="status")
        bar = QHBoxLayout(status)
        bar.setContentsMargins(12, 5, 12, 5)
        self.status = QLabel()
        self.coords = QLabel("X: —   Y: —")
        bar.addWidget(self.status, 1)
        bar.addWidget(self.coords)
        main.addWidget(status)
        self.navigation = Navigation(self.canvas, self.coordinates)
        self.build_model_controls()
        self.tabs.currentChanged.connect(self.tab_changed)
        self._reset_document(doc)
        self._poll.start()

    @property
    def busy(self):
        return self._future is not None

    def build_model_controls(self):
        p = panel_body(self.model_tab)
        label(p, "Geometría y cargas", "section")
        self.open_button = QPushButton("Abrir modelo JSON…")
        self.open_button.clicked.connect(self.open_json)
        p.addWidget(self.open_button)
        p.addSpacing(8)
        label(p, "Familia de malla", "section")
        self.family_group = QButtonGroup(self)
        self.families = {}
        for key, title in (("triangle", "Triangular"), ("quad", "Cuadrilateral")):
            radio = QRadioButton(title)
            self.family_group.addButton(radio)
            self.families[key] = radio
            p.addWidget(radio)
        self.families["triangle"].setChecked(True)
        self.family_group.buttonToggled.connect(lambda b, on: self.family_changed() if on else None)
        label(p, "Algoritmo Gmsh")
        self.algorithm = ComboBox()
        p.addWidget(self.algorithm)
        self.algorithm.currentTextChanged.connect(lambda _: self.invalidate())
        label(p, "Tamaño mínimo")
        self.size_min = SizeControl()
        p.addWidget(self.size_min)
        label(p, "Tamaño máximo")
        self.size_max = SizeControl()
        p.addWidget(self.size_max)
        self.size_min.changed.connect(lambda v: self.size_changed(True, v))
        self.size_max.changed.connect(lambda v: self.size_changed(False, v))
        label(p, "Iteraciones de suavizado")
        self.smoothing = IntegerControl(0, 100, 5)
        self.smoothing.changed.connect(lambda _: self.invalidate())
        p.addWidget(self.smoothing)
        p.addSpacing(7)
        label(p, "Elemento finito", "section")
        self.element_group = QButtonGroup(self)
        self.element_group.buttonToggled.connect(lambda b, on: self.invalidate() if on else None)
        self.elements = QWidget()
        self.element_layout = QVBoxLayout(self.elements)
        self.element_layout.setContentsMargins(0, 0, 0, 0)
        self.element_layout.setSpacing(4)
        p.addWidget(self.elements)
        self.radios = {}
        self.element_hint = label(p, "", "hint")
        p.addSpacing(7)
        self.auto_mesh = QCheckBox("Mallado automático")
        self.auto_mesh.setChecked(True)
        self.auto_mesh.toggled.connect(self.auto_changed)
        p.addWidget(self.auto_mesh)
        self.mesh_button = QPushButton("Generar malla")
        self.mesh_button.clicked.connect(self.generate_mesh)
        p.addWidget(self.mesh_button)
        label(p, "Rueda: zoom · Arrastre: pan\nDoble clic: ajustar vista", "hint")
        p.addStretch(1)

    def family(self):
        return next(k for k, b in self.families.items() if b.isChecked())

    def option(self):
        return next((o for o in OPTIONS if o.key in self.radios
                     and self.radios[o.key].isChecked()), None)

    def family_changed(self, invalidate=True):
        family = self.family()
        self.algorithm.blockSignals(True)
        self.algorithm.clear()
        self.algorithm.addItems(list(ALGORITHMS[family]))
        self.algorithm.blockSignals(False)
        self.element_group.blockSignals(True)
        for radio in self.radios.values():
            self.element_group.removeButton(radio)
            self.element_layout.removeWidget(radio)
            radio.setParent(None)
            radio.deleteLater()
        self.radios = {}
        for option in OPTIONS:
            if option.family == family and option.available:
                b = QRadioButton(option.label)
                self.radios[option.key] = b
                self.element_group.addButton(b)
                self.element_layout.addWidget(b)
        if self.radios:
            next(iter(self.radios.values())).setChecked(True)
        self.element_group.blockSignals(False)
        self.element_hint.setText("" if self.radios else "Sin elementos de cálculo compatibles con esta malla.")
        self.element_hint.setVisible(not self.radios)
        if invalidate:
            self.invalidate()

    def size_changed(self, minimum, value):
        other = self.size_max if minimum else self.size_min
        if (minimum and value > other.value()) or (not minimum and value < other.value()):
            other.blockSignals(True)
            other.set_value(value)
            other.blockSignals(False)
        self.invalidate()

    def _reset_document(self, doc):
        lo, hi, slider_lo, slider_hi = mesh_sizes(doc)
        self.controller = Controller(doc)
        for control, value in ((self.size_min, lo), (self.size_max, hi)):
            control.configure(slider_lo, slider_hi, value)
        self.family_changed(invalidate=False)
        self.setWindowTitle("FEMLite · " + doc.get("name", "Modelo"))
        self.invalidate(redraw=True)
        self.navigation.fit()

    def auto_changed(self, enabled):
        self._debounce.stop()
        self._pending = False
        if enabled and self.controller.mesh is None:
            self._debounce.start()
            self.status.setText("Preparando mallado automático…")
        elif not enabled and self.controller.mesh is None and not self.busy:
            self.status.setText("Geometría cargada · Genera la malla")
        self.update_buttons()

    def invalidate(self, redraw=False):
        self._revision += 1
        self._pending = False
        redraw = redraw or self.controller.mesh is not None or self.session is not None
        self.controller.invalidate()
        self.session = None
        self.tabs.setCurrentIndex(0)
        self.tabs.setTabEnabled(1, False)
        if redraw:
            self.preview(preserve=True)
        self._debounce.stop()
        if self.auto_mesh.isChecked():
            self._debounce.start()
            self.status.setText("Preparando mallado automático…")
        else:
            self.status.setText("Geometría cargada · Genera la malla")
        self.update_buttons()

    def update_buttons(self):
        self.run_button.setEnabled(not self.busy and self.controller.can_solve(self.option()))
        self.mesh_button.setEnabled(not self.auto_mesh.isChecked() and not self.busy)

    def preview(self, preserve=False):
        view = self.navigation.snapshot() if preserve and not self.navigation.fitted else None
        ax = draw_preview(self.figure, self.controller.document, self.controller.mesh)
        self.navigation.attach(ax, view=view)
        self.caption.setText(self.controller.document.get("name", "Modelo"))
        mesh = self.controller.mesh
        status = (f"{len(mesh.nodes)} nodos | {len(mesh.cells)} elementos" if mesh
                  else "Geometría cargada · Genera la malla")
        if mesh and not self.controller.can_solve(self.option()):
            status += " | Sin elemento de cálculo compatible"
        self.status.setText(status)
        self.canvas.draw_idle()

    def generate_mesh(self):
        if self.busy:
            self._pending = True
            return
        config = MeshConfig(self.family(), self.size_min.value(), self.size_max.value(),
                            self.algorithm.currentText(), self.smoothing.value())
        worker = Controller(self.controller.document)
        self._start_job("mesh", worker.mesh_model, config, self.option())

    def _start_job(self, kind, fn, *args):
        self._job_kind, self._job_revision = kind, self._revision
        self._pending = False
        self._future = self._executor.submit(fn, *args)
        self.status.setText("Generando malla con Gmsh…" if kind == "mesh"
                            else "Ensamblando y resolviendo…")
        self.update_buttons()

    def _finish_job(self):
        if not self.busy or not self._future.done():
            return
        future, kind = self._future, self._job_kind
        current = self._job_revision == self._revision
        self._future = None
        try:
            value = future.result()
            if current:
                if kind == "mesh":
                    self.controller.mesh = value
                    self.controller.model = None
                    self.preview(preserve=True)
                else:
                    self.controller.model = value
                    self.show_solution(value)
        except Exception as exc:
            if current:
                self.status.setText(str(exc))
                if kind == "solve" or not self.auto_mesh.isChecked():
                    QMessageBox.warning(self, "FEMLite", str(exc))
        if not current and self._pending:
            self._pending = False
            self.generate_mesh()
        self.update_buttons()

    def run(self):
        if self.busy or not self.controller.can_solve(self.option()):
            return
        self.tabs.setCurrentIndex(0)
        self.tabs.setTabEnabled(1, False)
        self.session = None
        worker = Controller(self.controller.document)
        worker.mesh = self.controller.mesh
        self._start_job("solve", worker.run, self.option())

    def show_solution(self, model):
        span = max(np.ptp(np.array(list(model.nodes.values())), axis=0).max(), 1e-12)
        umax = np.linalg.norm(model.U.reshape(-1, 2), axis=1).max()
        self.session = PlotSession(model, figure=self.figure, scale=.05*span/umax if umax else 1.)
        self._result_view_started = False
        self.build_results()
        self.tabs.setTabEnabled(1, True)
        self.tabs.setCurrentIndex(1)

    def build_results(self):
        old = self.result_tab.takeWidget()
        if old:
            old.deleteLater()
        p = panel_body(self.result_tab)
        label(p, "Visualización", "section")
        self.deformed = QCheckBox("Mostrar en estado deformado")
        p.addWidget(self.deformed)
        label(p, "Escala de deformada")
        self.scale = DoubleSpinBox()
        self.scale.setDecimals(6)
        self.scale.setRange(0., 1e15)
        self.scale.setKeyboardTracking(False)
        self.scale.setValue(self.session.scale)
        self.scale.setEnabled(False)
        p.addWidget(self.scale)
        p.addSpacing(9)
        label(p, "Resultados", "section")
        self.result_group = QButtonGroup(self.result_tab.widget())
        self.result_options = {}
        for q in (None, *(v for v in self.session.options if v[0] != "deformed")):
            b = QRadioButton("Modelo (malla, apoyos, cargas)" if q is None
                             else LABELS.get(q, " ".join(v for v in q if v)))
            self.result_group.addButton(b)
            self.result_options[b] = q
            p.addWidget(b)
            if q is None:
                b.setChecked(True)
        p.addStretch(1)
        self.result_group.buttonToggled.connect(lambda b, on: self.render_result() if on else None)
        self.scale.valueChanged.connect(lambda _: self.render_result())
        self.deformed.toggled.connect(self.deformation_changed)

    def deformation_changed(self, on):
        self.scale.setEnabled(on)
        self.render_result()

    def render_result(self):
        if self.session is None:
            return
        try:
            self.session.scale = self.scale.value()
            q = self.result_options[self.result_group.checkedButton()]
            view = self.navigation.snapshot() if self._result_view_started else None
            _, ax = self.session.render(q, model_visible=q is None, deform=self.deformed.isChecked())
            # Reserve the colorbar area also for Modelo, so switching results
            # keeps the identical drawing area and Cartesian limits.
            ax.set_position([0, .12, 1, .88])
            self.navigation.attach(ax, view=view)
            self._result_view_started = True
            name = LABELS.get(q, "Modelo")
            self.caption.setText(name)
            m = self.session.model
            state = "Deformado" if self.deformed.isChecked() else "No deformado"
            self.status.setText(f"{len(m.nodes)} nodos | {len(m.elements)} elementos | {m.solver_used} | {state}")
            self.canvas.draw_idle()
        except Exception as exc:
            self.status.setText(str(exc))

    def tab_changed(self, index):
        if index == 1 and self.session:
            self.render_result()
        elif index == 0:
            self._result_view_started = False
            self.preview(preserve=True)

    def open_json(self):
        path, _ = QFileDialog.getOpenFileName(self, "Abrir modelo", "", "Modelo JSON (*.json)")
        if path:
            try:
                self._reset_document(read_document(path))
            except Exception as exc:
                QMessageBox.warning(self, "Modelo JSON", str(exc))

    def toggle_panel(self):
        visible = self.panel.isHidden()
        self.panel.setVisible(visible)
        self.toggle.setText("☰  Contraer" if visible else "☰  Expandir")

    def coordinates(self, x, y):
        self.coords.setText("X: —   Y: —" if x is None else f"X: {x:.5g}   Y: {y:.5g}")

    def closeEvent(self, event):
        self._debounce.stop()
        self._poll.stop()
        self._executor.shutdown(wait=False, cancel_futures=True)
        super().closeEvent(event)
