"""Reusable Qt controls and light application palette."""
import math
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QWidget, QHBoxLayout, QSlider, QDoubleSpinBox, QSizePolicy, QScrollArea, QComboBox, QSpinBox
from PySide6.QtGui import QPalette, QColor, QPainter, QPen

STYLE = """
QWidget { color: #24354a; font-size: 13px; }
QMainWindow, QWidget#header, QWidget#canvasArea { background: white; }
QWidget#side, QScrollArea, QWidget#scrollBody { background: #f7f9fc; }
QWidget#side { border-right: 1px solid #e1e8f0; }
QWidget#status { background: #eff5fc; border-top: 1px solid #dce6f1; }
QLabel#title { font-size: 16px; font-weight: 600; color: #172b4d; }
QLabel#section { font-size: 13px; font-weight: 600; color: #172b4d; }
QLabel#hint { color: #64748b; font-size: 12px; }
QPushButton { background: #fff; border: 1px solid #d6e0eb; border-radius: 7px; padding: 7px 11px; }
QPushButton:hover { background: #edf4ff; border-color: #9cb9eb; }
QPushButton:pressed { background: #dce9fc; }
QPushButton:disabled { color: #94a3b8; background: #edf1f6; border-color: #e2e8f0; }
QPushButton#primary { color: white; background: #2563eb; border-color: #2563eb; font-weight: 600; }
QPushButton#primary:hover { background: #1d4ed8; }
QPushButton#primary:disabled { color: #8a9bb5; background: #e5ebf4; border-color: #e5ebf4; }
QComboBox, QSpinBox, QDoubleSpinBox { background: white; border: 1px solid #d6e0eb; border-radius: 6px; padding: 5px 7px; selection-background-color: #dbeafe; selection-color: #172b4d; }
QComboBox:hover, QSpinBox:hover, QDoubleSpinBox:hover { border-color: #90aee0; }
QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus { border-color: #3b82f6; }
QComboBox::drop-down { border: none; width: 25px; }
QComboBox::down-arrow { image: none; }
QComboBox QAbstractItemView { background: white; color: #24354a; border: 1px solid #d6e0eb; selection-background-color: #e4eeff; selection-color: #172b4d; outline: none; padding: 3px; }
QTabWidget::pane { border: none; background: #f7f9fc; }
QTabBar::tab { background: #f7f9fc; color: #64748b; border: none; padding: 11px 21px; border-bottom: 2px solid transparent; }
QTabBar::tab:selected { color: #2563eb; border-bottom: 2px solid #2563eb; font-weight: 600; }
QTabBar::tab:disabled { color: #a6b3c3; }
QRadioButton, QCheckBox { spacing: 8px; padding: 3px 0; }
QCheckBox::indicator { width: 15px; height: 15px; border: 1px solid #aebdd0; border-radius: 4px; background: white; }
QCheckBox::indicator:checked { background: #2563eb; border-color: #2563eb; image: url(CHECK_ICON); }
QRadioButton::indicator { width: 15px; height: 15px; border: 1px solid #aebdd0; background: white; }
QRadioButton::indicator { border-radius: 8px; }
QRadioButton::indicator:checked { border: 4px solid #2563eb; background: white; width: 9px; height: 9px; }
QSlider::groove:horizontal { height: 5px; border-radius: 2px; background: #dce6f2; }
QSlider::sub-page:horizontal { background: #8db6fa; border-radius: 2px; }
QSlider::handle:horizontal { width: 14px; margin: -5px 0; border-radius: 7px; background: #2563eb; }
QScrollArea { border: none; }
QToolTip { background: white; color: #24354a; border: 1px solid #d6e0eb; padding: 4px; }
"""


def apply_theme(app):
    app.setStyle("Fusion")
    palette = app.palette()
    palette.setColor(QPalette.ColorRole.Window, QColor("#f7f9fc"))
    palette.setColor(QPalette.ColorRole.Base, QColor("white"))
    palette.setColor(QPalette.ColorRole.Button, QColor("white"))
    palette.setColor(QPalette.ColorRole.Highlight, QColor("#2563eb"))
    palette.setColor(QPalette.ColorRole.HighlightedText, QColor("white"))
    app.setPalette(palette)
    from pathlib import Path
    app.setStyleSheet(STYLE.replace("CHECK_ICON", (Path(__file__).parent / "check.svg").as_posix()))


class SilentScroll(QScrollArea):
    """Hide both bars but retain wheel and keyboard scrolling."""
    def __init__(self):
        super().__init__()
        self.setWidgetResizable(True)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)


class ComboBox(QComboBox):
    """Show an explicit chevron and leave wheel scrolling to the sidebar."""
    def paintEvent(self, event):
        super().paintEvent(event)
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(QColor("#64748b"), 1.6))
        x, y = self.width()-14, self.height()//2
        painter.drawLine(x-4, y-2, x, y+2)
        painter.drawLine(x, y+2, x+4, y-2)

    def wheelEvent(self, event):
        event.ignore()


class SpinBox(QSpinBox):
    def __init__(self):
        super().__init__()
        self.setButtonSymbols(QSpinBox.ButtonSymbols.NoButtons)

    def wheelEvent(self, event):
        event.ignore()


class DoubleSpinBox(QDoubleSpinBox):
    def __init__(self):
        super().__init__()
        self.setButtonSymbols(QDoubleSpinBox.ButtonSymbols.NoButtons)

    def wheelEvent(self, event):
        event.ignore()


class Slider(QSlider):
    def wheelEvent(self, event):
        event.ignore()


class SizeControl(QWidget):
    """Logarithmic slider and editable numeric field in the same horizontal row."""
    changed = Signal(float)

    def __init__(self):
        super().__init__()
        self.low, self.high = .01, 1.
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0,0,0,0)
        layout.setSpacing(8)
        self.slider = Slider(Qt.Orientation.Horizontal)
        self.slider.setRange(0,1000)
        self.slider.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.number = DoubleSpinBox()
        self.number.setDecimals(12)
        self.number.setKeyboardTracking(False)
        self.number.setButtonSymbols(QDoubleSpinBox.ButtonSymbols.NoButtons)
        self.number.setFixedWidth(101)
        self.number.setRange(1e-12,1e12)
        self.number.setSizePolicy(QSizePolicy.Policy.Fixed,QSizePolicy.Policy.Fixed)
        layout.addWidget(self.slider,1)
        layout.addWidget(self.number)
        self.slider.valueChanged.connect(self._slider)
        self.number.valueChanged.connect(self._number)

    def configure(self, low, high, value):
        self.low,self.high=low,high
        self.number.blockSignals(True)
        # Keep enough decimals for the characteristic scale, but display compactly.
        self.number.setDecimals(max(3,min(12,3+max(0,-math.floor(math.log10(low))))))
        self.number.setMinimum(10.0**(-self.number.decimals()))
        self.number.setValue(value)
        self.number.blockSignals(False)
        self._sync_slider()

    def value(self):
        return self.number.value()

    def set_value(self,value):
        self.number.setValue(value)

    def _sync_slider(self):
        value=self.value()
        self.low=min(self.low,value)
        self.high=max(self.high,value)
        pos=round(1000*math.log(value/self.low)/math.log(self.high/self.low))
        self.slider.blockSignals(True)
        self.slider.setValue(pos)
        self.slider.blockSignals(False)

    def _number(self,value):
        self._sync_slider()
        self.changed.emit(value)

    def _slider(self,pos):
        value=self.low*(self.high/self.low)**(pos/1000)
        self.number.setValue(value)


class IntegerControl(QWidget):
    """Synchronized integer slider and editable field."""
    changed = Signal(int)

    def __init__(self, minimum, maximum, value):
        super().__init__()
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)
        self.slider = Slider(Qt.Orientation.Horizontal)
        self.slider.setRange(minimum, maximum)
        self.number = SpinBox()
        self.number.setRange(minimum, maximum)
        self.number.setKeyboardTracking(False)
        self.number.setFixedWidth(101)
        layout.addWidget(self.slider, 1)
        layout.addWidget(self.number)
        self.slider.setValue(value)
        self.number.setValue(value)
        self.slider.valueChanged.connect(self.number.setValue)
        self.number.valueChanged.connect(self.slider.setValue)
        self.number.valueChanged.connect(self.changed.emit)

    def value(self):
        return self.number.value()
