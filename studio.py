"""
RoseLab Studio — Orientation Analysis Dock Widget
====================================================
Native Qt/QGIS widgets. Matplotlib loaded lazily (not at import time) so
QGIS loads the plugin instantly with no lag. Canvas figures created only
when the Studio is first shown, not at startup.

Features
--------
  - Single-click open/close (fixed double-click bug)
  - Visible layer name + feature count + CRS unit
  - Azimuth filters wired (bug in previous version: were hardcoded off)
  - Attribute field weight selector
  - Multi-layer overlay (second dataset as outlined petals)
  - Set isolation — click a detected set to filter to that bearing window
  - Full stats table tab (all statistics, no CSV needed for quick review)
  - Export: PNG / PDF / SVG + stats CSV + bins CSV
"""

import os
import csv
import io
import traceback

import numpy as np

from qgis.PyQt.QtCore import Qt, QTimer, pyqtSlot
from qgis.PyQt.QtGui import QColor
from qgis.PyQt.QtWidgets import (
    QDockWidget, QWidget, QHBoxLayout, QVBoxLayout, QFormLayout,
    QScrollArea, QLabel, QComboBox, QSpinBox, QDoubleSpinBox,
    QCheckBox, QPushButton, QTabWidget, QSizePolicy, QGroupBox,
    QLineEdit, QFileDialog, QMessageBox, QSplitter, QApplication,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView,
)
from qgis.core import QgsMapLayerProxyModel, QgsFieldProxyModel
from qgis.gui import QgsMapLayerComboBox, QgsColorButton, QgsFieldComboBox

# ── Lazy matplotlib — loaded only on first render, not at plugin load ──────
_mpl_loaded = False
FigureCanvas = None
Figure = None
mpl_imread = None


def _ensure_mpl():
    global _mpl_loaded, FigureCanvas, Figure, mpl_imread
    if _mpl_loaded:
        return True
    try:
        import matplotlib
        matplotlib.use('Qt5Agg')
        from matplotlib.backends.backend_qt5agg import (
            FigureCanvasQTAgg as _FC,
        )
        from matplotlib.figure import Figure as _Fig
        from matplotlib.image import imread as _ri
        FigureCanvas = _FC
        Figure = _Fig
        mpl_imread = _ri
        _mpl_loaded = True
        return True
    except ImportError:
        return False


# ── Import core functions (algorithm module is already loaded by provider) ─
from .roselab_algorithm import (
    extract_segments, apply_filters, get_map_unit_label,
    recommended_bins, compute_stats, build_bins,
    draw_rose_panel, build_length_analysis_figure,
    WEIGHT_OPTIONS, SCALE_OPTIONS,
)


# ---------------------------------------------------------------------------
#  Thin canvas wrapper — created lazily
# ---------------------------------------------------------------------------

class RoseCanvas:
    """
    Wrapper that defers FigureCanvas creation until matplotlib is available.
    Holds a placeholder QLabel until first use.
    """
    def __init__(self, width, height, dpi):
        self._w = width
        self._h = height
        self._dpi = dpi
        self._canvas = None
        self.fig = None
        self._placeholder = QLabel('Loading...')
        self._placeholder.setAlignment(Qt.AlignCenter)

    def widget(self):
        """Return the Qt widget to embed in a layout."""
        if self._canvas is not None:
            return self._canvas
        return self._placeholder

    def _init(self):
        if self._canvas is not None:
            return
        if not _ensure_mpl():
            return
        self.fig = Figure(figsize=(self._w, self._h), dpi=self._dpi,
                          facecolor='white')
        self._canvas = FigureCanvas(self.fig)
        self._canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

    def ready(self):
        self._init()
        return self._canvas is not None

    def show_message(self, msg):
        self._init()
        if not self.ready():
            return
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        ax.set_facecolor('white')
        ax.text(0.5, 0.5, msg, ha='center', va='center',
                fontsize=10, color='#666666',
                transform=ax.transAxes, wrap=True)
        ax.axis('off')
        self.fig.tight_layout()
        self._canvas.draw()

    def draw(self):
        if self._canvas:
            self._canvas.draw()


# ---------------------------------------------------------------------------
#  Main Dock Widget
# ---------------------------------------------------------------------------

class RoseLabStudio(QDockWidget):

    def __init__(self, iface, parent=None):
        super().__init__('RoseLab — Orientation Analysis Studio', parent)
        self.iface = iface

        # Primary layer state
        self._bearings = None
        self._lengths = None
        self._unit_lbl = 'map units'
        self._layer = None

        # Secondary (overlay) layer state
        self._bearings2 = None
        self._lengths2 = None

        # Set isolation state — None means no isolation active
        self._set_isolation = None   # float azimuth of isolated set, or None

        # Canvas widgets — created lazily
        self._canvas_rose = None
        self._canvas_hist = None
        self._canvas_dist = None
        self._tabs = None

        self.setAllowedAreas(
            Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea | Qt.BottomDockWidgetArea
        )
        self.setMinimumWidth(880)
        self.setMinimumHeight(520)

        # Debounce timer — redraws 500 ms after last change
        self._debounce = QTimer()
        self._debounce.setSingleShot(True)
        self._debounce.setInterval(500)
        self._debounce.timeout.connect(self._update_preview)

        self._build_ui()

    # ── UI construction ────────────────────────────────────────────────────

    def _build_ui(self):
        root = QWidget()
        self.setWidget(root)

        outer = QHBoxLayout(root)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        # ── Left: controls panel ───────────────────────────────────────────
        ctrl_inner = QWidget()
        ctrl_layout = QVBoxLayout(ctrl_inner)
        ctrl_layout.setContentsMargins(6, 6, 6, 6)
        ctrl_layout.setSpacing(5)

        ctrl_scroll = QScrollArea()
        ctrl_scroll.setWidgetResizable(True)
        ctrl_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        ctrl_scroll.setFixedWidth(265)
        ctrl_scroll.setWidget(ctrl_inner)

        # ── Data ─────────────────────────────────────────────────────────
        g_data = QGroupBox('Data')
        gf = QFormLayout(g_data)
        gf.setSpacing(4)

        self.cb_layer = QgsMapLayerComboBox()
        self.cb_layer.setFilters(QgsMapLayerProxyModel.LineLayer)
        self.cb_layer.layerChanged.connect(self._on_layer_changed)
        gf.addRow('Layer', self.cb_layer)

        # Layer info label — shows name, n features, CRS unit
        self.lbl_layer_info = QLabel('No layer selected')
        self.lbl_layer_info.setWordWrap(True)
        gf.addRow('', self.lbl_layer_info)

        # Attribute weight field
        self.cb_attr = QgsFieldComboBox()
        self.cb_attr.setFilters(QgsFieldProxyModel.Numeric)
        self.cb_attr.setAllowEmptyFieldName(True)
        self.cb_attr.setCurrentIndex(0)
        gf.addRow('Weight field', self.cb_attr)

        self.sp_bins = QSpinBox()
        self.sp_bins.setRange(8, 180)
        self.sp_bins.setValue(36)
        self.sp_bins.setSuffix(' bins')
        gf.addRow('Bins', self.sp_bins)

        self.lbl_rec = QLabel('')
        gf.addRow('', self.lbl_rec)

        ctrl_layout.addWidget(g_data)

        # ── Rose Options ──────────────────────────────────────────────────
        g_rose = QGroupBox('Rose')
        gf2 = QFormLayout(g_rose)
        gf2.setSpacing(4)

        self.dd_weight = QComboBox()
        for o in WEIGHT_OPTIONS:
            self.dd_weight.addItem(o.split(' - ')[0] if ' - ' in o else o)
        gf2.addRow('Weight', self.dd_weight)

        self.dd_scale = QComboBox()
        for o in SCALE_OPTIONS:
            self.dd_scale.addItem(o.split(' (')[0] if ' (' in o else o)
        gf2.addRow('Scale', self.dd_scale)

        self.dd_mode = QComboBox()
        self.dd_mode.addItem('Bidirectional  0-180')
        self.dd_mode.addItem('Full circle  0-360')
        gf2.addRow('Mode', self.dd_mode)

        self.ck_half = QCheckBox('Half rose')
        gf2.addRow('', self.ck_half)

        self.ck_kde = QCheckBox('KDE curve')
        self.ck_kde.setChecked(True)
        gf2.addRow('', self.ck_kde)

        self.ck_mean = QCheckBox('Mean vector')
        self.ck_mean.setChecked(True)
        gf2.addRow('', self.ck_mean)

        self.ck_conf = QCheckBox('Confidence arc')
        gf2.addRow('', self.ck_conf)

        self.dd_conf = QComboBox()
        for c in ['90%', '95%', '99%']:
            self.dd_conf.addItem(c)
        self.dd_conf.setCurrentIndex(1)
        gf2.addRow('Conf. level', self.dd_conf)

        self.ck_circles = QCheckBox('Reference circles')
        self.ck_circles.setChecked(True)
        gf2.addRow('', self.ck_circles)

        self.ck_sets = QCheckBox('Auto set labels')
        self.ck_sets.setChecked(True)
        gf2.addRow('', self.ck_sets)

        self.btn_petal = QgsColorButton()
        self.btn_petal.setColor(QColor('#2166ac'))
        self.btn_petal.setMinimumWidth(60)
        gf2.addRow('Petal colour', self.btn_petal)

        self.btn_mean_col = QgsColorButton()
        self.btn_mean_col.setColor(QColor('#d62728'))
        self.btn_mean_col.setMinimumWidth(60)
        gf2.addRow('Mean colour', self.btn_mean_col)

        self.ed_label = QLineEdit('Study Area')
        gf2.addRow('Label', self.ed_label)

        ctrl_layout.addWidget(g_rose)

        # ── Overlay (second layer) ────────────────────────────────────────
        g_over = QGroupBox('Overlay (second dataset)')
        gf3 = QFormLayout(g_over)
        gf3.setSpacing(4)

        self.ck_overlay = QCheckBox('Enable overlay')
        gf3.addRow('', self.ck_overlay)

        self.cb_layer2 = QgsMapLayerComboBox()
        self.cb_layer2.setFilters(QgsMapLayerProxyModel.LineLayer)
        self.cb_layer2.setEnabled(False)
        gf3.addRow('Layer 2', self.cb_layer2)

        self.btn_overlay_col = QgsColorButton()
        self.btn_overlay_col.setColor(QColor('#e05c00'))
        self.btn_overlay_col.setMinimumWidth(60)
        self.btn_overlay_col.setEnabled(False)
        gf3.addRow('Overlay colour', self.btn_overlay_col)

        self.ed_label2 = QLineEdit('Dataset 2')
        self.ed_label2.setEnabled(False)
        gf3.addRow('Label 2', self.ed_label2)

        self.ck_overlay.stateChanged.connect(self._toggle_overlay)
        self.cb_layer2.layerChanged.connect(self._on_layer2_changed)

        ctrl_layout.addWidget(g_over)

        # ── Filters ───────────────────────────────────────────────────────
        self.btn_adv = QPushButton('Filters / Advanced')
        self.btn_adv.setCheckable(True)
        self.btn_adv.toggled.connect(lambda c: self.g_filters.setVisible(c))
        ctrl_layout.addWidget(self.btn_adv)

        self.g_filters = QGroupBox('Filters / Advanced')
        self.g_filters.setVisible(False)
        gf4 = QFormLayout(self.g_filters)
        gf4.setSpacing(4)

        self.sp_minlen = QDoubleSpinBox()
        self.sp_minlen.setRange(0, 1e9)
        self.sp_minlen.setPrefix('min ')
        self.sp_maxlen = QDoubleSpinBox()
        self.sp_maxlen.setRange(0, 1e9)
        self.sp_maxlen.setPrefix('max ')
        len_w = QWidget()
        len_l = QHBoxLayout(len_w)
        len_l.setContentsMargins(0, 0, 0, 0)
        len_l.addWidget(self.sp_minlen)
        len_l.addWidget(self.sp_maxlen)
        gf4.addRow('Length (0=off)', len_w)

        self.sp_rotation = QDoubleSpinBox()
        self.sp_rotation.setRange(0, 360)
        self.sp_rotation.setSuffix(' deg')
        gf4.addRow('Rotation offset', self.sp_rotation)

        # Azimuth filter 1
        self.ck_az1 = QCheckBox('Azimuth filter 1')
        gf4.addRow('', self.ck_az1)
        az1_w = QWidget()
        az1_l = QHBoxLayout(az1_w)
        az1_l.setContentsMargins(0, 0, 0, 0)
        self.sp_az1_min = QDoubleSpinBox()
        self.sp_az1_min.setRange(0, 360)
        self.sp_az1_min.setSuffix(' deg')
        self.sp_az1_max = QDoubleSpinBox()
        self.sp_az1_max.setRange(0, 360)
        self.sp_az1_max.setValue(90)
        self.sp_az1_max.setSuffix(' deg')
        az1_l.addWidget(self.sp_az1_min)
        az1_l.addWidget(QLabel('-'))
        az1_l.addWidget(self.sp_az1_max)
        gf4.addRow('  Az1 range', az1_w)

        # Azimuth filter 2
        self.ck_az2 = QCheckBox('Azimuth filter 2')
        gf4.addRow('', self.ck_az2)
        az2_w = QWidget()
        az2_l = QHBoxLayout(az2_w)
        az2_l.setContentsMargins(0, 0, 0, 0)
        self.sp_az2_min = QDoubleSpinBox()
        self.sp_az2_min.setRange(0, 360)
        self.sp_az2_min.setSuffix(' deg')
        self.sp_az2_max = QDoubleSpinBox()
        self.sp_az2_max.setRange(0, 360)
        self.sp_az2_max.setValue(90)
        self.sp_az2_max.setSuffix(' deg')
        az2_l.addWidget(self.sp_az2_min)
        az2_l.addWidget(QLabel('-'))
        az2_l.addWidget(self.sp_az2_max)
        gf4.addRow('  Az2 range', az2_w)

        self.ed_tectonic = QLineEdit()
        self.ed_tectonic.setPlaceholderText('Rift:045; Shear:130')
        gf4.addRow('Tectonic refs', self.ed_tectonic)

        ctrl_layout.addWidget(self.g_filters)

        # ── Set isolation ──────────────────────────────────────────────────
        g_sets = QGroupBox('Set Isolation')
        gf5 = QFormLayout(g_sets)
        gf5.setSpacing(4)
        self.lbl_sets_info = QLabel('Run preview to detect sets')
        self.lbl_sets_info.setWordWrap(True)
        gf5.addRow(self.lbl_sets_info)
        self.btn_clear_set = QPushButton('Clear isolation (show all)')
        self.btn_clear_set.clicked.connect(self._clear_set_isolation)
        self.btn_clear_set.setEnabled(False)
        gf5.addRow(self.btn_clear_set)
        # Set buttons added dynamically after detection
        self._set_btn_container = QWidget()
        self._set_btn_layout = QVBoxLayout(self._set_btn_container)
        self._set_btn_layout.setContentsMargins(0, 0, 0, 0)
        self._set_btn_layout.setSpacing(2)
        gf5.addRow(self._set_btn_container)
        ctrl_layout.addWidget(g_sets)

        # ── Actions ────────────────────────────────────────────────────────
        ctrl_layout.addSpacing(4)
        self.btn_update = QPushButton('Update Preview')
        self.btn_update.clicked.connect(self._update_preview)
        ctrl_layout.addWidget(self.btn_update)

        self.btn_export = QPushButton('Export Outputs...')
        self.btn_export.clicked.connect(self._export_all)
        ctrl_layout.addWidget(self.btn_export)

        ctrl_layout.addStretch()

        # ── Right: tabs ────────────────────────────────────────────────────
        self._right_widget = QWidget()
        self._right_layout = QVBoxLayout(self._right_widget)
        self._right_layout.setContentsMargins(0, 0, 0, 0)
        self._right_layout.setSpacing(0)

        # Tabs created lazily in _init_canvases()
        self._tabs_placeholder = QLabel('Select a line layer to begin.')
        self._tabs_placeholder.setAlignment(Qt.AlignCenter)
        self._right_layout.addWidget(self._tabs_placeholder)

        # Status bar
        self.lbl_status = QLabel('Ready')
        self._right_layout.addWidget(self.lbl_status)

        # ── Splitter ──────────────────────────────────────────────────────
        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(ctrl_scroll)
        splitter.addWidget(self._right_widget)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([265, 700])
        outer.addWidget(splitter)

        self._connect_signals()

    def _init_canvases(self):
        """Create matplotlib canvases on first use — keeps startup instant."""
        if self._tabs is not None:
            return
        if not _ensure_mpl():
            self._tabs_placeholder.setText('matplotlib is not available. '
                                           'Install it via OSGeo4W Shell: pip install matplotlib')
            return

        # Remove placeholder
        self._tabs_placeholder.setParent(None)

        self._canvas_rose = RoseCanvas(7, 7, 95)
        self._canvas_hist = RoseCanvas(9, 5, 95)
        self._canvas_dist = RoseCanvas(14, 8, 85)

        # Stats table
        self._stats_table = QTableWidget(0, 2)
        self._stats_table.setHorizontalHeaderLabels(['Statistic', 'Value'])
        self._stats_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self._stats_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self._stats_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._stats_table.setAlternatingRowColors(True)
        self._stats_table.verticalHeader().setVisible(False)
        self._stats_table.setSelectionBehavior(QAbstractItemView.SelectRows)

        self._tabs = QTabWidget()

        # Initialise each canvas widget
        for c in (self._canvas_rose, self._canvas_hist, self._canvas_dist):
            c._init()

        self._tabs.addTab(self._canvas_rose.widget(), 'Rose Diagram')
        self._tabs.addTab(self._canvas_hist.widget(), 'Histogram')
        self._tabs.addTab(self._canvas_dist.widget(), 'Distribution')
        self._tabs.addTab(self._stats_table, 'Statistics')

        self._right_layout.insertWidget(0, self._tabs)
        self._tabs.currentChanged.connect(self._on_tab_changed)

        self._canvas_rose.show_message('Select a layer and click Update Preview')
        self._canvas_hist.show_message('Switch here after running Update Preview')
        self._canvas_dist.show_message('Switch here after running Update Preview')

    # ── Signal wiring ──────────────────────────────────────────────────────

    def _connect_signals(self):
        controls = [
            self.sp_bins, self.dd_weight, self.dd_scale, self.dd_mode,
            self.ck_half, self.ck_kde, self.ck_mean, self.ck_circles, self.ck_sets,
            self.ck_conf, self.dd_conf,
            self.sp_minlen, self.sp_maxlen, self.sp_rotation,
            self.ck_az1, self.sp_az1_min, self.sp_az1_max,
            self.ck_az2, self.sp_az2_min, self.sp_az2_max,
        ]
        for w in controls:
            if isinstance(w, QComboBox):
                w.currentIndexChanged.connect(self._schedule_update)
            elif isinstance(w, (QSpinBox, QDoubleSpinBox)):
                w.valueChanged.connect(self._schedule_update)
            elif isinstance(w, QCheckBox):
                w.stateChanged.connect(self._schedule_update)

        self.ed_label.textChanged.connect(self._schedule_update)
        self.ed_label2.textChanged.connect(self._schedule_update)
        self.ed_tectonic.textChanged.connect(self._schedule_update)
        self.btn_petal.colorChanged.connect(self._schedule_update)
        self.btn_mean_col.colorChanged.connect(self._schedule_update)
        self.btn_overlay_col.colorChanged.connect(self._schedule_update)
        self.cb_attr.fieldChanged.connect(self._on_attr_changed)

    @pyqtSlot()
    def _schedule_update(self):
        self._debounce.start()

    # ── Layer handling ─────────────────────────────────────────────────────

    @pyqtSlot('QgsMapLayer*')
    def _on_layer_changed(self, layer):
        self._layer = layer
        self._bearings = None
        self._lengths = None
        self._set_isolation = None
        self._clear_set_buttons()

        if layer is None:
            self.lbl_layer_info.setText('No layer selected')
            self.lbl_rec.setText('')
            self.cb_attr.setLayer(None)
            return

        self.cb_attr.setLayer(layer)
        self._unit_lbl = get_map_unit_label(layer)
        n_feat = layer.featureCount()
        crs_str = layer.crs().authid()
        self.lbl_layer_info.setText(
            '{}\n{} features | {} | {}'.format(
                layer.name(), n_feat, self._unit_lbl, crs_str
            )
        )
        self.lbl_status.setText('Extracting segments...')
        QApplication.processEvents()
        try:
            self._bearings, self._lengths = extract_segments(layer)
            rec, bw = recommended_bins(len(self._bearings))
            self.lbl_rec.setText(
                'Sanderson & Peacock: {} bins ({} deg each)'.format(rec, bw)
            )
            self.lbl_status.setText(
                '{} segments extracted'.format(len(self._bearings))
            )
            self._schedule_update()
        except Exception as e:
            self.lbl_status.setText('Extraction error: {}'.format(str(e)))

    @pyqtSlot(str)
    def _on_attr_changed(self, field_name):
        """Re-extract with the new weight field."""
        if self._layer is None:
            return
        try:
            self._bearings, self._lengths = extract_segments(
                self._layer,
                attr_weight_field=field_name if field_name else None
            )
            self._schedule_update()
        except Exception as e:
            self.lbl_status.setText('Attr weight error: {}'.format(str(e)))

    def _toggle_overlay(self, state):
        enabled = bool(state)
        self.cb_layer2.setEnabled(enabled)
        self.btn_overlay_col.setEnabled(enabled)
        self.ed_label2.setEnabled(enabled)
        if not enabled:
            self._bearings2 = None
            self._lengths2 = None
        self._schedule_update()

    @pyqtSlot('QgsMapLayer*')
    def _on_layer2_changed(self, layer):
        self._bearings2 = None
        self._lengths2 = None
        if layer is None:
            return
        try:
            self._bearings2, self._lengths2 = extract_segments(layer)
            self._schedule_update()
        except Exception as e:
            self.lbl_status.setText('Layer 2 error: {}'.format(str(e)))

    # ── Set isolation ──────────────────────────────────────────────────────

    def _clear_set_isolation(self):
        self._set_isolation = None
        self.btn_clear_set.setEnabled(False)
        self.lbl_sets_info.setText('Showing all bearings')
        self._update_preview()

    def _isolate_set(self, az_deg, half_width=22.5):
        """Filter to bearings within half_width degrees of az_deg."""
        self._set_isolation = (az_deg, half_width)
        self.btn_clear_set.setEnabled(True)
        self.lbl_sets_info.setText(
            'Isolated: {:.0f}° ± {:.0f}°'.format(az_deg, half_width)
        )
        self._update_preview()

    def _clear_set_buttons(self):
        while self._set_btn_layout.count():
            item = self._set_btn_layout.takeAt(0)
            if item.widget():
                item.widget().deleteLater()

    def _rebuild_set_buttons(self, sets):
        """Build one button per detected fracture set."""
        self._clear_set_buttons()
        if not sets:
            self.lbl_sets_info.setText('No sets detected')
            return
        self.lbl_sets_info.setText('Click to isolate a set:')
        for i, (az, _prom) in enumerate(sets):
            btn = QPushButton('S{}  {:.0f}°'.format(i + 1, az))
            btn.setCheckable(True)
            # Capture az in closure
            btn.clicked.connect(lambda checked, a=az: self._isolate_set(a))
            self._set_btn_layout.addWidget(btn)

    # ── Helpers ────────────────────────────────────────────────────────────

    def _get_filtered_data(self, bearings=None, lengths=None):
        """Apply all current filter settings to the given arrays (or self._bearings)."""
        if bearings is None:
            bearings = self._bearings
            lengths = self._lengths
        if bearings is None or len(bearings) == 0:
            return np.array([]), np.array([]), True

        bidirectional = (self.dd_mode.currentIndex() == 0)

        # Set isolation takes priority over azimuth filters
        if self._set_isolation is not None:
            az_c, hw = self._set_isolation
            lo = (az_c - hw) % 360
            hi = (az_c + hw) % 360
            b, l = apply_filters(
                bearings.copy(), lengths.copy(),
                self.sp_minlen.value(), self.sp_maxlen.value(),
                True, lo, hi,
                False, 0, 90,
                bidirectional, self.sp_rotation.value()
            )
        else:
            b, l = apply_filters(
                bearings.copy(), lengths.copy(),
                self.sp_minlen.value(), self.sp_maxlen.value(),
                self.ck_az1.isChecked(), self.sp_az1_min.value(), self.sp_az1_max.value(),
                self.ck_az2.isChecked(), self.sp_az2_min.value(), self.sp_az2_max.value(),
                bidirectional, self.sp_rotation.value()
            )
        return b, l, bidirectional

    def _tectonic_refs(self):
        refs = []
        for entry in self.ed_tectonic.text().strip().split(';'):
            entry = entry.strip()
            if ':' in entry:
                parts = entry.split(':', 1)
                try:
                    refs.append((parts[0].strip(), float(parts[1].strip())))
                except ValueError:
                    pass
        return refs

    def _petal_hex(self):
        return self.btn_petal.color().name()

    def _mean_hex(self):
        return self.btn_mean_col.color().name()

    def _overlay_hex(self):
        return self.btn_overlay_col.color().name()

    # ── Preview update ─────────────────────────────────────────────────────

    @pyqtSlot()
    def _update_preview(self):
        self._init_canvases()

        if self._bearings is None:
            layer = self.cb_layer.currentLayer()
            if layer is not None:
                self._on_layer_changed(layer)
            if self._bearings is None:
                if self._canvas_rose:
                    self._canvas_rose.show_message('No layer selected')
                return

        self.btn_update.setEnabled(False)
        self.lbl_status.setText('Rendering...')
        QApplication.processEvents()

        try:
            self._render_rose()
            active = self._tabs.currentIndex() if self._tabs else 0
            if active == 1:
                self._render_histogram()
            elif active == 2:
                self._render_distribution()
            elif active == 3:
                self._render_stats_table()
            self._update_status_strip()
        except Exception as e:
            msg = 'Render error:\n{}'.format(traceback.format_exc()[-400:])
            if self._canvas_rose:
                self._canvas_rose.show_message(msg)
        finally:
            self.btn_update.setEnabled(True)

    @pyqtSlot(int)
    def _on_tab_changed(self, idx):
        if self._bearings is None:
            return
        if idx == 1:
            self._render_histogram()
        elif idx == 2:
            self._render_distribution()
        elif idx == 3:
            self._render_stats_table()

    # ── Renderers ─────────────────────────────────────────────────────────

    def _render_rose(self):
        if not self._canvas_rose or not self._canvas_rose.ready():
            return
        b, l, bidirectional = self._get_filtered_data()
        if len(b) == 0:
            self._canvas_rose.show_message('No segments after filtering')
            return

        n_bins = self.sp_bins.value()
        weight_idx = self.dd_weight.currentIndex()
        scale_idx = self.dd_scale.currentIndex()
        conf_idx = self.dd_conf.currentIndex()
        label = self.ed_label.text() or 'Study Area'

        weight_label = WEIGHT_OPTIONS[weight_idx].split(' - ')[-1]
        scale_label = SCALE_OPTIONS[scale_idx].split(' (')[0]
        mode_label = 'Bidirectional' if bidirectional else 'Full circle'

        edges, values = build_bins(b, l, n_bins, weight_idx, bidirectional)

        self._canvas_rose.fig.clear()
        ax = self._canvas_rose.fig.add_subplot(111, projection='polar')
        ax.set_facecolor('white')
        self._canvas_rose.fig.patch.set_facecolor('white')

        draw_rose_panel(
            ax, edges, values, scale_idx, self._petal_hex(),
            bidirectional, self.ck_half.isChecked(), 0, 0.0,
            self.ck_circles.isChecked(), False, 30.0,
            self.ck_mean.isChecked(), self._mean_hex(),
            self.ck_conf.isChecked(), conf_idx,
            self.ck_kde.isChecked(), self.ck_sets.isChecked(),
            b, self._tectonic_refs(),
            weight_label, scale_label, mode_label, label
        )

        # ── Overlay second layer ────────────────────────────────────────
        if (self.ck_overlay.isChecked()
                and self._bearings2 is not None
                and len(self._bearings2) > 0):
            b2, l2, _ = self._get_filtered_data(self._bearings2, self._lengths2)
            if len(b2) > 0:
                edges2, values2 = build_bins(b2, l2, n_bins, weight_idx, bidirectional)
                from .roselab_algorithm import apply_scale
                sc2 = apply_scale(values2, scale_idx)
                norm2 = sc2 / (sc2.max() + 1e-12)
                w2 = np.diff(edges2)
                plot_e2 = edges2[:-1]
                plot_v2 = norm2
                if bidirectional:
                    plot_e2 = np.concatenate([plot_e2, plot_e2 + np.pi])
                    plot_v2 = np.concatenate([norm2, norm2])
                    w2 = np.concatenate([w2, w2])
                oc = self._overlay_hex()
                lbl2 = self.ed_label2.text() or 'Dataset 2'
                for i in range(len(plot_e2)):
                    if plot_v2[i] > 1e-9:
                        ax.bar(plot_e2[i], plot_v2[i], width=w2[i],
                               align='edge', color='none',
                               edgecolor=oc, linewidth=1.5,
                               alpha=0.85, zorder=10)
                # Legend patch
                import matplotlib.patches as mpatches
                patch = mpatches.Patch(
                    facecolor='none', edgecolor=oc, linewidth=1.5,
                    label=lbl2
                )
                ax.legend(handles=[patch], loc='lower right',
                          bbox_to_anchor=(1.12, -0.08), fontsize=7)

        # ── Rebuild set isolation buttons ───────────────────────────────
        if self.ck_sets.isChecked() and len(b) > 5:
            from .roselab_algorithm import detect_fracture_sets
            sets = detect_fracture_sets(b, bidirectional)
            self._rebuild_set_buttons(sets)
        else:
            self._clear_set_buttons()
            self.lbl_sets_info.setText('Enable "Auto set labels" to detect sets')

        self._canvas_rose.fig.tight_layout()
        self._canvas_rose.draw()

    def _render_histogram(self):
        if not self._canvas_hist or not self._canvas_hist.ready():
            return
        b, l, _ = self._get_filtered_data()
        if len(l) == 0:
            self._canvas_hist.show_message('No data')
            return

        n_bins_h = min(60, max(15, int(round(2 * len(l) ** (1 / 3)))))
        label = self.ed_label.text() or 'Study Area'

        self._canvas_hist.fig.clear()
        ax = self._canvas_hist.fig.add_subplot(111)
        ax.set_facecolor('white')
        self._canvas_hist.fig.patch.set_facecolor('white')

        ax.hist(l, bins=n_bins_h, color=self._petal_hex(),
                alpha=0.72, edgecolor='white', linewidth=0.5)
        ax.axvline(np.mean(l), color='#d62728', lw=1.5, ls='--',
                   label='Mean={:.1f} {}'.format(np.mean(l), self._unit_lbl))
        ax.axvline(np.median(l), color='#555555', lw=1.5, ls=':',
                   label='Median={:.1f} {}'.format(np.median(l), self._unit_lbl))
        ax.set_xlabel('Length ({})'.format(self._unit_lbl), fontsize=9)
        ax.set_ylabel('Count', fontsize=9)
        ax.set_title('{} — Lengths  n={}'.format(label, len(l)),
                     fontsize=10, fontweight='bold')
        ax.grid(True, ls='--', lw=0.4, alpha=0.4)
        ax.legend(fontsize=8)
        ax.spines[['top', 'right']].set_visible(False)
        self._canvas_hist.fig.tight_layout()
        self._canvas_hist.draw()

    def _render_distribution(self):
        if not self._canvas_dist or not self._canvas_dist.ready():
            return
        b, l, _ = self._get_filtered_data()
        if len(l) < 10:
            self._canvas_dist.show_message(
                'Need at least 10 segments for distribution fitting')
            return

        label = self.ed_label.text() or 'Study Area'
        self._canvas_dist.show_message('Fitting distributions...')
        QApplication.processEvents()

        try:
            import matplotlib.pyplot as plt

            fig_tmp, _, ranked = build_length_analysis_figure(
                l, self._petal_hex(), label, 95, False, self._unit_lbl
            )
            buf = io.BytesIO()
            fig_tmp.savefig(buf, format='png', dpi=95,
                            bbox_inches='tight', facecolor='white')
            plt.close(fig_tmp)
            buf.seek(0)

            img = mpl_imread(buf)
            self._canvas_dist.fig.clear()
            ax = self._canvas_dist.fig.add_subplot(111)
            ax.imshow(img, aspect='auto')
            ax.axis('off')
            self._canvas_dist.fig.patch.set_facecolor('white')
            self._canvas_dist.fig.tight_layout(pad=0)
            self._canvas_dist.draw()

        except Exception as e:
            self._canvas_dist.show_message(
                'Distribution error:\n{}'.format(str(e)))

    def _render_stats_table(self):
        if self._stats_table is None:
            return
        b, l, _ = self._get_filtered_data()
        if len(b) == 0:
            return
        try:
            st = compute_stats(b, l, self.sp_bins.value(), self._unit_lbl)
            self._stats_table.setRowCount(len(st))
            for row, (k, v) in enumerate(st.items()):
                self._stats_table.setItem(row, 0, QTableWidgetItem(str(k)))
                self._stats_table.setItem(row, 1, QTableWidgetItem(str(v)))
        except Exception:
            pass

    def _update_status_strip(self):
        b, l, _ = self._get_filtered_data()
        if len(b) == 0:
            return
        try:
            st = compute_stats(b, l, self.sp_bins.value(), self._unit_lbl)
            n = st.get('N segments', len(b))
            mean = st.get('Circular mean azimuth 0-180 (deg)', 0)
            R = st.get('Mean resultant length R', 0)
            pval = st.get('Rayleigh p-value', 1.0)
            sig = 'sig' if pval < 0.05 else 'n.s.'
            self.lbl_status.setText(
                'n={}  mean={:.1f}°  R={:.3f}  Rayleigh p={:.4f} ({})  | {}'.format(
                    n, mean, R, pval, sig, self._unit_lbl
                )
            )
        except Exception:
            pass

    # ── Export ─────────────────────────────────────────────────────────────

    def _export_all(self):
        if self._bearings is None:
            QMessageBox.warning(self, 'No data', 'Select a layer first.')
            return

        folder = QFileDialog.getExistingDirectory(
            self, 'Export folder', os.path.expanduser('~')
        )
        if not folder:
            return

        stem = (self.ed_label.text() or 'study_area').replace(' ', '_')
        saved, errors = [], []

        def _save(name, fn):
            try:
                fn(os.path.join(folder, '{}_{}'.format(stem, name)))
                saved.append(name)
            except Exception as e:
                errors.append('{}: {}'.format(name, e))

        self._render_rose()
        _save('rose.png', lambda p: self._canvas_rose.fig.savefig(
            p, dpi=300, bbox_inches='tight', facecolor='white'))
        _save('rose.pdf', lambda p: self._canvas_rose.fig.savefig(
            p, format='pdf', bbox_inches='tight', facecolor='white'))
        _save('rose.svg', lambda p: self._canvas_rose.fig.savefig(
            p, format='svg', bbox_inches='tight', facecolor='white'))

        self._render_histogram()
        _save('histogram.png', lambda p: self._canvas_hist.fig.savefig(
            p, dpi=300, bbox_inches='tight', facecolor='white'))

        # Distribution — export from fresh high-res figure, not preview
        try:
            import matplotlib.pyplot as plt
            b, l, _ = self._get_filtered_data()
            if len(l) >= 10:
                fig_e, _, _ = build_length_analysis_figure(
                    l, self._petal_hex(),
                    self.ed_label.text() or 'Study Area',
                    300, False, self._unit_lbl
                )
                p = os.path.join(folder, '{}_distribution.png'.format(stem))
                fig_e.savefig(p, dpi=300, bbox_inches='tight', facecolor='white')
                plt.close(fig_e)
                saved.append('distribution.png')
        except Exception as e:
            errors.append('distribution.png: {}'.format(e))

        # Stats CSV
        try:
            b, l, _ = self._get_filtered_data()
            st = compute_stats(b, l, self.sp_bins.value(), self._unit_lbl)
            p = os.path.join(folder, '{}_statistics.csv'.format(stem))
            with open(p, 'w', newline='', encoding='utf-8') as f:
                w = csv.writer(f)
                w.writerow(['Statistic', 'Value'])
                for k, v in st.items():
                    w.writerow([k, v])
            saved.append('statistics.csv')
        except Exception as e:
            errors.append('statistics.csv: {}'.format(e))

        # Bins CSV
        try:
            b, l, bidir = self._get_filtered_data()
            n_bins = self.sp_bins.value()
            edges_b, _ = build_bins(b, l, n_bins, 0, bidir)
            _, fc = build_bins(b, l, n_bins, 0, bidir)
            _, fp = build_bins(b, l, n_bins, 1, bidir)
            _, cl = build_bins(b, l, n_bins, 2, bidir)
            _, lp = build_bins(b, l, n_bins, 3, bidir)
            bw = 180.0 / n_bins if bidir else 360.0 / n_bins
            mids = edges_b[:-1] + bw / 2.0
            p = os.path.join(folder, '{}_bins.csv'.format(stem))
            with open(p, 'w', newline='', encoding='utf-8') as f:
                w = csv.writer(f)
                w.writerow([
                    'Bin_no', 'From_deg', 'To_deg', 'Mid_deg',
                    'Freq_count', 'Freq_pct',
                    'Cum_length_{}'.format(self._unit_lbl), 'Length_pct',
                    'Mode', 'Bin_width_deg',
                ])
                for i in range(len(mids)):
                    w.writerow([
                        i + 1,
                        round(float(edges_b[i]), 4),
                        round(float(edges_b[i + 1]), 4),
                        round(float(mids[i]), 4),
                        round(float(fc[i]), 4), round(float(fp[i]), 4),
                        round(float(cl[i]), 4), round(float(lp[i]), 4),
                        'Bidir 0-180' if bidir else 'Full 0-360',
                        round(bw, 4),
                    ])
            saved.append('bins.csv')
        except Exception as e:
            errors.append('bins.csv: {}'.format(e))

        msg = 'Saved {} files to:\n{}\n\n{}'.format(
            len(saved), folder,
            '\n'.join('  [ok] ' + s for s in saved)
        )
        if errors:
            msg += '\n\nErrors:\n' + '\n'.join('  [!] ' + e for e in errors)
        QMessageBox.information(self, 'Export complete', msg)
