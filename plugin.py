import os
from qgis.PyQt.QtGui     import QIcon
from qgis.PyQt.QtWidgets import QAction
from qgis.PyQt.QtCore    import Qt
from qgis.core           import QgsApplication
from .provider           import RoseLabProvider


class RoseLabPlugin:

    def __init__(self, iface):
        self.iface    = iface
        self.provider = None
        self.studio   = None
        self.action   = None

    def initGui(self):
        self.provider = RoseLabProvider()
        QgsApplication.processingRegistry().addProvider(self.provider)

        icon_path = os.path.join(os.path.dirname(__file__), 'icon.png')
        self.action = QAction(
            QIcon(icon_path),
            'RoseLab — Orientation Analysis Studio',
            self.iface.mainWindow()
        )
        self.action.setToolTip('Open the RoseLab Orientation Analysis Studio')
        self.action.triggered.connect(self._open_studio)

        self.iface.addToolBarIcon(self.action)
        self.iface.addPluginToMenu('RoseLab', self.action)

    def unload(self):
        if self.provider:
            QgsApplication.processingRegistry().removeProvider(self.provider)
        if self.action:
            self.iface.removeToolBarIcon(self.action)
            self.iface.removePluginMenu('RoseLab', self.action)
        if self.studio:
            self.iface.removeDockWidget(self.studio)
            self.studio.deleteLater()
            self.studio = None

    def _open_studio(self):
        """Open or bring RoseLab Studio to front. Single click always works."""
        if self.studio is None:
            # Defer import so QGIS loads the plugin instantly
            from .studio import RoseLabStudio
            self.studio = RoseLabStudio(self.iface, self.iface.mainWindow())
            self.iface.addDockWidget(Qt.RightDockWidgetArea, self.studio)
            self.studio.setVisible(True)
        else:
            # Toggle visibility — if hidden, show and raise; if shown, hide
            if self.studio.isVisible():
                self.studio.hide()
            else:
                self.studio.setVisible(True)
                self.studio.raise_()
