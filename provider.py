from qgis.core import QgsProcessingProvider
from .roselab_algorithm import RoseLabAlgorithm


class RoseLabProvider(QgsProcessingProvider):

    def loadAlgorithms(self):
        self.addAlgorithm(RoseLabAlgorithm())

    def id(self):
        return 'roselab'

    def name(self):
        return 'RoseLab'

    def longName(self):
        return 'RoseLab — Circular Orientation Analysis'
