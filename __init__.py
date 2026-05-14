def classFactory(iface):
    from .plugin import RoseLabPlugin
    return RoseLabPlugin(iface)
