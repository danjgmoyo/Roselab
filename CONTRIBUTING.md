# Contributing to RoseLab

Bug reports and pull requests are welcome via [GitHub Issues](https://github.com/moyodanj/roselab/issues).

## Reporting a Bug

Please include:
- QGIS version (`Help → About`)
- Python version (`import sys; sys.version` in the QGIS Python console)
- Full traceback from the QGIS log panel (`View → Panels → Log Messages`)
- A minimal description of the input data (geometry type, CRS, approximate number of features)

## Development Setup

1. Clone the repository into your QGIS plugins directory:
   ```
   cd ~/.local/share/QGIS/QGIS3/profiles/default/python/plugins/
   git clone https://github.com/moyodanj/roselab.git roselab
   ```
2. Install dependencies:
   ```
   pip install scipy
   ```
3. In QGIS: **Plugins → Manage and Install Plugins → Installed → enable RoseLab**
4. Use the **Plugin Reloader** plugin during development to reload without restarting QGIS

## Code Style

- PEP 8, 4-space indent
- No external dependencies beyond `scipy` and `matplotlib` (both bundled with QGIS OSGeo4W)
- All drawing code must work through `draw_rose_panel()` — the single shared function called by both the Processing algorithm and the Studio
- New parameters must be added to both `initAlgorithm()` in `roselab_algorithm.py` and the Studio UI in `studio.py`

## License

By submitting a pull request you agree that your contribution will be licensed under GPL v2 or later.
