# Changelog

All notable changes to RoseLab are documented here.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

---

## [1.0.0] — 2024

### Added
- Rose diagram with 4 weight types (frequency count, frequency %, cumulative length, length %) and 4 petal scaling options (linear, square-root, logarithmic, area-proportion)
- Bidirectional (0–180°) and full-circle (0–360°) rose modes
- Half-rose option (clip to northern hemisphere)
- Attribute field weight — weight petals by any numeric field (aperture, displacement, confidence score, etc.)
- Auto bin-size recommendation following Sanderson & Peacock (2020)
- Von Mises KDE smooth density curve overlay
- Automatic fracture set detection up to 4 sets (S1–S4)
- Set isolation — click a detected set label to filter and re-analyse that bearing window only
- Mean vector ray with Watson (1956) confidence arc at 90/95/99%
- Concentric reference circles
- User-defined tectonic reference direction overlays
- Multi-layer overlay — second dataset rendered as outlined petals on the same rose
- Watson U2 non-parametric two-sample comparison test (Watson 1962)
- Terzaghi (1965) sampling bias correction for scanline and illumination-direction bias
- P20, P21, P22 fracture intensity metrics (Sanderson & Nixon 2015)
- Full circular statistics: mean, R, std dev, Rayleigh test, Kuiper test, anisotropy index (Woodcock 1977), Shannon entropy, cardinal quadrant summary
- Length distribution MLE fitting: power law (Pareto), lognormal, exponential, gamma
- AIC and KS-test model selection (Clauset et al. 2009)
- 6-panel distribution figure: PDF, log-binned PDF, model comparison bar chart, log-log PDF, CDF, CCDF
- Bias warnings for censoring, truncation, and scale dependence
- Outputs: rose PNG, PDF, SVG; distribution PNG; statistics CSV; bin CSV (compatible with RockWorks, Stereonet, GEOrient, Dips, OpenStereo, Excel)
- Interactive Studio dock widget with live debounced preview
- Four Studio tabs: Rose Diagram | Histogram | Distribution | Statistics table
- Export all outputs to a folder in one click from Studio
- Lazy matplotlib loading — QGIS no longer lags on plugin load
- Single-click Studio open/close
