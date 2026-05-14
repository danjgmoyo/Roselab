"""
***************************************************************************
*   Lineament / Fault Rose Diagram                                        *
*   QGIS Processing Algorithm                                             *
*                                                                         *
*   Structural geology orientation analysis tool for line datasets        *
*   from field mapping, DEM, or satellite imagery.                        *
*   Implements methods from peer-reviewed structural geology literature.  *
*                                                                         *
*   CORE                                                                  *
*     Auto bin-size (Sanderson & Peacock 2020)                           *
*     Weight: frequency | % total | cumulative length | length %         *
*     Scaling: linear | sqrt | log | area-proportion                     *
*     Mode: bidirectional (axial) | full circle (vectorial)              *
*     Half rose option                                                    *
*                                                                         *
*   STATISTICS                                                            *
*     Circular mean, std dev, resultant R                                *
*     Shannon entropy H                                                   *
*     Rayleigh test  (uniformity p-value)                                *
*     Kuiper test    (multimodal uniformity)                             *
*     Anisotropy index (Woodcock 1977 eigenvalue method)                 *
*     Cardinal quadrant summary N / NE / E / SE                         *
*                                                                         *
*   SAMPLING BIAS                                                         *
*     Terzaghi (1965) correction for scanline / illumination bias        *
*                                                                         *
*   INTENSITY METRICS                                                     *
*     P20  traces per unit area                                           *
*     P21  trace length per unit area  (Sanderson & Nixon 2015)          *
*     P22  dimensionless intensity                                        *
*                                                                         *
*   TWO-SAMPLE COMPARISON                                                 *
*     Watson U2 non-parametric test  (Watson 1962)                       *
*                                                                         *
*   LENGTH DISTRIBUTION                                                   *
*     MLE fitting: power law | lognormal | exponential | gamma           *
*     AIC + KS model selection  (Clauset et al. 2009)                   *
*     PDF | log-PDF | CDF | CCDF plots                                   *
*                                                                         *
*   OVERLAYS                                                              *
*     Von Mises KDE | Fracture set detection | Mean vector               *
*     Confidence arc | Reference circles/rays | Tectonic directions      *
*     Statistical interval petal colouring                               *
*                                                                         *
*   OUTPUTS                                                               *
*     Rose diagram: PNG + PDF + SVG                                      *
*     Length histogram PNG                                               *
*     Distribution analysis PNG (6-panel)                                *
*     Statistics CSV                                                      *
*     Full PDF analysis report                                            *
*                                                                         *
*   Requirements: QGIS 3.x, scipy                                        *
*     pip install scipy  (in OSGeo4W Shell)                              *
*                                                                         *
*   GNU General Public License v2 or later                               *
***************************************************************************
"""

import math
import csv
import numpy as np
from scipy.special import i0   # Modified Bessel function for von Mises KDE
from scipy.signal import find_peaks

from qgis.PyQt.QtCore import QCoreApplication
from qgis.core import (
    QgsProcessingAlgorithm,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterNumber,
    QgsProcessingParameterString,
    QgsProcessingParameterEnum,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterColor,
    QgsProcessing,
    QgsProcessingException,
    QgsProcessingParameterVectorLayer,
)



# =============================================================================
#  CRS Unit Detection
# =============================================================================

def get_map_unit_label(layer):
    """
    Return a human-readable unit string from the layer CRS.
    Examples: 'metres', 'feet', 'kilometres', 'degrees', 'unknown units'

    Uses QgsUnitTypes to convert the enum to a string, then normalises
    common abbreviations to full words for axis labels.
    """
    try:
        from qgis.core import QgsUnitTypes
        unit_enum = layer.crs().mapUnits()
        unit_str  = QgsUnitTypes.encodeUnit(unit_enum).lower()

        # Normalise abbreviations/codes to readable axis labels
        _map = {
            'meters':        'metres',
            'metres':        'metres',
            'm':             'metres',
            'feet':          'feet',
            'foot':          'feet',
            'ft':            'feet',
            'us survey feet':'feet (US)',
            'kilometers':    'kilometres',
            'kilometres':    'kilometres',
            'km':            'kilometres',
            'miles':         'miles',
            'mi':            'miles',
            'nautical miles':'nautical miles',
            'degrees':       'degrees',
            'degree':        'degrees',
            'dd':            'degrees',
            'unknown':       'unknown units',
        }
        return _map.get(unit_str, unit_str if unit_str else 'unknown units')
    except Exception:
        return 'unknown units'


def get_area_unit_label(unit_label):
    """Return squared version of a length unit label for area axes."""
    return unit_label + u'²'   # e.g.  'metres²'

# =============================================================================
#  Option lists
# =============================================================================

WEIGHT_OPTIONS = [
    'Frequency - occurrences per bin',
    'Frequency - percent of total',
    'Length - cumulative length per bin',
    'Length - percent of total length',
]

SCALE_OPTIONS = [
    'Linear',
    'Square-root (reveals minor trends)',
    'Logarithmic (highlights weak fabric)',
    'Area-proportion (petal area = frequency)',
]

MODE_OPTIONS = [
    'Bidirectional / Axial (0-180 deg)  -- use for undirected faults/lineaments',
    'Full circle / Vectorial (0-360 deg) -- use for directed features',
]

FILL_OPTIONS = [
    'Monochromatic (single colour)',
    'Statistical intervals (mean + std dev thresholds)',
]

CONFIDENCE_OPTIONS = ['90%', '95%', '99%']


# =============================================================================
#  Geometry
# =============================================================================

def segment_bearing(x1, y1, x2, y2):
    """Clockwise bearing from North, 0-360."""
    return math.degrees(math.atan2(x2 - x1, y2 - y1)) % 360


def segment_length(x1, y1, x2, y2):
    return math.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)


def extract_segments(layer, attr_weight_field=None):
    """Walk every feature, decompose into segments.

    If attr_weight_field is given, each segment's "length" (weight) is set
    to the feature's value for that field instead of the geometric length.
    This lets users weight petals by aperture, displacement, confidence, etc.

    Returns (bearings_deg, weights) as float64 numpy arrays.
    """
    bear_list, len_list = [], []
    use_attr = bool(attr_weight_field)
    fields = layer.fields()
    attr_idx = fields.lookupField(attr_weight_field) if use_attr else -1

    for feat in layer.getFeatures():
        geom = feat.geometry()
        if geom is None or geom.isEmpty():
            continue
        # Attribute weight: apply the field value as weight for every segment
        # in this feature (all sub-segments of a polyline share the feature's value)
        attr_val = None
        if use_attr and attr_idx >= 0:
            v = feat.attribute(attr_idx)
            try:
                attr_val = float(v)
            except (TypeError, ValueError):
                attr_val = None

        parts = geom.asMultiPolyline() if geom.isMultipart() else [geom.asPolyline()]
        for part in parts:
            for i in range(len(part) - 1):
                x1, y1 = part[i].x(),   part[i].y()
                x2, y2 = part[i+1].x(), part[i+1].y()
                if (x1, y1) == (x2, y2):
                    continue
                bear_list.append(segment_bearing(x1, y1, x2, y2))
                if use_attr and attr_val is not None:
                    len_list.append(attr_val)
                else:
                    len_list.append(segment_length(x1, y1, x2, y2))
    if not bear_list:
        raise QgsProcessingException(
            'No valid line segments found. '
            'Check that the layer has line geometry and is not empty.'
        )
    return np.array(bear_list, dtype=float), np.array(len_list, dtype=float)


# =============================================================================
#  Filtering
# =============================================================================

def apply_filters(bearings, lengths, min_len, max_len,
                  az1_active, az1_min, az1_max,
                  az2_active, az2_min, az2_max,
                  bidirectional, rotation):
    if rotation != 0.0:
        bearings = (bearings + rotation) % 360

    mask = np.ones(len(bearings), dtype=bool)
    if min_len > 0:
        mask &= (lengths >= min_len)
    if max_len > 0:
        mask &= (lengths <= max_len)

    def az_in_window(b, lo, hi):
        b = b % 360
        if lo <= hi:
            m = (b >= lo) & (b <= hi)
        else:
            m = (b >= lo) | (b <= hi)
        if bidirectional:
            b180 = (b + 180) % 360
            lo2, hi2 = (lo + 180) % 360, (hi + 180) % 360
            if lo2 <= hi2:
                m |= (b180 >= lo2) & (b180 <= hi2)
            else:
                m |= (b180 >= lo2) | (b180 <= hi2)
        return m

    if az1_active:
        mask &= az_in_window(bearings, az1_min, az1_max)
    if az2_active:
        mask &= az_in_window(bearings, az2_min, az2_max)

    return bearings[mask], lengths[mask]


# =============================================================================
#  Statistics
# =============================================================================

def circular_mean(deg):
    rad = np.deg2rad(deg)
    return np.degrees(np.arctan2(np.mean(np.sin(rad)), np.mean(np.cos(rad)))) % 360


def circular_std(deg):
    rad = np.deg2rad(deg)
    R = np.sqrt(np.mean(np.sin(rad))**2 + np.mean(np.cos(rad))**2)
    return np.degrees(np.sqrt(max(-2.0 * np.log(R + 1e-12), 0.0)))


def resultant_R(deg):
    rad = np.deg2rad(deg)
    return float(np.sqrt(np.mean(np.sin(rad))**2 + np.mean(np.cos(rad))**2))


def shannon_entropy(counts):
    p = counts / (counts.sum() + 1e-12)
    return float(-np.sum(p * np.log2(p + 1e-12)))


def rayleigh_test(deg):
    """
    Rayleigh test for circular uniformity.
    H0: distribution is uniform (no preferred direction).
    Returns (Z statistic, p-value).
    Ref: Jammalamadaka & SenGupta (2001), Mardia & Jupp (2000).
    """
    n   = len(deg)
    rad = np.deg2rad(deg)
    R   = resultant_R(deg) * n          # mean resultant length * n
    Z   = (R ** 2) / n
    # P-value approximation (Mardia & Jupp 2000, eq 4.5)
    p = math.exp(-Z) * (1 + (2*Z - Z**2) / (4*n) - (24*Z - 132*Z**2 + 76*Z**3 - 9*Z**4) / (288*n**2))
    p = max(0.0, min(1.0, p))
    return float(Z), float(p)


def kuiper_test(deg):
    """
    Kuiper test for circular uniformity — more powerful than Rayleigh
    for multimodal distributions (typical for fault sets).
    Returns (V statistic, significance level string).
    Ref: Fisher (1993) Statistical Analysis of Circular Data.
    """
    n   = len(deg)
    rad = np.sort(np.deg2rad(deg) % (2 * np.pi))
    uniform = np.arange(1, n + 1) / n
    D_plus  = np.max(uniform - rad / (2 * np.pi))
    D_minus = np.max(rad / (2 * np.pi) - (np.arange(0, n) / n))
    V = (D_plus + D_minus) * (math.sqrt(n) + 0.155 + 0.24 / math.sqrt(n))

    # Significance thresholds (Fisher 1993, Table A5)
    if V >= 2.001:
        sig = 'p < 0.01 (highly significant)'
    elif V >= 1.747:
        sig = 'p < 0.05 (significant)'
    elif V >= 1.537:
        sig = 'p < 0.10 (marginal)'
    else:
        sig = 'p > 0.10 (not significant)'
    return float(V), sig


def anisotropy_index(deg):
    """
    Orientation tensor anisotropy index from eigenvalues.
    Returns value 0 (isotropic) to 1 (perfectly anisotropic).
    Ref: Woodcock (1977), Benn (1994).
    """
    rad = np.deg2rad(deg)
    # Build 2x2 orientation tensor
    T = np.zeros((2, 2))
    for r in rad:
        v = np.array([math.cos(r), math.sin(r)])
        T += np.outer(v, v)
    T /= len(rad)
    eigenvalues = np.linalg.eigvalsh(T)
    eigenvalues = np.sort(eigenvalues)[::-1]   # descending
    e1, e2 = eigenvalues[0], eigenvalues[1]
    return float((e1 - e2) / (e1 + e2 + 1e-12))


def cardinal_summary(deg):
    """
    % of measurements falling in each 45-deg quadrant:
    N (337.5-22.5), NE (22.5-67.5), E (67.5-112.5), SE (112.5-157.5)
    S (157.5-202.5), SW (202.5-247.5), W (247.5-292.5), NW (292.5-337.5)
    For bidirectional data: fold to 0-180 and use 4 sectors only.
    """
    bi = deg % 180
    n  = len(bi)
    sectors = {
        'N (337.5-22.5 / 157.5-202.5)':   ((bi >= 157.5) | (bi < 22.5)).sum(),
        'NE (22.5-67.5 / 202.5-247.5)':   ((bi >= 22.5)  & (bi < 67.5)).sum(),
        'E (67.5-112.5 / 247.5-292.5)':   ((bi >= 67.5)  & (bi < 112.5)).sum(),
        'SE (112.5-157.5 / 292.5-337.5)': ((bi >= 112.5) & (bi < 157.5)).sum(),
    }
    return {k: round(100.0 * v / n, 2) for k, v in sectors.items()}


def recommended_bins(n):
    """
    Sanderson & Peacock (2020) recommendation:
    Use Rice's rule: bins = 2 * N^(1/3), rounded to nearest 5 deg interval.
    Returns (n_bins_rice, bin_width_deg).
    """
    bins_rice = max(8, int(round(2 * n ** (1.0/3.0))))
    # Round bin width to nearest 5 degrees
    bw = round(180.0 / bins_rice / 5) * 5
    bw = max(5, bw)
    n_bins_recommended = int(180.0 / bw)
    return n_bins_recommended, bw


def dominant_bin(deg, n_bins):
    edges = np.linspace(0, 180, n_bins + 1)
    counts, _ = np.histogram(deg % 180, bins=edges)
    idx = int(np.argmax(counts))
    pct = 100.0 * counts[idx] / (counts.sum() + 1e-12)
    return edges[idx], edges[idx+1], pct


def confidence_half_angle(n, R, conf_idx):
    """Watson (1956) confidence interval half-angle in degrees."""
    chi2 = [2.706, 3.841, 6.635][conf_idx]
    kappa = R * n
    if kappa < 1e-6:
        return 180.0
    arg = chi2 / (2.0 * kappa)
    return math.degrees(math.asin(min(1.0, math.sqrt(arg))))


def compute_stats(bearings, lengths, n_bins, unit_lbl='map units'):
    bi = bearings % 180
    c_bi,  _ = np.histogram(bi,      bins=np.linspace(0, 180, n_bins+1))
    c_360, _ = np.histogram(bearings, bins=np.linspace(0, 360, n_bins+1))
    dom_lo, dom_hi, dom_pct = dominant_bin(bi, n_bins)
    n   = len(bearings)
    R   = resultant_R(bi)
    Z_r, p_r = rayleigh_test(bi)
    V_k, sig_k = kuiper_test(bi)
    AI  = anisotropy_index(bi)
    rec_bins, rec_bw = recommended_bins(n)
    cards = cardinal_summary(bearings)

    st = {
        'N segments':                        int(n),
        'Total length ({})'.format(unit_lbl):  round(float(lengths.sum()), 2),
        'Mean segment length ({})'.format(unit_lbl): round(float(lengths.mean()), 2),
        'Median segment length ({})'.format(unit_lbl): round(float(np.median(lengths)), 2),
        'Max segment length ({})'.format(unit_lbl): round(float(lengths.max()), 2),
        'Min segment length ({})'.format(unit_lbl): round(float(lengths.min()), 2),
        'Circular mean azimuth 0-180 (deg)': round(circular_mean(bi), 2),
        'Circular mean azimuth 0-360 (deg)': round(circular_mean(bearings), 2),
        'Circular std dev (deg)':            round(float(circular_std(bi)), 2),
        'Mean resultant length R':           round(R, 4),
        'Anisotropy index (0=iso 1=aniso)':  round(AI, 4),
        'Shannon entropy H bidir (bits)':    round(shannon_entropy(c_bi), 4),
        'Shannon entropy H full (bits)':     round(shannon_entropy(c_360), 4),
        'Rayleigh Z statistic':              round(Z_r, 4),
        'Rayleigh p-value':                  round(p_r, 6),
        'Rayleigh result':                   'Reject uniformity (preferred direction exists)' if p_r < 0.05 else 'Fail to reject uniformity (distribution may be random)',
        'Kuiper V statistic':                round(V_k, 4),
        'Kuiper significance':               sig_k,
        'Dominant trend low (deg)':          round(dom_lo, 1),
        'Dominant trend high (deg)':         round(dom_hi, 1),
        'Dominant trend pct of total':       round(dom_pct, 2),
        'Number of bins used':               int(n_bins),
        'Bin width (deg)':                   round(180.0 / n_bins, 2),
        'Recommended bins (Sanderson & Peacock 2020)': int(rec_bins),
        'Recommended bin width (deg)':       int(rec_bw),
    }
    st.update(cards)
    return st



# =============================================================================
#  Terzaghi Sampling Bias Correction
# =============================================================================
#  Ref: Terzaghi (1965) Geotechnique 15(3):287-304
#       Tang et al. (2018) Advances in Civil Engineering (modified method)
#       Practical guide: cap sin(theta) >= 0.1 to avoid infinite weights
#         near the blind zone (Dempsey 2021, fractoolbox documentation)
# =============================================================================

def terzaghi_weights(bearings_deg, scanline_azimuth_deg, sin_cap=0.1):
    """
    Compute Terzaghi weighting factors for each bearing.

    For each lineament bearing, the weight = 1 / sin(theta) where theta is
    the acute angle between the scanline azimuth and the lineament bearing.
    Weights are capped at 1/sin_cap (default 10x) to handle the blind zone.

    Parameters
    ----------
    bearings_deg        : array of lineament bearings in degrees (0-360)
    scanline_azimuth_deg: azimuth of the sampling scanline / dominant mapping
                          direction (e.g. DEM illumination azimuth)
    sin_cap             : minimum value of sin(theta) — prevents infinite weights
                          near parallel (blind zone). Default 0.1 => max weight 10.

    Returns
    -------
    weights : float array, same length as bearings_deg

    Notes
    -----
    For remote sensing data, the scanline azimuth represents the illumination
    direction or acquisition geometry that biases lineament detection.
    Features parallel to the illumination are under-detected; this correction
    up-weights them.
    For field scanline data, use the exact scanline bearing.
    """
    b_rad = np.deg2rad(bearings_deg % 180)
    s_rad = np.deg2rad(scanline_azimuth_deg % 180)
    # Acute angle between scanline and each bearing
    delta = np.abs(b_rad - s_rad)
    # Fold to [0, pi/2]
    delta = np.where(delta > np.pi/2, np.pi - delta, delta)
    sin_theta = np.sin(delta)
    # Cap at sin_cap to avoid blind zone blow-up
    sin_theta = np.maximum(sin_theta, sin_cap)
    weights = 1.0 / sin_theta
    return weights


def apply_terzaghi(bearings, lengths, scanline_az, sin_cap=0.1):
    """
    Return Terzaghi-weighted copies of bearings and lengths.
    Each bearing is replicated proportional to its weight (integer replication).
    This preserves compatibility with all downstream functions.

    Strategy: weight each segment by w = 1/sin(theta), normalise weights to
    integers by scaling to the smallest weight = 1, then repeat each bearing
    that many times. Capped at max_repeat=10 to prevent dataset explosion.
    """
    weights = terzaghi_weights(bearings, scanline_az, sin_cap)
    # Scale so minimum weight = 1, cap maximum repeat at 10
    w_norm = weights / weights.min()
    repeats = np.clip(np.round(w_norm).astype(int), 1, 10)
    b_corrected = np.repeat(bearings, repeats)
    l_corrected  = np.repeat(lengths,  repeats)
    return b_corrected, l_corrected, weights


# =============================================================================
#  Fracture Intensity Metrics  P20 / P21
# =============================================================================
#  Ref: Sanderson & Nixon (2015) J. Struct. Geol. 72:55-66
#       Dershowitz & Herda (1992) — original PXY system
#       Nyberg et al. (2018) Geosphere — NetworkGT implementation
# =============================================================================

def compute_intensity_metrics(bearings, lengths, study_area_layer, unit_lbl='map units', area_unit_lbl=None):
    """
    Compute P20 and P21 fracture intensity metrics.

    P20 = number of fracture traces per unit area  [traces / map_unit^2]
    P21 = total fracture trace length per unit area [map_unit / map_unit^2 = 1/map_unit]
    P22 = dimensionless intensity = P21 * mean_length (Sanderson & Nixon 2015)

    Requires a polygon layer defining the study area boundary.
    If no polygon is provided, raw totals are returned without normalisation.

    Returns dict of intensity metrics.
    """
    if area_unit_lbl is None:
        area_unit_lbl = unit_lbl + u'\u00b2'
    metrics = {
        'N traces (raw segments)': int(len(bearings)),
        'Total length ({})'.format(unit_lbl): round(float(lengths.sum()), 2),
        'P20 (traces per {})'.format(area_unit_lbl): None,
        'P21 ({} per {})'.format(unit_lbl, area_unit_lbl): None,
        'P22 (dimensionless intensity)': None,
        'Study area ({})'.format(area_unit_lbl): None,
    }

    if study_area_layer is None:
        metrics['P20 (traces per {})'.format(area_unit_lbl)] = 'No area layer provided'
        metrics['P21 ({} per {})'.format(unit_lbl, area_unit_lbl)] = 'No area layer provided'
        metrics['P22 (dimensionless intensity)'] = 'No area layer provided'
        return metrics

    try:
        # Sum area of all polygons in the study area layer
        total_area = 0.0
        for feat in study_area_layer.getFeatures():
            geom = feat.geometry()
            if geom and not geom.isEmpty():
                total_area += geom.area()

        if total_area <= 0:
            metrics['Study area (map units^2)'] = 0.0
            metrics['P20 (traces per map unit^2)'] = 'Area = 0, check layer'
            metrics['P21 (length per map unit^2)'] = 'Area = 0, check layer'
            return metrics

        n_traces = len(bearings)
        total_length = float(lengths.sum())
        mean_length  = float(lengths.mean())

        P20 = n_traces / total_area
        P21 = total_length / total_area
        P22 = P21 * mean_length

        metrics['Study area ({})'.format(area_unit_lbl)]    = round(total_area, 2)
        metrics['P20 (traces per {})'.format(area_unit_lbl)] = round(P20, 6)
        metrics['P21 ({} per {})'.format(unit_lbl, area_unit_lbl)] = round(P21, 6)
        metrics['P22 (dimensionless intensity)'] = round(P22, 4)

    except Exception as e:
        metrics['P20 (traces per map unit^2)'] = 'Error: {}'.format(str(e))
        metrics['P21 (length per map unit^2)'] = 'Error: {}'.format(str(e))

    return metrics


# =============================================================================
#  Watson U2 Two-Sample Test
# =============================================================================
#  Ref: Watson (1962) Biometrika 49(1/2):57-63
#       Landler et al. (2021) Scientific Reports — recommended over
#         Watson-Williams for non-unimodal / non-von-Mises data
#       Mardia & Jupp (2000) Directional Statistics, Wiley, p.189
# =============================================================================

def watson_u2_test(deg1, deg2):
    """
    Watson's U2 two-sample test for circular data.
    Tests H0: the two samples come from the same circular distribution.
    Non-parametric — robust to multimodal and non-von-Mises distributions.
    Recommended by Landler et al. (2021, Sci Reports) over Watson-Williams
    for structural geology data which is typically multimodal.

    Parameters
    ----------
    deg1, deg2 : arrays of bearings in degrees (0-360 or 0-180)

    Returns
    -------
    U2   : Watson U2 statistic
    pval : approximate p-value string (critical value table from Mardia & Jupp 2000)
    interpretation : plain-English result string
    """

    def to_uniform(deg):
        rad = np.sort(np.deg2rad(deg) % (2 * np.pi))
        return rad / (2 * np.pi)

    n1 = len(deg1)
    n2 = len(deg2)

    if n1 < 5 or n2 < 5:
        return None, 'Insufficient data (n < 5)', 'Cannot compute — need at least 5 observations per sample'

    u1 = to_uniform(deg1)
    u2 = to_uniform(deg2)

    # Pool and rank
    combined = np.concatenate([u1, u2])
    labels   = np.concatenate([np.zeros(n1), np.ones(n2)])
    order    = np.argsort(combined)
    combined_sorted = combined[order]
    labels_sorted   = labels[order]

    N = n1 + n2
    i_all = np.arange(1, N + 1)

    # Rank sums for each sample
    ranks1 = i_all[labels_sorted == 0]
    ranks2 = i_all[labels_sorted == 1]

    T1 = ranks1.sum()
    T2 = ranks2.sum()

    # Watson U2 statistic
    U2 = (n1 * n2 * (T1/n1 - T2/n2)**2) / (N**2 * (N+1))
    # Correction for ties (minimal for continuous circular data)
    U2_corrected = U2 * N / (N - 1)

    # Critical values from Mardia & Jupp (2000) Table A8 (large sample approx)
    # U2 * N/(n1*n2) follows chi-squared(2) asymptotically
    stat = U2_corrected * N / (n1 * n2) if (n1 * n2) > 0 else 0
    from scipy import stats as _stats
    pval_num = float(1 - _stats.chi2.cdf(2 * stat * N, df=2))
    pval_num = max(0.0, min(1.0, pval_num))

    if pval_num < 0.001:
        pval_str = 'p < 0.001'
        interp = 'Highly significant — the two datasets have different orientation distributions'
    elif pval_num < 0.01:
        pval_str = 'p < 0.01'
        interp = 'Significant — the two datasets differ at the 1% level'
    elif pval_num < 0.05:
        pval_str = 'p < 0.05'
        interp = 'Significant — the two datasets differ at the 5% level'
    elif pval_num < 0.10:
        pval_str = 'p < 0.10'
        interp = 'Marginal — weak evidence of difference between datasets'
    else:
        pval_str = 'p = {:.3f}'.format(pval_num)
        interp = 'Not significant — cannot reject that both datasets share the same distribution'

    return round(float(U2_corrected), 5), pval_str, interp

# =============================================================================
#  Von Mises KDE
# =============================================================================

def vonmises_kde(deg, bidirectional, n_points=360, kappa=None):
    """
    Von Mises kernel density estimate for circular data.
    kappa controls bandwidth: higher = narrower (less smoothing).
    If kappa is None, uses rule-of-thumb: kappa = 1 / circular_std_rad^2.
    Returns (theta_rad_array, density_array) normalised to [0, 1].
    Ref: Fisher (1989) J. Structural Geology; Mardia & Jupp (2000).
    """
    if bidirectional:
        data = np.deg2rad(deg % 180)
        theta = np.linspace(0, np.pi, n_points)
    else:
        data = np.deg2rad(deg % 360)
        theta = np.linspace(0, 2 * np.pi, n_points)

    n = len(data)

    # Bandwidth selection: rule of thumb
    if kappa is None:
        R = resultant_R(np.rad2deg(data))
        # Concentration parameter estimate
        kappa = max(1.0, R * n / (1.0 - R**2 + 1e-12))
        kappa = min(kappa, 500.0)   # cap to avoid numerical issues

    # KDE: sum of von Mises kernels
    density = np.zeros(n_points)
    for xi in data:
        density += np.exp(kappa * np.cos(theta - xi))
    density /= (n * 2 * np.pi * i0(kappa))

    # Normalise to 0-1
    density = density / (density.max() + 1e-12)
    return theta, density


# =============================================================================
#  Fracture set detection
# =============================================================================

def detect_fracture_sets(deg, bidirectional, n_sets=4):
    """
    Auto-detect dominant fracture/fault sets from KDE peaks.
    Returns list of (mean_deg, prominence) tuples, up to n_sets.
    """
    theta, density = vonmises_kde(deg, bidirectional, n_points=720)
    peaks, props = find_peaks(density, prominence=0.05, distance=18)
    if len(peaks) == 0:
        return []
    # Sort by prominence
    proms = props['prominences']
    order = np.argsort(proms)[::-1]
    peaks = peaks[order][:n_sets]
    proms = proms[order][:n_sets]
    result = []
    for pk, pr in zip(peaks, proms):
        angle_deg = math.degrees(theta[pk]) % (180 if bidirectional else 360)
        result.append((round(angle_deg, 1), round(float(pr), 3)))
    return result


# =============================================================================
#  Rose bin builder
# =============================================================================

def build_bins(bearings, lengths, n_bins, weight_idx, bidirectional):
    if bidirectional:
        data  = np.deg2rad(bearings % 180)
        edges = np.linspace(0, np.pi, n_bins + 1)
    else:
        data  = np.deg2rad(bearings % 360)
        edges = np.linspace(0, 2 * np.pi, n_bins + 1)

    if weight_idx in (0, 1):
        counts, _ = np.histogram(data, bins=edges)
        values = counts.astype(float)
        if weight_idx == 1:
            values = 100.0 * values / (values.sum() + 1e-12)
    else:
        counts, _ = np.histogram(data, bins=edges, weights=lengths)
        values = counts.astype(float)
        if weight_idx == 3:
            values = 100.0 * values / (values.sum() + 1e-12)

    return edges, values


def apply_scale(values, scale_idx):
    v = np.array(values, dtype=float)
    if scale_idx == 0:   return v
    elif scale_idx == 1: return np.sqrt(np.maximum(v, 0))
    elif scale_idx == 2: return np.log1p(np.maximum(v, 0))
    elif scale_idx == 3: return np.sqrt(v / (v.sum() + 1e-12))
    return v


def statistical_colors(raw_values):
    mean_v = raw_values.mean()
    std_v  = raw_values.std()
    colors = []
    for v in raw_values:
        if v < mean_v + std_v:
            colors.append('#aec9e0')
        elif v < mean_v + 2 * std_v:
            colors.append('#6aaed6')
        elif v < mean_v + 3 * std_v:
            colors.append('#2171b5')
        else:
            colors.append('#08306b')
    return colors


# =============================================================================
#  Drawing
# =============================================================================

def draw_rose_panel(ax, edges, raw_values, scale_idx, petal_color,
                    bidirectional, half_rose, fill_idx, inner_radius,
                    show_circles, show_rays, ray_spacing,
                    show_mean, mean_color, show_conf, conf_idx,
                    show_kde, show_sets,
                    bearings_deg, tectonic_refs,
                    weight_label, scale_label, mode_label, label):
    """
    Draw a professional publication-quality rose diagram on a polar axes.
    Called by both the Processing algorithm and the Studio preview.
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    scaled = apply_scale(raw_values, scale_idx)
    width  = np.diff(edges)
    ir     = max(0.0, min(inner_radius, 0.9))
    norm   = scaled / (scaled.max() + 1e-12)

    # Mirror for bidirectional (0-180 → full 360)
    if bidirectional:
        plot_e = np.concatenate([edges[:-1], edges[:-1] + np.pi])
        plot_v = np.concatenate([norm, norm])
        plot_w = np.concatenate([width, width])
    else:
        plot_e = edges[:-1]; plot_v = norm; plot_w = width

    plot_v_offset = ir + plot_v * (1.0 - ir)

    # Petal colours
    if fill_idx == 1:
        base_c = statistical_colors(raw_values)
        colors = base_c * 2 if bidirectional else base_c
    else:
        colors = [petal_color] * len(plot_e)

    # ── Draw petals ──────────────────────────────────────────────────────────
    for i in range(len(plot_e)):
        if plot_v[i] < 1e-9:
            continue
        ax.bar(plot_e[i], plot_v_offset[i] - ir,
               width=plot_w[i], bottom=ir,
               align='edge', color=colors[i],
               alpha=0.82, edgecolor='white', linewidth=0.6, zorder=3)

    # ── Concentric reference circles ─────────────────────────────────────────
    theta_c = np.linspace(0, 2 * np.pi, 361)
    if show_circles:
        for k in range(1, 5):
            r = ir + (1.0 - ir) * k / 4
            ax.plot(theta_c, [r] * 361, color='#aaaaaa',
                    lw=0.5, ls='--', alpha=0.65, zorder=2)
            if k < 4:
                ax.text(np.deg2rad(6), r + 0.013, '{}%'.format(25 * k),
                        fontsize=5.5, ha='left', color='#777777', zorder=4)

    # ── User-defined reference rays ──────────────────────────────────────────
    if show_rays and ray_spacing > 0:
        for ang in np.arange(0, 360, ray_spacing):
            ax.plot([np.deg2rad(ang)] * 2, [ir, 1.0],
                    color='#cccccc', lw=0.5, ls=':', zorder=2)

    # ── Von Mises KDE ─────────────────────────────────────────────────────────
    if show_kde and len(bearings_deg) > 3:
        th_k, dens_k = vonmises_kde(bearings_deg, bidirectional)
        kde_r = ir + dens_k * (1.0 - ir)
        ax.plot(th_k, kde_r, color='#111111', lw=1.8, alpha=0.88, zorder=6)
        if bidirectional:
            ax.plot(th_k + np.pi, kde_r, color='#111111', lw=1.8, alpha=0.88, zorder=6)

    # ── Fracture set detection ────────────────────────────────────────────────
    if show_sets and len(bearings_deg) > 5:
        sets = detect_fracture_sets(bearings_deg, bidirectional)
        set_cols = ['#e41a1c', '#ff7f00', '#4daf4a', '#984ea3', '#a65628', '#f781bf']
        for si, (az, prom) in enumerate(sets):
            r_s = np.deg2rad(az)
            ax.plot([r_s, r_s], [ir, 1.01], color=set_cols[si],
                    lw=2.0, alpha=0.90, zorder=7)
            # Position label to avoid NE/cardinal overlap
            lbl_r = 1.20 if (si % 2 == 0) else 1.27
            ax.text(r_s, lbl_r, 'S{} {:.0f}\u00b0'.format(si + 1, az),
                    ha='center', va='center', fontsize=6.5,
                    color=set_cols[si], fontweight='bold', zorder=9,
                    bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                              edgecolor=set_cols[si], alpha=0.85, linewidth=0.8))
            if bidirectional:
                ax.plot([r_s + np.pi, r_s + np.pi], [ir, 1.01],
                        color=set_cols[si], lw=2.0, alpha=0.90, zorder=7)
                ax.text(r_s + np.pi, lbl_r, 'S{} {:.0f}\u00b0'.format(si + 1, (az + 180) % 360),
                        ha='center', va='center', fontsize=6.5,
                        color=set_cols[si], fontweight='bold', zorder=9,
                        bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                                  edgecolor=set_cols[si], alpha=0.85, linewidth=0.8))

    # ── Tectonic reference directions ─────────────────────────────────────────
    if tectonic_refs:
        for name, angle_deg in tectonic_refs:
            r_t = np.deg2rad(float(angle_deg))
            ax.plot([r_t, r_t], [0, 1.0], color='#444444',
                    lw=1.2, ls='-.', alpha=0.80, zorder=5)
            ax.text(r_t, 1.34, name, ha='center', va='center',
                    fontsize=6.5, color='#444444', style='italic', zorder=7,
                    bbox=dict(boxstyle='round,pad=0.15', facecolor='#FFFFEE',
                              edgecolor='#999999', alpha=0.9, linewidth=0.6))
            if bidirectional:
                ax.plot([r_t + np.pi, r_t + np.pi], [0, 1.0],
                        color='#444444', lw=1.2, ls='-.', alpha=0.80, zorder=5)

    # ── Mean vector + confidence arc ─────────────────────────────────────────
    if show_mean and len(bearings_deg) > 0:
        bi = np.array(bearings_deg) % 180 if bidirectional else np.array(bearings_deg)
        m_az  = circular_mean(bi)
        m_rad = np.deg2rad(m_az)
        R_val = resultant_R(bi)
        ax.annotate('', xy=(m_rad, 0.97), xytext=(m_rad, ir),
                    arrowprops=dict(arrowstyle='->', color=mean_color,
                                    lw=2.2, mutation_scale=14), zorder=9)
        if bidirectional:
            ax.annotate('', xy=(m_rad + np.pi, 0.97), xytext=(m_rad + np.pi, ir),
                        arrowprops=dict(arrowstyle='->', color=mean_color,
                                        lw=2.2, mutation_scale=14), zorder=9)
        if show_conf:
            n_b   = len(bearings_deg)
            ha    = confidence_half_angle(n_b, R_val, conf_idx)
            t_arc = np.linspace(m_rad - np.deg2rad(ha), m_rad + np.deg2rad(ha), 80)
            ax.plot(t_arc, [0.93] * 80, color=mean_color,
                    lw=2.0, ls='--', alpha=0.85, zorder=8)
            ax.text(m_rad, 1.38, CONFIDENCE_OPTIONS[conf_idx] + ' conf.',
                    ha='center', va='center', fontsize=6, color=mean_color, zorder=9,
                    bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                              edgecolor=mean_color, alpha=0.85, linewidth=0.7))
            if bidirectional:
                t_arc2 = t_arc + np.pi
                ax.plot(t_arc2, [0.93] * 80, color=mean_color,
                        lw=2.0, ls='--', alpha=0.85, zorder=8)

    # ── Compass framework ─────────────────────────────────────────────────────
    ax.set_theta_zero_location('N')
    ax.set_theta_direction(-1)
    ax.set_yticklabels([])
    ax.set_ylim(0, 1.45)
    ax.grid(False)
    ax.spines['polar'].set_visible(False)

    # Outer boundary circle
    ax.plot(theta_c, [1.0] * 361, color='#222222', lw=1.4, alpha=0.85, zorder=5)

    # Spokes at every 10°, weighted by angular significance
    for ang_deg in range(0, 360, 10):
        a     = np.deg2rad(ang_deg)
        card  = (ang_deg % 90 == 0)
        icard = (ang_deg % 45 == 0) and not card
        lw    = 1.0 if card else (0.55 if icard else 0.18)
        col   = '#333333' if card else ('#666666' if icard else '#cccccc')
        alp   = 0.70 if card else (0.45 if icard else 0.30)
        ax.plot([a, a], [ir, 1.0], color=col, lw=lw, ls='-', alpha=alp, zorder=1)

    # Tick marks outside boundary circle
    for ang_deg in range(0, 360, 10):
        a     = np.deg2rad(ang_deg)
        major = (ang_deg % 30 == 0)
        tlen  = 0.035 if major else 0.018
        ax.plot([a, a], [1.0, 1.0 + tlen], color='#333333',
                lw=0.9 if major else 0.4, alpha=0.8, zorder=6)
        # Degree numbers at 30° intervals, skipping where N/E/S/W go
        if major and ang_deg not in (0, 90, 180, 270):
            ax.text(a, 1.075, str(ang_deg),
                    ha='center', va='center', fontsize=5.5,
                    color='#555555', zorder=7)

    # Cardinal and intercardinal labels — drawn as text at fixed radius
    CARD_LABELS  = {0:'N', 45:'NE', 90:'E', 135:'SE',
                    180:'S', 225:'SW', 270:'W', 315:'NW'}
    CARD_SIZES   = {0:13, 90:13, 180:13, 270:13, 45:9, 135:9, 225:9, 315:9}
    CARD_WEIGHTS = {0:'bold', 90:'bold', 180:'bold', 270:'bold',
                    45:'semibold', 135:'semibold', 225:'semibold', 315:'semibold'}
    ax.set_xticks([])
    for deg, txt in CARD_LABELS.items():
        ax.text(np.deg2rad(deg), 1.12, txt,
                ha='center', va='center',
                fontsize=CARD_SIZES[deg],
                fontweight=CARD_WEIGHTS[deg],
                color='#111111', zorder=10)

    # Stats annotation (bottom-left)
    if len(bearings_deg) > 0:
        bi2   = np.array(bearings_deg) % 180 if bidirectional else np.array(bearings_deg)
        m_az2 = circular_mean(bi2)
        R2    = resultant_R(bi2)
        stxt  = 'n = {:,}\nMean = {:.1f}\u00b0\nR = {:.3f}'.format(
            len(bearings_deg), m_az2, R2)
        ax.text(-0.14, -0.06, stxt,
                transform=ax.transAxes, fontsize=7.5, color='#333333',
                va='top', ha='left',
                bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
                          edgecolor='#cccccc', alpha=0.90, linewidth=0.8))

    # Half rose
    if half_rose:
        ax.set_thetamin(0)
        ax.set_thetamax(180)

    ax.set_title(
        '{}\n{} | {} | {}'.format(label, weight_label, scale_label, mode_label),
        fontsize=10, fontweight='bold', pad=30, color='#1a1a1a')


# =============================================================================
#  Length Distribution Analysis
# =============================================================================
#
#  Literature basis:
#    Bonnet et al. (2001) Rev. Geophysics — four standard distributions for fractures
#    Clauset et al. (2009) SIAM Review    — MLE power law fitting + KS test
#    Davy et al. (2010) JGR              — piecewise power law for fracture populations
#    Kim et al. (2020) J. Coastal Res.   — lognormal in lineament datasets
#    Rizzo et al. (2024) J. Struct. Geol.— KS-based model selection for trace lengths
# =============================================================================

def fit_distributions(lengths):
    """
    Fit four distributions to lineament length data using MLE.
    Returns dict of {name: (params, ks_stat, ks_pval, aic)}.

    Distributions:
        power_law   — P(L) ~ L^(-alpha),  alpha = MLE exponent
        lognormal   — classic two-parameter lognormal
        exponential — P(L) ~ exp(-lambda * L)
        gamma       — two-parameter gamma (shape, scale)

    All fits use scipy.stats MLE.
    KS test p-value: probability of observing this KS distance if H0 (data
    follows the distribution) were true. p > 0.05 = cannot reject.
    AIC = 2k - 2*log(L) for model selection (lower = better).
    """
    from scipy import stats

    results = {}
    L = lengths[lengths > 0]

    # ── Power law (Pareto, i.e. truncated power law with xmin = min(L)) ──────
    try:
        b, loc, scale = stats.pareto.fit(L, floc=0)
        alpha_pl = b + 1          # conventional power-law exponent
        ks, pv = stats.kstest(L, lambda x: stats.pareto.cdf(x, b, loc=loc, scale=scale))
        logL = stats.pareto.logpdf(L, b, loc=loc, scale=scale).sum()
        aic  = 2*2 - 2*logL
        results['Power law'] = dict(params={'alpha': round(alpha_pl,4),
                                            'xmin':  round(float(scale),2)},
                                    ks=round(ks,4), pval=round(pv,4), aic=round(aic,2),
                                    dist=stats.pareto, fit_args=(b,), fit_kwds={'loc':loc,'scale':scale})
    except Exception:
        pass

    # ── Lognormal ─────────────────────────────────────────────────────────────
    try:
        shape, loc, scale = stats.lognorm.fit(L, floc=0)
        mu    = math.log(scale)
        sigma = shape
        ks, pv = stats.kstest(L, lambda x: stats.lognorm.cdf(x, shape, loc=loc, scale=scale))
        logL = stats.lognorm.logpdf(L, shape, loc=loc, scale=scale).sum()
        aic  = 2*2 - 2*logL
        results['Lognormal'] = dict(params={'mu': round(mu,4), 'sigma': round(sigma,4)},
                                    ks=round(ks,4), pval=round(pv,4), aic=round(aic,2),
                                    dist=stats.lognorm, fit_args=(shape,), fit_kwds={'loc':loc,'scale':scale})
    except Exception:
        pass

    # ── Exponential ───────────────────────────────────────────────────────────
    try:
        loc, scale = stats.expon.fit(L, floc=0)
        lam = 1.0 / scale
        ks, pv = stats.kstest(L, lambda x: stats.expon.cdf(x, loc=loc, scale=scale))
        logL = stats.expon.logpdf(L, loc=loc, scale=scale).sum()
        aic  = 2*1 - 2*logL
        results['Exponential'] = dict(params={'lambda': round(lam,6)},
                                      ks=round(ks,4), pval=round(pv,4), aic=round(aic,2),
                                      dist=stats.expon, fit_args=(), fit_kwds={'loc':loc,'scale':scale})
    except Exception:
        pass

    # ── Gamma ─────────────────────────────────────────────────────────────────
    try:
        a, loc, scale = stats.gamma.fit(L, floc=0)
        ks, pv = stats.kstest(L, lambda x: stats.gamma.cdf(x, a, loc=loc, scale=scale))
        logL = stats.gamma.logpdf(L, a, loc=loc, scale=scale).sum()
        aic  = 2*2 - 2*logL
        results['Gamma'] = dict(params={'shape': round(a,4), 'scale': round(scale,2)},
                                ks=round(ks,4), pval=round(pv,4), aic=round(aic,2),
                                dist=stats.gamma, fit_args=(a,), fit_kwds={'loc':loc,'scale':scale})
    except Exception:
        pass

    # Rank by AIC (lower = better)
    ranked = sorted(results.items(), key=lambda x: x[1]['aic'])
    return results, ranked


def build_length_analysis_figure(lengths, petal_color, label, out_dpi, normalize, unit_lbl='map units'):
    """
    Build a 2x3 figure with six panels:
      [0,0] PDF histogram (linear)       [0,1] PDF histogram (normalised)    [0,2] Model comparison bar
      [1,0] Log-log PDF (power-law check)[1,1] CDF                           [1,2] CCDF (survival)

    Four distributions fitted: power law, lognormal, exponential, gamma.
    Best fit identified by AIC and KS test.
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from scipy import stats

    L   = lengths[lengths > 0]
    n   = len(L)
    fit_results, ranked = fit_distributions(L)
    best_name = ranked[0][0] if ranked else None

    DIST_COLORS = {
        'Power law':   '#d62728',
        'Lognormal':   '#2166ac',
        'Exponential': '#2ca02c',
        'Gamma':       '#9467bd',
    }

    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    fig.patch.set_facecolor('white')
    for ax in axes.flat:
        ax.set_facecolor('white')
        ax.grid(True, linestyle='--', linewidth=0.4, alpha=0.5)

    n_bins = min(60, max(15, int(round(2 * n ** (1/3)))))
    x_plot = np.linspace(L.min(), L.max(), 500)

    # ── Panel [0,0]: Linear PDF histogram ────────────────────────────────────
    ax = axes[0, 0]
    counts, edges, _ = ax.hist(L, bins=n_bins, color=petal_color,
                                alpha=0.65, edgecolor='white', linewidth=0.4,
                                density=normalize, label='Data')
    ax.axvline(np.mean(L), color='#d62728', lw=1.5, ls='--',
               label='Mean={:.0f}'.format(np.mean(L)))
    ax.axvline(np.median(L), color='#555555', lw=1.5, ls=':',
               label='Median={:.0f}'.format(np.median(L)))
    # Overlay fitted PDFs
    for name, res in fit_results.items():
        try:
            pdf_vals = res['dist'].pdf(x_plot, *res['fit_args'], **res['fit_kwds'])
            if not normalize:
                pdf_vals = pdf_vals * n * (edges[1]-edges[0])
            ax.plot(x_plot, pdf_vals, color=DIST_COLORS[name],
                    lw=1.5, alpha=0.85,
                    label='{} (AIC={:.0f})'.format(name, res['aic']))
        except Exception:
            pass
    ax.set_xlabel('Length ({})'.format(unit_lbl), fontsize=8)
    ax.set_ylabel('Density' if normalize else 'Frequency', fontsize=8)
    ax.set_title('PDF — Linear scale', fontsize=9, fontweight='bold')
    ax.legend(fontsize=6.5, framealpha=0.85)

    # ── Panel [0,1]: Normalised PDF — log x axis ──────────────────────────────
    ax = axes[0, 1]
    # Log-spaced bins to avoid bias in power-law assessment (Bonnet et al. 2001)
    log_edges = np.logspace(np.log10(max(L.min(), 1e-3)),
                             np.log10(L.max()), n_bins)
    ax.hist(L, bins=log_edges, color=petal_color,
            alpha=0.65, edgecolor='white', linewidth=0.4, density=True)
    for name, res in fit_results.items():
        try:
            pdf_vals = res['dist'].pdf(x_plot, *res['fit_args'], **res['fit_kwds'])
            ax.plot(x_plot, pdf_vals, color=DIST_COLORS[name], lw=1.5, alpha=0.85,
                    label=name)
        except Exception:
            pass
    ax.set_xscale('log')
    ax.set_xlabel('Length ({}, log scale)'.format(unit_lbl), fontsize=8)
    ax.set_ylabel('Density', fontsize=8)
    ax.set_title('PDF — Log-binned (bias-free)', fontsize=9, fontweight='bold')
    ax.legend(fontsize=6.5, framealpha=0.85)

    # ── Panel [0,2]: Model comparison (KS stat + AIC) ────────────────────────
    ax = axes[0, 2]
    if fit_results:
        names  = list(fit_results.keys())
        ks_vals = [fit_results[n]['ks']   for n in names]
        colors  = [DIST_COLORS.get(n, '#888888') for n in names]
        bars = ax.bar(names, ks_vals, color=colors, alpha=0.75, edgecolor='white')
        ax.axhline(0.05, color='black', lw=1.0, ls='--', label='p=0.05 threshold')
        # Annotate with AIC and p-value
        for i, (name, bar) in enumerate(zip(names, bars)):
            res = fit_results[name]
            label_txt = 'AIC={:.0f}  p={:.3f}'.format(res['aic'], res['pval'])
            ax.text(bar.get_x() + bar.get_width()/2,
                    bar.get_height() + 0.002,
                    label_txt, ha='center', va='bottom', fontsize=6.5)
        ax.set_ylabel('KS statistic (lower = better fit)', fontsize=8)
        ax.set_title('Model comparison (KS stat; best = lowest)', fontsize=9, fontweight='bold')
        ax.legend(fontsize=7)
        if best_name:
            ax.set_xlabel('Best fit: {} (AIC={:.0f})'.format(
                best_name, fit_results[best_name]['aic']), fontsize=8)
        ax.tick_params(axis='x', labelsize=7)

    # ── Panel [1,0]: Log-log PDF (power-law visual check) ────────────────────
    ax = axes[1, 0]
    # Use log-spaced bins and plot density
    ax.hist(L, bins=log_edges, color=petal_color,
            alpha=0.55, edgecolor='white', linewidth=0.4, density=True)
    for name, res in fit_results.items():
        try:
            pdf_vals = res['dist'].pdf(x_plot, *res['fit_args'], **res['fit_kwds'])
            ax.plot(x_plot, pdf_vals, color=DIST_COLORS[name], lw=1.5, alpha=0.85,
                    label=name)
        except Exception:
            pass
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Length (log)', fontsize=8)
    ax.set_ylabel('Density (log)', fontsize=8)
    ax.set_title('Log-log PDF (straight line = power law)', fontsize=9, fontweight='bold')
    ax.legend(fontsize=6.5, framealpha=0.85)

    # ── Panel [1,1]: CDF ──────────────────────────────────────────────────────
    ax = axes[1, 1]
    L_sorted = np.sort(L)
    empirical_cdf = np.arange(1, n+1) / n
    ax.step(L_sorted, empirical_cdf, color=petal_color, lw=1.5,
            label='Empirical CDF', where='post')
    for name, res in fit_results.items():
        try:
            cdf_vals = res['dist'].cdf(x_plot, *res['fit_args'], **res['fit_kwds'])
            ax.plot(x_plot, cdf_vals, color=DIST_COLORS[name], lw=1.5,
                    alpha=0.85, label='{} (KS={:.3f})'.format(name, res['ks']))
        except Exception:
            pass
    ax.set_xlabel('Length ({})'.format(unit_lbl), fontsize=8)
    ax.set_ylabel('Cumulative probability', fontsize=8)
    ax.set_title('Cumulative Distribution Function (CDF)', fontsize=9, fontweight='bold')
    ax.legend(fontsize=6.5, framealpha=0.85)

    # ── Panel [1,2]: CCDF (Survival) log-log — standard for power law ─────────
    ax = axes[1, 2]
    empirical_ccdf = 1.0 - empirical_cdf
    ax.step(L_sorted, empirical_ccdf + 1e-10, color=petal_color, lw=1.5,
            label='Empirical CCDF', where='post')
    for name, res in fit_results.items():
        try:
            sf_vals = res['dist'].sf(x_plot, *res['fit_args'], **res['fit_kwds'])
            ax.plot(x_plot, np.maximum(sf_vals, 1e-10),
                    color=DIST_COLORS[name], lw=1.5, alpha=0.85,
                    label=name)
        except Exception:
            pass
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Length (log)', fontsize=8)
    ax.set_ylabel('P(L > x)  — log scale', fontsize=8)
    ax.set_title('CCDF Log-log (standard for power-law assessment)', fontsize=9, fontweight='bold')
    ax.legend(fontsize=6.5, framealpha=0.85)

    # Supertitle
    fig.suptitle(
        '{} — Length Distribution Analysis  (n={})'.format(label, n),
        fontsize=12, fontweight='bold', color='#222222', y=1.01
    )
    fig.tight_layout()
    return fig, fit_results, ranked





# =============================================================================
#  Algorithm
# =============================================================================

class RoseLabAlgorithm(QgsProcessingAlgorithm):

    LAYER_INPUT    = 'LAYER_INPUT'
    ATTR_WEIGHT    = 'ATTR_WEIGHT'
    N_BINS         = 'N_BINS'
    WEIGHT_TYPE    = 'WEIGHT_TYPE'
    SCALE_TYPE     = 'SCALE_TYPE'
    MODE_TYPE      = 'MODE_TYPE'
    LABEL          = 'LABEL'
    PETAL_COLOR    = 'PETAL_COLOR'
    MIN_LENGTH     = 'MIN_LENGTH'
    MAX_LENGTH     = 'MAX_LENGTH'
    AZ1_ACTIVE     = 'AZ1_ACTIVE'
    AZ1_MIN        = 'AZ1_MIN'
    AZ1_MAX        = 'AZ1_MAX'
    AZ2_ACTIVE     = 'AZ2_ACTIVE'
    AZ2_MIN        = 'AZ2_MIN'
    AZ2_MAX        = 'AZ2_MAX'
    ROTATION       = 'ROTATION'
    HALF_ROSE      = 'HALF_ROSE'
    SHOW_CIRCLES   = 'SHOW_CIRCLES'
    SHOW_MEAN      = 'SHOW_MEAN'
    MEAN_COLOR     = 'MEAN_COLOR'
    SHOW_CONF      = 'SHOW_CONF'
    CONF_LEVEL     = 'CONF_LEVEL'
    SHOW_KDE       = 'SHOW_KDE'
    SHOW_SETS      = 'SHOW_SETS'
    TECTONIC_REFS  = 'TECTONIC_REFS'
    # Terzaghi
    TERZAGHI_ON    = 'TERZAGHI_ON'
    TERZAGHI_AZ    = 'TERZAGHI_AZ'
    TERZAGHI_CAP   = 'TERZAGHI_CAP'
    # P20/P21
    STUDY_AREA     = 'STUDY_AREA'
    # Watson U2
    LAYER2_INPUT   = 'LAYER2_INPUT'
    LAYER2_LABEL   = 'LAYER2_LABEL'
    COMPARE_ON     = 'COMPARE_ON'

    OUTPUT_DPI     = 'OUTPUT_DPI'
    OUTPUT_DIST    = 'OUTPUT_DIST'
    OUTPUT_PNG     = 'OUTPUT_PNG'
    OUTPUT_PDF     = 'OUTPUT_PDF'
    OUTPUT_SVG     = 'OUTPUT_SVG'
    OUTPUT_CSV     = 'OUTPUT_CSV'
    OUTPUT_BINS    = 'OUTPUT_BINS'

    def tr(self, t):
        return QCoreApplication.translate('RoseLabAlgorithm', t)

    def createInstance(self):
        return RoseLabAlgorithm()

    def name(self):
        return 'roselab_rose_diagram'

    def displayName(self):
        return self.tr('Rose Diagram — Orientation Analysis')

    def group(self):
        return self.tr('RoseLab')

    def groupId(self):
        return 'roselab'

    def shortHelpString(self):
        return self.tr(
            '<b>Lineament / Fault Rose Diagram</b><br>'
            'Orientation analysis tool for structural geology line datasets extracted '
            'from DEM, satellite imagery, or field mapping.<br>'
            'Bearings are computed automatically from line geometry — '
            'no attribute columns required.<br><br>'

            '<b>Requirements</b><br>'
            'QGIS 3.x with Python 3. The following libraries must be installed '
            'in your QGIS Python environment (OSGeo4W Shell):<br>'
            '&nbsp;&nbsp;pip install scipy<br>'
            'scipy is required for the KDE curve and fracture set detection.<br>'

            '<b>Basic Options</b><br>'
            '<i>Input layer</i> — Any line vector layer (shapefile, GeoPackage, etc.).<br>'
            '<i>Number of bins</i> — Controls the angular width of each petal. '
            'Fewer bins = broader petals. The log shows the recommended bin count '
            'for your dataset size following Sanderson and Peacock (2020).<br>'
            '<i>Weight type</i> — What each petal length represents:<br>'
            '&nbsp;&nbsp;Frequency: count of line segments per bin.<br>'
            '&nbsp;&nbsp;Frequency percent: count as a percentage of all segments.<br>'
            '&nbsp;&nbsp;Cumulative length: total length of segments per bin.<br>'
            '&nbsp;&nbsp;Length percent: total length as a percentage of all lengths.<br>'
            '<i>Petal scaling</i> — How petal radii are scaled before plotting:<br>'
            '&nbsp;&nbsp;Linear: raw values, dominant directions strongly exaggerated.<br>'
            '&nbsp;&nbsp;Square-root: compresses large petals, reveals minor trends.<br>'
            '&nbsp;&nbsp;Logarithmic: strong compression, useful when one direction dominates.<br>'
            '&nbsp;&nbsp;Area-proportion: petal area (not radius) proportional to frequency.<br>'
            '<i>Rose mode</i> — Bidirectional folds data to 0-180 (use for undirected '
            'faults and lineaments). Full circle uses 0-360 (use for directed features).<br>'
            '<i>Half rose</i> — Clips the diagram to the northern hemisphere only (0-180), '
            'giving a traditional half-rose appearance.<br>'
            '<i>Dataset label</i> — Title shown on the figure and in the report.<br>'
            '<i>Petal colour</i> — Base colour of the rose petals.<br>'
            '<i>KDE curve</i> — Overlays a smooth Von Mises kernel density estimate '
            'on the rose histogram. Avoids the bin-boundary sensitivity problem.<br>'
            '<i>Mean vector ray</i> — Draws an arrow at the circular mean azimuth.<br>'
            '<i>Reference circles</i> — Concentric rings at 25%, 50%, 75%, 100% of '
            'the maximum petal length for scale reference.<br><br>'

            '<b>Advanced Options</b><br>'
            '<i>Petal fill style</i> — Monochromatic uses one colour. '
            'Statistical intervals colour petals by how anomalous they are relative '
            'to the mean (background / slightly / moderately / strongly anomalous).<br>'
            '<i>Length filters</i> — Exclude segments shorter or longer than a threshold '
            'in your layer map units.<br>'
            '<i>Azimuth filters</i> — Include only segments within one or two specified '
            'bearing windows. Useful for isolating a known fault set.<br>'
            '<i>Rotation offset</i> — Rotate all bearings by a fixed amount before analysis. '
            'Useful for correcting magnetic declination or comparing across regions.<br>'
            '<i>Reference rays</i> — Radial lines at fixed angular intervals for scale.<br>'
            '<i>Fracture set detection</i> — Automatically finds up to 4 dominant peaks '
            'in the KDE and labels them S1-S4 on the diagram.<br>'
            '<i>Tectonic reference directions</i> — Draw known structural directions '
            'on the rose for comparison. Format: Name:Angle; Name:Angle '
            '(e.g. Rift:045; Shear Zone:130).<br>'
            '<i>Confidence interval arc</i> — Draws the Watson (1956) confidence arc '
            'around the mean vector at 90, 95, or 99 percent.<br>'
            '<i>Output DPI</i> — Resolution of PNG outputs. '
            '150 = screen preview, 300 = standard print, 600 = publication.<br><br>'

            '<b>Outputs</b><br>'
            'Rose diagram — PNG, PDF (vector), SVG (editable vector for Inkscape/Illustrator).<br>'
            'Length histogram — PNG with log-log inset for power-law assessment.<br>'
            'Statistics CSV — All computed statistics in a spreadsheet-ready format.<br>'
            'Analysis report — Multi-page PDF with settings, diagrams, statistics tables, '
            'and written interpretation of results including literature references.<br><br>'

            '<b>Key References</b><br>'
            'Sanderson and Peacock (2020) Earth-Science Reviews 201, 103055.<br>'
            'Mardia and Jupp (2000) Directional Statistics, Wiley.<br>'
            'Woodcock (1977) GSA Bulletin 88(9), 1231-1236.'
        )

    def initAlgorithm(self, config=None):
        from qgis.core import QgsProcessingParameterDefinition

        def adv(param):
            """Mark a parameter as advanced (collapsed by default)."""
            param.setFlags(param.flags() | QgsProcessingParameterDefinition.FlagAdvanced)
            return param

        # ── BASIC parameters (always visible) ─────────────────────────────────
        self.addParameter(QgsProcessingParameterVectorLayer(
            self.LAYER_INPUT, self.tr('Line layer (lineaments, faults, joints, or any line dataset)'),
            types=[QgsProcessing.TypeVectorLine]
        ))
        from qgis.core import QgsProcessingParameterField
        self.addParameter(adv(QgsProcessingParameterField(
            self.ATTR_WEIGHT,
            self.tr('Weight by attribute field (optional — overrides weight type for length-based weighting)'),
            parentLayerParameterName=self.LAYER_INPUT,
            type=QgsProcessingParameterField.Numeric,
            optional=True
        )))
        self.addParameter(QgsProcessingParameterNumber(
            self.N_BINS,
            self.tr('Number of bins  (8-180)  |  see log for Sanderson & Peacock recommendation'),
            type=QgsProcessingParameterNumber.Integer,
            defaultValue=36, minValue=8, maxValue=180
        ))
        self.addParameter(QgsProcessingParameterEnum(
            self.WEIGHT_TYPE, self.tr('Weight type'),
            options=WEIGHT_OPTIONS, defaultValue=0
        ))
        self.addParameter(QgsProcessingParameterEnum(
            self.SCALE_TYPE, self.tr('Petal scaling'),
            options=SCALE_OPTIONS, defaultValue=0
        ))
        self.addParameter(QgsProcessingParameterEnum(
            self.MODE_TYPE, self.tr('Rose mode'),
            options=MODE_OPTIONS, defaultValue=0
        ))
        self.addParameter(QgsProcessingParameterString(
            self.LABEL, self.tr('Dataset label'), defaultValue='Study Area'
        ))
        self.addParameter(QgsProcessingParameterColor(
            self.PETAL_COLOR, self.tr('Petal colour'),
            defaultValue='#2166ac', optional=True
        ))
        self.addParameter(QgsProcessingParameterBoolean(
            self.SHOW_KDE, self.tr('Show Von Mises KDE smooth density curve'),
            defaultValue=True
        ))
        self.addParameter(QgsProcessingParameterBoolean(
            self.SHOW_MEAN, self.tr('Show mean vector ray'),
            defaultValue=True
        ))
        self.addParameter(QgsProcessingParameterColor(
            self.MEAN_COLOR, self.tr('Mean vector colour'),
            defaultValue='#d62728', optional=True
        ))
        self.addParameter(QgsProcessingParameterBoolean(
            self.SHOW_CIRCLES, self.tr('Show concentric reference circles'),
            defaultValue=True
        ))
        self.addParameter(QgsProcessingParameterBoolean(
            self.HALF_ROSE, self.tr('Half rose  (clip to northern hemisphere 0-180)'),
            defaultValue=False
        ))

        # ── ADVANCED — Appearance ──────────────────────────────────────────────

        # ── ADVANCED — Filters ─────────────────────────────────────────────────
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.MIN_LENGTH,
            self.tr('Min length filter  (0=no filter, map units)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.MAX_LENGTH,
            self.tr('Max length filter  (0=no filter, map units)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterBoolean(
            self.AZ1_ACTIVE, self.tr('Enable azimuth filter 1'),
            defaultValue=False
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.AZ1_MIN, self.tr('Azimuth filter 1 — Min (deg 0-360)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=360.0, optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.AZ1_MAX, self.tr('Azimuth filter 1 — Max (deg, clockwise from min)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=90.0, minValue=0.0, maxValue=360.0, optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterBoolean(
            self.AZ2_ACTIVE, self.tr('Enable azimuth filter 2'),
            defaultValue=False
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.AZ2_MIN, self.tr('Azimuth filter 2 — Min (deg 0-360)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=360.0, optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.AZ2_MAX, self.tr('Azimuth filter 2 — Max (deg, clockwise from min)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=90.0, minValue=0.0, maxValue=360.0, optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.ROTATION,
            self.tr('Data rotation offset  (deg clockwise from N, 0=none)'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=360.0, optional=True
        )))

        # ── ADVANCED — Overlays ────────────────────────────────────────────────
        self.addParameter(adv(QgsProcessingParameterBoolean(
            self.SHOW_SETS, self.tr('Auto-detect and label fracture sets (up to 4)'),
            defaultValue=True
        )))
        self.addParameter(adv(QgsProcessingParameterString(
            self.TECTONIC_REFS,
            self.tr('Tectonic reference directions  (Name:Angle; Name:Angle)  e.g. Rift:045; Shear:130'),
            defaultValue='', optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterBoolean(
            self.SHOW_CONF, self.tr('Show confidence interval arc'),
            defaultValue=False
        )))
        self.addParameter(adv(QgsProcessingParameterEnum(
            self.CONF_LEVEL, self.tr('Confidence level'),
            options=CONFIDENCE_OPTIONS, defaultValue=1
        )))


        # ── ADVANCED — Terzaghi Sampling Bias Correction ──────────────────────
        self.addParameter(adv(QgsProcessingParameterBoolean(
            self.TERZAGHI_ON,
            self.tr('Apply Terzaghi correction (correct for sampling direction bias)'),
            defaultValue=False
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.TERZAGHI_AZ,
            self.tr('Terzaghi: sampling/illumination azimuth (deg, 0-360). '
                    'Use DEM illumination direction for remote sensing data, '
                    'or exact scanline bearing for field data.'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=315.0, minValue=0.0, maxValue=360.0
        )))
        self.addParameter(adv(QgsProcessingParameterNumber(
            self.TERZAGHI_CAP,
            self.tr('Terzaghi: blind zone sin cap (default 0.1 = max 10x weight). '
                    'Prevents infinite weights for features parallel to sampling direction.'),
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.1, minValue=0.05, maxValue=0.5
        )))

        # ── ADVANCED — Fracture Intensity Metrics P20 / P21 ───────────────────
        self.addParameter(adv(QgsProcessingParameterVectorLayer(
            self.STUDY_AREA,
            self.tr('Study area polygon layer (required for P20/P21 intensity metrics). '
                    'P20 = traces per unit area, P21 = length per unit area '
                    '(Sanderson & Nixon 2015, J. Struct. Geol.)'),
            types=[QgsProcessing.TypeVectorPolygon],
            optional=True
        )))

        # ── ADVANCED — Two-sample Comparison (Watson U2) ──────────────────────
        self.addParameter(adv(QgsProcessingParameterBoolean(
            self.COMPARE_ON,
            self.tr('Compare with a second dataset (Watson U2 two-sample test)'),
            defaultValue=False
        )))
        self.addParameter(adv(QgsProcessingParameterFeatureSource(
            self.LAYER2_INPUT,
            self.tr('Second line layer for comparison'),
            types=[QgsProcessing.TypeVectorLine],
            optional=True
        )))
        self.addParameter(adv(QgsProcessingParameterString(
            self.LAYER2_LABEL,
            self.tr('Label for second dataset (shown on rose overlay)'),
            defaultValue='Dataset 2', optional=True
        )))

        self.addParameter(adv(QgsProcessingParameterNumber(
            self.OUTPUT_DPI,
            self.tr('Output image resolution (DPI). 150=screen, 300=print, 600=publication'),
            type=QgsProcessingParameterNumber.Integer,
            defaultValue=300, minValue=72, maxValue=600
        )))

        # ── Outputs ───────────────────────────────────────────────────────────
        self.addParameter(QgsProcessingParameterFileDestination(
            self.OUTPUT_PNG, self.tr('Output PNG (rose diagram)'),
            fileFilter='PNG Files (*.png)'
        ))
        self.addParameter(QgsProcessingParameterFileDestination(
            self.OUTPUT_PDF, self.tr('Output PDF (rose diagram)'),
            fileFilter='PDF Files (*.pdf)'
        ))
        self.addParameter(QgsProcessingParameterFileDestination(
            self.OUTPUT_SVG, self.tr('Output SVG (rose diagram, fully editable vector)'),
            fileFilter='SVG Files (*.svg)'
        ))
        self.addParameter(QgsProcessingParameterFileDestination(
            self.OUTPUT_DIST, self.tr('Output PNG (length distribution analysis — 6 panels with fitted models)'),
            fileFilter='PNG Files (*.png)'
        ))
        self.addParameter(QgsProcessingParameterFileDestination(
            self.OUTPUT_CSV, self.tr('Output CSV (full statistics)'),
            fileFilter='CSV Files (*.csv)'
        ))
        self.addParameter(QgsProcessingParameterFileDestination(
            self.OUTPUT_BINS,
            self.tr('Output CSV (bin data — bearing midpoints, counts, lengths, for import into other rose diagram software)'),
            fileFilter='CSV Files (*.csv)'
        ))

    # -------------------------------------------------------------------------
    def processAlgorithm(self, parameters, context, feedback):

        layer        = self.parameterAsVectorLayer(parameters, self.LAYER_INPUT, context)
        n_bins       = self.parameterAsInt(parameters,    self.N_BINS, context)
        attr_weight_field = self.parameterAsString(parameters, self.ATTR_WEIGHT, context)
        weight_idx   = self.parameterAsEnum(parameters,   self.WEIGHT_TYPE, context)
        scale_idx    = self.parameterAsEnum(parameters,   self.SCALE_TYPE, context)
        mode_idx     = self.parameterAsEnum(parameters,   self.MODE_TYPE, context)
        label        = self.parameterAsString(parameters, self.LABEL, context).strip() or 'Study Area'
        min_len      = self.parameterAsDouble(parameters, self.MIN_LENGTH, context)
        max_len      = self.parameterAsDouble(parameters, self.MAX_LENGTH, context)
        az1_active   = self.parameterAsBool(parameters,   self.AZ1_ACTIVE, context)
        az1_min      = self.parameterAsDouble(parameters, self.AZ1_MIN, context)
        az1_max      = self.parameterAsDouble(parameters, self.AZ1_MAX, context)
        az2_active   = self.parameterAsBool(parameters,   self.AZ2_ACTIVE, context)
        az2_min      = self.parameterAsDouble(parameters, self.AZ2_MIN, context)
        az2_max      = self.parameterAsDouble(parameters, self.AZ2_MAX, context)
        rotation     = self.parameterAsDouble(parameters, self.ROTATION, context)
        show_circles = self.parameterAsBool(parameters,   self.SHOW_CIRCLES, context)
        half_rose    = self.parameterAsBool(parameters,   self.HALF_ROSE, context)
        show_kde     = self.parameterAsBool(parameters,   self.SHOW_KDE, context)
        show_sets    = self.parameterAsBool(parameters,   self.SHOW_SETS, context)
        tec_ref_raw  = self.parameterAsString(parameters, self.TECTONIC_REFS, context).strip()
        show_mean    = self.parameterAsBool(parameters,   self.SHOW_MEAN, context)
        show_conf    = self.parameterAsBool(parameters,   self.SHOW_CONF, context)
        conf_idx     = self.parameterAsEnum(parameters,   self.CONF_LEVEL, context)
        out_png      = self.parameterAsString(parameters, self.OUTPUT_PNG, context)
        out_pdf      = self.parameterAsString(parameters, self.OUTPUT_PDF, context)
        out_svg      = self.parameterAsString(parameters, self.OUTPUT_SVG, context)
        out_csv      = self.parameterAsString(parameters, self.OUTPUT_CSV, context)
        out_bins     = self.parameterAsString(parameters, self.OUTPUT_BINS, context)
        out_dist     = self.parameterAsString(parameters, self.OUTPUT_DIST, context)
        out_dpi        = self.parameterAsInt(parameters, self.OUTPUT_DPI, context)
        terzaghi_on    = self.parameterAsBool(parameters,   self.TERZAGHI_ON, context)
        terzaghi_az    = self.parameterAsDouble(parameters, self.TERZAGHI_AZ, context)
        terzaghi_cap   = self.parameterAsDouble(parameters, self.TERZAGHI_CAP, context)
        study_area_lyr = self.parameterAsVectorLayer(parameters, self.STUDY_AREA, context)
        compare_on     = self.parameterAsBool(parameters,   self.COMPARE_ON, context)
        layer2_src     = self.parameterAsSource(parameters,  self.LAYER2_INPUT, context)
        label2         = self.parameterAsString(parameters,  self.LAYER2_LABEL, context).strip() or 'Dataset 2'


        try:
            petal_color = self.parameterAsColor(parameters, self.PETAL_COLOR, context).name()
        except Exception:
            petal_color = '#2166ac'
        try:
            mean_color = self.parameterAsColor(parameters, self.MEAN_COLOR, context).name()
        except Exception:
            mean_color = '#d62728'

        if layer is None:
            raise QgsProcessingException('Please select a line layer.')

        # Detect CRS unit for axis labels
        unit_lbl      = get_map_unit_label(layer)
        area_unit_lbl = get_area_unit_label(unit_lbl)
        feedback.pushInfo('Layer CRS unit detected: {}'.format(unit_lbl))
        if unit_lbl == 'degrees':
            feedback.pushWarning(
                'Layer appears to be in geographic coordinates (degrees). '
                'Length values will be in degrees, which is not meaningful '
                'for fracture intensity or length distribution analysis. '
                'Reproject to a projected CRS (e.g. UTM) before analysis.'
            )

        bidirectional = (mode_idx == 0)

        # Parse tectonic reference directions
        tectonic_refs = []
        if tec_ref_raw:
            for entry in tec_ref_raw.split(';'):
                entry = entry.strip()
                if ':' in entry:
                    parts = entry.split(':')
                    try:
                        tectonic_refs.append((parts[0].strip(), float(parts[1].strip())))
                    except ValueError:
                        pass

        # -- Extract ----------------------------------------------------------
        feedback.pushInfo('Extracting bearings from {} features...'.format(layer.featureCount()))
        if attr_weight_field:
            bearings, lengths = extract_segments(layer, attr_weight_field=attr_weight_field)
            feedback.pushInfo('  -> {} segments extracted (weighted by field: {})'.format(
                len(bearings), attr_weight_field))
        else:
            bearings, lengths = extract_segments(layer)
            feedback.pushInfo('  -> {} segments extracted'.format(len(bearings)))

        # Sanderson & Peacock bin recommendation
        rec_bins, rec_bw = recommended_bins(len(bearings))
        feedback.pushInfo('')
        feedback.pushInfo('--- Sanderson & Peacock (2020) recommendation ---')
        feedback.pushInfo('  Recommended bins : {}  ({} deg each)'.format(rec_bins, rec_bw))
        feedback.pushInfo('  Your setting     : {}  ({:.1f} deg each)'.format(
            n_bins, 180.0/n_bins))
        feedback.pushInfo('')

        # -- Filters ----------------------------------------------------------
        bearings, lengths = apply_filters(
            bearings, lengths, min_len, max_len,
            az1_active, az1_min, az1_max,
            az2_active, az2_min, az2_max,
            bidirectional, rotation
        )
        feedback.pushInfo('  -> {} segments after filtering'.format(len(bearings)))

        if len(bearings) == 0:
            raise QgsProcessingException(
                'No segments remain after filtering. '
                'Check your length and azimuth filter settings.'
            )

        # -- Terzaghi correction ----------------------------------------------
        terzaghi_weights_arr = None
        if terzaghi_on:
            feedback.pushInfo('')
            feedback.pushInfo('--- Terzaghi Sampling Bias Correction ---')
            feedback.pushInfo('  Sampling/illumination azimuth: {:.1f} deg'.format(terzaghi_az))
            feedback.pushInfo('  Blind zone sin cap: {}'.format(terzaghi_cap))
            feedback.pushWarning(
                'Terzaghi correction is designed for scanline/borehole data. '
                'For remote sensing lineaments, the azimuth should represent '
                'the DEM illumination or image acquisition direction. '
                'Interpret corrected results with caution (Terzaghi 1965).'
            )
            bearings, lengths, terzaghi_weights_arr = apply_terzaghi(
                bearings, lengths, terzaghi_az, terzaghi_cap
            )
            feedback.pushInfo('  -> {} segments after Terzaghi replication'.format(len(bearings)))
            feedback.pushInfo('  Weight range: {:.2f} — {:.2f}'.format(
                float(terzaghi_weights_arr.min()), float(terzaghi_weights_arr.max())))


        # -- Statistics -------------------------------------------------------
        feedback.pushInfo('')
        feedback.pushInfo('--- Statistics ---')
        st = compute_stats(bearings, lengths, n_bins, unit_lbl)
        for key in st:
            feedback.pushInfo('  {}: {}'.format(key, st[key]))

        # -- P20/P21 intensity metrics ----------------------------------------
        feedback.pushInfo('')
        feedback.pushInfo('--- Fracture Intensity Metrics (Sanderson & Nixon 2015) ---')
        intensity = compute_intensity_metrics(bearings, lengths, study_area_lyr, unit_lbl, area_unit_lbl)
        for k, v in intensity.items():
            feedback.pushInfo('  {}: {}'.format(k, v))
        # Merge intensity into stats dict for CSV and report
        st.update(intensity)

        # -- CSV --------------------------------------------------------------
        with open(out_csv, 'w', newline='', encoding='utf-8') as csvfile:
            writer = csv.writer(csvfile)
            writer.writerow(['Statistic', 'Value'])
            for key in st:
                writer.writerow([key, st[key]])
        feedback.pushInfo('CSV saved -> {}'.format(out_csv))

        # -- Bins CSV (bearing midpoints + all weight types) ------------------
        try:
            edges_b, _      = build_bins(bearings, lengths, n_bins, weight_idx, bidirectional)
            _, freq_counts  = build_bins(bearings, lengths, n_bins, 0, bidirectional)
            _, freq_pct     = build_bins(bearings, lengths, n_bins, 1, bidirectional)
            _, cum_len      = build_bins(bearings, lengths, n_bins, 2, bidirectional)
            _, len_pct      = build_bins(bearings, lengths, n_bins, 3, bidirectional)
            bin_width_b     = 180.0 / n_bins if bidirectional else 360.0 / n_bins
            midpoints       = edges_b[:-1] + bin_width_b / 2.0
            with open(out_bins, 'w', newline='', encoding='utf-8') as bf:
                bw = csv.writer(bf)
                bw.writerow([
                    'Bin_number',
                    'Bearing_from_deg',
                    'Bearing_to_deg',
                    'Bearing_midpoint_deg',
                    'Frequency_count',
                    'Frequency_pct',
                    'Cumulative_length_{}'.format(unit_lbl),
                    'Length_pct',
                    'Mode',
                    'Bin_width_deg',
                ])
                for i in range(len(midpoints)):
                    bw.writerow([
                        i + 1,
                        round(float(edges_b[i]), 4),
                        round(float(edges_b[i + 1]), 4),
                        round(float(midpoints[i]), 4),
                        round(float(freq_counts[i]), 4),
                        round(float(freq_pct[i]), 4),
                        round(float(cum_len[i]), 4),
                        round(float(len_pct[i]), 4),
                        'Bidirectional 0-180' if bidirectional else 'Full circle 0-360',
                        round(bin_width_b, 4),
                    ])
            feedback.pushInfo('Bins CSV saved -> {}'.format(out_bins))
            feedback.pushInfo('  Columns: bearing edges + midpoint, freq count, freq pct, cumulative length, length pct')
            feedback.pushInfo('  Compatible with: RockWorks, Stereonet, GEOrient, Dips, OpenStereo, Excel')
        except Exception as e:
            feedback.pushWarning('Bins CSV failed: {}'.format(str(e)))

        # -- Watson U2 two-sample comparison ----------------------------------
        watson_result = None
        bearings2     = None
        if compare_on and layer2_src is not None:
            feedback.pushInfo('')
            feedback.pushInfo('--- Watson U2 Two-Sample Test ---')
            try:
                from qgis.core import QgsVectorLayer
                # Extract from second source
                b2_list, l2_list = [], []
                for feat in layer2_src.getFeatures():
                    geom = feat.geometry()
                    if geom is None or geom.isEmpty():
                        continue
                    for part in geom.constGet():
                        try:
                            pts = list(part)
                        except TypeError:
                            pts = [part]
                        for i in range(len(pts)-1):
                            x1,y1 = pts[i].x(), pts[i].y()
                            x2,y2 = pts[i+1].x(), pts[i+1].y()
                            b2_list.append(segment_bearing(x1,y1,x2,y2))
                            l2_list.append(segment_length(x1,y1,x2,y2))
                bearings2 = np.array(b2_list)
                if len(bearings2) < 5:
                    feedback.pushWarning('Second dataset has fewer than 5 segments — skipping Watson U2 test.')
                    watson_result = None
                else:
                    u2_stat, u2_pval, u2_interp = watson_u2_test(bearings, bearings2)
                    watson_result = {
                        'Dataset 1': label,
                        'Dataset 2': label2,
                        'N (dataset 1)': len(bearings),
                        'N (dataset 2)': len(bearings2),
                        'Watson U2 statistic': u2_stat,
                        'Watson U2 p-value': u2_pval,
                        'Watson U2 interpretation': u2_interp,
                    }
                    for k, v in watson_result.items():
                        feedback.pushInfo('  {}: {}'.format(k, v))
                    st.update({'Watson U2 vs {}'.format(label2): u2_stat,
                               'Watson U2 p-value': u2_pval,
                               'Watson U2 result': u2_interp})
            except Exception as e:
                feedback.pushWarning('Watson U2 test failed: {}'.format(str(e)))

        # -- Rose data --------------------------------------------------------
        edges, values = build_bins(bearings, lengths, n_bins, weight_idx, bidirectional)

        weight_label = WEIGHT_OPTIONS[weight_idx].split(' - ')[1]
        scale_label  = SCALE_OPTIONS[scale_idx].split(' (')[0]
        mode_label   = MODE_OPTIONS[mode_idx].split('  --')[0].split('(')[1].rstrip(')')
        bin_width    = 180.0 / n_bins if bidirectional else 360.0 / n_bins

        # -- Rose figure ------------------------------------------------------
        fig, ax = plt.subplots(figsize=(9, 9), subplot_kw={'projection': 'polar'})
        fig.patch.set_facecolor('white')
        ax.set_facecolor('white')

        draw_rose_panel(
            ax, edges, values, scale_idx, petal_color,
            bidirectional, half_rose, 0, 0.0,
            show_circles, False, 30.0,
            show_mean, mean_color, show_conf, conf_idx,
            show_kde, show_sets,
            bearings, tectonic_refs,
            weight_label, scale_label, mode_label, label
        )

        # Stats legend strip
        p_str = '{:.4f}'.format(st['Rayleigh p-value'])
        sig_str = 'Significant' if st['Rayleigh p-value'] < 0.05 else 'Not significant'

        line1 = 'N={}  |  Total L={:.0f} {}  |  Mean L={:.1f} {}  |  Circ.mean={:.1f}deg  |  Circ.std={:.1f}deg  |  R={:.4f}'.format(
            st['N segments'],
            st.get('Total length ({})'.format(unit_lbl), st.get('Total length (map units)', 0)), unit_lbl,
            st.get('Mean segment length ({})'.format(unit_lbl), st.get('Mean segment length', 0)), unit_lbl,
            st['Circular mean azimuth 0-180 (deg)'],
            st['Circular std dev (deg)'], st['Mean resultant length R']
        )
        line2 = 'H={:.3f} bits  |  Anisotropy={:.4f}  |  Rayleigh p={}  ({})  |  Kuiper: {}  |  bins={} ({:.1f}deg)'.format(
            st['Shannon entropy H bidir (bits)'],
            st['Anisotropy index (0=iso 1=aniso)'],
            p_str, sig_str,
            st['Kuiper significance'],
            n_bins, bin_width
        )

        fig.text(0.5, 0.01, line1 + '\n' + line2,
                 ha='center', va='bottom', fontsize=7.2,
                 family='monospace', color='#333333',
                 bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
                           edgecolor='#aaaaaa', linewidth=0.8))

        # Statistical interval legend
        if fill_idx == 1:
            handles = [
                mpatches.Patch(color='#aec9e0', label='< mean+1std  (background)'),
                mpatches.Patch(color='#6aaed6', label='< mean+2std  (slightly anomalous)'),
                mpatches.Patch(color='#2171b5', label='< mean+3std  (moderately anomalous)'),
                mpatches.Patch(color='#08306b', label='>= mean+3std (strongly anomalous)'),
            ]
            ax.legend(handles=handles, loc='lower left',
                      bbox_to_anchor=(-0.18, -0.18), fontsize=7,
                      framealpha=0.85, title='Statistical Intervals', title_fontsize=7)

        fig.tight_layout(rect=[0.0, 0.10, 1.0, 1.0])

        fig.savefig(out_png, dpi=out_dpi, bbox_inches='tight', facecolor='white', transparent=False)
        feedback.pushInfo('Rose PNG saved -> {}'.format(out_png))
        fig.savefig(out_pdf, format='pdf', bbox_inches='tight', facecolor='white')
        feedback.pushInfo('Rose PDF saved -> {}'.format(out_pdf))
        fig.savefig(out_svg, format='svg', bbox_inches='tight', facecolor='white', transparent=False)
        feedback.pushInfo('Rose SVG saved -> {}'.format(out_svg))
        plt.close(fig)


        # -- Full 6-panel distribution analysis figure -----------------------
        feedback.pushInfo('')
        feedback.pushInfo('--- Length Distribution Analysis ---')
        feedback.pushWarning(
            'CENSORING BIAS: Fractures truncated by the study area boundary are recorded '
            'at a shorter-than-true length. This causes distribution parameters to be '
            'underestimated, especially in the tail. Check if many lineaments terminate '
            'at the map edge. Ref: Mauring & Tveranger (2025) Solid Earth.'
        )
        feedback.pushWarning(
            'TRUNCATION BIAS: Lineaments shorter than your detection limit (approx 3-5 pixels '
            'for DEM/satellite data) are absent from the dataset. Do not interpret the '
            'distribution shape below this limit. The rollover at the short-length end of '
            'the log-log plot is an artefact, not geology. Ref: Bonnet et al. (2001).'
        )
        feedback.pushWarning(
            'SCALE DEPENDENCE: Distribution parameters and dominant orientations are '
            'scale-dependent. Do not compare or combine results across different mapping scales.'
        )
        feedback.pushInfo('Fitting length distributions (power law, lognormal, exponential, gamma)...')
        try:
            fig3, fit_results, ranked = build_length_analysis_figure(
                lengths, petal_color, label, out_dpi, False, unit_lbl
            )
            fig3.savefig(out_dist, dpi=out_dpi, bbox_inches='tight',
                         facecolor='white')
            plt.close(fig3)
            feedback.pushInfo('Distribution analysis saved -> {}'.format(out_dist))
            feedback.pushInfo('')
            feedback.pushInfo('--- Distribution fit ranking (by AIC, lower = better) ---')
            for rank_i, (dname, dres) in enumerate(ranked):
                pval_str = 'p={:.4f} ({})'.format(
                    dres['pval'],
                    'cannot reject' if dres['pval'] > 0.05 else 'REJECTED at p<0.05'
                )
                feedback.pushInfo('  {}. {}  AIC={:.1f}  KS={:.4f}  {}'.format(
                    rank_i+1, dname, dres['aic'], dres['ks'], pval_str
                ))
        except Exception as e:
            feedback.pushWarning('Distribution analysis failed: {}'.format(str(e)))
            fit_results, ranked = {}, []
            out_dist = ''


        feedback.pushInfo('')
        feedback.pushInfo('--- Done ---')

        return {
            self.OUTPUT_PNG:    out_png,
            self.OUTPUT_PDF:    out_pdf,
            self.OUTPUT_SVG:    out_svg,
            self.OUTPUT_CSV:    out_csv,
            self.OUTPUT_BINS:   out_bins,
            self.OUTPUT_DIST:   out_dist,
        }
