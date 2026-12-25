"""
Method settings shared by every analysis.

The data paths, the list of cases and the output folders are NOT set here: they are set at the top of main.py,
which writes them into this module before any analysis runs.  Everything below is a method setting; change it here.
"""

# =============================================================================
# DATA SOURCE  (filled in by main.py)
# =============================================================================
CASE_DIR = None              # folder with one sub-folder per case, each holding FILE_NAME
FILE_NAME = "XY_prime.nc"    # instantaneous x-y plane, dims (time, y, x), variables u, v, w, pressure
AVG_DIR = None               # time-averaged files (density -> panel mask)
D_CSV = None                 # y0 summary csv with the Jackson displacement height d (column "d"); None to skip

DECOUPLING_DIR = None        # output folder of the sigma_v / decoupling analysis
PENETRATION_DIR = None       # output folder of the penetration-depth analysis
DP_RHO_DIR = None            # output folder of the d_p/l_p and rho_v plots
DELTA_S0_DIR = None          # output folder of the Delta S0 analysis
SPECTRA_DIR = None           # output folder of the raw / filtered spectra
PERCOLATION_DIR = None       # output folder of the percolation diagram
H_SENSITIVITY_DIR = None     # output folder of the d_p for different H
EDDY_PANELS_DIR = None       # output folder of the six-panel eddy maps

# =============================================================================
# TIME WINDOW AND DATA CLEANING
# =============================================================================
N_STEPS = 770                # snapshots in the window
WINDOW_POSITION = "last"     # "last", "first" or an integer start index
TIME_CHUNK = 40              # snapshots read at a time (memory)
EXPECTED_DT = 0.5            # [s] used if the time coordinate is unusable
ABS_LIMIT = 1.0e3            # |u| or |v| at or above this [m/s] (or inf) is corrupt and excluded
SOLID_RANGE_TOLERANCE = 1.0e-9   # a cell whose u and v never change more than this is solid

# =============================================================================
# GEOMETRY OF THE ARRAY
# =============================================================================
H_OF_LE = {1.94: 3.4586, 2.91: 4.4195, 3.88: 5.3767}   # panel top height h [m] for each le
LE_OFFSET = 0.21             # le' = le - LE_OFFSET (lower panel edge)
PANEL_LENGTH = 2.3071        # from panel_geometry_from_xml.csv
PANEL_THICKNESS = 0.2419
PANEL_TILT_DEG = 29.9
PANEL_RISE = 1.36            # y_top - y_bottom of one panel
PANEL_X_WIDTH = 2.12         # first_panel_x_max - first_panel_x_min
GEOMETRY = {                 # Sx: (first panel x_min, number of panels); Sx5 le3.88 has 9 panels (45 m domain)
    5.0: (1.38, 8),
    6.6: (1.38, 6),
    10.0: (1.38, 4),
    13.2: (4.48, 3),
    20.0: (7.88, 2),
}
LAMBDA_P_LENGTH = 2.3        # panel length in lambda_p = L cos(TILT_DEG) / Sx
TILT_DEG = 30.0
LP = 1.36                    # l_p [m], used for d_p / l_p

# =============================================================================
# FRICTION VELOCITY (imposed)
# =============================================================================
USTAR_DEFAULT = 0.227
USTAR_LE388 = 0.240          # le = 3.88 except Sx = 6.6

# =============================================================================
# PANEL MASK AND X-SECTORS
# =============================================================================
PANEL_MASK_SOURCE = "density"    # "density" (time-averaged file) or "geometry"
RHO_THRESHOLD = 1.179            # rho below this = panel cell (air is 1.17)
PANEL_TILT_SIGN = "auto"         # "auto", +1 (panel rises with x) or -1
SECTOR_MARGIN_M = 0.3            # x-margin around the panel columns
PANEL_ZONE_PAD = 0.3             # panel cells are looked for between le - pad and le + PANEL_RISE + pad

SECTORS = ("all", "footprint", "between")   # column sets to analyse and plot (keep the commas, also for one):
                             #   "all" = every column, "footprint" = under/around the panels, "between" = between the panels
                             #   e.g. ("all",) for the whole domain only.  The penetration analysis always computes all three
                             #   (its summary csv needs them) but only plots the ones listed here.

# =============================================================================
# DECOUPLING  (sigma_v, Reynolds stress, rho_v)
# =============================================================================
Y_REF_OVER_H = 1.5           # reference height for rho_v, in units of h
LAG_MAX_S = 7              # lags searched for the best correlation [s]
BUMP_RATIO = 1.2             # near-ground bump: sigma_v rises this much above its minimum in the gap
MID_GAP_FRACTION = 0.5       # "mid-gap" height = this * le'

# =============================================================================
# DELTA S0  (sweep - ejection stress fraction from third-order moments, Raupach 1981)
# =============================================================================
DELTA_S0_YMAX_OVER_H = 3.0   # the Delta S0 profiles are plotted from y = 0 up to this * h
DELTA_S0_XLIM = (-1.0, 1.0)  # x-range of the plot (Delta S0 is bounded by -1 and 1); None = automatic
DELTA_S0_MIN_ABS_M11 = 0.05  # heights where |M11| = |R_uv| is below this are left blank: the formula divides by M11
                             # and both Delta S0 values blow up where there is almost no stress (0 = keep everything)
DELTA_S0_PLOTS = ("local", "tip")   # figures to draw: "local" = Delta S0 (local stress), "tip" = Delta S_tip (tip stress)
DELTA_S_TIP_XLIM = None      # x-range of the Delta S_tip plot, e.g. (-0.5, 0.5); None = automatic
DELTA_S0_SHOW_QUADRANT = True    # also draw the directly measured Delta S0 (quadrant sums) as a thin faded line

# =============================================================================
# PENETRATION DEPTH  (Chen & Garcia-Mayoral 2026)
# =============================================================================
H_THRESHOLD = 1.6            # eddy threshold H in |u'v'| > H tau_tip
H_SWEEP = (1.2, 1.6, 2.0)    # d_p range reported over these (must contain H_THRESHOLD)
TAU_TIP_SOURCE = "avg_file"  # tau_tip = total stress at y = h, -(<u'v'> + <u~v~>) (Reynolds + dispersive), the paper's definition:
                             # "avg_file": from the 3-D time-averaged file in AVG_DIR (u, v, uv; panel cells removed), x-z average
                             #             (falls back to "window" if the file cannot be read)
                             # "window"  : from the time mean of the XY_prime window, x average
                             # "imposed" : TAU_TIP_FACTOR * u*^2 * (1 - h/H_domain) (the earlier version)
AVG_UV_KIND = "covariance"   # uv in the time-averaged file: "covariance" = overline(u'v') (your files, used as it is),
                             # "raw" = time mean <uv> (U V is subtracted), or "auto" (raw if uu is about u^2 or more where |u| > 1 m/s)
TAU_TIP_FACTOR = 1.0         # multiplies u*^2 (1 - h/H_domain), only with TAU_TIP_SOURCE = "imposed"
VR_RATIO = 0.25              # d_p: V_r / V_r,tip = this
VR_SWEEP = (0.20, 0.25, 0.30)    # d_p also at these thresholds (robustness)
SPLIT_WINDOW = True          # d_p from the first (W1) and second (W2) half of the window
DENSE_MAX = 0.2              # dense if d_p/h < this
SPARSE_MIN = 0.7             # sparse if d_p/h > this
SMOOTH_ROWS = 3              # running mean on V_r(y) (1 = none)

FILTER = True                # remove element-pitch spikes along x
SPIKE_RATIO = 2.0            # a pitch harmonic is a spike if its power >= this times its two neighbours
FILTER_ENERGY_KEEP = 0.97    # never remove more than 1 - this of the energy
MIN_SPIKE_ENERGY = 0.002     # ignore harmonics holding less than this fraction of the energy

SPECTRA_HEIGHTS_OVER_H = (0.5, 1.0, 1.5, 2.0)   # heights (in h) of the raw / filtered spectra figure, one column each
SPECTRA_FILTERED_COLOR = "tab:blue"              # shading of the filtered spectrum

# percolation diagram (choice of H, paper Appendix C)
PERCOLATION_H_MIN = 0.1      # smallest H of the sweep
PERCOLATION_H_MAX = 10.0     # largest H of the sweep
PERCOLATION_N_H = 30         # number of H values (log spaced; H_THRESHOLD is added)
PERCOLATION_EVERY = 5        # use every n-th snapshot of the window (1 = all; the labelling is repeated for every H)
PERCOLATION_YMAX_OVER_H = 3.0    # only rows y <= this * h (None = the whole plane)
PERCOLATION_LOG_Y = True     # log y axis, as in the paper
PERCOLATION_Y_MIN = 0.01     # lower y limit with the log axis

# d_p for different H (the H values are H_SWEEP)
H_COLORS = {1.2: "tab:purple", 1.6: "k", 2.0: "tab:red"}   # H: line colour (other H values get grey)

SIGMA_ABOVE_OVER_H = 1.24    # Jocher et al. 2018: 21.5 m / 17.3 m
SIGMA_BELOW_OVER_LE = 0.28   # Jocher et al. 2018: 2.5 m / 9 m crown base

EDDY_PLOTS = True            # eddy snapshot + occupancy figure per case
N_EDDY_SNAPSHOTS = 2         # snapshots shown above the occupancy map
OCCUPANCY_COMBINED = True    # one extra figure per Sx with the occupancy maps of OCCUPANCY_LE
OCCUPANCY_LE = (1.94, 3.88)

# =============================================================================
# d_p / l_p  AND  rho_v PLOTS
# =============================================================================
DP_SOURCE = "auto"           # where d_p comes from when the penetration analysis is not run in the same call:
                             # "auto" = penetration_depth_summary.csv if it exists, else recompute; "csv"; "recompute"
DP_PLOT_SECTORS = ("all",)   # panels of the d_p / l_p vs lambda_p figure: ("all",) = one plot over all x-columns;
                             # ("all", "footprint", "between") = the old three panels
DP_SHOW_MEAN = False         # True: also draw the black dashed mean over le
RHO_KIND = "best"            # "best" (lag with the largest |rho|) or "zero" (zero lag)
RHO_ALL_SX = (6.6, 10.0, 20.0)   # Sx panels of the all-columns rho_v plot

# =============================================================================
# PLOT STYLE
# =============================================================================
STYLES = {1.94: ("tab:blue", "-"), 2.91: ("tab:orange", "--"), 3.88: ("tab:green", ":")}   # le: (colour, line style)
Y_PLOT_MAX_OVER_H = 3.0
DECOUPLING_PLOT_ROWS = ("rho_v",)    # rows of sigma_v_profiles_<sector>.png: any of "sigma_v", "uv", "rho_v"
                                     # ("rho_v",) = 3 subplots (one per Sx); ("sigma_v", "uv", "rho_v") = the old 9 panels

EDDY_YMAX_OVER_H = 1.6       # eddy maps show 0 <= y <= this * h
EDDY_STRESS_LIM = 4.0        # colour range of -u'v'/tau_tip is +-this

# six-panel eddy maps (snapshot and average): rows = Sx, columns = le
EDDY_PANEL_SX = (6.6, 10.0, 20.0)
EDDY_PANEL_LE = (1.94, 3.88)
EDDY_PANEL_X_LENGTH = 20.0   # [m] x-window from the front of the first panel (20 m = one Sx20 pitch, 2 Sx10, 3 Sx6.6)
EDDY_PANEL_XTICK_STEP = 0.5  # x-tick spacing in x/Sx
EDDY_PANEL_YMAX_OVER_HDOMAIN = 0.20   # y-window 0 .. this * H_domain
EDDY_PANEL_H_DOMAIN = None   # [m] domain height; None = top of the grid (as in tau_tip)
EDDY_PANEL_SNAPSHOT = 0      # which of the N_EDDY_SNAPSHOTS sample snapshots to show (0 = first)
EDDY_PANEL_FIGSIZE = (16.0, 9.0)      # (width, height) [inch]
EDDY_PANEL_LEGEND_SIZE = 18  # font size of the -u'v' > H tau_tip legend
EDDY_PANEL_COLORBAR_LABEL_SIZE = 20   # font size of the colour-bar label
EDDY_PANEL_COLORBAR_SHRINK = 0.9      # colour-bar length as a fraction of the panel column
EDDY_PANEL_DPI = 200

GAP_SHADING = True           # shade the gap under the panels (0 .. le'/h), one colour per le, with a marker at le'/h
GAP_SHADE_ALPHA = 0.22       # transparency of that shading
RHO_XLIM = (-0.3, 1.0)

# =============================================================================
# FONT RULE  (applied to EVERY figure of the package by plotting/style.py)
# =============================================================================
FONT_FAMILY = "serif"        # "serif", "sans-serif", or a font name such as "Times New Roman"
MATH_FONT = "stix"           # font of the $...$ math text: "stix" (Times-like), "cm" (LaTeX), "dejavusans"

SUPTITLE_SIZE = 18           # figure title (top of the figure)
SUPTITLE_WEIGHT = "bold"     # "normal" or "bold"
TITLE_SIZE = 20              # subplot titles, e.g. "Sx = 10 m"
TITLE_WEIGHT = "bold"
LABEL_SIZE = 20              # axis labels and colour-bar labels
LABEL_WEIGHT = "normal"
TICK_SIZE = 13               # tick numbers
TICK_WIDTH = 1.2             # tick mark thickness [pt]
TICK_LENGTH = 5              # tick mark length [pt]
TICK_DIRECTION = "out"       # "in", "out" or "inout"
LEGEND_SIZE = 18
TEXT_SIZE = 12               # other text inside the axes (corner labels, "dense", "4 cells", ...)
TEXT_WEIGHT = "bold"         # weight of the corner labels ("Snapshot 1", "Average") and case names
LINE_WIDTH = 1.8             # profile lines
AXES_LINE_WIDTH = 1.0        # frame of each subplot

# =============================================================================
# TITLES AND AXIS LABELS  (every figure)
# =============================================================================
SHOW_FIGURE_TITLE = False     # title on top of the whole figure (suptitle; case name on the eddy maps)
SHOW_PANEL_TITLES = True     # title of each subplot, e.g. "Sx = 10 m" (False: identify the panels in the caption)
COMMON_AXIS_LABELS = True    # True: ONE x label centred under all panels and ONE y label at the left, for figures whose
                             #       panels compare the same quantity;  False: a label under/beside every panel
COMMON_LEGEND = True         # True: ONE horizontal legend above the panels;  False: a legend inside the panels
PANEL_LETTERS = True         # letter in the corner of each subplot of a comparison figure: a), b), c), ...
PANEL_LETTER_FORMAT = "{})"  # "{})" -> a)   "({})" -> (a)   "{}" -> a
PANEL_LETTER_POSITION = (0.03, 0.97)   # (x, y) in the subplot, 0..1 from the lower-left corner; (0.03, 0.97) = top left
PANEL_LETTER_SIZE = 16
PANEL_LETTER_WEIGHT = "bold"
