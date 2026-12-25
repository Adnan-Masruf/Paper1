"""
Method settings shared by every analysis.

The data paths, the list of cases and the output folders are NOT set here: they are set at the top of main.py,
which writes them into this module before any analysis runs.  Everything below is a method setting; change it here.
"""

# =============================================================================
# DATA SOURCE  (filled in by main.py)
# =============================================================================
CASE_DIR = None              # time-averaged data: one sub-folder per case, each holding <case name>.nc

DISPLACEMENT_DIR = None      # output folder of the displacement-height (d) analysis
SHEAR_LENGTH_DIR = None      # output folder of the shear-length (L_s) analysis
LOG_LAW_DIR = None           # output folder of the log-law (y0) fit

# =============================================================================
# GEOMETRY OF THE ARRAY
# =============================================================================
H_OF_LE = {0.0: 1.36, 1.94: 3.4586, 2.91: 4.4195, 3.88: 5.3767}   # panel top height h [m] for each le
H_EXCEPTIONS = {(20.0, 3.88):5.3767}    # (Sx, le): h, for cases whose h differs from H_OF_LE
LE_OFFSET = 0.21             # lower edge = le + LE_OFFSET;  d' = d - le - 0.21,  l_p = h - le - 0.21  (d'/l_p, L_s/l_p)
PANEL_LENGTH = 2.3           # panel length in lambda_p = L cos(TILT_DEG) / Sx
TILT_DEG = 30.0
Y_39_6_SX = (6.6, 13.2)      # Sx whose domain is 39.6 m high (330 cells); the others are 40 m (334 cells), le = 3.88 is
                             # 45 m (376 cells) except Sx = 6.6.  NOTE: your Ls script also had Sx = 3.3 on 39.6 m,
                             # your d script did not; add 3.3 here if that is right (it changes d of Sx3.3).

# =============================================================================
# DATA
# =============================================================================
RHO_THRESHOLD = 1.179        # rho below this = panel cell
F = 1                        # velocity scale factor for le = 3.88 (except Sx = 6.6): u, v times F, pressure times F^2

# =============================================================================
# JACKSON DISPLACEMENT HEIGHT d
# =============================================================================
# Control volume (CV) around each panel: a rectangle fitted to the panel cells, widened by three buffers [m]:
#   (b_up = above the panel, b_low = below the panel, b_min = at both ends along the panel)
CV_BUFFERS = {
    0.0: (0.12, 0.15, 0.09),
    1.94: (0.12, 0.15, 0.09),
    2.91: (0.13, 0.16, 0.09),
    3.88: (0.15, 0.18, 0.09),
}
MIN_PANEL_CELLS = 20         # a group of panel cells smaller than this is not a panel
N_FACE_POINTS = 300          # points along each CV face for the pressure integral
DROP_LAST_CV_CASES = ("Sx3.3 le1.94",)   # labels of the cases whose last CV is dropped (periodic duplicate of the first
                             # panel).  Was "the first case of the list", which was Sx3.3 le1.94; () = drop none
DY_GRID = 0.12               # grid spacing [m] used for the sub-grid limit 0.5 dy / mean(h - le) in the legend

# =============================================================================
# SHEAR LENGTH L_s = U / (dU/dy) at the inflection point
# =============================================================================
INFLECTION_YMIN_OVER_H = 0.5     # y_inf is searched in [YMIN h, YMAX h]
INFLECTION_YMAX_OVER_H = 1.6

# =============================================================================
# LOG LAW: y0 FIT IN THE INERTIAL SUBLAYER (ISL)      u/u* = (1/kappa) ln((y - d)/y0)
# =============================================================================
KAPPA = 0.4
USTAR_DEFAULT = 0.227        # imposed u* of the forcing [m/s]
USTAR_LE388 = 0.240          # le = 3.88 except Sx = 6.6
USTAR_MODE = "max_stress"    # u* used in u/u*:  "max_stress" = sqrt(max of total stress = shear + dispersive),
                             # "corrected" = imposed u* sqrt(1 - d/H),  "imposed" = imposed u*
STRESS_SEARCH_FRACTION = 0.3     # the stress maximum is searched below this fraction of the domain height H
USE_LOCAL_USTAR = False      # True: u* -> u* sqrt(1 - y/H) inside the fit
PROFILE_FRACTION = 0.3       # profiles are shown from y = h up to this fraction of H
FIT_LP = 1.36                # [m] length in the lower window bound h + b * FIT_LP
LOG_WINDOWS = (              # fitting windows (name, b, a):  y from h + b * FIT_LP  to  a * H + d.  The first one is used
    ("W1", 0.75, 0.10),      # for y0 and its envelope; the others are only in the csv
    ("W2", 1.50, 0.15),
    ("W3", 2.25, 0.25),
)
N_MIN = 6                    # a fitting window (and every sub-window) has at least this many grid points
SMOOTH_POINTS = 5            # moving average on U before dU/dy in Phi = kappa (y - d) dU/dy / sqrt(tau)
PHI_XLIM = (0.0, 3.0)        # x range of the Phi (ISL check) figure
# y0 envelope: every sub-window of W1, with d and with d -+ DY_GRID
# d of the log-law fit: same Jackson method as the d analysis, with these CV buffers and face points (your y0 script)
LOG_LAW_CV_BUFFERS = {
    1.94: (0.12, 0.15, 0.11),
    2.91: (0.13, 0.16, 0.11),
    3.88: (0.13, 0.16, 0.11),
}
LOG_LAW_FACE_POINTS = 400
LE_LINES = {0.0: "-", 1.94: "-", 2.91: "--", 3.88: ":"}   # le: line style in the all-profiles figure (colour = Sx)
REF_Y0 = 0.035               # [m] reference log line u/u* = (1/kappa) ln((y - REF_D)/REF_Y0) in the profile figure
REF_D = 0.0
FIT_SHADE_ALPHA = 0.12       # shading of each case's W1 fitting range in the profile figure
PROFILE_LEGEND_LOC = "lower right"   # place of the legend inside the first panel of the profile figure

# =============================================================================
# CV CHECK FIGURE  (U/U_h, streamlines, panels and the Jackson faces of one case)
# =============================================================================
CV_CHECK_CASES = ("Sx5 le0",)    # labels of the cases that get the figure (keep the comma); () = none
CV_CHECK_SHOW = True         # also show the figure on screen while the code runs
CV_CHECK_YMAX_OVER_H = 1.8   # figure shows 0 <= y <= this * h
CV_CHECK_LEVELS = 60         # number of colour levels
CV_CHECK_XMIN = 0.0          # x window [m]: one pitch from XMIN
CV_CHECK_XMAX = None         # None -> XMIN + Sx

# =============================================================================
# PLOT STYLE
# =============================================================================
LE_STYLES = {                # le: (colour, marker)
    0.0: ("tab:red", "*"),
    1.94: ("tab:blue", "o"),
    2.91: ("tab:orange", "^"),
    3.88: ("tab:green", "D"),
}
MARKER_SIZE = 8
PANEL_HEADROOM = 0.12        # extra space above the data in each panel (fraction of the y range), so the a), b)
                             # letters do not sit on a data point
TREND_LEGEND_LOC = "best"    # place of the mean / envelope / sub-grid legend inside panel b), e.g. "lower right"
SHOW_PLOTS = True            # plt.show() after each figure (False: only save the png)
DPI = 300

# =============================================================================
# FONT RULE  (applied to EVERY figure of the package by plotting/style.py)
# =============================================================================
FONT_FAMILY =  "Times New Roman"       # "serif", "sans-serif", or a font name such as "Times New Roman"
MATH_FONT = "stix"           # font of the $...$ math text: "stix" (Times-like), "cm" (LaTeX), "dejavusans"

SUPTITLE_SIZE = 18           # figure title (top of the figure)
SUPTITLE_WEIGHT = "bold"     # "normal" or "bold"
TITLE_SIZE =26             # subplot titles
TITLE_WEIGHT = "bold"
LABEL_SIZE = 22              # axis labels and colour-bar labels
LABEL_WEIGHT = "normal"
TICK_SIZE = 13               # tick numbers
TICK_WIDTH = 1.2             # tick mark thickness [pt]
TICK_LENGTH = 5              # tick mark length [pt]
TICK_DIRECTION = "out"       # "in", "out" or "inout"
LEGEND_SIZE = 16
TEXT_SIZE = 12               # other text inside the axes
TEXT_WEIGHT = "bold"
LINE_WIDTH = 1.8             # lines
AXES_LINE_WIDTH = 1.0        # frame of each subplot

# =============================================================================
# TITLES AND AXIS LABELS  (every figure)
# =============================================================================
SHOW_FIGURE_TITLE = False    # title on top of the whole figure
SHOW_PANEL_TITLES = False     # title of each subplot
COMMON_AXIS_LABELS = True    # True: ONE x label under all panels and ONE y label at the left;  False: one per panel
COMMON_LEGEND = True         # True: ONE horizontal legend above the panels;  False: a legend inside the panels
PANEL_LETTERS = True         # letter in the corner of each subplot of a comparison figure: a), b), c), ...
PANEL_LETTER_FORMAT = "{})"  # "{})" -> a)   "({})" -> (a)   "{}" -> a
PANEL_LETTER_POSITION = (0.03, 0.97)   # (x, y) in the subplot, 0..1 from the lower-left corner
PANEL_LETTER_SIZE = 16
PANEL_LETTER_WEIGHT = "bold"
