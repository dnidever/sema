"""Illustrated schematic of the SEMA inversion.

The figure has two parts:

* a flow of four rounded boxes (1 model atmosphere -> 2 synthesize spectra -> 3 compare with data -> 4 joint fit),
  with a loop from step 4 back to step 1, and two small illustrative panels per step;
* a strip of four icons showing what anchors the solution (the solar center-to-limb spectra, laboratory and ab initio
  gf values, fundamental Teff and log g, and the molecule-atom abundance ties).

All curves and grids are schematic, not real data.

Usage
-----
    python plot_schematic_art.py [OUTSTEM]

Writes ``OUTSTEM.pdf`` and ``OUTSTEM.png`` (default ``schematic_art``).
"""
import re
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

# ---------------------------------------------------------------------------------------------------- style
INK, MUTE, GRID, RED = "#1f1f1f", "#606060", "#d0d0d0", "#8B1A1A"
MOLC, ATC = "#2a6f97", "#b5651d"                     # molecules (blue), atoms (brown)
BOXFC, BOXEC = "#f6f6f6", "#9a9a9a"                   # step-box fill and edge
NBSP = "\u00a0"                                       # keeps "C I", "Fe II" etc. together in justified text
plt.rcParams.update({"font.family": "serif", "font.size": 6.4, "mathtext.fontset": "dejavuserif",
                     "axes.edgecolor": "#808080", "axes.linewidth": 0.6, "xtick.color": MUTE, "ytick.color": MUTE,
                     "xtick.major.size": 2, "ytick.major.size": 2, "xtick.labelsize": 5.8, "ytick.labelsize": 5.8,
                     "axes.labelcolor": INK, "axes.labelsize": 6.2})

FIGSIZE = (7.1, 6.5)                                  # inches
NODES = np.array([-4.0, -3.0, -2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5])   # log tau_R of the Delta-T nodes
LT = np.linspace(-5, 1, 300)                          # log tau_R grid for the curves

# Layout, in figure fractions.
COLS = [(0.022, 0.272), (0.292, 0.516), (0.536, 0.756), (0.776, 0.992)]  # x ranges of the four step boxes
XC = [(a + b) / 2 for a, b in COLS]                   # box centers
YB0, YB1 = 0.360, 0.935                               # bottom and top of the step boxes
YTITLE = 0.917                                        # step-title baseline region
TOP, TOPH = 0.685, 0.170                              # upper panels: bottom and height
BOT, BOTH = 0.430, 0.140                              # lower panels: bottom and height


# ---------------------------------------------------------------------------------------------------- helpers
def T_of(lt, teff=4300.0):
    """Gray-atmosphere-like temperature structure used for the illustration.

    Parameters
    ----------
    lt : numpy.ndarray
        log10 of the Rosseland optical depth.
    teff : float, optional
        Effective temperature in K.

    Returns
    -------
    numpy.ndarray
        Temperature in K at each depth.
    """
    tau = 10 ** lt
    return teff * (0.75 * (tau + 0.55 + 0.12 * np.exp(-tau / 0.05))) ** 0.25


def gauss_line(w, w0, depth, sigma=0.075):
    """Gaussian absorption profile (depth below the continuum).

    Parameters
    ----------
    w : numpy.ndarray
        Wavelengths in Angstrom.
    w0 : float
        Line center in Angstrom.
    depth : float
        Central depth, as a fraction of the continuum.
    sigma : float, optional
        Gaussian sigma in Angstrom.

    Returns
    -------
    numpy.ndarray
        Fractional depth at each wavelength.
    """
    return depth * np.exp(-0.5 * ((w - w0) / sigma) ** 2)


def panel_title(over, ax, text, xc):
    """Write a bold panel title centered on its step box, just above the panel.

    Parameters
    ----------
    over : matplotlib.axes.Axes
        Full-figure overlay axes (figure-fraction coordinates).
    ax : matplotlib.axes.Axes
        The panel the title belongs to.
    text : str
        Title text.
    xc : float
        x center of the step box, in figure fractions.
    """
    over.text(xc, ax.get_position().y1 + 0.007, text, ha="center", va="bottom", weight="bold", color=INK, fontsize=6.6)


def arrow(over, p, q, rad=0.0, lw=1.0, ms=9, col=MUTE):
    """Draw an arrow on the overlay axes.

    Parameters
    ----------
    over : matplotlib.axes.Axes
        Full-figure overlay axes.
    p, q : tuple of float
        Start and end points, in figure fractions.
    rad : float, optional
        Curvature of the arc (0 = straight).
    lw : float, optional
        Line width in points.
    ms : float, optional
        Arrow-head size (``mutation_scale``).
    col : str, optional
        Color.
    """
    over.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=ms, lw=lw, color=col,
                                   connectionstyle=f"arc3,rad={rad}", transform=over.transAxes))


def justified(fig, over, x0, x1, ytop, text, fontsize=6.2, leading=1.28, color=INK, maxstretch=2.0):
    """Write a paragraph fully justified between two x positions.

    Words are measured with the figure's renderer, wrapped greedily, and every line except the last is stretched to
    the full width by widening the gaps between words. The last line is set flush left. Math (``$...$``) is kept
    as one word.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure (needed for the renderer and its size).
    over : matplotlib.axes.Axes
        Full-figure overlay axes; text is placed in its (figure-fraction) coordinates.
    x0, x1 : float
        Left and right edges of the paragraph, in figure fractions.
    ytop : float
        Top of the paragraph, in figure fractions.
    text : str
        Paragraph text. Use ``~`` for a space that must not break or stretch (e.g. ``C~I``).
    fontsize : float, optional
        Font size in points.
    leading : float, optional
        Line spacing as a multiple of the font size.
    color : str, optional
        Text color.
    maxstretch : float, optional
        Largest allowed word gap, in units of a normal space. A line that would need wider gaps is set flush left.

    Returns
    -------
    float
        y of the bottom of the paragraph, in figure fractions.
    """
    rend = fig.canvas.get_renderer()

    def width(s):
        """Width of a string at the paragraph's font size, as a fraction of the figure width."""
        t = over.text(0, 0, s, fontsize=fontsize)
        wpx = t.get_window_extent(rend).width
        t.remove()
        return wpx / fig.bbox.width

    # split on spaces outside $...$ so that math stays in one piece
    words = [w.replace("~", NBSP) for w in re.findall(r"(?:\$[^$]*\$|[^\s$])+", text)]
    ww = [width(w) for w in words]
    space = width("a a") - width("aa")
    lines, cur, curw = [], [], 0.0
    for w, wd in zip(words, ww):                       # greedy wrap
        need = wd if not cur else curw + space + wd
        if cur and need > x1 - x0:
            lines.append(cur); cur, curw = [(w, wd)], wd
        else:
            cur.append((w, wd)); curw = need
    lines.append(cur)
    dy = fontsize * leading / 72.0 / fig.get_size_inches()[1]
    y = ytop - fontsize / 72.0 / fig.get_size_inches()[1]          # first baseline
    for i, ln in enumerate(lines):
        last = i == len(lines) - 1
        gap = space if (last or len(ln) == 1) else (x1 - x0 - sum(wd for _, wd in ln)) / (len(ln) - 1)
        if gap > maxstretch * space:                 # too loose to look good: set this line flush left instead
            gap = space
        x = x0
        for w, wd in ln:
            over.text(x, y, w, fontsize=fontsize, color=color, ha="left", va="baseline")
            x += wd + gap
        y -= dy
    return y + dy - 0.25 * fontsize / 72.0 / fig.get_size_inches()[1]


def limb_disk(n, coef):
    """Image of a limb-darkened stellar disk.

    Parameters
    ----------
    n : int
        Image size in pixels (n x n).
    coef : tuple of float
        Linear and quadratic limb-darkening coefficients (u1, u2).

    Returns
    -------
    numpy.ndarray
        Intensity image, NaN outside the disk.
    """
    yy, xx = np.mgrid[-1:1:n * 1j, -1:1:n * 1j]
    rr = np.hypot(xx, yy)
    mu = np.sqrt(np.clip(1 - rr ** 2, 0, 1))
    return np.where(rr <= 1, 1 - coef[0] * (1 - mu) - coef[1] * (1 - mu) ** 2, np.nan)


# ---------------------------------------------------------------------------------------------------- figure parts
def draw_flow(bg, over):
    """Draw the four step boxes with their titles, the arrows between them and the loop from step 4 to step 1.

    Parameters
    ----------
    bg : matplotlib.axes.Axes
        Background axes (drawn below the panels).
    over : matplotlib.axes.Axes
        Overlay axes (drawn above the panels).
    """
    steps = ["1  Model atmosphere", "2  Synthesize spectra", "3  Compare with data", "4  Fit all stars at once"]
    for (a, b), s in zip(COLS, steps):
        bg.add_patch(FancyBboxPatch((a, YB0), b - a, YB1 - YB0, boxstyle="round,pad=0.0,rounding_size=0.012",
                                    fc=BOXFC, ec=BOXEC, lw=0.9))
        bg.text((a + b) / 2, YTITLE, s, ha="center", va="center", weight="bold", fontsize=7.8, color=INK)
    for i in range(3):
        arrow(over, (COLS[i][1] - 0.004, YTITLE), (COLS[i + 1][0] + 0.004, YTITLE), lw=1.4, ms=11, col=INK)
    arrow(over, (XC[3], YB1 + 0.003), (XC[0], YB1 + 0.003), rad=0.075, lw=1.8, ms=14, col=INK)
    over.text(0.515, 0.982, "4 $\\to$ 1:  new T($\\tau$) = old + $\\Delta T$;  repeat until the steps are smaller "
              "than their errors", ha="center", va="center", fontsize=6.8, color=INK, style="italic")


def draw_step1(fig, over):
    """Step 1: the temperature structure with its nodes, and where each kind of line forms.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    over : matplotlib.axes.Axes
        Overlay axes, for the panel titles.
    """
    x0, x1 = 0.095, 0.255
    A = fig.add_axes([x0, TOP, x1 - x0, TOPH])
    A.imshow(np.linspace(0, 1, 256)[None, :], extent=(-5, 1, 2300, 2750), aspect="auto", cmap="inferno",
             vmin=-0.15, vmax=1.15)
    A.text(-4.85, 2525, "outer, cool", color="white", fontsize=5.6, va="center")
    A.text(0.85, 2525, "deep, hot", color=INK, fontsize=5.6, va="center", ha="right")
    T0 = T_of(LT)
    Tn = T0 + np.interp(LT, NODES, [140, 60, -20, -60, -80, -50, -10, 0, 0])
    A.plot(LT, T0, color=MUTE, lw=0.9, ls="--", label="start")
    A.plot(LT, Tn, color=INK, lw=1.3, label="fitted")
    A.plot(NODES, np.interp(NODES, LT, Tn), "o", ms=2.8, color=INK, zorder=5)
    A.set_xlim(-5, 1); A.set_ylim(2300, 6700); A.set_xlabel("log $\\tau_R$", labelpad=1); A.set_ylabel("T (K)", labelpad=1)
    A.legend(frameon=False, fontsize=5.8, loc="upper left", handlelength=1.5)
    A.text(-2.6, 4700, "$\\Delta T$ at 9 nodes", fontsize=5.8, color=INK, ha="center")
    panel_title(over, A, "Temperature structure", XC[0])

    B = fig.add_axes([x0, BOT, x1 - x0, BOTH])
    rows = [("CO, OH", -4.6, -2.3, MOLC), ("TiO, MgH", -3.2, -1.2, MOLC), ("CN", -2.8, -1.0, MOLC),
            ("Fe I low $\\chi$", -2.8, -0.7, ATC), ("[O I], [C I]", -2.0, -0.4, ATC), ("Fe II", -1.4, 0.0, ATC),
            ("C I high $\\chi$", -0.9, 0.2, ATC)]
    for i, (_, a, b, c) in enumerate(rows):
        B.add_patch(Rectangle((a, len(rows) - 1 - i - 0.32), b - a, 0.64, fc=c, ec="none", alpha=0.85))
    B.set_yticks(range(len(rows))); B.set_yticklabels([r[0] for r in rows][::-1], fontsize=5.6)
    for t, r in zip(B.get_yticklabels(), rows[::-1]):
        t.set_color(r[3])
    B.axvline(0, color=GRID, lw=0.8, zorder=0)
    B.set_xlim(-5, 1); B.set_ylim(-0.6, len(rows) - 0.4); B.set_xlabel("log $\\tau_R$", labelpad=1)
    panel_title(over, B, "Where lines form", XC[0])


def draw_step2(fig, over, w, lines):
    """Step 2: the current and a perturbed model spectrum, and the Jacobian (line response to each node).

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    over : matplotlib.axes.Axes
        Overlay axes, for the panel titles.
    w : numpy.ndarray
        Wavelength grid in Angstrom.
    lines : list of tuple
        (center in Angstrom, depth, kind) for each line; kind "a" = atomic, "o" = [O I].

    Returns
    -------
    numpy.ndarray
        The current model spectrum (normalized flux), reused in step 3.
    """
    x0, x1 = 0.358, 0.503
    C = fig.add_axes([x0, TOP, x1 - x0, TOPH])
    mod = 1 - sum(gauss_line(w, x, d) for x, d, _ in lines)
    pert = 1 - sum(gauss_line(w, x, d * (0.72 if k == "a" else 0.93)) for x, d, k in lines)
    C.plot(w, mod, color=INK, lw=1.0, label="current model")
    C.plot(w, pert, color=RED, lw=0.9, ls=(0, (3, 1.5)), label="+50 K at one node\n(exaggerated)")
    C.set_xlim(w[0], w[-1]); C.set_ylim(0.12, 1.1); C.set_ylabel("flux", labelpad=1); C.set_xticks([6298, 6300, 6302])
    C.set_xlabel("wavelength (Å)", labelpad=1)
    C.legend(frameon=False, fontsize=5.6, loc="lower left", handlelength=1.6, borderaxespad=0.1)
    panel_title(over, C, "Model spectra", XC[1])

    D = fig.add_axes([x0, BOT, x1 - x0, BOTH])
    for nm, (c, s, amp), col, mk in [("CO", (-3.3, 0.6, -0.030), MOLC, "o"),
                                     ("Fe I low $\\chi$", (-1.6, 0.6, -0.022), ATC, "s"),
                                     ("C I high $\\chi$", (-0.3, 0.35, 0.035), ATC, "^")]:
        r = amp * np.exp(-0.5 * ((NODES - c) / s) ** 2)
        D.plot(NODES, r, "-", color=col, lw=0.8); D.plot(NODES, r, mk, color=col, ms=2.6, label=nm)
    D.axhline(0, color=GRID, lw=0.7, zorder=0); D.set_xlim(-5, 1)
    D.set_ylabel("$\\Delta\\log$ EW", labelpad=1); D.set_xlabel("node log $\\tau_R$", labelpad=1)
    D.legend(frameon=False, fontsize=5.5, loc="upper left", handlelength=1.0, borderaxespad=0.1)
    panel_title(over, D, "Line response (Jacobian)", XC[1])
    return mod


def draw_step3(fig, over, w, lines, mod):
    """Step 3: model against the observed spectrum, and the line-strength ratio against formation depth.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    over : matplotlib.axes.Axes
        Overlay axes, for the panel titles.
    w : numpy.ndarray
        Wavelength grid in Angstrom.
    lines : list of tuple
        (center in Angstrom, depth, kind) for each line, as in `draw_step2`.
    mod : numpy.ndarray
        Current model spectrum on `w`.
    """
    x0, x1 = 0.600, 0.745
    E = fig.add_axes([x0, TOP, x1 - x0, TOPH])
    obs = 1 - sum(gauss_line(w, x, d * (1.25 if k == "o" else 1.0)) for x, d, k in lines)
    rng = np.random.default_rng(3)
    wo = w[::10]; oo = np.interp(wo, w, obs) + rng.normal(0, 0.008, wo.size)
    E.axvspan(6299.95, 6300.65, color="#dcdcdc", zorder=0)
    E.plot(w, mod, color=INK, lw=1.0, label="model"); E.plot(wo, oo, ".", ms=2.0, color=MOLC, label="observed")
    E.annotate("[O I]", (6300.3, 0.72), (6298.4, 0.52), fontsize=5.8, color=INK,
               arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTE))
    E.set_xlim(w[0], w[-1]); E.set_ylim(0.12, 1.1); E.set_xticks([6298, 6300, 6302])
    E.set_xlabel("wavelength (Å)", labelpad=1)
    E.legend(frameon=False, fontsize=5.6, loc="lower right", handlelength=1.2, borderaxespad=0.1)
    panel_title(over, E, "Model vs. observed", XC[2])

    F = fig.add_axes([x0, BOT, x1 - x0, BOTH])
    rng = np.random.default_rng(11)
    fz = rng.uniform(-4.3, 0.1, 70); mol = fz < -2.6
    la = -0.05 * (fz + 1.2) * (fz < -1.2) + rng.normal(0, 0.018, fz.size)
    F.plot(fz[~mol], la[~mol], "o", ms=2.2, color=ATC, alpha=0.85, label="atoms")
    F.plot(fz[mol], la[mol], "o", ms=2.2, color=MOLC, alpha=0.85, label="molecules")
    F.axhline(0, color=GRID, lw=0.7, zorder=0); F.set_xlim(-5, 1); F.set_ylim(-0.06, 0.29); F.set_yticks([0, 0.1, 0.2])
    F.set_xlabel("formation log $\\tau_R$", labelpad=1); F.set_ylabel("log $a$", labelpad=1)
    F.legend(frameon=False, fontsize=5.5, loc="lower left", handlelength=0.8, borderaxespad=0.1)
    F.text(0.8, 0.28, "$a$ = EW$_{\\rm obs}$/EW$_{\\rm model}$", fontsize=5.8, color=INK, va="top", ha="right")
    F.text(0.8, 0.237, "high-forming lines\ntoo strong", fontsize=5.4, color=MUTE, va="top", ha="right")
    panel_title(over, F, "Line strength vs. depth", XC[2])


def draw_step4(fig, over):
    """Step 4: the stars x lines grid of the joint fit, with justified notes on what each row and column carries.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    over : matplotlib.axes.Axes
        Overlay axes, for the title and notes.
    """
    G = fig.add_axes([0.846, 0.505, 0.139, TOP + TOPH - 0.505 - 0.012])
    stars = ["Sun", "Arcturus", "Pollux", "$\\mu$ Leo", "$\\alpha$ Tau", "$\\alpha$ Cet", "61 Cyg A",
             "$\\varepsilon$ Eri", "$\\tau$ Cet", "..."]
    groups = [("Fe", 4, ATC), ("Ti", 1, ATC), ("C", 1, ATC), ("O", 1, ATC), ("CO", 2, MOLC), ("OH", 2, MOLC),
              ("TiO", 2, MOLC)]
    ncol = sum(g[1] for g in groups)
    rng = np.random.default_rng(7); xg = 0
    for g, n, col in groups:
        for k in range(n):
            for r in range(len(stars) - 1):
                have = rng.random() > (0.12 if col == ATC else 0.35)
                if g in ("CO", "OH") and r == 0:          # no CO/OH lines measured in the Sun's optical spectrum
                    have = False
                G.add_patch(Rectangle((xg + k + 0.08, r + 0.08), 0.84, 0.84, fc=col if have else "white", ec=GRID,
                                      lw=0.4, alpha=0.75 if have else 1))
        G.text(xg + n / 2, -0.3, g, ha="center", va="bottom", fontsize=5.1, color=col)
        xg += n
    for r, s in enumerate(stars):
        G.text(-0.3, r + 0.5, s, ha="right", va="center", fontsize=5.8, color=INK)
    G.set_xlim(0, ncol + 0.3); G.set_ylim(len(stars) - 0.2, -1.3); G.axis("off")
    over.text(XC[3], TOP + TOPH + 0.007, "One joint fit", ha="center", va="bottom", weight="bold", fontsize=6.6,
              color=INK)
    xl, xr = COLS[3][0] + 0.016, COLS[3][1] - 0.016
    y = justified(fig, over, xl, xr, 0.492, "Each row is a star: $\\Delta T$ at 9 nodes, $\\Delta v_t$ and one "
                  "abundance per element.", fontsize=6.0)
    justified(fig, over, xl, xr, y - 0.010, "Each column is a line: one gf offset shared by all stars, held to its "
              "laboratory error.", fontsize=6.0)


def draw_anchors(fig, over):
    """Draw the strip of icons for what anchors the solution, each with a justified caption.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    over : matplotlib.axes.Axes
        Overlay axes, for the header and captions.
    """
    over.plot([0.03, 0.97], [0.340, 0.340], color=GRID, lw=0.8)
    over.text(0.03, 0.326, r"$\dagger$", color=RED, fontsize=11, va="top")
    over.text(0.055, 0.323, "What anchors the solution", weight="bold", color=INK, va="top", fontsize=8.2)
    over.text(0.965, 0.323, "molecules", color=MOLC, ha="right", va="top", fontsize=6.4)
    over.text(0.875, 0.323, "atoms", color=ATC, ha="right", va="top", fontsize=6.4)

    W = 0.215; xs = [0.035 + i * 0.243 for i in range(4)]; y0, h = 0.095, 0.185
    caps = ["The Sun, observed at 14 positions from disk center to limb, calibrates every line's gf value.",
            "Laboratory gf values for atoms and ab initio values for molecules: line strengths are not free parameters.",
            "Fundamental $T_{\\rm eff}$ and log~g fix each model's total flux and gravity.",
            "One abundance per element feeds its atomic and molecular lines (C~I/CO, [O~I]/OH, Mg~I/MgH, Ti~I/TiO)."]
    icons = [fig.add_axes([x, y0, W, h]) for x in xs]
    for ax, x, cap in zip(icons, xs, caps):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        ax.text(0.0, 1.0, r"$\dagger$", color=RED, fontsize=9, va="top", transform=ax.transAxes)
        justified(fig, over, x, x + 0.228, y0 - 0.008, cap, fontsize=6.1, maxstretch=2.6)

    # (a) the Sun: limb-darkened disk, observed positions from center to limb
    ax = icons[0]; ax.set_aspect("equal", adjustable="datalim")
    cx, cy, R = 0.42, 0.47, 0.40
    ax.imshow(limb_disk(300, (0.62, 0.2)), extent=(cx - R, cx + R, cy - R, cy + R), cmap="inferno", vmin=-0.1,
              vmax=1.15, origin="lower")
    mus = np.linspace(1.0, 0.1, 14); rpos = np.sqrt(1 - mus ** 2)
    ax.plot(cx + R * rpos, np.full(14, cy), "o", ms=2.0, mfc="white", mec=INK, mew=0.4)
    ax.text(cx, cy + 0.07, "center", fontsize=5.6, ha="center", color=INK)
    ax.annotate("limb", (cx + R * rpos[-1], cy), (cx + R + 0.10, cy + 0.22), fontsize=5.6, color=INK,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTE))

    # (b) energy levels; a photon arriving from the left drives the transition
    ax = icons[1]
    for y, lab in ((0.22, "$E_{\\rm low}$"), (0.74, "$E_{\\rm up}$")):
        ax.plot([0.40, 0.84], [y, y], color=INK, lw=1.4); ax.text(0.86, y, lab, va="center", fontsize=6.2, color=INK)
    ax.add_patch(FancyArrowPatch((0.62, 0.24), (0.62, 0.72), arrowstyle="-|>", mutation_scale=9, color=MOLC, lw=1.2))
    xw = np.linspace(0.06, 0.52, 120)
    ax.plot(xw, 0.48 + 0.035 * np.sin((xw - 0.06) * 2 * np.pi / 0.065), color=ATC, lw=0.9)
    ax.add_patch(FancyArrowPatch((0.50, 0.48), (0.585, 0.48), arrowstyle="-|>", mutation_scale=7, color=ATC, lw=0.9))
    ax.text(0.20, 0.60, "$h\\nu$", fontsize=6.4, color=ATC, ha="center")
    ax.text(0.62, 0.86, "$\\log gf$: measured or computed", ha="center", fontsize=6.0, color=INK)

    # (c) fundamental Teff and log g from the angular diameter, bolometric flux, mass and distance
    ax = icons[2]; ax.set_aspect("equal", adjustable="datalim")
    ax.imshow(limb_disk(200, (0.7, 0.0)), extent=(0.08, 0.38, 0.52, 0.82), cmap="inferno", vmin=-0.1, vmax=1.2,
              origin="lower")
    ax.add_patch(FancyArrowPatch((0.06, 0.45), (0.40, 0.45), arrowstyle="<|-|>", mutation_scale=6, color=INK, lw=0.6))
    ax.text(0.23, 0.38, "angular diameter $\\theta$\n(interferometry)", fontsize=5.6, ha="center", va="top", color=INK)
    ax.text(0.47, 0.78, "$T_{\\rm eff}^4 = \\dfrac{4\\,F_{\\rm bol}}{\\sigma\\,\\theta^2}$", fontsize=7.0, va="center",
            color=INK)
    ax.text(0.47, 0.48, "$g = \\dfrac{G M}{R^2},\\ R = \\dfrac{\\theta\\, d}{2}$", fontsize=7.0, va="center", color=INK)

    # (d) one abundance feeding an atomic line (forms deep) and the molecular lines (form high)
    ax = icons[3]
    ax.add_patch(FancyBboxPatch((0.36, 0.84), 0.28, 0.14, boxstyle="round,pad=0.01,rounding_size=0.03", fc="white",
                                ec=INK, lw=0.8))
    ax.text(0.50, 0.91, "A(C)", ha="center", va="center", fontsize=7.2, color=INK, weight="bold")
    ax.add_patch(FancyArrowPatch((0.44, 0.83), (0.24, 0.70), arrowstyle="-|>", mutation_scale=8, color=ATC, lw=0.9))
    ax.add_patch(FancyArrowPatch((0.56, 0.83), (0.76, 0.70), arrowstyle="-|>", mutation_scale=8, color=MOLC, lw=0.9))
    xx = np.linspace(0.05, 0.43, 200)
    ax.plot(xx, 0.62 - 0.18 * np.exp(-0.5 * ((xx - 0.24) / 0.025) ** 2), color=ATC, lw=1.1)
    xx = np.linspace(0.57, 0.95, 300)
    band = sum(d * np.exp(-0.5 * ((xx - c) / 0.012) ** 2)
               for c, d in [(0.64, 0.14), (0.70, 0.18), (0.76, 0.12), (0.82, 0.16), (0.88, 0.10)])
    ax.plot(xx, 0.62 - band, color=MOLC, lw=1.0)
    ax.text(0.24, 0.37, "C I line\nforms deep:\nfixes A(C)", fontsize=5.6, ha="center", va="top", color=ATC)
    ax.text(0.76, 0.37, "CO lines\nform high:\nthen measure T", fontsize=5.6, ha="center", va="top", color=MOLC)


def main(out):
    """Build the schematic and write it as PDF and PNG.

    Parameters
    ----------
    out : str
        Output path stem; writes ``out + ".pdf"`` and ``out + ".png"``.
    """
    fig = plt.figure(figsize=FIGSIZE)
    bg = fig.add_axes([0, 0, 1, 1], zorder=-1); bg.set_xlim(0, 1); bg.set_ylim(0, 1); bg.axis("off")
    over = fig.add_axes([0, 0, 1, 1], zorder=10); over.set_xlim(0, 1); over.set_ylim(0, 1); over.axis("off")
    over.patch.set_alpha(0)
    w = np.linspace(6296.6, 6303.4, 900)
    lines = [(6297.79, 0.42, "a"), (6298.46, 0.12, "a"), (6300.30, 0.22, "o"), (6301.50, 0.62, "a"),
             (6302.49, 0.52, "a")]
    draw_flow(bg, over)
    draw_step1(fig, over)
    mod = draw_step2(fig, over, w, lines)
    draw_step3(fig, over, w, lines, mod)
    draw_step4(fig, over)
    draw_anchors(fig, over)
    fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=200)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "schematic_art")
