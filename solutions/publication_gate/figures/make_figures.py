"""Figures 1-3 of the paper (PDF with embedded fonts and 300 DPI PNG). Reads only checked JSON/CSV files.

Run with the figure environment (requirements_figures.txt), after fig3_trajectories.py:
  python make_figures.py [1] [2] [3]
"""
import csv
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
SOL = HERE.parents[1]
MERGE, BIF = SOL / "catalog_merge", SOL / "d2_mass_bifurcation"
BLUE, RED, GREEN, PINK, INK, GRAY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#1a1a1a", "#666666"
WIDTH = 6.85  # inch, full text width of CMDA / Physica D
plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "legend.fontsize": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.direction": "in", "ytick.direction": "in",
    "text.color": INK, "axes.labelcolor": INK, "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "legend.frameon": False})


def read(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(HERE / f"{name}.{ext}", metadata={"CreationDate": None} if ext == "pdf" else None)
    plt.close(fig)
    print("wrote", name)


def tint(color, share):
    """share 1: full colour, 0: white."""
    return tuple(1 - share * (1 - c) for c in to_rgb(color))


# ------------------------------------------------------------------------------------------------ figure 1

CLASS = {"C1": ("^", RED, 30), "C2": ("o", BLUE, 24), "D2": ("s", GREEN, 24)}
DMIN = [(1e-2, 1.0, r"$d_{\min}/R\geq10^{-2}$"), (1e-3, 0.42, r"$10^{-3}\leq d_{\min}/R<10^{-2}$"), (1e-4, 0.0, r"$10^{-4}<d_{\min}/R<10^{-3}$")]


def figure1():
    orbits = read(MERGE / "manifest_main.json")["orbits"]
    sub = read(MERGE / "addendum" / "subthreshold_close_approach.json")["orbit"]
    assert len(orbits) == 68
    fig, ax = plt.subplots(figsize=(WIDTH, 4.3))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.89, bottom=0.265)
    for o in orbits:
        marker, color, size = CLASS[o["spatial_group"]]
        share = next(s for limit, s, _ in DMIN if o["d_min_norm"] >= limit)
        ax.scatter(o["T_inv"], np.log10(o["max_mod"]), s=size, marker=marker, facecolor=tint(color, share), edgecolor=color, linewidth=0.9, zorder=3)
    ax.scatter(sub["T_inv"], np.log10(sub["max_mod"]), s=52, marker="D", facecolor="white", edgecolor=INK, linewidth=1.1, zorder=3)
    ax.scatter(sub["T_inv"], np.log10(sub["max_mod"]), s=16, marker="x", color=INK, linewidth=0.9, zorder=4)
    double = [o for o in [*orbits, sub] if o["multiplicity_2"]]
    assert len(double) == 8 and all(4 in o["half_shift_orders"] for o in double)
    ax.scatter([o["T_inv"] for o in double], [np.log10(o["max_mod"]) for o in double], s=135, marker="o", facecolor="none", edgecolor=INK, linewidth=0.8, zorder=2)

    named = {o["name"]: o for o in [*orbits, sub]}
    notes = {"d2_m1_T49.56357649_d0.00012": ("$T^{\\!*}\\!=49.56$  ($D_4$)\n3/5 elliptic pairs", (-13, 0), "right"),
             "d2_m1_T43.32138176_d0.00023": ("$T^{\\!*}\\!=43.32$  ($D_{2d}$)\nlowest $\\max|\\lambda|$ at $m=1$: %.2f", (-13, -6), "right"),
             "d2_m1_T54.83913358_d0.00006": ("$T^{\\!*}\\!=54.84$  ($D_{2d}$), 3/5\naddendum, $d_{\\min}/R=6.0\\times10^{-5}$", (16, -13), "right"),
             "c2_m1_004": ("$T^{\\!*}\\!=39.91$  ($S_4$)", (-11, 1), "right"), "c2_m1_005": ("$T^{\\!*}\\!=40.57$  ($C_4$)", (9, -7), "left"),
             "c2_m1_T36.53709162_d0.05213": ("$T^{\\!*}\\!=36.54$  ($C_4$)", (-12, 9), "right"),
             "d2_m1_T33.32666184_d0.00894": ("$T^{\\!*}\\!=33.33$  ($D_{2d}$)", (22, 1), "left"),
             "d2_m1_T33.69275709_d0.00229": ("$T^{\\!*}\\!=33.69$  ($D_4$)", (10, -3), "left")}
    for name, (text, offset, align) in notes.items():
        o = named[name]
        ax.annotate(text % o["max_mod"] if "%" in text else text, (o["T_inv"], np.log10(o["max_mod"])), xytext=offset, textcoords="offset points",
                    ha=align, va="top" if offset[1] < -10 else "center", fontsize=8, linespacing=1.15, zorder=5,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=GRAY, shrinkA=0, shrinkB=2) if name.startswith("d2_m1_T33.32") else None)
    ax.set(xlabel=r"scale-invariant period $T_{\rm inv}=T\,(|E|/\Sigma m_i)^{1/2}\,|E|/\Sigma_{i<j}m_im_j$", ylabel=r"$\log_{10}\,\max|\lambda|$", xlim=(2.62, 4.72), ylim=(0.5, 12.3), yticks=range(2, 13, 2))
    top = ax.secondary_xaxis("top", functions=(lambda x: 12 * x, lambda x: x / 12))
    top.set_xlabel(r"$T^{\!*}\!=T|E|^{3/2}$ for $m_1=\dots=m_4=1$", labelpad=5)
    top.tick_params(width=0.6)
    count = {c: sum(o["spatial_group"] == c for o in orbits) for c in CLASS}
    label = {"C1": "$C_1$", "C2": "$C_2$", "D2": "$D_2$"}
    a = [Line2D([], [], ls="", marker=m, ms=5.2, mfc=c, mec=c, label=f"{label[k]} ({count[k]})") for k, (m, c, _) in CLASS.items()]
    b = [Line2D([], [], ls="", marker="o", ms=5.2, mfc=tint(GRAY, s), mec=GRAY, label=t) for _, s, t in DMIN]
    c = [Line2D([], [], ls="", marker="o", ms=10, mfc="none", mec=INK, mew=0.8, label="$T/2$ symmetry of order 4 (double $\\lambda$)"),
         Line2D([], [], ls="", marker="D", ms=6.2, mfc="white", mec=INK, label="addendum, below $d_{\\min}/R=10^{-4}$")]
    for handles, x, title in ((a, 0.07, "spatial symmetry"), (b, 0.27, "closest approach"), (c, 0.58, "marked orbits")):
        leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x, 0.165), title=title, alignment="left", handletextpad=0.5, labelspacing=0.35, borderpad=0)
        leg.get_title().set_fontsize(8.5)
    save(fig, "fig1_catalog_landscape")


# ------------------------------------------------------------------------------------------------ figure 2

def branch(name):
    """[(m, {block: [(type, value, angle, sign)]})] in branch order; type e, c or r, value = modulus (signed for r)."""
    rows = [r for r in csv.DictReader((BIF / "branch_summary.csv").open(encoding="utf-8")) if r["branch"] == name]
    out = []
    for r in rows:
        blocks = {}
        for part in r["pairs"].split("|"):
            block, *pairs = part.split()
            blocks[block] = []
            for p in pairs:
                if p[0] == "e":
                    angle, sign = re.fullmatch(r"e([\d.]+)\(([+-])\)", p).groups()
                    blocks[block].append(("e", 1.0, float(angle), sign))
                elif p[0] == "c":
                    modulus, angle = p[1:].split("@")
                    blocks[block].append(("c", float(modulus), abs(float(angle)), ""))
                else:
                    blocks[block].append(("r", float(p[1:]), 0.0 if float(p[1:]) > 0 else 180.0, ""))
        out.append((float(r["mu"]), blocks))
    return out


def whole(name):
    """The branch through m = 1 from its lowest m upwards; the m = 1 point occurs once."""
    return branch(name + "_down")[:0:-1] + branch(name + "_up")


def refine(points, block, signs="++", lo=-np.inf, hi=np.inf, step=2e-4):
    """The same branch with `block` interpolated in m between the computed points (outside [lo, hi]: unchanged).

    The multipliers themselves have square-root corners where pairs meet, but the sum and the product of b = lambda + 1/lambda
    over the pairs of a block are smooth functions of m. These are interpolated (cubic, four nearest points) and solved for
    lambda again. The points have to be monotonic in m. signs: Krein signs of the elliptic pairs, larger angle first.
    """
    def coefficients(pairs):
        b = []
        for kind, value, a, _ in pairs:
            z = value * np.exp(1j * np.radians(a)) if kind != "r" else complex(value)
            if not (kind == "c" and value > QUARTET_A):
                b.append(z + 1 / z)
        if len(b) == 2 and all(p[0] == "c" for p in pairs):
            b = [b[0], b[0].conjugate()]
        return [sum(b).real, (b[0] * b[1]).real] if len(b) == 2 else [b[0].real]

    m = np.array([q[0] for q in points])
    c = np.array([coefficients(q[1][block]) for q in points])
    grid = np.arange(max(m[0], lo), min(m[-1], hi), step)
    out = [q for q in points if q[0] < lo]
    for x in grid:
        k = int(np.clip(np.searchsorted(m, x) - 2, 0, len(m) - 4))
        node = m[k:k + 4]
        weight = [np.prod([(x - node[j]) / (node[i] - node[j]) for j in range(4) if j != i]) for i in range(4)]
        v = np.dot(weight, c[k:k + 4])
        if len(v) == 2:
            disc = v[0] ** 2 - 4 * v[1]
            root = np.sqrt(complex(disc if abs(disc) > 1e-9 else 0))
            b = [(v[0] + root) / 2, (v[0] - root) / 2]
        else:
            b = [complex(v[0])]
        pairs = []
        for z in b:
            lam = (z + np.sqrt(z * z - 4)) / 2
            lam = lam if abs(lam) >= 1 else 1 / lam
            if abs(z.imag) > 1e-9:
                pairs.append(("c", abs(lam), abs(np.degrees(np.angle(lam))), ""))
            elif abs(z.real) < 2:
                pairs.append(("e", 1.0, np.degrees(np.arccos(z.real / 2)), ""))
            else:
                pairs.append(("r", lam.real, 0.0 if lam.real > 0 else 180.0, ""))
        rank = iter(signs)
        pairs = [(*q[:3], next(rank)) if q[0] == "e" else q for q in sorted(pairs, key=lambda q: -q[2])]
        out.append((x, {block: pairs}))
    return out + [q for q in points if q[0] > hi]


STYLE = {"+": dict(color=BLUE, ls="-"), "-": dict(color=RED, ls="-"), "c": dict(color=GREEN, ls=(0, (5, 1.6))), "r": dict(color=INK, ls=(0, (1.2, 1.3)))}
QUARTET_A = 90  # the C2-even quartet with |lambda| > 90 is left out of the diagrams


def pieces(points, block, select, value, extra=()):
    """Curve of one pair along the branch, split where `select` finds nothing; `extra` adds (index, m, value) end points."""
    runs, run = [], []
    for m, blocks in points:
        p = select(blocks[block])
        if p is None:
            if run:
                runs.append(run)
            run = []
        else:
            run.append((m, value(p)))
    if run:
        runs.append(run)
    for k, side, m, v in extra:
        runs[k].insert(0 if side == 0 else len(runs[k]), (m, v))
    return [np.array(r).T for r in runs]


def pick(kind, rank=0, sign=None, key=2):
    """rank-th pair of a type, sorted downwards by angle (key 2) or |modulus| (key 1)."""
    def f(pairs):
        s = sorted((p for p in pairs if p[0] == kind and abs(p[1]) < QUARTET_A * 4 and not (kind == "c" and p[1] > QUARTET_A) and (sign is None or p[3] == sign)), key=lambda p: -abs(p[key]))
        return s[rank] if rank < len(s) else None
    return f


angle, modulus = (lambda p: p[2]), (lambda p: abs(p[1]))


def draw(ax, runs, style, **kw):
    for x, y in runs:
        ax.plot(x, y, **{**STYLE[style], "lw": 1.35, "solid_capstyle": "round", **kw})


def figure2():
    crit = {c["name"]: c["m"] for c in read(HERE.parent / "manifest_bifurcation.json")["critical_masses"]}
    fig = plt.figure(figsize=(WIDTH, 7.3))
    outer = fig.add_gridspec(2, 2, left=0.075, right=0.985, top=0.915, bottom=0.06, wspace=0.2, hspace=0.24)
    axes = {}
    for k, cell in zip("abcd", outer):
        inner = cell.subgridspec(2, 1, height_ratios=(2.1, 1), hspace=0.06)
        top = fig.add_subplot(inner[0])
        low = fig.add_subplot(inner[1], sharex=top)
        top.tick_params(labelbottom=False)
        low.set_xlabel("$m$", labelpad=1)
        low.set_yscale("log")
        axes[k] = top, low
    for k in "ac":
        axes[k][0].set_ylabel("angle of $\\lambda$ (deg)")
        axes[k][1].set_ylabel("$|\\lambda|$")
    title = {"a": "(a)  $T^{\\!*}\\!=49.56$, direction 1 (axis of $g^2$)", "b": "(b)  $T^{\\!*}\\!=49.56$, direction 2", "c": "(c)  $T^{\\!*}\\!=43.32$, direction 1 (axis of $g^2$)", "d": "(d)  $T^{\\!*}\\!=43.32$, direction 2"}
    for k, (top, _) in axes.items():
        top.set_title(title[k], loc="left", fontsize=9.5, pad=4)

    def vertical(k, m, **kw):
        for ax in axes[k]:
            ax.axvline(m, color=GRAY, lw=0.6, ls=(0, (4, 2)), zorder=0, **kw)

    def band(k, lo, hi):
        for ax in axes[k]:
            ax.axvspan(lo, hi, color="#e9eef4", lw=0, zorder=-1)

    note = dict(fontsize=8, linespacing=1.1)

    # (a) both odd pairs elliptic with sign +; the lower one reaches +1, later the even pair
    top, low = axes["a"]
    raw = whole("T49_dir1")
    p, pe = refine(raw, "odd", "++", hi=1.65), refine(raw, "even", "-", hi=1.65)
    m1, m1d, m2 = crit["T49_dir1_plus1_odd"], crit["T49_dir1_plus1_odd_down"], crit["T49_dir1_plus1_even"]
    band("a", m1d, m1)
    draw(top, pieces(p, "odd", pick("e", 0), angle), "+")
    draw(top, pieces(p, "odd", pick("e", 1), angle, [(0, 0, m1d, 0), (0, 1, m1, 0)]), "+")
    draw(top, pieces(pe, "even", pick("e"), angle, [(0, 1, m2, 0)]), "-")
    draw(low, pieces(p, "odd", pick("r"), modulus, [(0, 1, m1d, 1), (1, 0, m1, 1)]), "r")
    draw(low, pieces(pe, "even", pick("r"), modulus, [(0, 0, m2, 1)]), "r")
    for m in (m1, m2):
        vertical("a", m)
        top.plot(m, 0, "o", ms=4, color=INK, clip_on=False, zorder=5)
    top.set(xlim=(0.865, 1.6), ylim=(0, 100), yticks=range(0, 91, 15))
    low.set(ylim=(0.9, 30), yticks=[1, 3, 10], yticklabels=["1", "3", "10"])
    top.plot(1, 61.139, "o", ms=4.2, mfc="white", mec=BLUE, zorder=5)
    top.annotate("double pair\n$61.139^\\circ$", (1, 61.139), xytext=(1.0, 36), ha="center", va="top", **note)
    top.text((m1d + m1) / 2, 93, "3/5", ha="center", **note)
    top.text((m1 + m2) / 2, 93, "2/5", ha="center", **note)
    top.text((m2 + 1.6) / 2, 93, "1/5", ha="center", **note)
    top.text(m1 + 0.012, 5, f"$+1$ at\n$m={m1:.4f}$", va="bottom", **note)
    top.text(m2 + 0.012, 5, f"$+1$ at\n$m={m2:.4f}$", va="bottom", **note)

    # (b) Krein collision in the odd block
    top, low = axes["b"]
    raw = whole("T49_dir2")
    p = refine(raw, "odd", "-+")
    mk, mkd = crit["T49_dir2_krein"], crit["T49_dir2_krein_down"]
    ak = next(q["angle_deg"] for c in read(BIF / "data" / "critical.json") if c["name"] == "T49_dir2_krein" for q in c["point"]["pairs"] if q["block"] == "odd" and q["angle_deg"] > 0)
    band("b", mkd, mk)
    draw(top, pieces(raw, "even", pick("e"), angle), "+")
    for sign in "+-":
        draw(top, pieces(p, "odd", pick("e", 0, sign), angle, [(0, 0, mkd, ak), (0, 1, mk, ak)]), sign)
    draw(top, pieces(p, "odd", pick("c"), angle, [(0, 1, mkd, ak), (1, 0, mk, ak)]), "c")
    draw(low, pieces(p, "odd", pick("c"), modulus, [(0, 1, mkd, 1), (1, 0, mk, 1)]), "c")
    vertical("b", mk)
    top.plot(mk, ak, "o", ms=4, color=INK, zorder=5)
    top.set(xlim=(0.96, 1.152), xticks=[1, 1.05, 1.1, 1.15], ylim=(55, 120), yticks=range(60, 116, 10))
    low.set(ylim=(0.97, 2.05), yticks=[1, 1.25, 1.5, 2], yticklabels=["1", "1.25", "1.5", "2"])
    top.text(1, 115.5, "3/5", ha="center", **note)
    top.text(1.085, 115.5, "1/5", ha="center", **note)
    top.annotate(f"Krein collision\n$m={mk:.6f}$, ${ak:.1f}^\\circ$", (mk, ak), xytext=(1.027, 96), ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.5, color=GRAY, shrinkB=3), **note)
    top.text(1.0, 80, "$78.395^\\circ$", ha="center", **note)
    top.text(1.0175, 57.6, "$61.139^\\circ$ (double)", ha="right", **note)

    # (c) quartet turns from 180 to 0 deg, elliptic bubble, fold
    top, low = axes["c"]
    p = whole("T43_dir1")
    mq, mi, mo, mf = (crit["T43_dir1_" + s] for s in ("quartet_to_real", "plus1_in", "plus1_out", "fold"))
    fold = max(range(len(p)), key=lambda i: p[i][0])
    first, second = p[:fold + 1], p[fold + 1:]
    first = [q for q in first if not any(x[0] == "e" for x in q[1]["even"])]
    second = [q for q in p[len(first):]]
    band("c", mi, mo)
    computed = [(q[0], x[2]) for q in first for x in q[1]["odd"] if x[0] == "e"]
    sign_bubble = next(x[3] for q in first for x in q[1]["odd"] if x[0] == "e")
    fine = refine(first, "odd", sign_bubble * 2, hi=1.42)
    judged = next(o for o in read(HERE.parent / "manifest_bifurcation.json")["orbits"] if o["name"] == "T43_dir1_m1.335")
    judged = judged["bifurcation"]["m"], next(abs(q["angle_deg"]) for q in judged["pairs"] if q["type"] == "elliptic")
    draw(top, pieces(fine, "odd", pick("c"), angle, [(-1, 1, mq, 0)]), "c")
    draw(low, pieces(fine, "odd", pick("c"), modulus, [(-1, 1, mq, 2.0831)]), "c")
    bubble = pieces(fine, "odd", pick("e"), angle, [(0, 0, mi, 0), (0, 1, mo, 0)])
    draw(top, bubble, sign_bubble)
    draw(top, pieces(second, "even", pick("e"), angle, [(0, 0, mf, 0)]), "-")
    real = lambda rank: pick("r", rank, key=1)
    after = [q for q in fine if q[0] > mq]
    print("bubble at the judged m:", float(np.interp(judged[0], *bubble[0])), "judged orbit:", judged[1])
    for label, runs, want in (("quartet end", pieces(fine, "odd", pick("c"), angle), mq), ("bubble start", bubble, mi), ("bubble end", bubble, mo)):
        x = runs[0][0]
        print(label, "interpolated", x[-1] if label == "quartet end" else x[1] if "start" in label else x[-2], "critical mass", want)
    draw(low, pieces(after, "odd", real(0), modulus, [(0, 0, mq, 2.0831)]), "r")
    inner_pair = pieces([q for q in after if q[0] < mi], "odd", real(1), modulus, [(0, 0, mq, 2.0831), (0, 1, mi, 1)]) + pieces([q for q in after if q[0] > mo], "odd", real(1), modulus, [(0, 0, mo, 1)])
    draw(low, inner_pair, "r")
    draw(low, pieces(first, "even", real(0), modulus, [(0, 1, mf, 1)]), "r")
    for rank in (0, 1):
        draw(low, pieces(second, "odd", real(rank), modulus), "r", alpha=0.45)
    vertical("c", mf)
    top.plot([mq, mf], [0, 0], "o", ms=4, color=INK, clip_on=False, zorder=5)
    top.plot(1, 180, "o", ms=4.2, mfc="white", mec=GREEN, zorder=5, clip_on=False)
    top.set(xlim=(0.94, 1.545), ylim=(0, 205), yticks=range(0, 181, 45))
    low.set(ylim=(0.9, 900), yticks=[1, 10, 100], yticklabels=["1", "10", "100"])
    top.text(1.02, 184, "double, $\\lambda=-2.0774$", **note)
    top.text(mq - 0.02, 4, f"real at\n$m={mq:.4f}$", ha="right", va="bottom", **note)
    top.text(mf - 0.01, 198, f"fold at\n$m={mf:.4f}$", ha="right", va="top", **note)
    top.text(1.372, 116, "second sheet,\n1/5", ha="left", va="bottom", **note)
    low.text(1.5, 260, "second sheet", color=GRAY, ha="right", **note)
    zoom = top.inset_axes([0.085, 0.10, 0.27, 0.27])
    draw(zoom, bubble, sign_bubble)
    zoom.plot(*np.array([*computed, judged]).T, "o", ms=2.8, color=STYLE[sign_bubble]["color"])
    zoom.set(xlim=(1.318, 1.350), ylim=(0, 1.35 * max(bubble[0][1])), xticks=[round(mi, 4), round(mo, 4)], yticks=[0, 5])
    zoom.axvspan(mi, mo, color="#e9eef4", lw=0, zorder=-1)
    zoom.tick_params(labelsize=7, pad=2)
    zoom.set_title("elliptic bubble, 1/5", fontsize=8, pad=3)

    # (d) the even half of the doublet passes -1
    top, low = axes["d"]
    raw = whole("T43_dir2")
    p, pe = refine(raw, "odd"), refine(raw, "even", "+")
    mp_ = crit["T43_dir2_minus1"]
    band("d", mp_, 1.3)
    draw(top, pieces(pe, "even", pick("e"), angle, [(0, 0, mp_, 180)]), "+")
    negative = lambda pairs: next((q for q in pairs if q[0] == "r" and q[1] < 0), None)
    positive = lambda pairs: next((q for q in pairs if q[0] == "r" and q[1] > 0), None)
    draw(top, pieces(p, "odd", negative, angle), "r")
    draw(low, pieces(pe, "even", negative, modulus, [(0, 1, mp_, 1)]), "r")
    draw(low, pieces(p, "odd", negative, modulus), "r")
    draw(low, pieces(p, "odd", positive, modulus), "r")
    vertical("d", mp_)
    top.plot(mp_, 180, "o", ms=4, color=INK, zorder=5)
    low.plot(1, 2.0774, "o", ms=4.2, mfc="white", mec=INK, zorder=5)
    top.set(xlim=(0.96, 1.22), ylim=(100, 195), yticks=range(105, 181, 15))
    low.set(ylim=(0.9, 40), yticks=[1, 3, 10, 30], yticklabels=["1", "3", "10", "30"])
    top.text((0.96 + mp_) / 2, 187.5, "0/5", ha="center", **note)
    top.text((mp_ + 1.22) / 2, 187.5, "1/5", ha="center", **note)
    top.text(mp_ - 0.005, 168, f"$-1$ (period doubling)\n$m={mp_:.4f}$", ha="right", va="center", **note)
    low.text(1.0, 1.12, "$-2.0774$ (double)", ha="center", **note)
    low.text(1.188, 4.7, "$\\lambda<-1$", ha="center", **note)
    low.text(0.985, 11.5, "$\\lambda>1$", ha="center", **note)

    from matplotlib.ticker import NullFormatter, NullLocator
    for _, low in axes.values():
        low.yaxis.set_minor_formatter(NullFormatter())
        low.yaxis.set_minor_locator(NullLocator())
    handles = [Line2D([], [], lw=1.5, label=t, **STYLE[s]) for s, t in (("+", "elliptic, Krein sign $+$"), ("-", "elliptic, Krein sign $-$"), ("c", "complex quartet"), ("r", "real pair"))]
    fig.legend(handles=handles, loc="upper center", ncol=4, bbox_to_anchor=(0.53, 0.992), handlelength=2.6, columnspacing=2.2)
    save(fig, "fig2_bifurcation_T49_T43")


# ------------------------------------------------------------------------------------------------ figure 3

def camera(elev, azim):
    """Rows: page right, page up, towards the viewer."""
    e, a = np.radians([elev, azim])
    return np.array([[-np.sin(a), np.cos(a), 0], [-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)], [np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)]])


def by_arc_length(x, step=0.004):
    s = np.append(0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1)))
    grid = np.linspace(0, s[-1], int(s[-1] / step) + 1)
    return np.array([np.interp(grid, s, x[:, k]) for k in range(3)]).T


def best_view(curves):
    """Oblique view in which the eight brake positions stay clear of each other and of all paths."""
    ends = np.array([c[k] for c in curves for k in (0, -1)])
    # everything except the part of the own path next to the marker
    rest = [np.concatenate([d if j != n // 2 else (d[40:] if n % 2 == 0 else d[:-40]) for j, d in enumerate(curves)])[::4] for n in range(8)]

    def score(v):
        P = camera(*v)[:2].T
        e = ends @ P
        apart = min(np.linalg.norm(a - b) for k, a in enumerate(e) for b in e[:k])
        clear = min(np.linalg.norm(x @ P - a, axis=1).min() for a, x in zip(e, rest))
        # paths that run along each other on the page but not in space are hard to read
        n, i, j, gap, sine = crossings(pieces_of(curves), camera(*v))
        return min(apart / 2, clear) - 0.004 * np.sum(sine < 0.35) / 2
    return max(((e, a) for e in range(18, 42, 3) for a in range(274, 358, 4)), key=score)


CHUNK = 8


def pieces_of(curves):
    """[(body, first index, points)] of short pieces, one point of overlap."""
    return [(i, a, c[a:a + CHUNK + 1]) for i, c in enumerate(curves) for a in range(0, len(c) - 1, CHUNK)]


def crossings(parts, P, near=0.022, depth=0.03):
    """Pairs (i in front of j) of pieces that meet on the page but not in space, with the sine of their angle."""
    mid = np.array([q.mean(axis=0) for *_, q in parts]) @ P.T
    d = np.array([q[-1] - q[0] for *_, q in parts]) @ P.T
    u = d[:, :2] / np.linalg.norm(d[:, :2], axis=1)[:, None]
    gap = mid[:, None, 2] - mid[None, :, 2]
    close = np.linalg.norm(mid[:, None, :2] - mid[None, :, :2], axis=2) < near
    i, j = np.nonzero(close & (gap > depth))
    return len(parts), i, j, gap[i, j], np.abs(u[i, 0] * u[j, 1] - u[i, 1] * u[j, 0])


def figure3():
    data = read(HERE / "fig3_trajectories.json")
    titles = ["(a)  $T^{\\!*}\\!=49.56$, $D_4$, 3/5", "(b)  $T^{\\!*}\\!=43.32$, $D_{2d}$, 0/5", "(c)  $T^{\\!*}\\!=54.84$, $D_{2d}$, 3/5"]
    colors = [BLUE, RED, GREEN, PINK]
    fig = plt.figure(figsize=(WIDTH, 2.75))
    half = 0.78  # half-width of every panel in units of R: one scale for all three
    for k, (o, title) in enumerate(zip(data, titles)):
        x = np.array(o["positions_over_R"])
        curves = [by_arc_length(x[:, i]) for i in range(4)]
        view = best_view(curves)
        P = camera(*view)
        ax = fig.add_axes([0.004 + k * 0.333, 0.09, 0.326, 0.326 * WIDTH / 2.75])
        ax.set(xlim=(-half, half), ylim=(-half, half), aspect="equal")
        ax.axis("off")
        parts = pieces_of(curves)
        _, front, _, _, sine = crossings(parts, P)
        cut = set(front[sine > 0.35])  # a white edge only where a path really passes in front of another one
        order = sorted(range(len(parts)), key=lambda n: (parts[n][2] @ P[2]).mean())
        for z, n in enumerate(order):
            i, a, q = parts[n]
            q = curves[i][max(a - 1, 0):a + CHUNK + 2] @ P.T[:, :2]
            if n in cut:
                ax.plot(*(parts[n][2] @ P.T[:, :2]).T, color="white", lw=3.4, solid_capstyle="butt", zorder=2 + z * 1e-4)
            ax.plot(*q.T, color=colors[i], lw=1.15, solid_capstyle="round", zorder=2 + z * 1e-4 + 5e-5)
        for i, c in enumerate(curves):
            q = c @ P.T[:, :2]
            ax.plot(*q[0], "o", ms=5.6, mfc="white", mec=colors[i], mew=1.3, zorder=5)
            ax.plot(*q[-1], "s", ms=5.2, mfc=colors[i], mec="white", mew=0.5, zorder=5)
            away = q[0] - q[12]
            ax.text(*(q[0] + 0.085 * away / np.linalg.norm(away)), str(i + 1), fontsize=8.5, ha="center", va="center", zorder=6)
        corner = np.array([-0.70, -0.70])
        for axis, name in zip(np.eye(3), "xyz"):
            tip = 0.125 * axis @ P.T[:, :2]
            ax.annotate("", corner + tip, corner, arrowprops=dict(arrowstyle="-|>", lw=0.6, color=GRAY, mutation_scale=5, shrinkA=0, shrinkB=0))
            size = np.linalg.norm(tip)
            ax.text(*(corner + tip * (1 + 0.045 / size)), f"${name}$", fontsize=8, color=GRAY, ha="center", va="center")
        if k == 0:
            ax.plot([0.42, 0.67], [-0.72, -0.72], color=INK, lw=1)
            ax.text(0.545, -0.69, "$0.25\\,R$", fontsize=8, ha="center", va="bottom")
        fig.text(0.015 + k * 0.333, 0.935, title, fontsize=9.5)
        if k == 2:
            fig.text(0.049 + k * 0.333, 0.873, "addendum", fontsize=9.5)  # on its own line, far from the right edge
        assert max(np.abs(c @ P.T[:, :2]).max() for c in curves) < half - 0.09
        print(o["name"], "view (elevation, azimuth)", view)
    handles = [Line2D([], [], ls="", marker="o", ms=5.6, mfc="white", mec=INK, mew=1.1, label="at rest, $t=0$"), Line2D([], [], ls="", marker="s", ms=5, color=INK, label="at rest, $t=T/2$")]
    handles += [Line2D([], [], color=c, lw=1.5, label=f"body {i + 1}") for i, c in enumerate(colors)]
    fig.legend(handles=handles, loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.0), columnspacing=1.8, handletextpad=0.5)
    save(fig, "fig3_flagship_orbits")


if __name__ == "__main__":
    for k in sys.argv[1:] or "123":
        {"1": figure1, "2": figure2, "3": figure3}[k]()
