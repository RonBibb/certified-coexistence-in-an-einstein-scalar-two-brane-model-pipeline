"""Render Figure 4 from frozen interval records and the stated local inequalities."""
from fractions import Fraction
import json
from pathlib import Path
from zipfile import ZipFile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "data" / "PAIR_FOLD_CONNECTION_REVIEW.zip"
BLUE, RED, GREY = "#12627d", "#a5442f", "#4d5361"


def midpoint(interval):
    return float(sum(map(Fraction, interval["exact"])) / 2)


def main():
    with ZipFile(ARCHIVE) as archive:
        accepted = json.loads(archive.read("native/ACCEPTED_CONNECTION_RESULT.json"))
        audit = json.loads(archive.read("native/CONNECTION_AUDIT.json"))
    plt.rcParams.update({"font.family":"DejaVu Serif", "font.size":10.8, "axes.titlesize":11,
                         "axes.spines.top":False, "axes.spines.right":False,
                         "pdf.fonttype":42, "axes.formatter.useoffset":False})
    fig, (ax, action, mass) = plt.subplots(3, 1, figsize=(6.30, 6.55),
                                          gridspec_kw={"height_ratios":[1.58, 0.70, 1.25]})
    fig.subplots_adjust(left=.166, right=.938, top=.951, bottom=.08, hspace=1.12)
    for row in accepted["rows"]:
        a, b = map(lambda t: float(Fraction(t)), row["A_exact"])
        lo, hi = map(lambda t: float(Fraction(t)), row["R"]["exact"])
        color = BLUE if lo > 0 else RED if hi < 0 else GREY
        ax.add_patch(Rectangle((a,lo), b-a, hi-lo, facecolor=color, edgecolor=color, linewidth=.64, alpha=.72))
    ax.axhline(0, linewidth=.7, color=GREY)
    markers = [(midpoint(audit["pair_identification"][0]["A"]), BLUE, "Stable root"),
               (midpoint(audit["fold_A"]), GREY, "Fold"),
               (midpoint(audit["pair_identification"][1]["A"]), RED, "Unstable root")]
    for x, color, label in markers:
        ax.axvline(x, linewidth=.8, ls="--", color=color)
        ax.text(x, .32, label, ha="center", va="bottom", color=color)
    ax.set(xlim=(.097596,.098104), ylim=(-.41,.415), xlabel=r"Lower-wall launch $A$",
           ylabel=r"Residual $R(0,A)$", xticks=[.0976,.0977,.0978,.0979,.0980,.0981], yticks=[-.4,-.2,0,.2])
    ax.set_title("(a) Residual bounds over 80 whole launch intervals",loc="left", pad=8)
    fold = midpoint(audit["fold_v"])
    displacement = lambda x: (x - fold) * 1e5
    pair, upper = displacement(-.0303), displacement(-.030298)
    action.plot([0,upper],[.49,.49],lw=7, color="#86b6a9",solid_capstyle="butt",zorder=1)
    action.plot([0],[.49], marker="o", ms=6, markerfacecolor="white", markeredgecolor=GREY)
    action.plot([upper],[.49], marker="o", ms=5, color="#31634e")
    action.plot([pair],[.49], marker="D", ms=5, color=RED)
    action.annotate("Rational pair", xy=(pair,.49), xytext=(2.75,.84), ha="center", color=RED,
                    arrowprops={"arrowstyle":"-", "color":RED,"lw":.8})
    action.annotate("Fold / local mass law", xy=(0,.49), xytext=(.85,.84), ha="center", color=GREY,
                    arrowprops={"arrowstyle":"-", "color":GREY,"lw":.8})
    action.set(xlim=(-.08,4.07),ylim=(.34,1.10),yticks=[],
               xlabel=r"Action displacement from fold ($10^{-5}$)", xticks=[0,1,2,3,4])
    action.spines["left"].set_visible(False)
    action.set_title("(b) Actions with two intersections on the curve",loc="left",pad=8)
    x = np.linspace(0,2.15,350)
    low, high = [coef*np.sqrt(x*1e-8)*1e6 for coef in (.0238,.0379)]
    for sign,color in [(1,BLUE),(-1,RED)]:
        mass.fill_between(x,sign*low,sign*high,color=color,alpha=.2)
        mass.plot(x,sign*low,color=color,linewidth=1.15)
        mass.plot(x,sign*high,color=color,linewidth=1.15)
    mass.axhline(0, color=GREY, lw=.7)
    mass.text(.57,3.85,"Stable",ha="left",va="bottom",color=BLUE)
    mass.text(.50,-3.7,"Unstable",ha="left",va="top",color=RED)
    mass.set(xlim=(0,2.15),ylim=(-6.3,6.3),yticks=[-5,0,5],xticks=[0,.5,1,1.5,2],
             xlabel=r"Action displacement $v-v_*$ ($10^{-8}$)",ylabel=r"Mass squared $\mu_1$ ($10^{-6}$)")
    mass.set_title("(c) Finite spectral bounds near the fold",loc="left",pad=8)
    for ext in ("pdf","png"):
        fig.savefig(ROOT/"figures"/("fold_envelopes."+ext),dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
