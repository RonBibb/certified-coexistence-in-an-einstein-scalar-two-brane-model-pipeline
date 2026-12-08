"""Recreate two article figures from archived outputs without evolving a field."""
from __future__ import annotations

import io
import json
import tarfile
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
NAVY = "#1e4d73"
ORANGE = "#ad541d"
GREY = "#575d64"
TEAL = "#237262"
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42,
                     "savefig.bbox": "tight", "savefig.pad_inches": 0.03})


def fixed_action_roots(records):
    windows = json.loads(records.read("pairs/results/AUDIT_X1.json"))
    roots = json.loads(records.read("pairs/results/AUDIT_X3.json"))
    fig, ax = plt.subplots(figsize=(3.55, 2.65), layout="constrained")
    labels = ["E0  Reference", "E1  Low bulk mass", "E2  High bulk mass",
              "E3  Low mass + wall", "E4  High mass + wall", "E5  Eight changes"]
    for i, case in enumerate(windows):
        left = np.mean(roots[case + "_root_left"]["A"])
        right = np.mean(roots[case + "_root_right"]["A"])
        low, high = windows[case]["Astar_bracket_decimal"]
        ax.plot([left, right], [i, i], color="#a2a7ad", lw=1.25, zorder=1)
        ax.scatter(left, i, marker="o", s=27, color=NAVY, zorder=3, label="Index 0" if i == 0 else None)
        ax.scatter(right, i, marker="s", s=25, color=ORANGE, zorder=3, label="Index 1" if i == 0 else None)
        ax.plot([low, high], [i, i], lw=2.4, color=GREY)
        ax.plot(np.mean([low, high]), i, "|", ms=8.3, mew=1.4, color=GREY, label="Fold" if i == 0 else None)
    ax.set_yticks(np.arange(6), labels, fontsize=7.4)
    ax.set_ylim(5.42, -0.42)
    ax.set_xlim(.097595, .098105)
    ax.set_xticks([.0976, .0978, .0980, .0981])
    ax.tick_params(axis="x", labelsize=7.5)
    ax.set_xlabel(r"Lower-wall launch  $A=\Phi(0)$")
    ax.grid(axis="x", color="#d6d9da", lw=.5)
    ax.legend(ncol=3, loc="lower right", bbox_to_anchor=(1.02,1.0),
              frameon=False, handlelength=.8, columnspacing=.9, fontsize=7.5)
    fig.savefig(OUT / "fixed_action_roots.pdf")
    plt.close(fig)


def homogeneous_evolution(records):
    target = json.loads(records.read("history/scalar_seeds/TARGETS_BACKGROUND_E1.json"))["backgrounds"]
    a_u, a_s = (target[k]["A"] for k in ("unstable", "stable"))
    with tarfile.open(fileobj=io.BytesIO(records.read("evolution/stage2/runs.tar.gz")), mode="r:gz") as archive:
        rows = {}
        for seed in ("Wd", "Md", "C0"):
            filename = f"runs/run_N80_common_{seed}.csv"
            with archive.extractfile(filename) as stream:
                rows[seed] = np.genfromtxt(stream, delimiter=",", names=True, usecols=("t", "Phi_a"))
    fig, (ax, late) = plt.subplots(2, 1, figsize=(3.55,3.25), layout="constrained")
    for key, label, color, style in (("Wd", "Lower-wall seed W", NAVY, "-"),
                                    ("Md", "Two-wall seed M", ORANGE, "--"),
                                    ("C0", "Matched control", GREY, ":")):
        t, phi = rows[key]["t"], rows[key]["Phi_a"]
        ax.plot(t, (a_u - phi)/(a_u-a_s), label=label, color=color, ls=style, lw=1.45)
        if key != "C0":
            late.plot(t[t>=5000], np.abs(phi[t>=5000]-a_s), color=color, ls=style, lw=1.45)
    ax.set_title("(a)", loc="left", fontweight="bold", fontsize=8.5)
    late.set_title("(b)", loc="left", fontweight="bold", fontsize=8.5)
    ax.axhline(1, color=TEAL, zorder=-1, lw=.7)
    ax.set_ylabel("Fraction traversed")
    ax.set_xlabel("Strip time")
    ax.set_ylim(-.18,1.08)
    ax.set_xlim(0,6800)
    ax.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.legend(fontsize=6.8, loc="upper left", frameon=False, handlelength=1.75)
    late.set_yscale("log")
    late.set_xlim(5000,6800)
    late.set_xlabel("Strip time")
    late.set_ylabel(r"$|\Phi_a-\Phi_{a,\mathrm{s}}|$")
    late.set_xticks([5000,5600,6200,6800])
    late.grid(axis="y", color="#dddddd", lw=.5)
    fig.savefig(OUT / "homogeneous_evolution.pdf")
    plt.close(fig)


if __name__ == "__main__":
    with ZipFile(ROOT / "data" / "extended_evidence.zip") as records:
        fixed_action_roots(records)
        homogeneous_evolution(records)
