"""Render the six fixed pilot cells at a=0.80; no fitting or simulation.

Run python3 checks/pilot.py from the manuscript folder. The only input is
the unchanged pilot_summary.csv beside this script. Outputs pilot.pdf.
"""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent
VOLUMES = (400, 1600, 6400)
PANELS = (("early", "Early passage"), ("p02", "At least 2%"),
          ("p05", "At least 5%"), ("p10", "At least 10%"))
ARMS = (("MM", "M/M", "o", "0.09", "0.09", -0.115),
        ("MD", "M/D", "s", "white", "0.24", 0.115))


def render():
    with (HERE / "pilot_summary.csv").open(newline="", encoding="utf-8-sig") as fp:
        selected = [r for r in csv.DictReader(fp) if
                    r["profile"] == "unequal" and float(r["a"]) == .8]
    rows = {(r["arm"], int(r["V"])): r for r in selected}
    if len(selected) != 6 or set(rows) != {(a[0], v) for a in ARMS for v in VOLUMES}:
        raise ValueError("Expected both routing arms at all three frozen volumes.")
    if any(int(r["n"]) != 500 or int(r["censored"]) != 0 for r in selected):
        raise ValueError("Unexpected replication or censoring counts.")
    mpl.rcParams.update({"font.family": "DejaVu Serif", "font.size": 8,
                         "pdf.fonttype": 42, "mathtext.fontset": "dejavuserif",
                         "text.color": "0.09", "axes.labelcolor": "0.12",
                         "xtick.color": "0.16", "ytick.color": "0.16"})
    fig, axes = plt.subplots(1, 4, sharey=True, figsize=(6.35, 2.32))
    fig.subplots_adjust(left=.093, right=.994, bottom=.225, top=.762, wspace=.135)
    for ax, (column, title) in zip(axes, PANELS):
        ax.set_title(title, weight="bold", fontsize=8.6, pad=4)
        ax.set_xlim(-.51, 2.51)
        ax.set_xticks(range(3), [str(v) for v in VOLUMES])
        ax.set_ylim(0, .55)
        ax.set_yticks([0, .1, .2, .3, .4, .5])
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.tick_params(length=0, labelsize=7.7, pad=4)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="0.84", lw=.5)
        for side in ("left", "right", "top"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("0.46")
        ax.spines["bottom"].set_linewidth(.6)
        for key, _, marker, face, edge, dx in ARMS:
            for i, volume in enumerate(VOLUMES):
                cell = rows[key, volume]
                # Plot the saved limits directly, including the interval at zero.
                value, lo, hi = [float(cell[column + suffix])
                                 for suffix in ("", "_lo", "_hi")]
                if not (0 <= lo <= value <= hi <= .55):
                    raise ValueError("Pilot interval outside the chart range.")
                x = i + dx
                ax.vlines(x, lo, hi, colors=edge, lw=.85)
                ax.hlines((lo, hi), x - .073, x + .073, colors=edge, lw=.85)
                ax.plot(x, value, marker=marker, ms=4.35, markerfacecolor=face,
                        markeredgecolor=edge, markeredgewidth=1.0, ls="none",
                        clip_on=False, zorder=4)
    axes[0].set_ylabel("Histories", fontsize=8.4, labelpad=4)
    handles = [Line2D([], [], label=label, marker=marker, ms=4.6, ls="none",
                      markerfacecolor=face, markeredgecolor=edge)
               for _, label, marker, face, edge, _ in ARMS]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.543, 1.025),
               frameon=False, ncol=2, handletextpad=.35, handlelength=1.1,
               columnspacing=2.0, fontsize=8.3)
    fig.text(.543, .022, r"Regional volume $V$", ha="center", fontsize=8.8)
    fig.savefig(HERE.parent / "pilot.pdf", metadata={"CreationDate": None,
                "Title": "Frozen pilot at mean target density 0.80"})
    plt.close(fig)


if __name__ == "__main__":
    render()
