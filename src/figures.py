"""One figure: which ancestry group makes each variant "too common"?"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as c

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
SERIES = [("faf95_highest_other", "Highest other group", "#00b894", "D", 52),
          ("faf95_european", "European", "#f47230", "s", 56),
          ("faf95_african", "African/African American", "#257de0", "o", 74)]
FLOOR = 4e-7


def ancestry_figure(t, unsettled):
    d = t[t.clinvar_class.isin(unsettled) & (t.afr_ac > 0) & (t.frequency_evidence == "BS1")]
    d = d.sort_values(["bs1_needs_african_data", "faf95_african"]).reset_index(drop=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK})
    fig, ax = plt.subplots(figsize=(8.4, 0.34 * len(d) + 2.5), dpi=170)
    need = d.index[d.bs1_needs_african_data]
    if len(need):
        ax.axhspan(need.min() - 0.5, need.max() + 0.5, color="#257de0", alpha=0.10, lw=0)
    ax.axvline(c.BS1_AF, color=MUTED, lw=1.5, dashes=(6, 4), zorder=1)
    for col, name, colour, mark, size in SERIES:
        x = d[col].clip(lower=FLOOR)
        ax.scatter(x, d.index, s=size, marker=mark, color=colour, edgecolor="white",
                   linewidth=1.3, label=name, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(FLOOR * 0.65, 1.2e-2)
    ax.set_ylim(-0.7, len(d) - 0.3)
    ax.set_xticks([FLOOR, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2],
                  ["0", "1 in 1M", "1 in 100K", "1 in 10K", "1 in 1,000", "1 in 100"])
    ax.minorticks_off()
    ax.set_yticks(d.index, d.hgvsp.str.replace("p.", "", regex=False))
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelcolor=INK)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.text(c.BS1_AF, len(d) - 0.25, "Too common for HNA, 1 in 10K", ha="center", va="bottom",
            color=MUTED, fontsize=9)
    ax.set_xlabel("Filtering allele frequency (95% lower bound), gnomAD v4.1", color=MUTED, labelpad=8)
    h, l = ax.get_legend_handles_labels()
    fig.legend(h[::-1], l[::-1], loc="lower center", ncol=3, frameon=False, fontsize=9.5)
    fig.suptitle(f"{len(need)} SEPTIN9 variants look too common only when African data are counted",
                 x=0.02, y=0.985, ha="left", fontsize=12.5, fontweight="bold")
    fig.text(0.02, 0.985 - 0.36 / fig.get_figheight(),
             "Variants ClinVar lists as uncertain or conflicting, seen in African-ancestry people. Shaded: only African data cross the line.",
             ha="left", va="top", color=MUTED, fontsize=8.8)
    fig.subplots_adjust(left=0.15, right=0.97, top=1 - 1.05 / fig.get_figheight(),
                        bottom=1.0 / fig.get_figheight())
    fig.savefig(c.FIGURES / "ancestry_frequency.png", facecolor="white")
    plt.close(fig)
