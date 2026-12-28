"""Enrichment plot: full-panel primary (A + D) + sensitivity (E) with 95% CIs."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

R = "results"
t = pd.read_csv(f"{R}/comparison_table_full.csv")
est = t[t["row_type"] == "estimate"].copy()

def get(model, annot):
    r = est[(est["model"] == model) & (est["annotation"] == annot)].iloc[0]
    return float(r["enrichment"]), float(r["enrich_se"]), float(r["enrich_CI_low"]), float(r["enrich_CI_high"])

main = [
    ("A: Evo2 (baseline-adj.)", *get("A_evo2_base", "evo2"), "#1b6ec2", True),
    ("A: Uniform (baseline-adj.)", *get("A_uniform_base", "uniform"), "#d95f02", True),
    ("A: PolyFun (baseline-adj.)", *get("A_polyfun_base", "polyfun"), "#757575", False),
    ("A: Permuted (baseline-adj.)", *get("A_permuted_base", "permuted"), "#757575", False),
    ("D joint: Evo2", *get("D_joint", "evo2"), "#1b6ec2", True),
    ("D joint: Uniform", *get("D_joint", "uniform"), "#d95f02", True),
]
sens = [
    ("E: Evo2 (baseline-adj., HM3 w.)", *get("E_evo2_base_hm3w", "evo2"), "#1b6ec2", True),
    ("E: Uniform (baseline-adj., HM3 w.)", *get("E_uniform_base_hm3w", "uniform"), "#d95f02", True),
    ("E joint: Evo2 (HM3 w.)", *get("E_joint_hm3w", "evo2"), "#1b6ec2", True),
    ("E joint: Uniform (HM3 w.)", *get("E_joint_hm3w", "uniform"), "#d95f02", True),
]

fig, axes = plt.subplots(2, 1, figsize=(11, 8.5), sharex=True,
                         gridspec_kw={"height_ratios": [3, 2], "hspace": 0.12})
fig.suptitle("T2D heritability enrichment: Evo2 vs uniform priors (full-panel S-LDSC, 22 chr, no HapMap3 restriction)",
             fontsize=12, fontweight="bold", y=0.97)

XLIM = (-10, 400)
for ax, rows, title in zip(axes,
                           [main, sens],
                           ["Primary: baseline-adjusted (A) and joint (D) models — full-panel weights",
                            "Sensitivity E: same models with HapMap3 regression weights (1,168,149 SNPs)"]):
    ax.set_title(title, fontsize=10.5, loc="left", pad=8)
    y = list(range(len(rows) - 1, -1, -1))
    for yi, (label, e, se, lo, hi, color, hl) in zip(y, rows):
        ax.errorbar([e], [yi], xerr=[[e - lo], [hi - e]], fmt="o",
                    color=color, ecolor=color, elinewidth=2 if hl else 1.5,
                    capsize=5, capthick=2 if hl else 1.5, markersize=8 if hl else 6,
                    markeredgewidth=1.5 if hl else 1, zorder=3)
        ax.text(hi + 7, yi, f"{e:.1f} [{lo:.1f}, {hi:.1f}]",
                va="center", ha="left", fontsize=8.5,
                fontweight="bold" if hl else "normal", color=color if hl else "#333333")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9)
    ax.axvline(1, color="black", linestyle="--", linewidth=1.2, alpha=0.7)
    ax.text(12, len(rows) - 1, "- - enrichment = 1 (no enrichment)", va="center", ha="left",
            fontsize=8, style="italic")
    ax.set_xlim(*XLIM)
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.tick_params(axis="x", labelsize=9)

axes[1].set_xlabel("Enrichment (95% CI = estimate ± 1.96 × jackknife SE)", fontsize=10)
fig.text(0.01, 0.02,
         ("Note: standalone single-annotation (B) models are tabulated separately (not plotted): "
          "without baseline-LD conditioning their enrichments are on a different scale "
          "(Evo2 3189.5, uniform 2589.6, PolyFun 2952.5, permuted 3041.4; SE = 0 by construction) "
          "and are not comparable to baseline-adjusted/joint estimates. "
          "Error bars are exact 200-block delete-jackknife 95% CIs; E-panel CIs use HapMap3 weights."),
         fontsize=7.5, color="#444444", ha="left", va="bottom", wrap=True,
         bbox=dict(boxstyle="square,pad=0.4", facecolor="#f5f5f5", edgecolor="#cccccc"))
plt.tight_layout(rect=[0, 0.07, 1, 0.93])
fig.savefig(f"{R}/enrichment_plot_full.png", dpi=200, bbox_inches="tight")
fig.savefig(f"{R}/enrichment_plot_full.svg", bbox_inches="tight")
print("wrote enrichment_plot_full.png/.svg")
for label, e, se, lo, hi, c, hl in main + sens:
    print(f"{label}: {e:.2f} [{lo:.2f}, {hi:.2f}]")
