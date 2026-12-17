#!/usr/bin/env python3
# ============================================================================
# 18_dma_review_figures.py
# Builds Figure 1 (multi-cycle forest, showing the six-cycle non-discovery
# pooled estimate alongside the all-cycle random-effects estimate) and Figure 5
# (sensitivity forest, showing the graded dietary/lifestyle adjustments and the
# seafood + protein + alcohol + arsenobetaine "acid test").
#
# Inputs are the survey-model results already computed in R (hard-coded here as
# the published point estimates / CIs so the figure is self-contained and
# reproducible without re-running the survey models).
# Output: figures/fig1_forest_multicycle.{png,pdf}
#         figures/fig3_sensitivity_forest.{png,pdf}
# ============================================================================
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

FIG = Path(__file__).resolve().parent / "figures"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, RED, AMBER, ORANGE = "#4472c4", "#c0392b", "#e8a33d", "#dd8452"

# ---------------------------------------------------------------------------
# Figure 1: multi-cycle forest
# ---------------------------------------------------------------------------
# label, beta, lo, hi, p
cycles = [
    ("2005-06 (n=1,439)", 0.074, -0.022, 0.170, "0.176"),
    ("2007-08 (n=1,520)", 0.165, 0.087, 0.243, "0.004"),
    ("2009-10 (n=1,710)", 0.081, -0.001, 0.163, "0.097"),
    ("2011-12 (n=1,438)", 0.096, 0.016, 0.176, "0.046"),
    ("2013-14 (n=1,610)", 0.154, 0.052, 0.256, "0.025"),
    ("2015-16 (n=1,491)", 0.096, -0.010, 0.202, "0.122"),
    ("2017-18 (n=1,359)", 0.225, 0.154, 0.296, "0.001"),
]
# pooled diamonds: label, beta, lo, hi, colour
pooled = [
    ("Non-discovery pooled (6 cyc)", 0.112, 0.076, 0.148, ORANGE),
    ("Pooled, all cycles (RE)", 0.131, 0.086, 0.176, RED),
]

fig, ax = plt.subplots(figsize=(11, 7))
n = len(cycles)
ys = list(range(n, 0, -1))
for (lab, b, lo, hi, p), y in zip(cycles, ys):
    ax.plot([lo, hi], [y, y], color=BLUE, lw=2, zorder=2)
    ax.plot(b, y, "s", color=BLUE, ms=11, zorder=3)
    ax.text(-0.165, y, lab, ha="right", va="center", fontsize=11, fontweight="bold")
    ax.text(0.40, y, f"{b:.3f} ({lo:.3f}, {hi:.3f})", ha="right", va="center",
            fontsize=11, family="monospace")
    ax.text(0.455, y, p, ha="right", va="center", fontsize=11, family="monospace")

ax.axhline(0.4, color="0.6", lw=0.8)
# pooled diamonds below the line
dy = -0.2
for i, (lab, b, lo, hi, col) in enumerate(pooled):
    y = dy - i * 0.9
    h = 0.22
    ax.fill([lo, b, hi, b], [y, y + h, y, y - h], color=col, zorder=3)
    ax.text(-0.165, y, lab, ha="right", va="center", fontsize=11, fontweight="bold")
    ax.text(0.40, y, f"{b:.3f} ({lo:.3f}, {hi:.3f})", ha="right", va="center",
            fontsize=11, family="monospace")

ax.axvline(0, color="0.4", ls="--", lw=1)
ax.set_xlim(-0.17, 0.46)
ax.set_ylim(dy - 0.9 - 0.6, n + 1.1)
ax.set_yticks([])
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_xlabel(r"$\beta$ (mg/dL per log-unit DMA)", fontsize=12, fontweight="bold")
ax.text(-0.165, n + 0.7, "Cycle (n)", ha="right", va="center", fontsize=12, fontweight="bold")
ax.text(0.40, n + 0.7, r"$\beta$ (95% CI)", ha="right", va="center", fontsize=12, fontweight="bold")
ax.text(0.455, n + 0.7, "p", ha="right", va="center", fontsize=12, fontweight="bold")
ax.set_title("Association between urinary DMA and serum uric acid\n"
             "across seven NHANES cycles (2005-2018)", fontsize=14, fontweight="bold")
ax.text(0.115, dy - 0.9 - 0.45,
        r"All-cycle pool I$^2$ = 47.7%; non-discovery pool I$^2$ = 0.0%",
        ha="center", va="center", fontsize=10, style="italic", color="0.35")
plt.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(FIG / f"fig1_forest_multicycle.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)
print("wrote fig1_forest_multicycle")

# ---------------------------------------------------------------------------
# Figure 5: sensitivity forest (saved as fig3_sensitivity_forest.* to match
# the existing asset that maps to manuscript "Figure 5")
# ---------------------------------------------------------------------------
# group, label, n, beta, lo, hi, p, colour
rows = [
    ("h", "Primary (pooled)  n=10,567", 0.124, 0.091, 0.158, "<0.0001", RED),
    ("s", "Dietary / lifestyle", None, None, None, "", None),
    ("d", "+ Seafood frequency  n=10,073", 0.113, 0.078, 0.148, "<0.0001", AMBER),
    ("d", "+ Any seafood (binary)  n=10,073", 0.118, 0.083, 0.153, "<0.0001", AMBER),
    ("d", "+ Dietary protein  n=10,028", 0.123, 0.088, 0.158, "<0.0001", AMBER),
    ("d", "+ Alcohol  n=10,028", 0.103, 0.068, 0.137, "<0.0001", AMBER),
    ("d", "+ Physical activity  n=9,118", 0.133, 0.097, 0.170, "<0.0001", AMBER),
    ("d", "+ Seafood+protein+alcohol  n=10,025", 0.097, 0.062, 0.133, "<0.0001", ORANGE),
    ("d", "+ ...+ arsenobetaine (acid test)  n=10,025", 0.070, 0.029, 0.111, "0.001", ORANGE),
    ("s", "Arsenic / dilution", None, None, None, "", None),
    ("a", "+ Arsenobetaine  n=10,567", 0.089, 0.048, 0.130, "<0.0001", AMBER),
    ("a", "+ Urinary creatinine  n=7,715", 0.090, 0.034, 0.146, "0.0022", AMBER),
    ("a", "+ eGFR  n=10,567", 0.121, 0.089, 0.154, "<0.0001", BLUE),
    ("s", "Metabolic / other", None, None, None, "", None),
    ("m", "+ HbA1c  n=10,551", 0.123, 0.090, 0.156, "<0.0001", BLUE),
    ("m", "+ Triglycerides  n=4,982", 0.121, 0.075, 0.167, "<0.0001", BLUE),
    ("m", "+ Hypertension  n=10,232", 0.131, 0.096, 0.166, "<0.0001", BLUE),
    ("m", "+ GGT  n=10,565", 0.112, 0.077, 0.146, "<0.0001", BLUE),
    ("m", "Exclude ULT users  n=10,440", 0.129, 0.095, 0.164, "<0.0001", BLUE),
    ("m", "Males only  n=5,180", 0.181, 0.126, 0.236, "<0.0001", BLUE),
    ("m", "Females only  n=5,387", 0.076, 0.035, 0.117, "0.0004", BLUE),
]
fig, ax = plt.subplots(figsize=(12, 9))
y = len(rows)
ytick = []
for grp, lab, b, lo, hi, p, col in rows:
    if grp == "s":
        ax.text(-0.055, y, lab, ha="left", va="center", fontsize=11,
                fontweight="bold", style="italic", color="0.3")
    else:
        ax.plot([lo, hi], [y, y], color=col, lw=2, zorder=2)
        ax.plot(b, y, "s", color=col, ms=10, zorder=3)
        ax.text(0.30, y, f"{b:.3f} ({lo:.3f}, {hi:.3f})", ha="right", va="center",
                fontsize=10.5, family="monospace")
        ax.text(0.345, y, p, ha="right", va="center", fontsize=10.5, family="monospace")
        ax.text(-0.055, y, lab, ha="left", va="center", fontsize=10.5)
    y -= 1

ax.axvline(0, color="0.4", ls="--", lw=1)
ax.axvline(0.124, color="0.75", ls="-", lw=0.8, zorder=1)
ax.set_xlim(-0.06, 0.345)
ax.set_ylim(0, len(rows) + 1.5)
ax.set_yticks([])
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_xlabel(r"$\beta$ (mg/dL per log-unit DMA)", fontsize=12, fontweight="bold")
ax.text(0.30, len(rows) + 0.8, r"$\beta$ (95% CI)", ha="right", va="center",
        fontsize=12, fontweight="bold")
ax.text(0.345, len(rows) + 0.8, "p", ha="right", va="center", fontsize=12, fontweight="bold")
ax.set_title("Sensitivity analyses: DMA-uric acid association\n"
             "across model specifications (pooled, cycle-adjusted)",
             fontsize=14, fontweight="bold")
plt.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(FIG / f"fig3_sensitivity_forest.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)
print("wrote fig3_sensitivity_forest")
