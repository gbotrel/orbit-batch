#!/usr/bin/env python3
"""Generate publication-grade preprocessing tradeoff figure (fig_preprocessing.pdf) matching make_figures.py style."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.85,
    "grid.linewidth": 0.45,
    "lines.linewidth": 1.8,
})

C_GGM   = "#C0392B"   # crimson
C_OURS  = "#1F4E79"   # deep navy
C_TEAL  = "#0E8A7D"   # teal
C_PLUM  = "#6C3483"   # plum
C_HELL  = "#B9770E"   # warm ochre

fig, ax = plt.subplots(figsize=(6.4, 3.8))

# 1. Bounded-offline GGM lower bound: T_on >= min(r^{1/2}, r/P)
x_ggm = np.array([0.0, 0.5, 1.0])
y_ggm = np.array([0.5, 0.5, 0.0])
ax.plot(x_ggm, y_ggm, color=C_GGM, linestyle="--", linewidth=1.8,
        label=r"Bounded-offline GGM lower bound ($P T_{\mathrm{online}} + T_{\mathrm{online}}^2 = \Omega(r)$)", zorder=4)

# 2. Our unconditional preprocessing tradeoff: P = S = r^a, T_on = r^{(1-a)/2} for a in [1/3, 1)
x_ours = np.linspace(1/3, 0.985, 200)
y_ours = 0.5 * (1.0 - x_ours)
ax.plot(x_ours, y_ours, color=C_OURS, linestyle="-", linewidth=2.2,
        label=r"This work, Thm.~\ref{thm:preprocessing} ($P = S$, $P T_{\mathrm{online}}^2 = \widetilde{O}(r)$)" if False else
              r"This work: unconditional $P T_{\mathrm{online}}^2 = \widetilde{O}(r)$ ($P = \widetilde{O}(S)$)", zorder=5)

# Shade the unconditional GGM-separation region between our curve and GGM
x_fill = np.linspace(1/3, 0.985, 200)
y_ggm_fill = np.minimum(0.5, 1.0 - x_fill)
y_ours_fill = 0.5 * (1.0 - x_fill)
ax.fill_between(x_fill, y_ours_fill, y_ggm_fill, color=C_OURS, alpha=0.10, zorder=1)
ax.text(0.595, 0.315, "Unconditional\nGGM separation", fontsize=7.8,
        color=C_OURS, ha="center", va="center", style="italic")

# 3. DLOG Hellman / DP tables line at log_r P = 1 (heuristic S T^2 = r, P = Omega(r))
ax.plot([1.0, 1.0], [0.02, 0.50], color=C_HELL, linestyle=":", linewidth=2.0, zorder=3,
        label=r"DLOG Hellman / DP tables ($P = \Omega(r)$, heuristic $S T_{\mathrm{online}}^2 = \widetilde{O}(r)$)")

# Key milestone points
ax.scatter([0.0], [0.5], color=C_GGM, marker="s", s=46, zorder=6)
ax.annotate(r"Pollard $\rho$ $(0, \frac{1}{2})$",
            xy=(0.0, 0.5), xytext=(0.045, 0.535),
            fontsize=8.0, color=C_GGM)

ax.scatter([1/3], [1/3], color=C_PLUM, marker="D", s=52, edgecolor="white", linewidth=0.6, zorder=7)
ax.annotate(r"Cold single-target" + "\n" + r"$(\frac{1}{3}, \frac{1}{3})$",
            xy=(1/3, 1/3), xytext=(0.11, 0.275),
            fontsize=8.0, fontweight="bold", color=C_PLUM,
            arrowprops=dict(arrowstyle="->", color=C_PLUM, lw=1.0, connectionstyle="arc3,rad=-0.12"),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_PLUM, lw=0.6, alpha=0.95))

ax.scatter([0.5], [0.25], color=C_TEAL, marker="o", s=64, edgecolor="white", linewidth=0.8, zorder=8)
ax.annotate(r"Zero-smoothness BLS12 / BN / BLS24" + "\n" + r"$P = \widetilde{O}(r^{1/2}),\, S = r^{1/2},\, T_{\mathrm{online}} = \widetilde{O}(r^{1/4})$",
            xy=(0.5, 0.25), xytext=(0.07, 0.082),
            fontsize=7.9, fontweight="bold", color=C_TEAL,
            arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.1, connectionstyle="arc3,rad=0.14"),
            bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=C_TEAL, lw=0.7, alpha=0.96))

ax.scatter([1.0], [0.25], color=C_HELL, marker="^", s=58, edgecolor="white", linewidth=0.6, zorder=7)
ax.annotate(r"Hellman ($S = r^{1/2}$)" + "\n" + r"$(1, \frac{1}{4})$",
            xy=(1.0, 0.25), xytext=(0.76, 0.385),
            fontsize=7.8, color=C_HELL, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=C_HELL, lw=0.95, connectionstyle="arc3,rad=-0.15"),
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=C_HELL, lw=0.6, alpha=0.94))

# Double-headed arrows showing the two gaps at (1/2, 1/4)
ax.annotate("", xy=(0.5, 0.493), xytext=(0.5, 0.260),
            arrowprops=dict(arrowstyle="<->", color=C_GGM, lw=1.15, ls="-"), zorder=6)
ax.text(0.483, 0.395, r"$r^{1/4}$ online" + "\n" + r"gain vs. GGM",
        fontsize=7.6, color=C_GGM, ha="right", va="center", fontweight="bold")

ax.annotate("", xy=(0.988, 0.25), xytext=(0.514, 0.25),
            arrowprops=dict(arrowstyle="<->", color=C_HELL, lw=1.15, ls="-"), zorder=6)
ax.text(0.845, 0.268, r"$r^{1/2}$ offline gain" + "\n" + r"vs. Hellman",
        fontsize=7.6, color=C_HELL, ha="center", va="bottom", fontweight="bold")

# Clean axes formatting
ax.set_xlim(-0.03, 1.06)
ax.set_ylim(-0.01, 0.59)
ax.set_xticks([0, 1/3, 1/2, 3/4, 1])
ax.set_xticklabels([r"$0$", r"$1/3$", r"$1/2$", r"$3/4$", r"$1$"])
ax.set_yticks([0, 1/4, 1/3, 1/2])
ax.set_yticklabels([r"$0$", r"$1/4$", r"$1/3$", r"$1/2$"])
ax.set_xlabel(r"Offline preprocessing time exponent $\log_r P$")
ax.set_ylabel(r"Online time exponent $\log_r T_{\mathrm{online}}$")
ax.grid(True, alpha=0.32)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=1,
          frameon=True, framealpha=0.94, edgecolor="#CCCCCC", borderpad=0.35, labelspacing=0.25)

fig.tight_layout()
pdf_out = HERE / "fig_preprocessing.pdf"
png_out = HERE / "fig_preprocessing.png"
fig.savefig(pdf_out, bbox_inches="tight")
fig.savefig(png_out, dpi=200, bbox_inches="tight")
print(f"Wrote {pdf_out} ({pdf_out.stat().st_size} B) and {png_out}")
