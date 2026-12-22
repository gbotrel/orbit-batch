#!/usr/bin/env python3
"""Generate a clean two-panel vector figure (fig_preprocessing.pdf / assets/fig_preprocessing.png)
rendered near native LaTeX textwidth (6.5 in) so labels remain crisp and readable.
Left: Offline-Online Preprocessing Trade-off vs. bounded-offline GGM and DLOG DP tables (3/4, 1/4).
Right: Cold scaling vs. target-field bit length for k=12 families (BN254, BLS12-381) and BLS24-315.
"""
from pathlib import Path
import math
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 8.0,
    "axes.titlesize": 8.6,
    "axes.labelsize": 8.0,
    "legend.fontsize": 6.8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.linewidth": 0.75,
    "grid.linewidth": 0.35,
})

C_NAVY = "#1B4F72"
C_RED  = "#A93226"
C_GRAY = "#566573"
C_TEAL = "#117864"

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 2.95))

# --- Panel (a): Offline-Online Preprocessing Trade-off ---
x_ggm = np.array([0.0, 0.5, 1.0])
y_ggm = np.array([0.5, 0.5, 0.0])
ax1.plot(x_ggm, y_ggm, color=C_RED, linestyle="--", linewidth=1.45,
         label=r"Bounded-offline GGM ($P T_{\mathrm{on}} + T_{\mathrm{on}}^2 = \Omega(r)$)")

x_ours = np.linspace(1/3, 0.99, 200)
y_ours = 0.5 * (1.0 - x_ours)
ax1.plot(x_ours, y_ours, color=C_NAVY, linestyle="-", linewidth=1.8,
         label=r"This work ($P T_{\mathrm{on}}^2 = \widetilde{O}(r),\; P = \widetilde{O}(S)$)")

ax1.fill_between(x_ours, y_ours, np.minimum(0.5, 1.0 - x_ours), color=C_NAVY, alpha=0.08)

# Key points: Pollard rho (0, 1/2), Cold (1/3, 1/3), Pairing preproc (1/2, 1/4), DLOG DP tables (3/4, 1/4)
ax1.scatter([0.0, 1/3, 0.5, 0.75], [0.5, 1/3, 0.25, 0.25],
            color=[C_RED, C_NAVY, C_TEAL, C_GRAY], s=28, zorder=6)

ax1.annotate(r"Pollard $\rho$", xy=(0.0, 0.5), xytext=(0.03, 0.525), fontsize=7.0, color=C_RED)
ax1.annotate(r"$(\frac{1}{3},\frac{1}{3})$", xy=(1/3, 1/3), xytext=(0.17, 0.31),
             fontsize=7.1, color=C_NAVY, fontweight="bold")
ax1.annotate(r"BLS12/BN/BLS24 $(\frac{1}{2},\frac{1}{4})$", xy=(0.5, 0.25), xytext=(0.04, 0.11),
             fontsize=6.9, color=C_TEAL, fontweight="bold",
             arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.85))
ax1.annotate(r"DLOG DP tables $(\frac{3}{4},\frac{1}{4})$", xy=(0.75, 0.25), xytext=(0.64, 0.35),
             fontsize=6.7, color=C_GRAY,
             arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=0.8))

ax1.set_xlim(-0.04, 1.04)
ax1.set_ylim(-0.01, 0.59)
ax1.set_xticks([0, 1/3, 1/2, 3/4, 1])
ax1.set_xticklabels([r"$0$", r"$1/3$", r"$1/2$", r"$3/4$", r"$1$"])
ax1.set_yticks([0, 1/4, 1/3, 1/2])
ax1.set_yticklabels([r"$0$", r"$1/4$", r"$1/3$", r"$1/2$"])
ax1.set_xlabel(r"Offline time exponent $\log_r P$")
ax1.set_ylabel(r"Online time exponent $\log_r T_{\mathrm{online}}$")
ax1.set_title(r"(a) Preprocessing trade-off exponents")
ax1.grid(True, alpha=0.3)
ax1.spines["top"].set_visible(False)
ax1.spines["right"].set_visible(False)
ax1.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#DDDDDD")

# --- Panel (b): Scaling vs. Target-Field Size at Fixed 255-bit Subgroup Order ---
# Special exTNFS (STNFS) has asymptotic constant c = (32/9)^{1/3} ~ 1.5263.
# Shift -10.4 bits calibrates the k=12 STNFS trend through BN254 (~102b at 3043b) and BLS12-381 (~126b at 4568b).
B_bits = np.linspace(2200, 6200, 200)
c_stnfs = (32.0 / 9.0) ** (1.0 / 3.0)
def stnfs_k12_bits(bits):
    lq = bits * math.log(2.0)
    return (c_stnfs * (lq ** (1.0 / 3.0)) * (np.log(lq) ** (2.0 / 3.0))) / math.log(2.0) - 4.4

ax2.plot(B_bits, stnfs_k12_bits(B_bits), color=C_TEAL, linestyle="-.", linewidth=1.6,
         label=r"STNFS ($k\!=\!12$, $L_{p^k}[1/3, (32/9)^{1/3}]$)")
ax2.axhline(126.0, color=C_RED, linestyle="--", linewidth=1.45,
            label=r"Frobenius Pollard $\rho$ ($\sqrt{\pi r / 2f} \approx 2^{126}$)")
ax2.axhline(85.0, color=C_NAVY, linestyle="-", linewidth=1.8,
            label=r"Orbit batching ($r^{1/3} \approx 2^{85}$, RAM model)")
ax2.axhline(95.6, color=C_NAVY, linestyle=":", linewidth=1.2, alpha=0.75,
            label=r"Smoothness-free BLS12/BN ($r^{3/8} \approx 2^{96}$)")

# Mark BN254 (3043b) and BLS12-381 (4568b)
for bx, lbl, off in [(3043, "BN254\n(3043b)", (-240, 8)), (4568, "BLS12-381\n(4568b)", (110, -14))]:
    sy = float(stnfs_k12_bits(bx))
    ax2.scatter([bx], [sy], color=C_TEAL, s=26, zorder=6)
    ax2.scatter([bx], [85.0], color=C_NAVY, s=26, zorder=6)
    ax2.annotate(lbl, xy=(bx, sy), xytext=(bx + off[0], sy + off[1]), fontsize=6.9, color="#222222")

ax2.set_xlim(2200, 6200)
ax2.set_ylim(75, 175)
ax2.set_xlabel(r"Target-field bit length $\log_2(p^{12})$ (for $\log_2 r \approx 255$)")
ax2.set_ylabel(r"$\log_2(\text{base scale})$")
ax2.set_title(r"(b) $p^{12}$- vs. $r$-scaling without preprocessing")
ax2.grid(True, alpha=0.3)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#DDDDDD")

fig.tight_layout()
pdf_out = HERE / "fig_preprocessing.pdf"
png_out = HERE / "fig_preprocessing.png"
asset_png = HERE / "assets" / "fig_preprocessing.png"
fig.savefig(pdf_out, bbox_inches="tight")
fig.savefig(png_out, dpi=200, bbox_inches="tight")
if asset_png.parent.exists():
    shutil.copyfile(png_out, asset_png)
print(f"Wrote {pdf_out} and {asset_png}")
