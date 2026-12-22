#!/usr/bin/env python3
"""Generate a clean, minimalist 3-stage orbit-batching schematic (fig_pipeline.pdf / assets/fig_pipeline.png)."""
from pathlib import Path
import shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "cm",
})

fig, ax = plt.subplots(figsize=(9.2, 2.35))
ax.set_xlim(0, 9.2)
ax.set_ylim(0, 2.35)
ax.axis("off")

BORDER = "#2C3E50"
BG_BOX = "#FFFFFF"
ACCENT = "#1B4F72"

def draw_panel(x, y, w, h, header, lines):
    outer = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.03,rounding_size=0.06",
                           linewidth=1.0, edgecolor=BORDER, facecolor=BG_BOX, zorder=2)
    ax.add_patch(outer)
    hh = 0.38
    ax.plot([x - 0.02, x + w + 0.02], [y + h - hh, y + h - hh],
            color=BORDER, linewidth=0.75, zorder=4)
    ax.text(x + w / 2, y + h - hh / 2 + 0.01, header,
            ha="center", va="center", fontsize=9.2, fontweight="bold", color="#111111", zorder=5)
    cy = y + h - hh - 0.17
    for txt, dy, fs, col in lines:
        ax.text(x + w / 2, cy, txt, ha="center", va="top", fontsize=fs, color=col, zorder=5)
        cy -= dy

draw_panel(
    0.08, 0.10, 2.74, 2.14,
    "1. Orbit Invariant ($|H| = d$)",
    [
        ("Frobenius-aligned Gaussian period:", 0.25, 8.4, "#222222"),
        ("$T_H(a) := \\sum_{h \\in H} g^{ah} \\in \\mathbb{F}_p$", 0.45, 9.8, ACCENT),
        ("$H$-invariant: $T_H(ah) = T_H(a)$", 0.27, 8.3, "#333333"),
        ("Wild list ($g^x$) vs. Tame list ($g$):", 0.25, 8.2, "#222222"),
        ("Tests $M_A M_B d \\asymp r$ linear relations", 0.22, 8.4, "#111111"),
    ]
)

draw_panel(
    3.16, 0.10, 2.94, 2.14,
    "2. Rational-Series Batching",
    [
        ("Along progression $a + i\\beta$:", 0.25, 8.4, "#222222"),
        ("$\\sum_{i \\geq 0} T_H(a\\!+\\!i\\beta)X^i = \\frac{N_{a,\\beta}(X)}{D_\\beta(X)}$", 0.50, 9.6, ACCENT),
        ("Degree-$d$ subproduct tree over $\\mathbb{F}_p$", 0.27, 8.3, "#333333"),
        ("Newton inverse + cyclic streaming:", 0.25, 8.2, "#222222"),
        ("All $M$ values in $\\widetilde{O}(d + M)$ ops", 0.22, 8.4, "#111111"),
    ]
)

draw_panel(
    6.44, 0.10, 2.68, 2.14,
    "3. Collision & $H$-Recovery",
    [
        ("Match $A_i = B_j$ by sort or lookup", 0.28, 8.3, "#222222"),
        ("Isolate candidate orbit element:", 0.25, 8.3, "#222222"),
        ("$Y = (z g^{\\alpha+i\\beta})^{b_j^{-1}\\;\\mathrm{mod}\\;r} \\in g^H$", 0.44, 9.2, ACCENT),
        ("Recover $h \\in H$ via Frobenius BSGS", 0.28, 8.2, "#333333"),
        ("Return $x \\equiv h b_j - \\alpha - i\\beta \\;(\\mathrm{mod}\\;r)$", 0.22, 8.4, ACCENT),
    ]
)

for x1, x2 in [(2.85, 3.13), (6.13, 6.41)]:
    arr = FancyArrowPatch((x1, 1.17), (x2, 1.17),
                          arrowstyle="-|>,head_length=5.5,head_width=3.5",
                          color=BORDER, linewidth=1.25, zorder=6)
    ax.add_patch(arr)

pdf_out = HERE / "fig_pipeline.pdf"
png_out = HERE / "fig_pipeline.png"
asset_png = HERE / "assets" / "fig_pipeline.png"
fig.savefig(pdf_out, bbox_inches="tight")
fig.savefig(png_out, dpi=200, bbox_inches="tight")
if asset_png.parent.exists():
    shutil.copyfile(png_out, asset_png)
print(f"Wrote {pdf_out} and {asset_png}")
