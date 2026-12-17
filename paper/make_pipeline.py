#!/usr/bin/env python3
"""Generate a crisp 1-glance 3-step architectural diagram (fig_pipeline.pdf / .png) for Section 1."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
})

fig, ax = plt.subplots(figsize=(10.5, 3.90))
ax.set_xlim(0, 10.5)
ax.set_ylim(0, 3.90)
ax.axis("off")

def draw_box(x, y, w, h, title, body_lines, edge_color, header_bg, body_bg):
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.10",
                         linewidth=1.3, edgecolor=edge_color, facecolor=body_bg, zorder=2)
    ax.add_patch(box)
    hh = 0.44
    hdr = FancyBboxPatch((x, y + h - hh), w, hh, boxstyle="round,pad=0.04,rounding_size=0.10",
                         linewidth=1.0, edgecolor=edge_color, facecolor=header_bg, zorder=3)
    ax.add_patch(hdr)
    ax.add_patch(plt.Rectangle((x - 0.03, y + h - hh - 0.04), w + 0.06, 0.14,
                               facecolor=header_bg, edgecolor="none", zorder=3))
    ax.plot([x - 0.04, x + w + 0.04], [y + h - hh - 0.04, y + h - hh - 0.04],
            color=edge_color, linewidth=0.9, zorder=4)
    ax.text(x + w / 2, y + h - hh / 2 - 0.01, title,
            ha="center", va="center", fontsize=9.6, fontweight="bold", color="white", zorder=5)
    top_y = y + h - hh - 0.22
    for text, dy, fs, fw, col in body_lines:
        ax.text(x + w / 2, top_y, text, ha="center", va="top",
                fontsize=fs, fontweight=fw, color=col, zorder=5)
        top_y -= dy

# Box 1: Orbit Compression
draw_box(
    0.15, 1.05, 3.05, 2.70,
    "1. Orbit Compression  ($H \\leq \\mathbb{F}_r^\\times$)",
    [
        ("Collapse $d$-element orbit via $\\mathbb{F}_{p^n}$ addition:", 0.27, 8.6, "normal", "#222222"),
        ("$T(a) := \\sum_{h \\in H} g^{ah} \\in \\mathbb{F}_p$", 0.56, 10.4, "bold", "#1F4E79"),
        ("$H$-invariant: $T(ah) = T(a)$  &  Frobenius $\\Rightarrow \\mathbb{F}_p$", 0.34, 8.3, "normal", "#333333"),
        ("Build two length-$M$ progression lists:", 0.28, 8.5, "normal", "#222222"),
        ("$A_i = T(x\\!+\\!\\alpha\\!+\\!i\\beta),\\quad B_j = T(\\gamma\\!+\\!j\\delta)$", 0.36, 9.0, "bold", "#1B2631"),
        ("Tests $M^2 d \\asymp r$ relations ($M \\asymp d \\asymp r^{1/3}$)", 0.25, 8.5, "bold", "#0E6251"),
    ],
    edge_color="#1F4E79", header_bg="#1F4E79", body_bg="#F4F8FB"
)

# Box 2: Rational Generating-Function Batching
draw_box(
    3.72, 1.05, 3.20, 2.70,
    "2. Batch Evaluation  ($\\widetilde{O}(d\\!+\\!M)$)",
    [
        ("Naive $M$ sums: $O(Md) = O(r^{2/3})$ (too slow).", 0.28, 8.5, "normal", "#922B21"),
        ("Along progression $a\\!+\\!i\\beta$, series is rational:", 0.28, 8.5, "normal", "#222222"),
        ("$\\sum_{i\\geq 0} T(a\\!+\\!i\\beta) X^i = \\sum_{h\\in H}\\!\\frac{g^{ha}}{1 - g^{h\\beta}X} = \\frac{N(X)}{D(X)}$", 0.62, 9.3, "bold", "#0E6251"),
        ("Frobenius descends $N, D$ to $\\mathbb{F}_p[X]$ (deg $d$)", 0.31, 8.4, "normal", "#333333"),
        ("Subproduct tree $\\to$ $N \\cdot D^{-1}\\;\\mathrm{mod}\\;X^M$ via NTT", 0.32, 8.6, "bold", "#1B2631"),
        ("Outputs all $M$ fingerprints in $\\widetilde{O}(r^{1/3})$", 0.25, 8.5, "bold", "#0E6251"),
    ],
    edge_color="#0E8A7D", header_bg="#0E8A7D", body_bg="#F2FAF8"
)

# Box 3: Sort-Merge & Recovery
draw_box(
    7.44, 1.05, 2.91, 2.70,
    "3. Sort-Merge & Lookup",
    [
        ("Sort & merge $A, B$ in $\\widetilde{O}(M)$ for $A_i = B_j$", 0.34, 8.6, "normal", "#222222"),
        ("Divide out known $b_j = \\gamma + j\\delta$ in exp:", 0.28, 8.5, "normal", "#222222"),
        ("$Y = (z\\, g^{\\alpha + i\\beta})^{b_j^{-1}\\;\\mathrm{mod}\\;r} = g^h$", 0.45, 9.5, "bold", "#6C3483"),
        ("Recover $h \\in H$ ($\\mathcal{T}_H$ of size $d/f$ or BSGS)", 0.34, 8.5, "normal", "#333333"),
        ("Recover secret discrete log:", 0.27, 8.5, "normal", "#222222"),
        ("$x \\equiv h b_j - \\alpha - i\\beta \\;\\;(\\mathrm{mod}\\;r)$", 0.25, 9.4, "bold", "#6C3483"),
    ],
    edge_color="#6C3483", header_bg="#6C3483", body_bg="#F9F4FC"
)

# Arrows between boxes
for x1, x2 in [(3.25, 3.67), (6.97, 7.39)]:
    arr = FancyArrowPatch((x1, 2.30), (x2, 2.30),
                          arrowstyle="-|>,head_length=7,head_width=4.5",
                          color="#34495E", linewidth=1.8, zorder=6)
    ax.add_patch(arr)

# Bottom callout bar: Unconditional Weighted Amplification
bot = FancyBboxPatch((0.15, 0.12), 10.20, 0.72, boxstyle="round,pad=0.04,rounding_size=0.08",
                     linewidth=1.1, edgecolor="#B7950B", facecolor="#FEF9E7", zorder=2)
ax.add_patch(bot)
ax.text(5.25, 0.62,
        "Unconditional Zero-Heuristic Analysis (Section 2):  "
        "Worst-case $p$: merge $L = \\Theta(\\log r)$ copies into ONE degree-$Ld$ series ($L^{1/3}$ overhead);",
        ha="center", va="center", fontsize=8.4, fontweight="bold", color="#7D6608", zorder=5)
ax.text(5.25, 0.27,
        "Almost-all-$p$ ($\\log p / \\log r > 4/3$, e.g. BLS12): global prime-sum conservation certifies single-period $L = 1$ directly.",
        ha="center", va="center", fontsize=8.3, color="#5D4E06", zorder=5)

pdf_out = HERE / "fig_pipeline.pdf"
png_out = HERE / "fig_pipeline.png"
fig.savefig(pdf_out, bbox_inches="tight")
fig.savefig(png_out, dpi=180, bbox_inches="tight")
print(f"Wrote {pdf_out} ({pdf_out.stat().st_size} B) and {png_out}")
