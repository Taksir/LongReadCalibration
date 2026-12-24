"""Figure 1: schematic of the model and the panel decision. Drawn only; no data, no numbers."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import figstyle as S

S.setup()
fig, ax = plt.subplots(figsize=(S.W2, 9.5 * S.CM))
ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")
BLK, GREY, BLUE = "#222222", "#8a8a8a", "#0072B2"
T = {"t1": [(0, 6), (10, 16), (22, 30)], "t2": [(0, 6), (22, 30)], "t3": [(10, 16), (22, 30)]}
YT = {"t1": 52, "t2": 47, "t3": 42}

def gene(x0):
    for k, ex in T.items():
        y = YT[k]
        ax.plot([x0 + ex[0][0], x0 + ex[-1][1]], [y, y], color=BLK, lw=0.6)
        for a, b in ex:
            ax.add_patch(Rectangle((x0 + a, y - 1.1), b - a, 2.2, fc=BLK, ec="none"))
        ax.text(x0 - 1.2, y, f"{k[0]}$_{k[1]}$", fontsize=8, va="center", ha="right")

def bar(x0, a, b, y, color, h=1.6, hollow=False):
    ax.add_patch(Rectangle((x0 + a, y - h / 2), b - a, h, fc="none" if hollow else color, ec=color, lw=0.9))

# a: short reads
ax.text(0, 59, "a", fontsize=9, fontweight="bold", va="top")
ax.text(4, 59, "Short reads give compatibility classes", fontsize=8, va="top")
gene(6)
for y, (a, b), lab in [(35, (11, 14), "class {t$_1$, t$_3$}"), (31, (23, 26), "class {t$_1$, t$_2$, t$_3$}"), (27, (1, 4), "class {t$_1$, t$_2$}")]:
    bar(6, a, b, y, GREY)
    ax.text(6 + 33, y, lab, fontsize=7.5, va="center")
ax.text(6, 22.3, "A read joins the class of all isoforms\nthat could have produced it.", fontsize=7.5, va="top")

# b: long reads
ax.text(52, 59, "b", fontsize=9, fontweight="bold", va="top")
ax.text(56, 59, "Long reads are near full length, with truncation", fontsize=8, va="top")
gene(58)
bar(58, 0, 30, 35, BLUE)
ax.text(58 + 33, 35, "full length: one isoform", fontsize=7.5, va="center")
bar(58, 10, 30, 31, BLUE)
ax.text(58 + 33, 31, "truncated: several fit", fontsize=7.5, va="center")
bar(58, 22, 30, 27, BLUE)
ax.text(58 + 33, 27, "short stub: weak signal", fontsize=7.5, va="center")
ax.text(58, 22.3, "Reads are anchored at the 3' end. A cut read\nloses the 5' exons it never covers.", fontsize=7.5, va="top")

ax.text(6 + 31, 54.6, "3'", fontsize=6.5, ha="center", va="center"); ax.text(6, 54.6, "5'", fontsize=6.5, ha="center", va="center")
ax.text(58 + 31, 54.6, "3'", fontsize=6.5, ha="center", va="center"); ax.text(58, 54.6, "5'", fontsize=6.5, ha="center", va="center")
# c: panel choice under a budget
ax.text(0, 16, "c", fontsize=9, fontweight="bold", va="top")
ax.text(4, 16, "Choice: which genes get the fixed long-read budget", fontsize=8, va="top")
chosen = [True, False, True, False, False, True, False]
for i, c in enumerate(chosen):
    x = 4 + i * 11.2
    ax.add_patch(FancyBboxPatch((x, 5.5), 9.2, 5.2, boxstyle="round,pad=0.1,rounding_size=0.6",
                                fc=BLUE if c else "white", ec=BLK, lw=0.6))
    ax.text(x + 4.6, 8.1, f"gene {i+1}", ha="center", va="center", fontsize=7, color="white" if c else BLK)
ax.text(84, 9.6, "filled: on the panel", fontsize=7.5, color=BLUE, va="center")
ax.text(84, 6.8, "open: short reads only", fontsize=7.5, va="center")
ax.text(4, 2.8, "A ranking by K or by expected variance reduction picks the filled genes. The budget buys long reads there.",
        fontsize=7.5, va="top")
S.save(fig, "fig1_overview")
