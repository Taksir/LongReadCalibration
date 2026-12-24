"""Main figure 6: what the calibration of a study needs.
(a) error by the number of calibration lines, (b) error by reads per library and number of calibration lines in LongBench,
(c) distance between references made with different long-read tools, (d) share of the Salmon error that the full offset removes, by the
study and tool that it was learned from. Inputs: results/heldout/calibration_lines.tsv, calibration_reads.tsv, reference_tools_distance.tsv,
reference_tools_transfer.tsv."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import figstyle as S

S.setup()
num, reads = S.heldout("calibration_lines"), S.heldout("calibration_reads")
dist, tr = S.heldout("reference_tools_distance"), S.heldout("reference_tools_transfer")
fig = plt.figure(figsize=(S.W2, 14.4 * S.CM))
top = fig.add_gridspec(1, 2, left=-0.06, right=0.90, bottom=0.57, top=0.88, wspace=0.26)
low = fig.add_gridspec(1, 2, left=0.125, right=0.90, bottom=0.12, top=0.45, wspace=0.78, width_ratios=[0.9, 1])

# a: error by number of calibration lines, mean over the choices of lines and then over the test lines
ax = fig.add_subplot(top[0])
SER = [("LongBench", "ONT_direct_RNA", "LongBench, direct RNA", S.LEARNED, "o", True), ("LongBench", "PacBio", "LongBench, PacBio", S.LEARNED, "v", False),
       ("SG-NEx", "direct_RNA", "SG-NEx, direct RNA", S.BLUE, "o", True), ("SG-NEx", "PacBio", "SG-NEx, PacBio", S.BLUE, "v", False)]
for study, truth, lab, col, mk, full in SER:
    m = num[(num.study == study) & (num.truth == truth)].groupby(["calibration_lines", "line"]).error.mean().groupby("calibration_lines").mean()
    ax.plot(m.index, m, color=col, lw=1.5, ls="-" if full else (0, (4, 1.5)), marker=mk, ms=5, mfc=col if full else "white", mec=col, mew=0.9, label=lab)
ax.set_xlim(-0.3, 7.3); ax.set_xticks(range(8)); ax.set_ylim(0, 0.32); ax.set_yticks([0, .1, .2, .3])
ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Calibration lines (0: Salmon alone)"); ax.set_ylabel("Squared usage error")
ax.legend(loc="upper right", borderaxespad=0.1, handlelength=2.4)
S.panel_letter(ax, "a", dx=-0.19)

# b: error by reads per long-read library, LongBench against direct RNA, mean over the lines
ax = fig.add_subplot(top[1])
q = reads[(reads.truth == "ONT_direct_RNA") & (reads.reads_per_library != "all")]
q = q.assign(n=q.reads_per_library.astype(int))
NEED = [("own_library", 0, "library of the new line", S.INK, "s", (0, (4, 1.5))), ("calibrated", 1, "1 calibration line", "#cc8fa9", "o", "-"),
        ("calibrated", 3, "3 calibration lines", "#aa4a78", "o", "-"), ("calibrated", 7, "7 calibration lines", S.LEARNED, "o", "-")]
for est, k, lab, col, mk, ls in NEED:
    m = q[(q.estimate == est) & (q.calibration_lines == k)].groupby("n").error.mean()
    ax.plot(m.index, m, color=col, lw=1.5, ls=ls, marker=mk, ms=4.6, mec="white", mew=0.5, label=lab)
ax.set_xscale("log"); ax.set_xlim(2.3e4, 1.35e7); ax.minorticks_off()
ax.set_xticks([3e4, 1e5, 3e5, 1e6, 3e6, 1e7], ["30k", "100k", "300k", "1M", "3M", "10M"])
ax.set_ylim(0, 0.32); ax.set_yticks([0, .1, .2, .3])
ax.yaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Nanopore cDNA reads per library"); ax.set_ylabel("Error against direct RNA")
ax.legend(loc="upper right", borderaxespad=0.1, handlelength=2.4)
S.panel_letter(ax, "b", dx=-0.19)

# c: distance between usage estimates from different reads and tools
ax = fig.add_subplot(low[0])
PAIRS = [("SG-NEx", "Salmon", "NanoCount_dRNA", "Salmon, NanoCount direct RNA"), ("SG-NEx", "Salmon", "bambu_dRNA", "Salmon, bambu direct RNA"),
         ("SG-NEx", "NanoCount_dRNA", "bambu_dRNA", "NanoCount, bambu, both direct RNA"), ("SG-NEx", "NanoCount_PacBio", "bambu_PacBio", "NanoCount, bambu, both PacBio"),
         ("SG-NEx", "NanoCount_dRNA", "NanoCount_PacBio", "direct RNA, PacBio, both NanoCount"), ("SG-NEx", "bambu_dRNA", "bambu_PacBio", "direct RNA, PacBio, both bambu"),
         ("LongBench", "Salmon", "Oarfish_dRNA", "Salmon, Oarfish direct RNA"), ("LongBench", "Oarfish_dRNA", "Oarfish_PacBio", "direct RNA, PacBio, both Oarfish"),
         ("LongBench", "Oarfish_cDNA", "Oarfish_dRNA", "cDNA, direct RNA, both Oarfish")]
ys, y = [], 0
for k, (st, a, b, lab) in enumerate(PAIRS):
    if k and PAIRS[k - 1][0] != st:
        y -= 0.6
    q = dist[(dist.study == st) & (dist.a == a) & (dist.b == b)]
    col = S.BLUE if a == "Salmon" else S.INK
    ax.scatter(q.distance, [y] * len(q), s=14, facecolor=col, edgecolor="white", linewidths=0.3, alpha=0.85, zorder=3)
    ys.append(y); y -= 1
ax.set_yticks(ys, [x[3] for x in PAIRS]); ax.tick_params(axis="y", length=0, labelsize=6.6); ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(0, 0.4); ax.set_xticks([0, .1, .2, .3, .4]); ax.xaxis.grid(True, color=S.GRID, lw=0.5); ax.set_axisbelow(True)
ax.axhline((ys[5] + ys[6]) / 2, color="#c9c9c9", lw=0.6)
ax.set_xlabel("Squared distance between two estimates")
ax.text(0.985, ys[5] + 0.12, "SG-NEx", transform=ax.get_yaxis_transform(), ha="right", fontsize=6.6, color=S.MUTED)
ax.text(0.985, ys[8] - 0.12, "LongBench", transform=ax.get_yaxis_transform(), ha="right", fontsize=6.6, color=S.MUTED)
ax.text(-0.93, 1.04, "c", transform=ax.transAxes, fontsize=9, fontweight="bold")

# d: share of the Salmon error that the full offset removes, mean over lines
ax = fig.add_subplot(low[1])
tr["cut"] = 100 * (1 - tr.corrected_error / tr.mean_error)
R = [("SG-NEx", "own_cDNA", "SG-NEx cDNA"), ("SG-NEx", "NanoCount_dRNA", "SG-NEx NanoCount"), ("SG-NEx", "bambu_dRNA", "SG-NEx bambu"),
     ("LongBench", "cDNA", "LongBench cDNA"), ("LongBench", "dRNA", "LongBench direct RNA"), ("LongBench", "PacBio", "LongBench PacBio")]
names = {(s, t) for s, t in zip(tr.learned_in, tr.learned_from)}
R = [(s, next(n for s_, n in sorted(names) if s_ == s and (n == t or n == f"Oarfish_{t}" or n == f"ONT_{t}")), lab) for s, t, lab in R]
M = np.full((6, 6), np.nan)
for i, (s, t, _) in enumerate(R):
    for j, (s2, t2, _) in enumerate(R):
        q = tr[(tr.learned_in == s) & (tr.learned_from == t) & (tr.tested_in == s2) & (tr.truth == t2)]
        if len(q):
            M[i, j] = q.cut.mean()
cm = LinearSegmentedColormap.from_list("d", ["#c98a00", "#f3f3f3", S.LEARNED])
ax.imshow(M, cmap=cm, vmin=-90, vmax=90, aspect="auto")
for i in range(6):
    for j in range(6):
        if np.isfinite(M[i, j]):
            ax.text(j, i, f"{M[i, j]:.0f}".replace("-", "\u2212"), ha="center", va="center", fontsize=7, color="white" if abs(M[i, j]) > 60 else S.INK)
ax.set_yticks(range(6), [r[2] for r in R]); ax.set_xticks(range(6), [r[2].split(" ", 1)[1].replace("direct RNA", "direct\nRNA").replace("NanoCount", "Nano-\nCount") for r in R])
ax.tick_params(length=0, labelsize=6.6)
for x, st in ((1, "SG-NEx"), (4, "LongBench")):
    ax.text(x, -0.185, st, ha="center", va="center", fontsize=6.6, color=S.MUTED, transform=ax.get_xaxis_transform())
for sp in ax.spines.values():
    sp.set_visible(False)
ax.axhline(2.5, color="white", lw=2); ax.axvline(2.5, color="white", lw=2)
ax.set_ylabel("Offset learned from"); ax.set_xlabel("Error defined by", labelpad=13)
ax.set_title("Salmon error removed (%)", fontsize=7.6, pad=4)
ax.text(-0.70, 1.04, "d", transform=ax.transAxes, fontsize=9, fontweight="bold")
S.save(fig, "main6_needs")
