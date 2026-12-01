"""
Time-scaled HPIV2 tree from a Nextstrain/Auspice JSON, coloured by clade,
with study samples (Nottingham / Leiden) highlighted.

Usage:  python plot_tree_study_highlight.py HPIV2_whole-genome.json [out_name] [colour_by]
        colour_by = clade_membership (default) or country (or any coloring
        key in the JSON that has a colour scale, e.g. region)
Output: hpiv2_tree_study.pdf / .svg / .png  (vector files are editable in
        Illustrator / Inkscape / PowerPoint)
"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import logging

# ---- font: Aptos (Office body font) ----
# On a machine with Aptos installed (any Windows PC with Office 365), the PDF
# and PNG are drawn in Aptos. The SVG keeps text as live text tagged
# font-family "Aptos", so it shows in Aptos when opened in PowerPoint etc.
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Aptos", "Aptos Display", "Calibri", "Arial",
                        "DejaVu Sans"],
    "svg.fonttype": "none",   # keep SVG text editable, not outlines
    "pdf.fonttype": 42,       # embed TrueType so PDF text stays editable
})

json_path = sys.argv[1] if len(sys.argv) > 1 else "HPIV2_whole-genome.json"
out = sys.argv[2] if len(sys.argv) > 2 else "hpiv2_tree_study"
d = json.load(open(json_path))

COLOR_BY = sys.argv[3] if len(sys.argv) > 3 else "clade_membership"
UNKNOWN = "#bbbbbb"
# colours straight from the JSON so they match Auspice
_coloring = next(c for c in d["meta"]["colorings"] if c["key"] == COLOR_BY)
col_map = dict(_coloring["scale"])
LEGEND_TITLE = _coloring["title"]
def colour(n):
    return col_map.get(val(n, COLOR_BY), UNKNOWN)
STUDY_COL = {"Nottingham": "#000000", "Leiden": "#000000"}   # ring colour
STUDY_MARK = {"Nottingham": "o", "Leiden": "D"}               # marker shape

def val(n, k):
    return n.get("node_attrs", {}).get(k, {}).get("value")

# ---- layout: x = num_date, y = tip order (postorder) ----
tips, segs, cols, labels = [], [], [], []
def layout(n):
    if "children" in n:
        ys = [layout(c) for c in n["children"]]
        n["_y"] = sum([ys[0], ys[-1]]) / 2
    else:
        n["_y"] = len(tips); tips.append(n)
    return n["_y"]
layout(d["tree"])

def collect(n, parent_x):
    x = val(n, "num_date"); y = n["_y"]
    c = colour(n)
    segs.append([(parent_x, y), (x, y)]); cols.append(c)          # horizontal
    lab = n.get("branch_attrs", {}).get("labels", {}).get("clade")
    if lab: labels.append((parent_x, x, y, lab))
    if "children" in n:
        ys = [ch["_y"] for ch in n["children"]]
        segs.append([(x, min(ys)), (x, max(ys))]); cols.append(c)  # vertical
        for ch in n["children"]: collect(ch, x)
root = d["tree"]; collect(root, val(root, "num_date"))

# ---- plot ----
fig, ax = plt.subplots(figsize=(7.5, 9))
ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.8,
                                 capstyle="round", zorder=1))

bg = [t for t in tips if not val(t, "study_samples")]
ax.scatter([val(t, "num_date") for t in bg], [t["_y"] for t in bg],
           s=7, c=[colour(t) for t in bg],
           linewidths=0, zorder=2)

for grp in ["Nottingham", "Leiden"]:
    st = [t for t in tips if val(t, "study_samples") == grp]
    ax.scatter([val(t, "num_date") for t in st], [t["_y"] for t in st],
               s=26, marker=STUDY_MARK[grp],
               c=[colour(t) for t in st],
               edgecolors=STUDY_COL[grp], linewidths=0.9, zorder=3)

xmax = max(val(t, "num_date") for t in tips)

# Clade labels: centred on the branch that defines the clade, just above it,
# with a white halo so they never sit on top of other lines.
# Fine-tune any label with LABEL_NUDGE = {"clade": (dx_years, dy_rows)}.
# Labels listed in LABEL_BELOW are drawn under their branch instead of above.
LABEL_NUDGE = {"2-5": (-1.6, 0), "1-3": (4, 0)}
LABEL_BELOW = {"2-2", "1-3"}
for x0, x1, y, lab in labels:
    dx, dy = LABEL_NUDGE.get(lab, (0, 0))
    below = lab in LABEL_BELOW
    ax.text((x0 + x1) / 2 + dx, y + (-2.5 if below else 2.5) + dy, lab,
            fontsize=7.5, color="#333", ha="center",
            va="top" if below else "bottom", fontweight="bold",
            path_effects=[pe.withStroke(linewidth=2.5, foreground="white")],
            zorder=4)


ax.set_xlim(val(root, "num_date") - 1, xmax + 1.5)
ax.set_ylim(-10, len(tips) + 12)
ax.set_yticks([]); ax.set_xlabel("Date")
for s in ["left", "right", "top"]: ax.spines[s].set_visible(False)
ax.grid(axis="x", color="#eeeeee", lw=0.6); ax.set_axisbelow(True)

present = {val(t, COLOR_BY) for t in tips}
clade_handles = [Patch(color=c, label=k) for k, c in col_map.items()
                 if k in present]
if present - set(col_map):
    clade_handles.append(Patch(color=UNKNOWN, label="Unknown"))
LEGEND_FS = 14          # legend text size (title is LEGEND_FS + 1)
RATE = "4.26e-4"        # rate estimate from the TreeTime clock fit
RATE_FS = 12

study_handles = [
    Line2D([], [], marker="o", ls="", mfc="white", mec="k", mew=1.2, ms=11,
           label="Nottingham (this study)"),
    Line2D([], [], marker="D", ls="", mfc="white", mec="k", mew=1.2, ms=9,
           label="Leiden (this study)"),
    Line2D([], [], marker="o", ls="", mfc="#bbbbbb", mec="none", ms=6,
           label="Public sequences"),
]
l1 = ax.legend(handles=clade_handles, title=LEGEND_TITLE, loc="upper left",
               bbox_to_anchor=(0, 1), fontsize=LEGEND_FS,
               title_fontsize=LEGEND_FS + 1, frameon=False, ncol=2,
               borderaxespad=0, handlelength=1.6, columnspacing=1.2)
l1._legend_box.align = "left"        # title in line with the colour boxes
ax.add_artist(l1)

plt.tight_layout()

# stack rate text and study legend directly under the colour legend
fig.canvas.draw()
inv = ax.transAxes.inverted()
def bottom_of(artist):
    bb = artist.get_window_extent(fig.canvas.get_renderer())
    return inv.transform((0, bb.y0))[1]
rate = ax.text(0.0, bottom_of(l1) - 0.02,
               f"Rate estimate: {RATE} substitutions per site per year",
               transform=ax.transAxes, fontsize=RATE_FS, ha="left", va="top")
fig.canvas.draw()
ax.legend(handles=study_handles, loc="upper left",
          bbox_to_anchor=(0, bottom_of(rate) - 0.01), fontsize=LEGEND_FS,
          frameon=False, borderaxespad=0, handlelength=1.6)

for ext in ["pdf", "svg", "png"]:
    fig.savefig(f"{out}.{ext}", dpi=300 if ext == "png" else None)
print("saved", out)