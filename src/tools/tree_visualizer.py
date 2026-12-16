import os
import subprocess
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo

# Confidence thresholds
HIGH, MED = 90, 70
COLORS = {"high": "#1a9850", "med": "#fdae61", "low": "#d73027"}

def _get_support(clade):
    val = clade.confidence
    if val is None and clade.name:
        try:
            val = float(clade.name)
        except ValueError:
            return None
    return val

def _layout(tree):
    x = tree.depths()
    if max(x.values()) == 0:
        x = tree.depths(unit_branch_length=True)
    y = {}
    for i, leaf in enumerate(tree.get_terminals()):
        y[leaf] = i
    def set_y(clade):
        if clade.is_terminal():
            return y[clade]
        ys = [set_y(c) for c in clade.clades]
        y[clade] = sum(ys) / len(ys)
        return y[clade]
    set_y(tree.root)
    return x, y

def draw_blast_tree(tree_file: str, output_file: str = None) -> str:
    """
    Draw a phylogenetic tree from BLAST analysis with bootstrap support.
    """
    if not os.path.exists(tree_file):
        raise FileNotFoundError(f"Tree file not found: {tree_file}")

    if not output_file:
        output_dir = os.path.dirname(tree_file)
        output_file = os.path.join(output_dir, "blast_tree_bootstrap.png")

    # 1. Load tree
    tree = Phylo.read(tree_file, "newick")
    tree.root_at_midpoint()
    tree.ladderize()

    x, y = _layout(tree)
    n_leaves = tree.count_terminals()
    max_x = max(x.values())

    # Detect support scale
    sups = [_get_support(c) for c in tree.get_nonterminals()]
    sups = [s for s in sups if s is not None]
    scale100 = (max(sups) > 1.0) if sups else True
    hi, md = (HIGH, MED) if scale100 else (HIGH / 100, MED / 100)

    fig, ax = plt.subplots(figsize=(10, max(6, n_leaves * 0.4)))

    # 2. Draw branches
    def draw(clade):
        for child in clade.clades:
            ax.plot([x[clade], x[child]], [y[child], y[child]], color="black", lw=1.2)
            draw(child)
        if clade.clades:
            ys = [y[c] for c in clade.clades]
            ax.plot([x[clade], x[clade]], [min(ys), max(ys)], color="black", lw=1.2)

    draw(tree.root)

    # 3. Draw leaf labels
    for leaf in tree.get_terminals():
        ax.text(x[leaf] + max_x * 0.01, y[leaf], leaf.name, va="center", fontsize=10)

    # 4. Draw internal nodes (colored circles + support text)
    for node in tree.get_nonterminals():
        s = _get_support(node)
        if s is None or node is tree.root:
            continue
        level = "high" if s >= hi else "med" if s >= md else "low"
        ax.scatter(x[node], y[node], s=50, color=COLORS[level],
                   edgecolor="black", linewidth=0.5, zorder=3)
        txt = f"{s:.0f}" if scale100 else f"{s:.2f}"
        ax.text(x[node] - max_x * 0.008, y[node] + 0.15, txt, ha="right",
                va="bottom", fontsize=8, color="#333333")

#    # 5. Scale bar
#    bar = float(f"{max_x * 0.2:.1g}")
#    y0 = -1.5
#    ax.plot([0, bar], [y0, y0], color="black", lw=2)
#    ax.text(bar / 2, y0 - 0.4, f"{bar:g}", ha="center", va="top", fontsize=10)
#    
#    # === 改进 3：更学术的比例尺说明 ===
#    ax.text(bar + max_x * 0.01, y0, "Expected substitutions per site", va="center", fontsize=9)

    # 6. Legend for confidence
    lo_txt = f"<{md:g}"
    legend = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["high"],
               markeredgecolor="k", markersize=8, label=f"High (≥{hi:g})"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["med"],
               markeredgecolor="k", markersize=8, label=f"Medium ({md:g}–{hi:g})"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["low"],
               markeredgecolor="k", markersize=8, label=f"Low ({lo_txt})"),
    ]
    ax.legend(handles=legend, title="Bootstrap support (%)", loc="lower right",
              bbox_to_anchor=(1.0, 0.0), frameon=False, fontsize=9, title_fontsize=10)

    # 7. Final layout adjustments
    ax.set_xlim(-max_x * 0.02, max_x * 1.35)
    ax.set_ylim(-2.5, n_leaves + 1)
    ax.axis("off")
    
    # === 改进 1：修改标题 ===
    ax.set_title("Maximum Likelihood Phylogenetic Tree (RAxML-NG)", pad=20, fontsize=14)

    plt.tight_layout()
    fig.savefig(output_file, dpi=300)
    plt.close(fig)
    
    return output_file

def open_file_with_default_app(file_path: str):
    try:
        if os.name == 'nt':
            os.startfile(file_path)
        elif os.uname().sysname == 'Darwin':
            subprocess.Popen(["open", file_path])
        else:
            # Non-blocking so the GTK main loop is not frozen while the
            # image viewer starts up.
            subprocess.Popen(["xdg-open", file_path])
    except Exception as e:
        print(f"Failed to open file: {e}", flush=True)
