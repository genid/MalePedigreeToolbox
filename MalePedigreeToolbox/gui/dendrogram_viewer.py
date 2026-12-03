"""
Interactive dendrogram viewer: zoom, search for a man, show only chosen clusters.

Reads the <pedigree>_dendrogram.json written by the dendrograms command (names, scipy linkage matrix, cluster per man)
and draws it with ECharts (built into NiceGUI).
"""

import json
from pathlib import Path

import numpy as np
from nicegui import ui
from scipy.cluster.hierarchy import to_tree

PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#bcbd22", "#17becf"]
MIXED = "#7f7f7f"  # links joining different clusters


def layout(linkage: list, names: list, clusters: dict, keep: set = None):
    """Leaves (name, x) and links [(colour, [(x, y) ...])] of the tree, pruned to the names in keep.

    A pruned node with one kept child is replaced by that child, so the shown men keep their original heights.
    """
    leaves, links = [], []

    def walk(node):
        """Returns (x, height, set of clusters below) or None when nothing below is kept."""
        if node.is_leaf():
            name = names[node.id]
            if keep is not None and name not in keep:
                return None
            x = len(leaves) * 10 + 5
            leaves.append((name, x))
            return x, 0.0, {clusters.get(name)}
        left, right = walk(node.get_left()), walk(node.get_right())
        if left is None or right is None:
            return left or right
        below = left[2] | right[2]
        colour = PALETTE[(next(iter(below)) - 1) % len(PALETTE)] if len(below) == 1 else MIXED
        links.append((colour, [(left[0], left[1]), (left[0], node.dist), (right[0], node.dist), (right[0], right[1])]))
        return (left[0] + right[0]) / 2, node.dist, below

    if len(names) == 1:  # one man: no linkage
        if keep is None or names[0] in keep:
            leaves.append((names[0], 5))
    elif names:
        walk(to_tree(np.asarray(linkage, dtype=float)))
    return leaves, links


def chart_options(leaves, links, clusters, highlight=None) -> dict:
    series = {}
    for colour, points in links:
        data = series.setdefault(colour, [])
        data.extend([list(p) for p in points] + ["-"])  # "-" breaks the line between links
    line_series = [{"type": "line", "data": data, "symbol": "none", "lineStyle": {"color": colour, "width": 1.5},
                    "silent": True, "animation": False} for colour, data in series.items()]
    leaf_points = [{"value": [x, 0], "name": name,
                    "itemStyle": {"color": "#e00000" if name == highlight else
                                  PALETTE[(clusters.get(name, 1) - 1) % len(PALETTE)]},
                    "symbolSize": 14 if name == highlight else 6,
                    "label": {"fontWeight": "bold", "color": "#e00000", "fontSize": 13} if name == highlight else {}}
                   for name, x in leaves]
    return {
        "animation": False,
        "grid": {"left": 60, "right": 30, "top": 40, "bottom": 140},
        "tooltip": {"trigger": "item", "formatter": "{b}"},
        "toolbox": {"feature": {"saveAsImage": {"title": "Save image", "pixelRatio": 2},
                                "dataZoom": {"title": {"zoom": "Zoom area", "back": "Undo zoom"}},
                                "restore": {"title": "Reset"}}},
        # filterMode none: links running out of view are clipped instead of losing their horizontal part
        "dataZoom": [{"type": "inside", "xAxisIndex": 0, "filterMode": "none"},
                     {"type": "slider", "xAxisIndex": 0, "bottom": 10, "filterMode": "none"}],
        "xAxis": {"type": "value", "show": False, "min": 0, "max": max(len(leaves) * 10, 10)},
        "yAxis": {"type": "value", "name": "distance", "min": 0},
        "series": line_series + [{
            "type": "scatter", "data": leaf_points, "symbolSize": 6, "z": 3,
            "label": {"show": True, "position": "bottom", "rotate": 90, "align": "right", "verticalAlign": "middle",
                      "fontSize": 10, "formatter": "{b}"},
        }],
    }


def dendrogram_viewer(json_path: Path):
    """Viewer for one dendrogram JSON file."""
    tree = json.loads(Path(json_path).read_text())
    names, linkage, clusters = tree["names"], tree["linkage"], {k: int(v) for k, v in tree["clusters"].items()}
    members = {}
    for name, cluster in clusters.items():
        members.setdefault(cluster, []).append(name)
    state = {"highlight": None, "shown": []}

    with ui.row().classes("w-full items-end gap-4"):
        search = ui.select(sorted(names, key=str.lower), label="Search for a man", with_input=True, clearable=True,
                           on_change=lambda e: find(e.value)).classes("w-64")
        shown = ui.select({c: f"Cluster {c} ({len(m)} men)" for c, m in sorted(members.items())}, multiple=True,
                          label="Show only clusters (empty = all)", clearable=True,
                          on_change=lambda e: show_clusters(e.value or [])).classes("w-96").props("use-chips")
    info = ui.label().classes("text-body2")
    chart = ui.echart({}).classes("w-full h-[36rem]")
    ui.label("Scroll to zoom, drag to move; hover a dot for the name. Use the toolbar (top right) to save the view "
             "as an image.").classes("text-caption text-grey-7")

    def redraw():
        keep = {n for c in state["shown"] for n in members.get(c, [])} or None
        leaves, links = layout(linkage, names, clusters, keep)
        chart.options.clear()
        chart.options.update(chart_options(leaves, links, clusters, state["highlight"]))
        chart.update()
        return leaves

    def show_clusters(selected):
        state["shown"] = list(selected)
        redraw()

    def find(name):
        state["highlight"] = name
        if name and state["shown"] and clusters.get(name) not in state["shown"]:
            shown.value = state["shown"] + [clusters[name]]  # triggers a redraw with his cluster added
        leaves = redraw()
        if not name:
            info.set_text("")
            return
        cluster = clusters.get(name)
        others = sorted(n for n in members.get(cluster, []) if n != name)
        info.set_text(f"{name} is in cluster {cluster}" + (f" with: {', '.join(others)}" if others else " (alone)"))
        x = dict(leaves).get(name)
        if x is not None:
            chart.run_chart_method("dispatchAction", {"type": "dataZoom", "startValue": max(0, x - 150),
                                                      "endValue": x + 150})

    redraw()
    return search
