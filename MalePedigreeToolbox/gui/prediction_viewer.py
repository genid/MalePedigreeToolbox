"""
Interactive view of <name>_meiotic_distance.csv: a table of pairs; selecting pairs plots their relative likelihood per meiotic distanceion.

One pair: bars with the 85/95/99% likelihood intervals shaded and the highest likelihood marked. Several pairs: one line each.
"""

import re
from pathlib import Path

import pandas as pd
from nicegui import ui

from MalePedigreeToolbox.generational_distance_prediction.exact_predict import INTERVAL_COLUMNS as RANGE_COLUMNS, CAVEAT

SHADES = dict(zip(RANGE_COLUMNS, ["rgba(1, 109, 198, 0.26)", "rgba(1, 109, 198, 0.16)", "rgba(1, 109, 198, 0.08)"]))


def read_predictions(path: Path) -> tuple:
    """(table, probabilities): relative likelihoods, one row per pair and one column per meiotic distance (1..G)."""
    df = pd.read_csv(path)
    df = df.loc[:, [not str(c).startswith("Unnamed") for c in df.columns]]
    generations = [c for c in df.columns if str(c).isdigit()]
    probabilities = df.set_index("sample")[generations].astype(float)
    probabilities.columns = [int(g) for g in generations]
    table = df[["sample"] + [c for c in RANGE_COLUMNS + ["markers used"] if c in df.columns]].copy()
    table.insert(1, "highest likelihood", probabilities.idxmax(axis=1).values)
    return table, probabilities


def parse_range(text) -> tuple:
    """'11-20(87.27)' -> (11, 20); None when it cannot be read."""
    match = re.match(r"\s*(\d+)-(\d+)", str(text))
    return (int(match.group(1)), int(match.group(2))) if match else None


def chart_options(pairs: list, table: pd.DataFrame, probabilities: pd.DataFrame) -> dict:
    generations = [str(g) for g in probabilities.columns]
    options = {
        "animation": False,
        "tooltip": {"trigger": "axis", ":valueFormatter": "(v) => v.toFixed(4)"},
        "toolbox": {"feature": {"saveAsImage": {"title": "Save image", "pixelRatio": 2}}},
        "grid": {"left": 60, "right": 30, "top": 50, "bottom": 50},
        "xAxis": {"type": "category", "data": generations, "name": "number of meioses separating the two men", "nameLocation": "middle",
                  "nameGap": 30},
        "yAxis": {"type": "value", "name": "relative likelihood"},
        "legend": {"top": 0, "type": "scroll"},
        "series": [],
    }
    if len(pairs) == 1:
        pair = pairs[0]
        row = table.set_index("sample").loc[pair]
        areas = []
        for column in reversed(RANGE_COLUMNS):  # widest first, so the narrower ones are drawn on top
            span = parse_range(row.get(column))
            if span:
                areas.append([{"xAxis": str(span[0]),
                               "itemStyle": {"color": SHADES[column]}}, {"xAxis": str(span[1])}])
        most_likely = str(int(row["highest likelihood"]))
        options["series"].append({
            "type": "bar", "name": pair, "data": probabilities.loc[pair].tolist(), "barCategoryGap": "10%",
            "itemStyle": {"color": "#016DC6"},
            "markArea": {"silent": True, "data": areas},
            "markPoint": {"data": [{"name": "highest likelihood", "coord": [most_likely, float(probabilities.loc[pair].max())],
                                    "value": most_likely}], "itemStyle": {"color": "#082444"}},
        })
    else:
        for pair in pairs:
            options["series"].append({"type": "line", "name": pair, "data": probabilities.loc[pair].tolist(),
                                      "showSymbol": False, "smooth": True})
    return options


def prediction_viewer(path: Path):
    table, probabilities = read_predictions(path)
    ui.label("Click a pair to plot it; tick several pairs to compare them.").classes("text-caption text-grey-7")
    search = ui.input("Search pairs", on_change=lambda e: grid.run_grid_method("setGridOption", "quickFilterText",
                                                                               e.value or "")) \
        .props("clearable dense").classes("w-64")
    headers = {"sample": "Pair", "highest likelihood": "Highest likelihood at (meioses)",
               **{c: f"{c[:2]}% likelihood interval" for c in RANGE_COLUMNS}, "markers used": "Markers"}
    fields = {c: c if c == "sample" else f"c{i}" for i, c in enumerate(table.columns)}  # AG Grid: no dots in fields
    grid = ui.aggrid({
        "columnDefs": [{"field": fields[c], "headerName": headers.get(c, c), "flex": 2 if c == "sample" else 1}
                       for c in table.columns],
        "rowData": table.rename(columns=fields).to_dict("records"),
        "rowSelection": {"mode": "multiRow", "enableClickSelection": True},
        "defaultColDef": {"sortable": True, "filter": True, "resizable": True, "minWidth": 90},
    }, theme="quartz").classes("w-full h-64")
    chart = ui.echart({}).classes("w-full h-96")
    ui.label(CAVEAT).classes("text-body2 text-bold")
    ui.label("One pair: shaded areas are the 85% (darkest), 95% and 99% likelihood intervals; the marker is the "
             "highest likelihood. Hover for exact values; the icon at the top right saves the chart.") \
        .classes("text-caption text-grey-7")

    def plot(pairs: list):
        pairs = [p for p in pairs if p in probabilities.index] or [table["sample"].iloc[0]]
        chart.options.clear()
        chart.options.update(chart_options(pairs, table, probabilities))
        chart.update()

    async def selection_changed():
        plot([row["sample"] for row in await grid.get_selected_rows()])

    grid.on("selectionChanged", selection_changed)
    plot([])
    return search
