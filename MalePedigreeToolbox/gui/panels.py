"""
Y-STR panels: per panel the markers, their total mutation rate, copy number and two-step percentage.

A panel is one CSV file (Marker, Copies, Rate, Two_step_percent) in PANEL_DIR. The same file is accepted by the
prediction (-r) and dendrogram (-mr) commands, so selecting a panel in a form just fills in its path.
On first use the panels shipped in MalePedigreeToolbox/default_panels are copied to PANEL_DIR.
"""

import os
import re
import shutil
from pathlib import Path

import pandas as pd
from nicegui import ui

from MalePedigreeToolbox.generational_distance_prediction.exact_predict import DEFAULT_TWO_STEP_PERCENT

PANEL_DIR = Path(os.environ.get("MPT_PANEL_DIR", Path.home() / ".male_pedigree_toolbox" / "panels"))
DEFAULT_PANELS = Path(__file__).parents[1] / "default_panels"
ACTIVE_FILE = PANEL_DIR.parent / "active_panel.txt"
COLUMNS = ["Marker", "Copies", "Rate", "Two_step_percent"]
HEADER_WORDS = {"Marker": ("marker", "name", "str", "locus"), "Copies": ("cop",),
                "Two_step_percent": ("two", "2", "step"), "Rate": ("rate", "mu", "mutation")}


# ---- files ------------------------------------------------------------------------------------------------------

def panel_names() -> list:
    if not PANEL_DIR.exists():
        PANEL_DIR.mkdir(parents=True)
        for file in DEFAULT_PANELS.glob("*.csv"):
            shutil.copy(file, PANEL_DIR / file.name)
    return sorted((p.stem for p in PANEL_DIR.glob("*.csv")), key=str.lower)


def get_active() -> str:
    """The panel whose rates the analyses use, remembered between sessions."""
    names = panel_names()
    remembered = ACTIVE_FILE.read_text().strip() if ACTIVE_FILE.is_file() else ""
    return remembered if remembered in names else ("RMplex" if "RMplex" in names else (names[0] if names else None))


def set_active(name: str):
    if name:
        ACTIVE_FILE.write_text(name)


def panel_path(name: str) -> Path:
    return PANEL_DIR / f"{name}.csv"


def load_panel(name: str) -> pd.DataFrame:
    return pd.read_csv(panel_path(name)).reindex(columns=COLUMNS)


def safe_name(name: str) -> str:
    return re.sub(r'[\\/:*?"<>|]', "_", (name or "").strip())


# ---- checking and pasting ---------------------------------------------------------------------------------------

def clean_panel(df: pd.DataFrame) -> tuple:
    """Return (cleaned panel, list of problems). Empty Copies -> 1; empty Two_step_percent stays empty (= default)."""
    df = df.reindex(columns=COLUMNS).copy()
    df["Marker"] = df["Marker"].fillna("").astype(str).str.strip()
    df = df[df["Marker"] != ""]
    problems = []
    for column in ["Copies", "Rate", "Two_step_percent"]:
        text = df[column].astype(str).str.strip().str.replace(",", ".", regex=False).replace({"": None, "nan": None,
                                                                                             "None": None})
        numbers = pd.to_numeric(text, errors="coerce")
        bad = df.loc[numbers.isna() & text.notna(), "Marker"].tolist()
        if bad:
            problems.append(f"{column} is not a number for: {', '.join(bad)}")
        df[column] = numbers
    df["Copies"] = df["Copies"].fillna(1)
    checks = [("Rate", df["Rate"].isna(), "Rate is missing"),
              ("Rate", (df["Rate"] < 0) | (df["Rate"] > 1), "Rate must be between 0 and 1"),
              ("Copies", (df["Copies"] < 1) | (df["Copies"] % 1 != 0), "Copies must be a whole number of 1 or more"),
              ("Two_step_percent", (df["Two_step_percent"] < 0) | (df["Two_step_percent"] > 100),
               "Two-step percentage must be between 0 and 100")]
    for _, wrong, message in checks:
        if wrong.any():
            problems.append(f"{message} for: {', '.join(df.loc[wrong, 'Marker'])}")
    duplicated = df.loc[df["Marker"].duplicated(), "Marker"].unique().tolist()
    if duplicated:
        problems.append(f"Listed more than once: {', '.join(duplicated)}")
    if df.empty:
        problems.append("The panel has no markers")
    df["Copies"] = df["Copies"].astype("Int64") if not problems else df["Copies"]
    return df.reset_index(drop=True), problems


def parse_pasted(text: str) -> pd.DataFrame:
    """Rows copied from Excel (tab separated; comma, semicolon also accepted).

    With a header row the columns are recognised by name; without one the order is Marker, Rate, Copies,
    Two-step percentage (the last two optional). Decimal commas (Dutch Excel) are accepted.
    """
    lines = [line for line in text.strip("\n").splitlines() if line.strip()]
    if not lines:
        return pd.DataFrame(columns=COLUMNS)
    sep = "\t" if "\t" in lines[0] else ";" if ";" in lines[0] else ","
    rows = pd.DataFrame([[cell.strip() for cell in line.split(sep)] for line in lines])  # rows may differ in length
    first = rows.iloc[0].fillna("").str.strip().tolist()
    has_header = len(first) > 1 and pd.isna(pd.to_numeric(first[1].replace(",", "."), errors="coerce"))
    if has_header:
        names = []
        for cell in first:
            low = cell.lower()
            match = next((column for column, words in HEADER_WORDS.items()
                          if column not in names and any(w in low for w in words)), None)
            names.append(match or f"ignored_{len(names)}")
        rows = rows.iloc[1:]
    else:
        names = ["Marker", "Rate", "Copies", "Two_step_percent"][:rows.shape[1]] + \
            [f"ignored_{i}" for i in range(max(0, rows.shape[1] - 4))]
    rows.columns = names
    return rows.reindex(columns=COLUMNS)


def open_folder():
    from MalePedigreeToolbox.gui.main_gui import open_with_system  # here: main_gui imports this module
    open_with_system(PANEL_DIR)


# ---- page -------------------------------------------------------------------------------------------------------

PASTE_HELP = ("Copy the cells in Excel and paste them here. Columns: Marker, Rate (total mutation rate of the marker "
              "per generation), Copies (optional, default 1) and Two-step % (optional, default "
              f"{DEFAULT_TWO_STEP_PERCENT:g}). A header row is recognised by its names; without one the columns must "
              "be in this order.")


def panels_page(container: ui.column, on_change=lambda: None):
    """on_change: called after a panel is created or deleted (to update the panel list in the header)."""
    state = {"name": None}

    with container:
        ui.label("A panel holds the Y-STRs of a kit with their total mutation rate, number of copies and the share "
                 "of mutations that are two-step (default 3%). The panel chosen at the top of the window is used "
                 "by Generational distance, and by Dendrograms and Full analysis when weighing by mutation rate. Panels are stored as CSV files in "
                 f"{PANEL_DIR}.").classes("text-body2 opacity-80")
        with ui.row().classes("w-full items-center"):
            chooser = ui.select([], label="Panel", on_change=lambda e: show(e.value)).classes("w-72")
            ui.button("New", icon="add", on_click=lambda: new_dialog()).props("flat")
            ui.button("Duplicate", icon="content_copy", on_click=lambda: new_dialog(copy=True)).props("flat")
            ui.button("Delete", icon="delete", on_click=lambda: delete_dialog()).props("flat color=negative")
            ui.button("Open folder", icon="folder", on_click=open_folder).props("flat")
        grid = ui.aggrid({
            "columnDefs": [
                {"field": "Marker", "headerName": "Marker", "editable": True},
                {"field": "Rate", "headerName": "Total mutation rate", "editable": True},
                {"field": "Copies", "headerName": "Copies", "editable": True},
                {"field": "Two_step_percent", "headerName": f"Two-step % (empty = {DEFAULT_TWO_STEP_PERCENT:g})",
                 "editable": True},
            ],
            "rowData": [], "rowSelection": {"mode": "multiRow"}, "singleClickEdit": True,
            "stopEditingWhenCellsLoseFocus": True,
            "defaultColDef": {"sortable": True, "resizable": True, "flex": 1},
        }, theme="quartz").classes("w-full h-[30rem]")
        with ui.row().classes("w-full items-center"):
            ui.button("Add row", icon="playlist_add", on_click=lambda: add_rows(pd.DataFrame([{"Marker": ""}])))\
                .props("flat")
            ui.button("Paste rows from Excel", icon="content_paste", on_click=lambda: paste_dialog()).props("flat")
            ui.button("Remove selected rows", icon="playlist_remove", on_click=lambda: remove_selected())\
                .props("flat")
            ui.space()
            ui.button("Save", icon="save", on_click=lambda: save()).props("unelevated")

    def refresh(select: str = None):
        names = panel_names()
        chooser.set_options(names)
        chooser.value = select if select in names else (names[0] if names else None)
        if chooser.value is None:
            show(None)

    def set_rows(df: pd.DataFrame):
        grid.options["rowData"] = df.astype(object).where(df.notna(), None).to_dict("records")
        grid.update()

    def show(name):
        state["name"] = name
        set_rows(load_panel(name) if name else pd.DataFrame(columns=COLUMNS))

    async def current_rows() -> pd.DataFrame:
        return pd.DataFrame(await grid.get_client_data(), columns=COLUMNS)

    async def add_rows(rows: pd.DataFrame):
        set_rows(pd.concat([await current_rows(), rows.reindex(columns=COLUMNS)], ignore_index=True))

    async def remove_selected():
        selected = await grid.get_selected_rows()
        if not selected:
            ui.notify("Tick the rows to remove first.", type="info")
            return
        rows = await current_rows()
        drop = {(str(r.get("Marker")), str(r.get("Rate"))) for r in selected}
        set_rows(rows[[(str(m), str(r)) not in drop for m, r in zip(rows.Marker, rows.Rate)]])

    async def save():
        if state["name"] is None:
            ui.notify("Make a panel first (New).", type="warning")
            return
        panel, problems = clean_panel(await current_rows())
        if problems:
            ui.notify("Not saved. " + " | ".join(problems), type="negative", multi_line=True, timeout=0,
                      close_button=True)
            return
        panel.to_csv(panel_path(state["name"]), index=False)
        set_rows(panel)
        ui.notify(f"Saved panel {state['name']} ({len(panel)} markers)", type="positive")

    def paste_area():
        ui.label(PASTE_HELP).classes("text-caption")
        return ui.textarea(placeholder="DYS19\t0.0029\t1\nDYF387S1\t0.0102\t2\t3").classes("w-full font-mono") \
            .props("outlined rows=10")

    def paste_dialog():
        with ui.dialog() as dialog, ui.card().classes("w-[40rem]"):
            ui.label("Paste rows from Excel").classes("text-h6")
            area = paste_area()
            replace = ui.switch("Replace all rows of this panel")

            async def apply():
                rows = parse_pasted(area.value or "")
                if replace.value:
                    set_rows(rows)
                else:
                    await add_rows(rows)
                dialog.close()
                ui.notify(f"{len(rows)} rows pasted; check them and press Save.", type="info")
            with ui.row().classes("w-full justify-end"):
                ui.button("Cancel", on_click=dialog.close).props("flat")
                ui.button("Paste", on_click=apply).props("unelevated")
        dialog.open()

    def new_dialog(copy: bool = False):
        if copy and state["name"] is None:
            ui.notify("Choose a panel to duplicate first.", type="info")
            return
        with ui.dialog() as dialog, ui.card().classes("w-[40rem]"):
            ui.label(f"Duplicate panel {state['name']}" if copy else "New panel").classes("text-h6")
            name = ui.input("Name", value=f"{state['name']} copy" if copy else "").classes("w-full")
            area = None if copy else paste_area()

            async def create():
                new = safe_name(name.value)
                if not new:
                    ui.notify("Give the panel a name.", type="warning")
                    return
                if panel_path(new).exists():
                    ui.notify(f"A panel called {new} already exists.", type="warning")
                    return
                rows = await current_rows() if copy else parse_pasted(area.value or "")
                panel, problems = clean_panel(rows)
                if problems and not (len(problems) == 1 and problems[0] == "The panel has no markers"):
                    ui.notify("Not created. " + " | ".join(problems), type="negative", multi_line=True, timeout=0,
                              close_button=True)
                    return
                panel.to_csv(panel_path(new), index=False)
                dialog.close()
                refresh(new)
                on_change()
                ui.notify(f"Panel {new} created with {len(panel)} markers.", type="positive")
            with ui.row().classes("w-full justify-end"):
                ui.button("Cancel", on_click=dialog.close).props("flat")
                ui.button("Create", on_click=create).props("unelevated")
        dialog.open()

    def delete_dialog():
        if state["name"] is None:
            return
        with ui.dialog() as dialog, ui.card():
            ui.label(f"Delete panel {state['name']}? This removes its file.")

            def delete():
                panel_path(state["name"]).unlink(missing_ok=True)
                dialog.close()
                refresh()
                on_change()
            with ui.row().classes("w-full justify-end"):
                ui.button("Cancel", on_click=dialog.close).props("flat")
                ui.button("Delete", on_click=delete, color="negative").props("unelevated")
        dialog.open()

    refresh()
