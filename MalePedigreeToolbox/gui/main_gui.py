"""
Male Pedigree Toolbox graphical interface (NiceGUI).

The forms are generated from the command line parser in main.py, so every command and option of the CLI is available
here with the same names, defaults and help texts. A command runs in a background thread through main.main(); its log
is shown live and the files it writes are shown in the app afterwards (tables, figures) or can be opened directly.

Run with `mpt_gui` (own desktop window) or `mpt_gui --browser` (in the web browser, e.g. when no desktop window
backend is available).
"""

import argparse
import os
import subprocess
import sys
import time
import traceback
from pathlib import Path
from threading import Thread

import pandas as pd
from nicegui import app, ui

from MalePedigreeToolbox import __version__, main, thread_termination
from MalePedigreeToolbox.gui import panels
from MalePedigreeToolbox.gui.dendrogram_viewer import dendrogram_viewer
from MalePedigreeToolbox.gui.prediction_viewer import prediction_viewer
from MalePedigreeToolbox import distances, mutation_diff, utility
from MalePedigreeToolbox.generational_distance_prediction.exact_predict import OUT_SUFFIX as PREDICTION_SUFFIX
from MalePedigreeToolbox.gui.help_texts import HELP

# ---- command metadata -------------------------------------------------------------------------------------------

PAGES = [  # (subcommand, title, icon)
    ("all", "Full analysis", "auto_awesome"),
    ("distances", "Pairwise distances", "account_tree"),
    ("pairwise_mutation", "Pairwise mutations", "compare_arrows"),
    ("pedigree_mutation", "Pedigree mutations", "family_restroom"),
    ("dendrograms", "Dendrograms", "schema"),
    ("prediction", "Meiotic distance", "timeline"),
    ("results", "Open results", "folder_open"),  # not a command: browse an earlier output folder
    ("panels", "Panels", "inventory_2"),  # not a command: the panel editor
]
TREE_SUFFIX = "_dendrogram.json"
RATE_OPTIONS = {"rates", "mutation_rates"}  # filled in from the active panel instead of a file field
SHARED_OPTIONS = {"run_name", "tgf_folder", "allele_file", "outdir", "dist_file", "full_marker_csv", "input"}  # kept per session
NEXT_STEP = {  # output file name ending -> (page, option) it is the input of
    distances.DISTANCE_SUFFIX: ("pairwise_mutation", "dist_file"),
    mutation_diff.FULL_SUFFIX: ("dendrograms", "full_marker_csv"),
    mutation_diff.PER_PAIR_SUFFIX: ("prediction", "input"),
}


def next_step(path: Path):
    """(page, option) the file is an input of, or None."""
    return next((target for suffix, target in NEXT_STEP.items() if path.name.endswith(suffix)), None)
PAGE_TITLES = {name: title for name, title, _ in PAGES}
ASSETS = Path(__file__).parent / "assets"
NAVY, BLUE = "#082444", "#016DC6"  # logo colours
TABLE_SUFFIXES = {".csv", ".tsv"}
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".svg"}
MAX_TABLE_ROWS = 5000  # shortcut: tables above this are cut off in the viewer, open the file for the full table


def subcommand_parsers() -> dict:
    parser = main.get_argument_parser()
    action = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction))  # noqa
    helps = {choice.dest: choice.help for choice in action._choices_actions}  # noqa
    return {name: (sub, helps.get(name, "")) for name, sub in action.choices.items()}


def field_kind(action: argparse.Action) -> str:
    """Decide which input widget an argparse option gets."""
    if isinstance(action, argparse._StoreTrueAction):  # noqa
        return "switch"
    metavar = str(action.metavar or "")
    if metavar.startswith("FILE"):
        return "file"
    if metavar.startswith("PATH") or "folder" in action.dest or action.dest == "outdir":
        return "folder"
    if action.type in (int, float):
        return "number"
    return "text"


LABELS = {"outdir": "Output folder", "tgf_folder": "TGF folder", "run_name": "Run name",
          "dist_file": f"Distances file (…{distances.DISTANCE_SUFFIX})",
          "full_marker_csv": f"Full mutations file (…{mutation_diff.FULL_SUFFIX})",
          "min_dist": "Minimum dendrogram distance",
          "input": f"Mutations per pair file (…{mutation_diff.PER_PAIR_SUFFIX})", "rates": "Mutation rate file",
          "generations": "Maximum number of meioses (G)", "newick": "Also write Newick files", "plots": "Write plots (PDF)",
          "prediction_file": "Write prediction input file"}


GUI_REQUIRED = {"run_name"}  # optional on the command line, asked for in the GUI


def label_of(action: argparse.Action) -> str:
    label = LABELS.get(action.dest, action.dest.replace("_", " ").capitalize())
    required = action.required or action.dest in GUI_REQUIRED or isinstance(action, argparse._StoreTrueAction)  # noqa
    return label + ("" if required else " (optional)")


def build_arguments(subcommand: str, actions: list, values: dict, log_name: str) -> list:
    arguments = ["-f", "-ln", log_name, subcommand]
    for action in actions:
        value = values.get(action.dest)
        flag = action.option_strings[0]
        if field_kind(action) == "switch":
            if value:
                arguments.append(flag)
        elif value not in (None, ""):
            if action.type is int:
                value = int(value)
            arguments += [flag, str(value)]
    return arguments


def open_with_system(path: Path):
    if sys.platform.startswith("win"):
        os.startfile(path)  # noqa
    else:
        subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(path)])


# ---- running a command ------------------------------------------------------------------------------------------

class CommandRun(Thread):
    def __init__(self, arguments: list):
        super().__init__(daemon=True)
        self.arguments = arguments
        self.error = ""

    def run(self):
        try:
            main.main(*self.arguments, is_gui=True)
        except BaseException as e:  # noqa: catches SystemExit from argparse too
            self.error = f"{type(e).__name__}: {e}\n{traceback.format_exc()}" if not isinstance(e, SystemExit) else \
                "The command stopped; see the log above for the reason."


# ---- page building ----------------------------------------------------------------------------------------------

async def pick_path(target: ui.input, folder: bool):
    window = app.native.main_window
    if window is None:
        ui.notify("Type or paste the path; file dialogs are only available in the desktop window.", type="info")
        return
    import webview
    dialog = webview.FileDialog.FOLDER if folder else webview.FileDialog.OPEN
    result = await window.create_file_dialog(dialog_type=dialog)
    if result:
        target.value = result[0]


def help_button(dest: str):
    """A "?" button that opens the longer help of an option."""
    if dest not in HELP:
        return
    with ui.dialog() as dialog, ui.card().classes("w-[40rem] max-w-full"):
        ui.markdown(HELP[dest]).classes("text-sm")
        ui.button("Close", on_click=dialog.close).props("flat").classes("self-end")
    ui.button(icon="help_outline", on_click=dialog.open).props("flat round dense size=sm color=grey-7") \
        .tooltip("More information")


def command_form(subcommand: str, sub: argparse.ArgumentParser, description: str, shared: dict, go):
    """shared: values carried between pages (SHARED_OPTIONS and inputs handed over from a previous run);
    go(page): open another page."""
    actions = sorted((a for a in sub._actions if a.dest != "help"), key=lambda a: a.dest != "run_name")  # noqa
    fields = {}
    with ui.card().classes("w-full"):
        ui.label(description).classes("text-body2 opacity-80")
        for action in actions:
            kind = field_kind(action)
            help_text = (action.help or "").replace("%%", "%")
            if kind == "switch":
                with ui.row().classes("items-center gap-1"):
                    fields[action.dest] = ui.switch(label_of(action), value=bool(action.default)).tooltip(help_text)
                    help_button(action.dest)
            elif kind == "number":
                with ui.row().classes("items-center gap-1"):
                    fields[action.dest] = ui.number(label_of(action), value=action.default,
                                                    format="%d" if action.type is int else None).classes("w-64") \
                        .tooltip(help_text)
                    help_button(action.dest)
            elif action.dest in RATE_OPTIONS:
                with ui.row().classes("items-center gap-1"):
                    if action.required:  # prediction: always the active panel
                        ui.icon("inventory_2", color="primary")
                        ui.label().bind_text_from(shared, "panel", lambda n: f"Mutation rates from panel: {n}")
                    else:  # dendrograms: weigh or not
                        fields[action.dest] = ui.switch("Weigh markers by mutation rate")
                        ui.label().classes("text-grey-7").bind_text_from(shared, "panel", lambda n: f"(panel {n})")
                    help_button(action.dest)
                continue
            else:
                with ui.row().classes("w-full items-center no-wrap"):
                    field = ui.input(label_of(action), value=action.default if isinstance(action.default, str)
                                     and action.default not in ("0", "no_value") else None) \
                        .classes("grow").props("clearable").tooltip(help_text)
                    if kind in ("file", "folder"):
                        ui.button(icon="folder_open" if kind == "folder" else "description",
                                  on_click=lambda f=field, k=kind: pick_path(f, k == "folder")) \
                            .props("flat round").tooltip("Browse")
                    help_button(action.dest)
                    fields[action.dest] = field
                    if shared.get(action.dest):
                        field.value = shared[action.dest]
                source = shared.get("filled_from", {}).get(action.dest)
                note = ui.label(f"Filled in from the {source} run. Clear it (✕) or browse to use another file.") \
                    .classes("text-caption text-primary -mt-2") if source and field.value else None
                if action.dest in SHARED_OPTIONS:
                    def remember(e, d=action.dest, n=note):
                        shared[d] = e.value
                        if shared.get("filled_from", {}).pop(d, None) and n:  # the user chose another file
                            n.set_visibility(False)
                    field.on_value_change(remember)
            if kind != "switch" and help_text:
                ui.label(help_text).classes("text-caption text-grey-6 -mt-2")
        with ui.row().classes("w-full justify-end"):
            run_button = ui.button("Run", icon="play_arrow").props("unelevated size=lg")

    status = ui.row().classes("w-full items-center gap-4")
    with ui.expansion("Log", icon="article").classes("w-full").props("dense") as log_box:
        log_view = ui.log(max_lines=2000).classes("w-full h-64 font-mono text-xs")
    results = ui.column().classes("w-full")

    def missing_required() -> list:
        missing = [label_of(a) for a in actions if (a.required or a.dest in GUI_REQUIRED)
                   and a.dest not in RATE_OPTIONS and not fields[a.dest].value]
        uses_panel = any(a.dest == "rates" for a in actions) or (fields.get("mutation_rates") and
                                                                fields["mutation_rates"].value)
        if uses_panel and not panels.panel_path(shared["panel"] or "").is_file():
            missing.append("a panel (choose one at the top)")
        return missing

    def start():
        missing = missing_required()
        if missing:
            ui.notify("Please fill in: " + ", ".join(missing), type="warning")
            return
        values = {dest: field.value for dest, field in fields.items()}
        panel_file = str(panels.panel_path(shared["panel"] or ""))
        if any(a.dest == "rates" for a in actions):
            values["rates"] = panel_file
        if "mutation_rates" in values:
            values["mutation_rates"] = panel_file if values["mutation_rates"] else None
        outdir = Path(values["outdir"])
        outdir.mkdir(parents=True, exist_ok=True)
        log_dir = outdir / utility.LOG_FOLDER
        log_dir.mkdir(exist_ok=True)
        log_name = main.get_log_file_name("no_value", log_dir, f"{utility.sanitize_string(values['run_name'])}_"
                                                               f"{subcommand}")
        thread_termination.clear_semaphore()
        run = CommandRun(build_arguments(subcommand, actions, values, log_name))
        started = time.time()
        run.start()
        show_running(run, log_dir / log_name, outdir, started)

    def show_running(run: CommandRun, log_file: Path, outdir: Path, started: float):
        log_view.clear()
        log_box.open()
        results.clear()
        status.clear()
        with status:
            spinner = ui.spinner(size="md")
            state = ui.label("Running...")
            stop = ui.button("Cancel", icon="stop", color="negative",
                             on_click=lambda: (thread_termination.request_exit(), state.set_text("Cancelling...")))
        position = {"bytes": 0}

        def poll():
            if log_file.exists():
                with open(log_file) as f:
                    f.seek(position["bytes"])
                    new = f.read()
                    position["bytes"] = f.tell()
                for line in new.splitlines():
                    log_view.push(line)
            if run.is_alive():
                return
            timer.cancel()
            spinner.delete()
            stop.delete()
            if run.error:
                log_view.push(run.error)
                state.set_text("Failed")
                ui.notify("The command failed; see the log.", type="negative")
            else:
                log_box.close()
                state.set_text(f"Finished in {time.time() - started:.1f} s")
                ui.notify("Finished", type="positive")
            with status:
                ui.button("Open output folder", icon="folder", on_click=lambda: open_with_system(outdir)).props("flat")
            show_results(outdir, started)

        timer = ui.timer(0.5, poll)

    def show_results(outdir: Path, started: float):
        files = sorted(p for p in outdir.rglob("*") if p.is_file() and p.stat().st_mtime >= started - 1
                       and p.suffix.lower() != ".log")
        with results:
            if not files:
                ui.label("No output files were written.").classes("text-grey-7")
                return
            # autofill: every new file that is an input elsewhere is filled in there (the newest run wins)
            for path in files:
                if next_step(path):
                    option = next_step(path)[1]
                    shared[option] = str(path)
                    shared.setdefault("filled_from", {})[option] = PAGE_TITLES[subcommand]
            file_browser(files, outdir, shared, go)

    run_button.on_click(start)


def file_browser(files: list, outdir: Path, shared: dict, go):
    """Result files: hand-over buttons, a file list and a preview of the selected file."""
    ui.label(f"Results ({len(files)} files)").classes("text-h6")
    with ui.row().classes("items-center"):
        for path in files:
            if next_step(path):
                page, option = next_step(path)
                ui.button(f"Use {path.name} in {PAGE_TITLES[page]}", icon="arrow_forward",
                          on_click=lambda p=path, pg=page, o=option: (shared.__setitem__(o, str(p)), go(pg))) \
                    .props("outline no-caps")
    if len(files) == 1:  # nothing to choose from: use the full width for the preview
        show_file(files[0])
        return
    with ui.splitter(value=28).classes("w-full border rounded") as splitter:
        with splitter.before:
            tree = ui.tree(folder_nodes(files, outdir), on_select=lambda e: select(e.value)).props("dense") \
                .classes("w-full text-sm")
        with splitter.after:
            preview = ui.column().classes("w-full p-2")

    def select(key):
        if key is None or Path(key).is_dir():  # clicking a folder only opens or closes it
            return
        preview.clear()
        with preview:
            show_file(Path(key))

    tree.expand([str(outdir / folder) for folder in {p.relative_to(outdir).parts[0] for p in files}
                 if (outdir / folder).is_dir()])
    first = next((p for p in files if p.name.endswith((TREE_SUFFIX, PREDICTION_SUFFIX))), files[0])
    tree.expand([str(parent) for parent in first.parents if outdir in parent.parents])
    tree.select(str(first))
    select(str(first))


def folder_nodes(files: list, outdir: Path) -> list:
    """Nested tree nodes (folders first, then files) of the files below outdir; node id = the full path."""
    root = {}
    for path in files:
        level = root
        for part in path.relative_to(outdir).parts[:-1]:
            level = level.setdefault(part, {})
        level[path.name] = path

    def nodes(level: dict, base: Path) -> list:
        folders = [{"id": str(base / name), "label": name, "icon": "folder", "children": nodes(content, base / name)}
                   for name, content in sorted(level.items()) if isinstance(content, dict)]
        leaves = [{"id": str(content), "label": name, "icon": file_icon(content)}
                  for name, content in sorted(level.items()) if not isinstance(content, dict)]
        return folders + leaves
    return nodes(root, outdir)


def file_icon(path: Path) -> str:
    if path.name.endswith((TREE_SUFFIX, PREDICTION_SUFFIX)):
        return "insights"
    suffix = path.suffix.lower()
    if suffix in TABLE_SUFFIXES:
        return "table_chart"
    if suffix in IMAGE_SUFFIXES or suffix == ".pdf":
        return "image"
    return "description"


def show_file(path: Path):
    with ui.row().classes("items-center"):
        ui.label(str(path)).classes("text-caption text-grey-7")
        ui.button("Open", icon="open_in_new", on_click=lambda p=path: open_with_system(p)).props("flat dense")
    suffix = path.suffix.lower()
    try:
        if path.name.endswith(TREE_SUFFIX):
            dendrogram_viewer(path)
        elif path.name.endswith(PREDICTION_SUFFIX):
            prediction_viewer(path)
        elif suffix in TABLE_SUFFIXES:
            df = pd.read_csv(path, sep="\t" if suffix == ".tsv" else ",")
            if len(df) > MAX_TABLE_ROWS:
                ui.label(f"Showing the first {MAX_TABLE_ROWS} of {len(df)} rows.").classes("text-caption")
                df = df.head(MAX_TABLE_ROWS)
            df = df.loc[:, [not str(c).startswith("Unnamed") for c in df.columns]]
            df.columns = [str(c) for c in df.columns]
            numeric = df.select_dtypes("float").columns
            df[numeric] = df[numeric].apply(lambda col: col.map(lambda v: float(f"{v:.4g}")))
            ui.aggrid.from_pandas(df.fillna(""), theme="quartz", auto_size_columns=False, options={
                "defaultColDef": {"sortable": True, "filter": True, "resizable": True, "minWidth": 90},
                "autoSizeStrategy": {"type": "fitCellContents"}, "pagination": True, "paginationPageSize": 100,
            }).classes("w-full h-[32rem]")
        elif suffix in IMAGE_SUFFIXES:
            ui.image(app.add_static_file(local_file=path)).classes("max-w-full").props("fit=contain")
        elif suffix == ".pdf":
            url = app.add_static_file(local_file=path, single_use=False)
            ui.element("iframe").props(f'src="{url}"').classes("w-full h-[40rem] border-0")
        else:
            ui.label("No preview for this file type; use Open.").classes("text-grey-7")
    except Exception as e:  # a broken output file must not break the app
        ui.label(f"Could not show this file: {e}").classes("text-negative")


def results_page(container, shared: dict, go):
    """Browse the files of an earlier output folder with the same previews as after a run."""
    with container:
        ui.label("Open the results of an earlier run: tables, figures, the dendrogram viewer and the meiotic distance "
                 "explorer.").classes("text-body2 opacity-80")
        with ui.row().classes("w-full items-center no-wrap"):
            folder = ui.input("Output folder", value=shared.get("outdir")).classes("grow").props("clearable")
            ui.button(icon="folder_open", on_click=lambda: pick_path(folder, True)).props("flat round") \
                .tooltip("Browse")
        area = ui.column().classes("w-full")

    def scan():
        area.clear()
        path = Path(folder.value or "")
        if not folder.value or not path.is_dir():
            return
        files = sorted(p for p in path.rglob("*") if p.is_file() and p.suffix.lower() != ".log")
        with area:
            if files:
                file_browser(files, path, shared, go)
            else:
                ui.label("No result files in this folder.").classes("text-grey-7")

    folder.on_value_change(lambda _: scan())
    scan()


def root():
    parsers = subcommand_parsers()
    ui.colors(primary=BLUE, secondary=NAVY)
    # Quasar marks dark mode with body--dark: show the matching logo
    ui.add_css(".body--dark .mpt-logo-light, body:not(.body--dark) .mpt-logo-dark {display: none !important}"
               ".mpt-active {background: #E3EFFA} .body--dark .mpt-active {background: rgba(1, 109, 198, 0.3)}")
    dark = ui.dark_mode()
    with ui.header().classes("items-center justify-between").style(f"background-color: {NAVY}"):
        with ui.row().classes("items-center"):
            ui.image("/mpt-assets/icon.png").classes("w-9 h-9 rounded bg-white")
            ui.label("Male Pedigree Toolbox").classes("text-h6")
            ui.label(f"v{__version__}").classes("text-caption opacity-70")
        with ui.row().classes("items-center"):
            panel_select = ui.select(panels.panel_names(), label="Panel", on_change=lambda e: panels.set_active(e.value)) \
                .props("dark dense options-dense color=white").classes("w-56") \
                .tooltip("Y-STR panel whose mutation rates are used; edit panels on the Panels page")
            ui.button(icon="dark_mode", on_click=dark.toggle).props("flat round color=white").tooltip("Dark mode")

    with ui.left_drawer(value=True, bordered=True).classes("p-0") as drawer:
        drawer.props("width=240")
        ui.image("/mpt-assets/logo.png").classes("w-full bg-white mpt-logo-light")
        ui.image("/mpt-assets/logo_dark.png").classes("w-full mpt-logo-dark")
        ui.separator()
        menu = ui.list().classes("w-full")
    content = ui.column().classes("w-full max-w-5xl mx-auto p-4")
    shared = {"panel": panels.get_active()}
    panel_select.bind_value(shared, "panel")
    panel_select.value = shared["panel"]

    def panels_changed():
        panel_select.set_options(panels.panel_names())
        shared["panel"] = panels.get_active()

    def go(subcommand: str):
        show(subcommand, PAGE_TITLES[subcommand])

    def show(subcommand: str, title: str):
        content.clear()
        with content:
            ui.label(title).classes("text-h5")
        if subcommand == "panels":
            panels.panels_page(content, panels_changed)
        elif subcommand == "results":
            results_page(content, shared, go)
        else:
            sub, description = parsers[subcommand]
            with content:
                command_form(subcommand, sub, description, shared, go)
        for item, name in menu_items:
            item.classes(add="mpt-active text-primary" if name == subcommand else "",
                         remove="" if name == subcommand else "mpt-active text-primary")

    menu_items = []
    with menu:
        for subcommand, title, icon in PAGES:
            with ui.item(on_click=lambda s=subcommand, t=title: show(s, t)) as item:
                with ui.item_section().props("avatar"):
                    ui.icon(icon)
                with ui.item_section():
                    ui.item_label(title)
            menu_items.append((item, subcommand))
    show(*PAGES[0][:2])


def mpt_gui(arguments=None):
    """Start the GUI. Options: --browser (open in the web browser), --port PORT."""
    parser = argparse.ArgumentParser(prog="mpt_gui", description="Male Pedigree Toolbox graphical interface")
    parser.add_argument("--browser", action="store_true", help="Open in the web browser instead of a desktop window")
    parser.add_argument("--port", type=int, default=None, help="Port for the local server (default: chosen freely)")
    parser.add_argument("--no-show", action="store_true", help="Do not open a browser (with --browser)")
    args = parser.parse_args(arguments)
    utility.use_bundled_graphviz()
    native = not args.browser
    if native:
        try:
            import webview  # noqa: F401
        except ImportError:
            print("pywebview is not installed; opening in the web browser instead.")
            native = False
    app.add_static_files("/mpt-assets", ASSETS)
    # window icon; on Windows pywebview loads it with System.Drawing.Icon, which only accepts .ico (a PNG crashes it)
    app.native.start_args["icon"] = str(ASSETS / ("icon.ico" if sys.platform == "win32" else "icon.png"))
    ui.run(root, title="Male Pedigree Toolbox", native=native, window_size=(1280, 860) if native else None,
           host="127.0.0.1", port=args.port, reload=False, show=not args.no_show, show_welcome_message=not native, favicon=ASSETS / "icon.ico")


if __name__ in {"__main__", "__mp_main__"}:
    import multiprocessing
    multiprocessing.freeze_support()  # the frozen app starts worker and window processes from its own executable
    mpt_gui()
