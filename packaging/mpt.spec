# -*- mode: python ; coding: utf-8 -*-
"""
PyInstaller build of the desktop app and the command-line program, on Windows, macOS and Linux.

Run from the repository root:  pyinstaller packaging/mpt.spec
Environment: MPT_GRAPHVIZ_DIR = a folder with Graphviz (a conda environment holding only graphviz); it is shipped
as 'graphviz' and found by utility.use_bundled_graphviz(). Output: dist/MalePedigreeToolbox (app) and dist/mpt (CLI);
on macOS also dist/MalePedigreeToolbox.app.
"""
import os
import sys
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

ROOT = os.path.abspath(os.path.join(SPECPATH, ".."))
PKG = os.path.join(ROOT, "MalePedigreeToolbox")
ASSETS = os.path.join(PKG, "gui", "assets")
graphviz_dir = os.environ.get("MPT_GRAPHVIZ_DIR")

datas = [(ASSETS, "MalePedigreeToolbox/gui/assets"),
         (os.path.join(PKG, "default_panels"), "MalePedigreeToolbox/default_panels")]
if graphviz_dir and sys.platform != "darwin":  # macOS: copied in after the build (ditto), see release.yml
    datas.append((graphviz_dir, "graphviz"))
hidden = ["sklearn.neighbors._partition_nodes"] + collect_submodules("MalePedigreeToolbox")
cli_hidden = [m for m in hidden if ".gui" not in m]
# the command line needs none of the desktop app (NiceGUI, pywebview, Qt): leaving them out makes it much smaller
CLI_EXCLUDES = ["MalePedigreeToolbox.gui", "nicegui", "webview", "PyQt6", "PyQt5", "PySide6", "qtpy", "fastapi",
                "uvicorn", "starlette", "clr", "pythonnet", "objc", "AppKit", "WebKit"]
icon = os.path.join(ASSETS, "icon.ico" if sys.platform == "win32" else "icon.png")


def build(entry, name, windowed, extra_datas=(), hiddenimports=hidden, excludes=()):
    a = Analysis([os.path.join(SPECPATH, entry)], pathex=[ROOT], datas=datas + list(extra_datas),
                 hiddenimports=hiddenimports, excludes=["MalePedigreeToolbox.MPT_Newick_update", *excludes],
                 noarchive=False)
    exe = EXE(PYZ(a.pure), a.scripts, [], exclude_binaries=True, name=name, console=not windowed, icon=icon,
              upx=False)
    return COLLECT(exe, a.binaries, a.datas, name=name, upx=False)


app = build("entry_gui.py", "MalePedigreeToolbox", windowed=True,
            extra_datas=collect_data_files("nicegui") + collect_data_files("webview"))
cli = build("entry_cli.py", "mpt", windowed=False, hiddenimports=cli_hidden, excludes=CLI_EXCLUDES)
if sys.platform == "darwin":
    BUNDLE(app, name="MalePedigreeToolbox.app", icon=icon, bundle_identifier="nl.erasmusmc.malepedigreetoolbox",
           info_plist={"NSHighResolutionCapable": True})
