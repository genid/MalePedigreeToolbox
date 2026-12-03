"""Entry point of the frozen desktop app (PyInstaller)."""
import multiprocessing

if __name__ == "__main__":
    multiprocessing.freeze_support()  # worker and window processes are started from this executable
    from MalePedigreeToolbox.gui.main_gui import mpt_gui
    mpt_gui()
