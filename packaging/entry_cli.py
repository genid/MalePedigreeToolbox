"""Entry point of the frozen command-line program (PyInstaller)."""
import multiprocessing

if __name__ == "__main__":
    multiprocessing.freeze_support()
    from MalePedigreeToolbox.main import command_line_main
    command_line_main()
