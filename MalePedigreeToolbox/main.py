#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
The main starting point of the Male pedigree toolbox pipeline
Author: Bram van Wersch

NOTE:
IMPORTANT: Python3.6 or higher needs to be used because some of the modules rely on sorted dictionaries
"""

# library imports
import argparse
import logging
import multiprocessing
from typing import Union
import time
import datetime
import sys
import os
from sys import argv
from pathlib import Path
import re

# own imports
from MalePedigreeToolbox import utility
from MalePedigreeToolbox import thread_termination

if sys.version_info <= (3, 6):
    raise SystemExit(f"Minimal python version required is 3.6, detected version"
                     f" {'.'.join(map(str, list(sys.version_info)[:3]))}")

LOG: Union[logging.Logger, None] = None
FORCE: bool = False
RUNNING_GUI: bool = True


class CustomArgParser(argparse.ArgumentParser):
    """User as custom argument parser to make sure errors are called with the gui"""

    def error(self, message):
        if RUNNING_GUI:
            raise argparse.ArgumentError(None, f'{self.prog}: error: {message}\n')
        else:
            super().error(message)


def command_line_main():
    """Called from the if __name__ == __main__"""
    multiprocessing.freeze_support()  # worker processes in the frozen (PyInstaller) executable
    utility.use_bundled_graphviz()
    # make sure to set certain values that are only applicable when calling script directly
    thread_termination.disable_thread_termination()
    global RUNNING_GUI
    RUNNING_GUI = False
    main()


@thread_termination.ThreadTerminable
def main(*arguments, is_gui=False):
    """Main entry point"""
    global RUNNING_GUI

    if not is_gui:
        thread_termination.disable_thread_termination()
        RUNNING_GUI = False

    parser = get_argument_parser()

    # for testing purposes without popen and gui
    arguments = argv[1:] if len(arguments) == 0 else arguments
    if '-f' in arguments or '--force' in arguments:
        global FORCE
        FORCE = True
    if "--version" in arguments:
        with open(Path(__file__).parent / "__init__.py") as f:
            version_match = re.search(
                r"^__version__ = ['\"]([^'\"]*)['\"]", f.read(), re.M
            )
            if version_match:
                print(f"MalePedigreeToolbox {version_match.group(1)}")
                return
            raise RuntimeError("Failed to find version string")
    try:
        name_space = parser.parse_args(arguments)
    except utility.MalePedigreeToolboxError as e:
        parser.error(str(e))
        return

    if name_space.subcommand is None:
        parser.error("No subcommand provided")  # noqa
    log_dir = utility.module_dir(name_space.outdir, utility.LOG_FOLDER)
    log_file_name = get_log_file_name(name_space.log_name, log_dir,
                                      f"{utility.run_name(name_space)}_{name_space.subcommand}")

    start_time = time.time()
    # needs to be after parsing!!!!
    setup_logger(start_time, name_space.log_level, log_file_name, log_dir)
    full_command = ' '.join(argv)
    LOG.info(f"Running MalePedigreeToolbox with command '{full_command}' from"
             f" {'command line ' if not RUNNING_GUI else 'GUI'}.")

    # all imports are locally to make sure libraries get only loaded when a certain command is chosen
    if not name_space.subcommand:
        parser.print_help()
        raise SystemExit("Please provide subcommand")
    elif name_space.subcommand == "distances":
        LOG.info("Loading libraries...")
        from MalePedigreeToolbox import distances
        distances.main(name_space)
    elif name_space.subcommand == "pairwise_mutation":
        LOG.info("Loading libraries...")
        from MalePedigreeToolbox import mutation_diff
        mutation_diff.main(name_space)
    elif name_space.subcommand == "dendrograms":
        LOG.info("Loading libraries...")
        from MalePedigreeToolbox import predict_pedigrees
        predict_pedigrees.main(name_space)
    elif name_space.subcommand == "pedigree_mutation":
        LOG.info("Loading libraries...")
        from MalePedigreeToolbox import infer_pedigree_mutations
        infer_pedigree_mutations.main(name_space)
    elif name_space.subcommand == "all":
        LOG.info("Loading libraries...")
        from MalePedigreeToolbox import run_it_all
        run_it_all.main(name_space)
    elif name_space.subcommand == "prediction":
        LOG.info("Loading libraries...")
        from MalePedigreeToolbox.generational_distance_prediction import exact_predict
        exact_predict.main(name_space)
    else:
        # should never reach here unless mistake was made by programmer
        raise SystemExit("Invalid subcommand, fix it!")
    LOG.info(f"The log file can be found at '{log_dir / log_file_name}'")
    for handler in [h for h in LOG.handlers if isinstance(h, logging.FileHandler)]:
        handler.close()  # release the log file (Windows cannot delete or move open files)
        LOG.removeHandler(handler)


def get_log_file_name(user_provided_name: str, directory: Path, base_name: str = "run") -> str:
    """The given name, or <base_name>.log made unique in the directory (base: <run name>_<command>)."""
    if user_provided_name != "no_value":
        return user_provided_name
    name = f"{base_name}.log"
    all_present_files = set(p.name for p in Path(directory).glob("*"))
    count = 1
    while name in all_present_files:
        name = f"{base_name}{count}.log"
        count += 1
    return name


def setup_logger(start_time: float, level: str, log_file_name: str, output_directory: Path):
    """
    instantiate the logger
    """
    log_file_loc = output_directory / log_file_name
    # make sure that a potentially existing logfile is emptied
    if os.path.exists(log_file_loc):
        open(log_file_loc, "w").close()

    if level == "basic":
        level = logging.INFO
    elif level == "debug":
        level = logging.DEBUG
    else:
        level = logging.WARNING

    logger = logging.getLogger("mpt")
    handlers = logger.handlers[:]
    for handler in handlers:
        handler.close()
        logger.removeHandler(handler)

    logger.propagate = False
    logger.setLevel(level)

    handler = logging.StreamHandler(sys.stdout)
    formatter = MyFormatter('%(levelname)s %(currentTime)s (%(passedTime)s sec) - %(message)s',
                            starttime=start_time)
    handler.setFormatter(formatter)
    logger.addHandler(handler)

    file_handler = logging.FileHandler(filename=log_file_loc)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)

    global LOG
    LOG = logger

    LOG.debug('Logger created')


class MyFormatter(logging.Formatter):
    """
    Copied from MultiGeneBlast (my code)
    """
    def __init__(self, fmt, starttime=time.time()):
        logging.Formatter.__init__(self, fmt)
        self._start_time = starttime

    def format(self, record):
        """
        Overwrite of the format function that prints the passed time and adds
        current time to the existing format
        :See: logging.Formatter.format()
        """
        # difference = datetime.datetime.now() - self._start_time
        record.passedTime = "{:.3f}".format(time.time() - self._start_time)
        record.currentTime = datetime.datetime.now().time()
        return super(MyFormatter, self).format(record)


def default_threads() -> int:
    return max(1, min(8, os.cpu_count() or 1))


def get_argument_parser() -> argparse.ArgumentParser:
    parser = CustomArgParser(description="Welcome to the male pedigree toolbox kit a toolbox for investigating "
                                         "pedigrees and estimating age based on y-chromosmal markers.",
                             epilog="Created by: Arwin Ralf, Diego Montiel Gonzalez and Bram van Wersch, 2023",)
    parser.add_argument("-ll", "--log_level",
                        help="Configure the logger for printing a certain level of information. 'basic': just simple "
                             "output, debug: all output including issues, 'silent': no output except warnings",
                        choices=["debug", "basic", "silent"], default='basic', metavar="STRING")
    parser.add_argument("-f", "--force", help="Force file/ directory creations regardless if they exist or not.",
                        action="store_true")  # the presence -f or --force will be checked before parcing
    parser.add_argument("-ln", "--log_name",
                        help="The name of the log file. If no name is provided a unique name will be chosen "
                             "automatically", default="no_value", metavar="STRING")

    # add subparsers for the different program functionalities into subcommand
    subparsers = parser.add_subparsers(dest="subcommand")
    add_pairwise_distance_subparser(subparsers)
    add_mutation_differentation_subparser(subparsers)
    add_infer_pedigree_mutations_parser(subparsers)
    add_dendogram_parser(subparsers)
    add_all_parser(subparsers)
    add_predict_parser(subparsers)
    for sub in subparsers.choices.values():
        sub.add_argument("-n", "--run_name", metavar="STRING",
                         help="Name of this run; all output files start with it (default: the name of the output "
                              "folder).")
    return parser


def add_pairwise_distance_subparser(subparsers):
    pairwise_dist_parser = subparsers.add_parser("distances",
                                                 help="This module calculates the pairwise distances (in meioses) of "
                                                      "all individuals in a predefined pedigree. The pedigree"
                                                      " structure needs to be provided in TFG format as can be "
                                                      "done easily using, e.g., yEd. Multiple TGF files in a single"
                                                      " folder can be analyzed together. Individuals with genotypic"
                                                      " data available need to receive a label, while individuals"
                                                      " without genotypic data should remain unlabeled.")
    pairwise_dist_parser.add_argument("-t", "--tgf_folder",  required=True,
                                      help="Folder name containing at least 1 .tgf file.", metavar="PATH",
                                      type=utility.check_tgf_folder)
    pairwise_dist_parser.add_argument("-o", "--outdir", help="Output directory for all files",
                                      required=True, metavar="PATH",
                                      type=lambda path: utility.check_create_out_folder(path, force=FORCE))


def add_mutation_differentation_subparser(subparsers):
    mutation_parser = subparsers.add_parser("pairwise_mutation",
                                            help="This module estimates the number of mutations that may have occured"
                                                 " between each pair that belong to the same pedigree. When combined"
                                                 " with the output file from the pairwise distance calculation this"
                                                 " module will also calculate the differentiation rates. Lastly this"
                                                 " module can produce an input file for the meiotic distance (prediction) command.")
    mutation_parser.add_argument("-af", "--allele_file", help="File containing the pedigree, individual and "
                                                              "genotypic information.",
                                 required=True, metavar="FILE", type=utility.check_in_file)
    mutation_parser.add_argument("-df", "--dist_file", help="File of distances between samples. This can be "
                                                            "generated with the help of the 'distances' command",
                                 metavar="FILE(OPTIONAL)", type=utility.check_in_file)
    mutation_parser.add_argument("-pf", "--prediction_file", help="Add this option if you want a file to be generated"
                                                                  " that can be used by the prediction command to"
                                                                  " calculate the meiotic distance between individuals "
                                                                  "in a pedigree.",
                                 action="store_true")
    mutation_parser.add_argument("-o", "--outdir", help="Output directory for all files",
                                 type=lambda path: utility.check_create_out_folder(path, force=FORCE),
                                 metavar="PATH", required=True)


def add_infer_pedigree_mutations_parser(subparsers):
    pedigree_parser = subparsers.add_parser("pedigree_mutation",
                                            help="This module will use both the genotypic information as the pedigree"
                                                 " information to estimate the total number of mutations that have"
                                                 " occured within the pedigree. The module will visualize the infered"
                                                 " mutations for each pedigree. Additional it will create a file with"
                                                 " estimations of the locus-specific mutation rates based on all"
                                                 " provided pedigrees together.")
    pedigree_parser.add_argument("-af", "--allele_file", help="File containing the pedigree, individual and genotypic"
                                                              " information.",
                                 required=True, metavar="FILE", type=utility.check_in_file)
    pedigree_parser.add_argument("-t", "--tgf_folder",  required=True,
                                 help="Folder name containing at least 1 .tgf file.", metavar="PATH",
                                 type=utility.check_tgf_folder)
    pedigree_parser.add_argument("-mm", "--minimum_mutations",
                                 help="Minimum mutations that need to be present in order for the pedigree to be drawn"
                                      " (default=1).",
                                 default=1, type=int, metavar="INT(OPTIONAL)")
    pedigree_parser.add_argument("-th", "--threads", type=int, default=default_threads(), metavar="INT(OPTIONAL)",
                                 help="Number of pedigrees analysed at the same time, each in its own process (default: the "
                                      "number of CPU cores, at most 8; 1 = no parallel processing).")
    pedigree_parser.add_argument("-o", "--outdir", required=True,
                                 help="Output directory for all files", metavar="PATH",
                                 type=lambda path: utility.check_create_out_folder(path, force=FORCE))


def add_dendogram_parser(subparsers):
    dendogram_parser = subparsers.add_parser("dendrograms",
                                             help="This module will draw dendrograms for each pedigree and based on"
                                                  " the pairwise mutations. These dendrograms can help to determine"
                                                  " the position of an unknown patrilineal relative in a pedigree."
                                                  " The dendrograms can also be used in population genetics."
                                                  " The dendrograms can be weighted by providing a file with the"
                                                  " mutation rates of the included Y-STRs.")
    dendogram_parser.add_argument("-fm", "--full_marker_csv", help="The file containing full mutation "
                                                                   "differentiations (pairwise_mutations/<run name>_mutations_full.csv)"
                                                                   " generated with the mut_diff command",
                                  required=True, metavar="FILE", type=utility.check_in_file)
    dendogram_parser.add_argument("-mr", "--mutation_rates", help="A csv file with two colums containing the marker"
                                                                  " name and mutation rate of each Y-STR, or a "
                                                                  "panel file (columns Marker and Rate)",
                                  metavar="FILE", type=utility.check_in_file)
    dendogram_parser.add_argument("-o", "--outdir", help="Output directory for all files",
                                  required=True, metavar="PATH",
                                  type=lambda path: utility.check_create_out_folder(path, force=FORCE))
    dendogram_parser.add_argument("-c", "--clusters", help="An integer for the number of clusters or 'opt' for the "
                                                           "optimal clustering based on solhoute score. "
                                                           "(default = 0)", metavar="STRING", default="0")
    dendogram_parser.add_argument("-md", "--min_dist",
                                  help="The minimum distance an arm of the dendrogram is drawn. Since distances can be "
                                       "often 0 dendograms can look a bit strange. (default = 0.1)", default=0.1,
                                  metavar="FLOAT(OPTIONAL)", type=float)
    dendogram_parser.add_argument("-nw", "--newick", help="When provided, also write each dendrogram as a Newick "
                                                          "format file (.nwk) in addition to the PDF.",
                                  action="store_true")


def add_all_parser(subparsers):
    all_parser = subparsers.add_parser("all", help="Performs all of the commands in order, first calculating distance,"
                                                   "than mutation differentiation, followed by dendograms for "
                                                   "mutation differentiation rates and finaly caclulates mutation "
                                                   "rates from pedigrees.")
    all_parser.add_argument("-t", "--tgf_folder",  required=True,
                            help="Folder name containing at least 1 .tgf file.", metavar="PATH",
                            type=utility.check_tgf_folder)
    all_parser.add_argument("-af", "--allele_file", help="File containing the pedigree, individual and genotypic"
                                                         " information.",
                            required=True, metavar="FILE", type=utility.check_in_file)
    all_parser.add_argument("-o", "--outdir", help="Output directory for all files",
                            required=True, metavar="PATH",
                            type=lambda path: utility.check_create_out_folder(path, force=FORCE))
    all_parser.add_argument("-pf", "--prediction_file", help="Add this option if you want a file to be generated"
                                                             " that can be used by the prediction command to"
                                                             " calculate the meiotic distance between individuals "
                                                             "in a pedigree.", action="store_true")
    all_parser.add_argument("-md", "--min_dist",
                            help="The minimum distance an arm of the dendrogram is drawn. Since distances can be "
                                 "often 0 dendograms can look a bit strange. (default = 0.1)", default=0.1,
                            metavar="FLOAT(OPTIONAL)", type=float)
    all_parser.add_argument("-mr", "--mutation_rates", help="A csv file with two colums containing the marker name and"
                                                            " mutation rate of each Y-STR, or a panel file "
                                                            "(columns Marker and Rate)",
                            metavar="FILE(OPTIONAL)", type=utility.check_in_file)

    all_parser.add_argument("-mm", "--minimum_mutations",
                            help="Minimum mutations that need to be present in order for the pedigree to be drawn"
                                 " (default=1).",
                            default=1, type=int, metavar="INT(OPTIONAL)")
    all_parser.add_argument("-th", "--threads", type=int, default=default_threads(), metavar="INT(OPTIONAL)",
                            help="Number of pedigrees analysed at the same time, each in its own process (default: the "
                                 "number of CPU cores, at most 8; 1 = no parallel processing).")
    all_parser.add_argument("-c", "--clusters", help="An integer for the number of clusters or 'opt' for the "
                                                     "optimal clustering based on solhoute score. "
                                                     "(default = 0)", metavar="STRING", default="0")
    all_parser.add_argument("-nw", "--newick", help="When provided, also write each dendrogram as a Newick "
                                                    "format file (.nwk) in addition to the PDF.",
                            action="store_true")


def add_predict_parser(subparsers):
    predict_parser = subparsers.add_parser("prediction",
                                           help="Meiotic distance: relative likelihood of each number of meioses "
                                                "separating two men, from the number of mutations between them. " + "Relative likelihoods under a uniform prior over 1–G, not population-specific probabilities.")
    predict_parser.add_argument("-i", "--input",
                                help="Mutation counts per pair of men. Columns are marker names, rows are pairs,"
                                     " samples in CSV or TSV format. This file can be generated from pedigrees trough "
                                     "the pairwise_mutation command "
                                     "instead.", metavar="FILE", required=True,
                                type=utility.check_in_file)
    predict_parser.add_argument("-r", "--rates",
                                help="Mutation rate file with one row per marker and columns Marker, Copies "
                                     "(optional, default 1) and Prob_0, Prob_1, Prob_2 (probability of no, a one-step "
                                     "and a two-step mutation of the whole marker; see "
                                     "examples/Mutation_rates_for_simulations), or a panel file with columns Marker, "
                                     "Copies, Rate and Two_step_percent (optional, default 3). The meiotic distance is "
                                     "calculated exactly from these rates. Missing values in the input file are left "
                                     "out of the calculation.",
                                metavar="FILE", type=utility.check_in_file, required=True)
    predict_parser.add_argument("-g", "--generations",
                                help="Maximum number of meioses G to consider (default: 50). All "
                                     "distances from 1 up to G are considered equally likely beforehand (uniform prior).",
                                metavar="INT", type=int, default=50)
    predict_parser.add_argument("-p", "--plots", help="Specify this argument if all comparissons in the input file "
                                                      "should be plotted, showing the 85, 95 and 99 %% likelihood "
                                                      "intervals. With many pairs a lot of plots are "
                                                      "generated, so be warned, it can take a while.",
                                action="store_true")
    predict_parser.add_argument("-o", "--outdir", help="Output directory for all files", metavar="PATH", required=True,
                                type=lambda path: utility.check_create_out_folder(path, force=FORCE))


if __name__ == '__main__':
    # entry point for the tool
    command_line_main()
