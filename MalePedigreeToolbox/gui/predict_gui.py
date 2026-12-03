import PySimpleGUI as sg

from MalePedigreeToolbox.gui.gui_parts import TextLabel, Frame
from MalePedigreeToolbox.gui.gui_constants import LINE_LENGTH, HALFWAY_START_NR


sg.theme("Lightgrey1")


predict_frame = Frame(
    "Predict generations",
    layout=[
        [sg.Text(
            "Predict the generational distance between 2 individuals based on the "
            "number of mutations between them.",
            size=(LINE_LENGTH, 3)
        )],
        [TextLabel("Input file"),
         sg.InputText(key="input_pr", size=(HALFWAY_START_NR, 1)),
         sg.FileBrowse(key="input_pr")],
        [sg.Text(
            "Mutation rates table to predict. Columns are marker names, Rows as"
            " samples in CSV or TSV format. This file can be generated from pedigrees trough "
            "the pairwise_mutation command instead.",
            size=(LINE_LENGTH, 2)
        )],
        [TextLabel("Mutation rates"),
         sg.InputText(key="rates_pr", size=(HALFWAY_START_NR, 1)),
         sg.FileBrowse(key="rates_pr")],
        [sg.Text(
            "Mutation rate file: one row per marker with columns Marker, Copies and Prob_0, Prob_1, Prob_2. The "
            "distance is calculated exactly from these rates. Empty cells in the input file count as missing data.",
            size=(LINE_LENGTH, 2)
        )],
        [TextLabel("Max generations"),
         sg.InputText(key="generations_pr", default_text="50", size=(8, 1))],
        [sg.Text("Largest generational distance considered.", size=(LINE_LENGTH, 1))],
        [TextLabel("Include plots"),
         sg.Checkbox(
             "",
             key='plots_pr',
             enable_events=True)],
        [sg.Text("Warning! If many comparisons are made, selecting this option will use a lot of resouces and it will "
                 "significantly extend the running time.", size=(LINE_LENGTH, 3))],
        [TextLabel("Outdir"),
         sg.InputText(key="output_pr", size=(HALFWAY_START_NR, 1)),
         sg.FolderBrowse(key="output_pr")],
        [sg.Text(
            "Output directory for all files.",
            size=(LINE_LENGTH, 1)
        )],
    ],
)

layout = [[predict_frame]]
