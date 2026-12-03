# GUI manual

The desktop app runs the same analyses as the [command line](cli-manual.md). Start it with:
- **Windows**: the *Male Pedigree Toolbox* shortcut, or `MalePedigreeToolbox.exe` in the portable folder;
- **macOS**: *MalePedigreeToolbox* in Applications;
- **Linux**: the AppImage;
- **pip install**: `mpt_gui`. Add `mpt_gui --browser` to open it in the web browser instead of its own window.

## The window

- **Left menu**: one page per analysis, plus *Open results* and *Panels*.
- **Header**:
  - the active **Panel**, used wherever mutation rates are needed;
  - the light/dark mode switch.
- **Every option** has a **?** button that explains it: what it does, where the file comes from, its format, and
  what happens when you leave it empty.

## A typical analysis

1. **Choose a panel** at the top (e.g. *RMplex*), or make your own on the *Panels* page.
2. **Full analysis**:
   - enter a **Run name** (e.g. `FamilyX`; all output files start with it);
   - choose the **TGF folder** (pedigrees), the **allele file** and an **output folder**;
   - click **Run**. The log shows the progress, and **Stop** cancels the run.
3. **Look at the results.** When the run is done, the results appear below it. Each module has its own folder:
   - **tables** can be sorted and filtered;
   - **PDFs and pictures** are shown, with a button to open them in their own program;
   - a **dendrogram** opens in the interactive viewer.
4. **Hand files on** to the next step. Buttons such as *Use FamilyX_mutations_per_pair.csv in Meiotic distance* open
   the next page with the file filled in. The run name, output folder and input files also carry over between
   pages.
5. **Meiotic distance**: the active panel's rates are used. The result opens in the explorer:
   - click a pair to see its relative likelihood per number of meioses, with the 85/95/99% likelihood intervals
     shaded;
   - tick several pairs to compare them.

## Pages

| Page | Does |
|---|---|
| Full analysis | Distances, pairwise mutations, pedigree mutations and dendrograms in one go |
| Pairwise distances | Meioses between all men of each pedigree |
| Pairwise mutations | Mutations between all pairs, per marker; optionally the input for Meiotic distance |
| Pedigree mutations | Minimum mutations per pedigree and marker, pedigree pictures, mutation rates |
| Dendrograms | Clusters of men by mutation distance. The switch *Weigh markers by mutation rate* uses the active panel |
| Meiotic distance | Relative likelihood of each number of meioses separating the men of each pair |
| Open results | Opens the output folder of an earlier run, shown as a folder tree |
| Panels | Store, edit and choose marker panels |

## Panels

A panel is a list of markers, each with a total mutation rate per meiosis, a number of copies and a two-step
percentage (empty means 3%). MPT comes with RMplex, PPY23, YFP, YForGen and their combinations with RMplex.

On the *Panels* page you can:
- **Edit** values in the table, **add or remove rows**, then **Save**.
- **New panel**: paste rows straight from Excel (Marker, Rate, and optionally Copies and Two-step %). Decimal commas
  are accepted.
- **Duplicate or delete** a panel.
- **Open folder**: shows the panel CSV files, to share them or to add panel files from colleagues.

The panel chosen in the header is the active one. It is used everywhere and remembered the next time.

Panels are stored in your user folder (`.male_pedigree_toolbox/panels`), so they survive updates.

## Viewers

- **Dendrogram viewer**:
  - search for a man, who is then highlighted with his cluster members listed;
  - show only chosen clusters;
  - scroll to zoom, and save the view as an image.
- **Meiotic-distance explorer**: a table of pairs (searchable and sortable) and a chart of the selected pair or
  pairs. The values are relative likelihoods under a uniform prior over 1–G, not population-specific
  probabilities; see the [technical manual](technical-manual.md#how-to-read-the-result).
- **Pedigree pictures**:
  - each genotype has its own colour;
  - an untyped man who can have several genotypes in a minimum-mutation solution is drawn in split colours, or
    grey with "?" when there are more than 6;
  - the number on a line is the number of mutations.

## Speed

Pedigree mutations analyses several pedigrees at the same time (*Threads*, default the number of CPU cores, at most
8). Lower it on a computer with little memory. The results are the same.
