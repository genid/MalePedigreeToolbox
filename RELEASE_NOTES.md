## Male Pedigree Toolbox 2.0.2

### Security
- **Browser mode is only reachable from your own computer.** `mpt_gui --browser` (and the fallback when the app
  window cannot open) used to accept connections from the whole network.
- **Dendrogram file names** are cleaned of path characters, like their folder already was, so a pedigree name in
  the input file can no longer write files outside the output folder.
- **Pillow 13 or newer** is required.
- **Release builds**: only the step that creates the release may write to the repository, and the AppImage tool is a
  fixed, checksum-verified version.

### Fixed
- **Sharper app icon** on Windows (taskbar, Start menu, desktop), with a transparent background. At small sizes the
  icon shows only the toolbox with the Y.

## Male Pedigree Toolbox 2.0.1

### Fixed
- **Windows: the desktop app did not start.** The window crashed while loading its icon. The release builds now also
  start the desktop app in its own window on Windows and macOS to check it stays running.
- **Smaller command-line downloads.** The command-line program no longer contains the desktop app.

## Male Pedigree Toolbox 2.0.0

### Downloads
| | Desktop app | Command line |
|---|---|---|
| Windows | `MalePedigreeToolbox-windows-setup.exe` (installer), `MalePedigreeToolbox-windows-portable.zip` | `mpt-cli-windows.zip` |
| macOS (Apple silicon) | `MalePedigreeToolbox-macos.dmg` (unsigned: right-click → Open the first time) | `mpt-cli-macos.tar.gz` |
| Linux | `MalePedigreeToolbox-linux.AppImage` | `mpt-cli-linux.tar.gz` |

Graphviz is included in all downloads.

### New
- **Exact meiotic distance** (`prediction`). The relative likelihood of each number of meioses between two men is
  calculated exactly from the marker mutation rates, for any panel, any maximum distance and with missing markers.
  This replaces the simulations and machine-learning models.
- **Panels**: marker sets with total mutation rate, copies and two-step share. Seven kits are included, and your
  own can be pasted from Excel in the desktop app.
- **New desktop app**:
  - help behind every option;
  - result files handed on to the next step;
  - Open results, with an interactive dendrogram viewer and a meiotic-distance explorer.
- **Run name** (`-n`): every output file starts with it. Each module writes into its own folder.
- **Split colours** in pedigree pictures for untyped men who can have several genotypes.
- **Dendrograms** as PDF (wider for large pedigrees) and JSON. Weighting by mutation rate uses the panel.
- **Parallel** pedigree analysis (`-th`).
- **Installers** for Windows, macOS and Linux.

### Changed
- `pedigree_mutation` finds the true **minimum** number of mutations. The former greedy method could count too many
  mutations in a few cases, so totals can be slightly lower than with v1.
- Samples without any allele for a marker are treated as untyped, not as allele 0.
- `pairwise_mutation` handles markers that are missing for a pair correctly.
- **Wording**: generational distance is now **meiotic distance**, and probabilities are **relative likelihoods**
  (uniform prior). The result columns are now `85/95/99 likelihood interval`.
- Python 3.11 or newer is required.

### Removed
- The `simulate` and `make_models` commands and the model-based prediction (including loading model files).
- Unused dependencies (setuptools and pytest at runtime, tqdm). matplotlib is no longer pinned to 3.3.4.
