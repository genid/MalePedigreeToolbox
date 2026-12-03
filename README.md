<p align="center"><img src="MalePedigreeToolbox/gui/assets/logo.png" alt="Male Pedigree Toolbox" width="420"></p>

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![GitHub Release](https://img.shields.io/github/v/release/genid/MalePedigreeToolbox)](https://github.com/genid/MalePedigreeToolbox/releases/latest)
[![Release builds](https://github.com/genid/MalePedigreeToolbox/actions/workflows/release.yml/badge.svg)](https://github.com/genid/MalePedigreeToolbox/actions/workflows/release.yml)
[![GitHub issues](https://img.shields.io/github/issues/genid/MalePedigreeToolbox)](https://github.com/genid/MalePedigreeToolbox/issues)
[![Python](https://img.shields.io/badge/python-3.11%2B-blue?logo=python&logoColor=white)](https://www.python.org)
[![GUI: NiceGUI](https://img.shields.io/badge/GUI-NiceGUI-5898d4)](https://nicegui.io)
[![Platform](https://img.shields.io/badge/platform-Windows%20%7C%20macOS%20%7C%20Linux-lightgrey)](https://github.com/genid/MalePedigreeToolbox/releases/latest)

<br>

<div align="center">

[![Download for Windows](https://img.shields.io/badge/Download-Windows-0078D6?style=for-the-badge&logo=windows&logoColor=white)](https://github.com/genid/MalePedigreeToolbox/releases/latest/download/MalePedigreeToolbox-windows-setup.exe)
[![Download for macOS](https://img.shields.io/badge/Download-macOS-000000?style=for-the-badge&logo=apple&logoColor=white)](https://github.com/genid/MalePedigreeToolbox/releases/latest/download/MalePedigreeToolbox-macos.dmg)
[![Download for Linux](https://img.shields.io/badge/Download-Linux-FCC624?style=for-the-badge&logo=linux&logoColor=black)](https://github.com/genid/MalePedigreeToolbox/releases/latest/download/MalePedigreeToolbox-linux.AppImage)

</div>

<br>

The Male Pedigree Toolbox (MPT) analyses male pedigrees with Y-chromosomal STR markers. From pedigree structures
and Y-STR genotypes it calculates:
- the meiotic distances between all men in a pedigree;
- the mutations between all pairs of men, per marker and copy;
- the minimum number of mutations in each pedigree, drawn on the pedigree, with marker-specific mutation rates;
- clusters of related men (dendrograms) based on their mutation distances;
- the meiotic distance between two men from the mutations between them, calculated exactly from the marker mutation
  rates.

Any Y-STR panel works, including multi-copy markers and intermediate alleles.

## What's new in v2.0

- **Exact meiotic distance.** The relative likelihood of each number of meioses separating two men is calculated
  exactly from the marker mutation rates, which replaces the former simulations and machine-learning models. It
  works for any panel and any maximum distance, and it handles missing markers.
- **Minimum mutations in pedigrees.** The number of mutations in a pedigree is now the true minimum, and untyped men
  get the genotypes that achieve it. Untyped men who can have several genotypes are drawn in split colours.
- **New desktop app** (Windows, macOS, Linux):
  - a **Panels** page to store marker sets with mutation rates, copies and two-step share (paste from Excel);
  - help behind every option;
  - result files handed on to the next step;
  - an **Open results** page with an interactive dendrogram viewer and a meiotic-distance explorer.
- **Clear output layout.** A run name starts every file name, and each module writes into its own folder.
- **Faster.** Pedigrees are analysed in parallel.
- **Installers for every platform**, with Graphviz included.

See the [release notes](RELEASE_NOTES.md) for details.

## Documentation

| Document | Description |
|----------|-------------|
| [GUI manual](docs/gui-manual.md) | Step-by-step guide to the desktop app |
| [Command-line manual](docs/cli-manual.md) | All commands, options, input formats and output files |
| [Technical manual](docs/technical-manual.md) | How mutations, minimum mutations and the meiotic distance are calculated |
| [Release notes](RELEASE_NOTES.md) | Changes per version |

## Download

Use the buttons above for a one-click download, or see all files on the
[Releases page](https://github.com/genid/MalePedigreeToolbox/releases/latest).

### Desktop app

| Platform | File | Notes |
|----------|------|-------|
| Windows | `MalePedigreeToolbox-windows-setup.exe` | Installer |
| Windows | `MalePedigreeToolbox-windows-portable.zip` | No installation: unzip and run `MalePedigreeToolbox.exe` |
| macOS (Apple silicon) | `MalePedigreeToolbox-macos.dmg` | Unsigned, see the note below |
| Linux | `MalePedigreeToolbox-linux.AppImage` | Make it executable (`chmod +x`), then run it |

### Command line

| Platform | File |
|----------|------|
| Windows | `mpt-cli-windows.zip` (unzip; run `mpt\mpt.exe`) |
| macOS (Apple silicon) | `mpt-cli-macos.tar.gz` (unpack; run `mpt/mpt`) |
| Linux | `mpt-cli-linux.tar.gz` (unpack; run `mpt/mpt`) |

The Windows installer also installs the command-line program, in the `cli` folder of the installation.
All downloads include Graphviz, which draws the pedigrees, so nothing else needs to be installed.

> **macOS note:** the app is not signed. The first time, right-click it and choose **Open**, or run
> `xattr -dr com.apple.quarantine <file>` in Terminal.

### Python package

```bash
pip install "git+https://github.com/genid/MalePedigreeToolbox"
mpt --version   # command line
mpt_gui         # desktop app
```

This needs Python 3.11 or newer. For the pedigree pictures, also install [Graphviz](https://graphviz.org/download/)
and make sure `dot` is on the PATH.

## Quick start

The example data are in the [examples](examples) folder.

```bash
# everything at once: distances, mutations, pedigree mutations and dendrograms
mpt all -t examples/Mutation_rate_example/tgf -af examples/Mutation_rate_example/Alleles_example.csv -o results -n FamilyX -pf

# meiotic distance between the pairs, with the RMplex panel
mpt prediction -i results/pairwise_mutations/FamilyX_mutations_per_pair.csv \
    -r MalePedigreeToolbox/default_panels/RMplex.csv -o results -n FamilyX
```

The results are in `results/`, with one folder per module:

```
results/
  distances/              FamilyX_distances.csv
  pairwise_mutations/     FamilyX_mutations_full.csv, _mutations_summary.csv, _mutations_per_pair.csv, ...
  pedigree_mutations/     FamilyX_pedigree_mutations.csv and one folder per pedigree with its pictures
  dendrograms/            one folder per pedigree: <pedigree>_dendrogram.pdf, clusters, ...
  meiotic_distance/       FamilyX_meiotic_distance.csv
  logs/
```

In the desktop app, the same steps are on the pages in the left menu, and **Open results** shows these folders.

<p align="center"><img src="docs/images/split_colour_example.png" alt="Pedigree with inferred mutations" width="520"></p>

*A pedigree for one marker. Typed men are labelled. The single 65→66 mutation could sit on any line above man A, so
the untyped men there are drawn half white (65), half red (66).*

## Reading the meiotic distance

The meiotic distance is the number of meioses separating the two men: father–son 1, brothers 2, uncle–nephew 3,
first cousins 4. The values are **relative likelihoods under a uniform prior over 1–G, not population-specific
probabilities**. See the [technical manual](docs/technical-manual.md#how-to-read-the-result) for what this means.

## Contact

Department of Genetic Identification, Erasmus MC, Rotterdam. Questions and bug reports:
[GitHub issues](https://github.com/genid/MalePedigreeToolbox/issues).
