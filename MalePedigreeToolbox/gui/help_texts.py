"""
Help shown behind the "?" button of each form field, keyed by the argparse dest in main.py (Markdown).

Per field: what it is, where the file comes from, its format, and (optional fields) what happens when left empty.
"""

TGF_FOLDER = """
**Pedigree structures**, one `.tgf` file per pedigree (Trivial Graph Format).

**Where from:** draw the pedigree in a graph editor that saves TGF (e.g. yEd) or write it by hand.
The file name is the pedigree name and must match the *Pedigree* column of the allele file.

**Format:** first the men, one per line (`number name`), then a line `#`, then one line per father-son link
(`father son`). Men without a name (unknown, not typed) still need a number.
```
1 Grandfather
2
3 Son_A
4 Son_B
#
1 2
2 3
2 4
```
Example: `examples/Mutation_rate_example/tgf`.
"""

ALLELE_FILE = """
**Y-STR genotypes** of all men.

**Where from:** your own typing results, exported to CSV (or Excel for Pairwise mutations).

**Format:** one row per man per marker. Columns `Pedigree`, `Sample`, `Marker`, `Allele_1` ... `Allele_6`
(as many allele columns as the marker with the most copies needs). Sample names must match the names in the TGF
files. Leave the allele cells empty for a man who was not typed for that marker.
```
Pedigree,Sample,Marker,Allele_1,Allele_2,Allele_3,Allele_4
Family1,Son_A,DYS19,14,,,
Family1,Son_A,DYF1000,47,49,65.1,71.1
```
Example: `examples/Mutation_rate_example/Alleles_example.csv`.
"""

HELP = {
    "tgf_folder": TGF_FOLDER,
    "allele_file": ALLELE_FILE,
    "run_name": """
**Name of this analysis**, e.g. `FamilyX`. Every output file starts with it (`FamilyX_distances.csv`,
`FamilyX_mutations_full.csv`, ...), so files of different analyses are easy to tell apart. Use the same run name
on every page of one analysis.
""",
    "outdir": """
**Folder for the results.** It is created when it does not exist. Each command writes into its own subfolder:
`distances`, `pairwise_mutations`, `pedigree_mutations`, `dendrograms`, `generational_distance`, and the logs go
to `logs`. Files of an earlier run with the same run name are overwritten.
""",
    "dist_file": """
**Number of meioses between the men of each pair.**

**Where from:** `distances/<run name>_distances.csv`, made by **Pairwise distances** from the TGF files.

**Format:** columns pedigree, sample 1, sample 2, distance (meioses).

**If left empty:** no `<run name>_differentiation.csv` (the share of pairs that differ, per number of meioses) is written;
the other results are the same.
""",
    "prediction_file": """
**Also write `<run name>_mutations_per_pair.csv`:** one row per pair of men with the number of mutations per marker.

This file is the input of **Generational distance**, which estimates how many generations separate each pair.
""",
    "minimum_mutations": """
**When to draw a pedigree picture.** A picture of a pedigree for a marker is only drawn when at least this many
mutations were found in it (default 1, so markers without mutations get no picture). The mutation counts and rates
in the tables do not depend on this.
""",
    "full_marker_csv": """
**Mutations per pair and marker.**

**Where from:** `pairwise_mutations/<run name>_mutations_full.csv`, made by **Pairwise mutations** (or **Full analysis**).
""",
    "mutation_rates": """
**Weigh markers by their mutation rate.** A mutation in a slowly mutating marker says more about distance than one in
a fast marker, so each mutation is weighted by −log10(rate).

**Where from:** the panel chosen at the top of the window (edit it on the **Panels** page). Every marker in the
data needs a rate in that panel.

**If off:** every mutation counts as 1.
""",
    "threads": """
**How many pedigrees are analysed at the same time**, each in its own process. The default is the number of CPU
cores of this computer (at most 8). More is faster with many pedigrees but uses more memory; `1` analyses them one
after another. The results are the same either way.
""",
    "clusters": """
**Colour clusters in the dendrograms.**
- `0` (default): no clusters.
- a number, e.g. `3`: split each dendrogram into that many clusters.
- `opt`: choose the number of clusters with the best silhouette score.
""",
    "min_dist": """
**Shortest branch drawn** in the dendrograms (default 0.1). Many pairs have 0 mutations, which would draw branches
of length 0; this keeps them visible.
""",
    "newick": """
**Also write each dendrogram as a Newick file** (`.nwk`), which tree viewers and other software can read.
If off, only the PDF pictures are written.
""",
    "input": """
**Mutations per pair of men**, the pairs whose generational distance you want to know.

**Where from:** `<run name>_mutations_per_pair.csv`, made by **Pairwise mutations** with *Write prediction input
file* on.
You can also make it yourself.

**Format:** CSV or TSV. First column the pair name, then one column per marker with the number of mutations
(differences in repeat units) between the two men. Leave a cell empty when the marker was not typed in one of them;
it is then left out of the calculation.
```
sample,DYS19,DYS389I,DYF387S1
ManA_ManB,0,1,
```
Marker names must match the rate file or panel.
""",
    "rates": """
**Mutation rates of the markers.**

**Where from:** the panel chosen at the top of the window. On the **Panels** page you can see and edit its markers:
total mutation rate per generation (all copies together), number of copies, and the share of mutations that are
two-step (empty = 3%). New panels can be pasted from Excel there.

(On the command line, `-r` takes the panel's CSV file or an older rate file with `Prob_0, Prob_1, Prob_2`.)

Markers of the input that are not in the rates are skipped, with a warning in the log.
""",
    "generations": """
**Largest number of generations considered** (default 50). Every distance from 1 up to this number is considered
equally likely beforehand; the result gives the probability of each. Choose it well above the distances you expect.
""",
    "plots": """
**Also write a PDF chart per pair** with the probability of each generational distance and the 85/95/99% ranges.
With many pairs this writes many files and takes longer. If off, only the table is written.
""",
}
