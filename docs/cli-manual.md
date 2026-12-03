# Command-line manual

MPT version 2.0. The command is `mpt` (or `mpt/mpt`, `mpt\mpt.exe` from the downloads). `mpt <command> -h` lists
the options of a command.

```
mpt [-ll {debug,basic,silent}] [-f] [-ln NAME] <command> [options]
```

| General option | Meaning |
|---|---|
| `-ll`, `--log_level` | `basic` (default), `debug` (everything) or `silent` (warnings only) |
| `-f`, `--force` | Write into an output folder that already exists |
| `-ln`, `--log_name` | Name of the log file (default `<run name>_<command>.log`, made unique) |
| `--version` | Print the version |

Every command takes these options:
- `-o/--outdir`: the output folder (required);
- `-n/--run_name`: the run name (default: the name of the output folder). All output files start with it.

Each command writes into its own subfolder of the output folder, and the log goes to `logs/`:

| Command | Folder |
|---|---|
| `distances` | `distances/` |
| `pairwise_mutation` | `pairwise_mutations/` |
| `pedigree_mutation` | `pedigree_mutations/` |
| `dendrograms` | `dendrograms/` |
| `prediction` | `meiotic_distance/` |
| `all` | the first four of the above |

## Input files

**Pedigrees (TGF).** A folder with one `.tgf` file per pedigree (Trivial Graph Format, e.g. saved by yEd). The file
name is the pedigree name. The file lists the men first (`number name`), then a line `#`, then one `father son` line
per link. Untyped men get a number but no name.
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

**Alleles (CSV).** One row per man per marker. Sample names must match the TGF files. Use as many allele columns as
the marker with the most copies needs. Leave the cells empty for a man who was not typed for that marker.
```
Pedigree,Sample,Marker,Allele_1,Allele_2,Allele_3,Allele_4
Family1,Son_A,DYS19,14,,,
Family1,Son_A,DYF1000,47,49,65.1,71.1
```

**Panel / mutation rates (CSV).** One row per marker:
```
Marker,Copies,Rate,Two_step_percent
DYF1000,4,0.0359,
DYS19,1,0.0023,3
```
- `Rate` is the total mutation rate per meiosis of the marker (all copies together).
- `Copies` defaults to 1.
- `Two_step_percent` is the share of mutations that are two-step; it defaults to 3.

The kits that come with MPT are in [`MalePedigreeToolbox/default_panels`](../MalePedigreeToolbox/default_panels):
RMplex, PPY23, YFP, YForGen and their combinations with RMplex. Older rate files are also accepted:
- `prediction`: `Marker, Copies, Prob_0, Prob_1, Prob_2`;
- `dendrograms`: `Marker, Rate`.

## distances

Meiotic distance between all pairs of men in each pedigree.

```bash
mpt distances -t examples/Mutation_rate_example/tgf -o results -n FamilyX
```

| Option | Meaning |
|---|---|
| `-t`, `--tgf_folder` | Folder with the `.tgf` files (required) |

Output: `distances/<run>_distances.csv` with the columns pedigree, sample 1, sample 2 and distance in meioses.

## pairwise_mutation

The number of mutations between all pairs of men in a pedigree, per marker and copy. The copies of multi-copy
markers are paired so that the number of mutations is as small as possible.

```bash
mpt pairwise_mutation -af examples/Mutation_rate_example/Alleles_example.csv \
    -df results/distances/FamilyX_distances.csv -o results -n FamilyX -pf
```

| Option | Meaning |
|---|---|
| `-af`, `--allele_file` | Alleles file (required) |
| `-df`, `--dist_file` | Distances file from `distances`. With it, the differentiation per number of meioses is also written |
| `-pf`, `--prediction_file` | Also write the input file for `prediction` |

Output in `pairwise_mutations/`:
- `<run>_mutations_full.csv`: every pair, marker and copy;
- `<run>_mutations_summary.csv`: total mutations per pair;
- `<run>_differentiation.csv` (with `-df`): share of differing pairs per number of meioses, with a Clopper-Pearson
  95% interval;
- `<run>_mutations_per_pair.csv` (with `-pf`): one row per pair, one column per marker.

## pedigree_mutation

Infers the genotypes of untyped men and the **minimum** number of mutations in each pedigree, per marker. It draws
the pedigrees and estimates marker mutation rates. Meioses that lead only to untyped men without typed descendants
are not counted.

```bash
mpt pedigree_mutation -af examples/Mutation_rate_example/Alleles_example.csv -t examples/Mutation_rate_example/tgf -o results -n FamilyX
```

| Option | Meaning |
|---|---|
| `-af`, `--allele_file` | Alleles file (required) |
| `-t`, `--tgf_folder` | Folder with the `.tgf` files (required) |
| `-mm`, `--minimum_mutations` | Draw a marker's pedigree only when it has at least this many mutations (default 1) |
| `-th`, `--threads` | Pedigrees analysed at the same time, each in its own process (default: number of CPU cores, at most 8; `1` = one after another). The results are the same |

Output in `pedigree_mutations/`:
- `<run>_pedigree_mutations.csv`: per marker, the meioses, mutations, mutation rate and Clopper-Pearson 95% interval
  over all pedigrees.
- Per pedigree, a folder `<pedigree>/` with:
  - `<pedigree>_mutations.csv`: the same as above, for this pedigree;
  - `pedigree_<pedigree>_marker_<marker>.pdf`: a picture per marker with mutations;
  - `pedigree_<pedigree>_all_markers.pdf`: all markers together, one colour per genotype;
  - `pedigree_<pedigree>_all_marker_edge_info.csv`: which marker mutated on which line.

In the pictures, an untyped man who can have several genotypes in a minimum-mutation solution is drawn with one
colour band per possible genotype. With more than 6 possibilities he is drawn grey with "?".

## dendrograms

Clusters men by their mutation distance. Mutations can be weighted by the marker mutation rate.

```bash
mpt dendrograms -fm results/pairwise_mutations/FamilyX_mutations_full.csv \
    -mr MalePedigreeToolbox/default_panels/RMplex.csv -c opt -o results -n FamilyX
```

| Option | Meaning |
|---|---|
| `-fm`, `--full_marker_csv` | `<run>_mutations_full.csv` from `pairwise_mutation` (required) |
| `-mr`, `--mutation_rates` | Panel or `Marker,Rate` file. Each mutation is then weighted by −log10(rate) |
| `-c`, `--clusters` | `0` = no clusters (default), a number, or `opt` (best silhouette score) |
| `-md`, `--min_dist` | Shortest branch drawn (default 0.1) |
| `-nw`, `--newick` | Also write Newick (`.nwk`) files |

Output, per pedigree, in `dendrograms/<pedigree>/`:
- `<pedigree>_dendrogram.pdf`: wider for large pedigrees;
- `<pedigree>_dendrogram_clusters.txt`;
- `<pedigree>_dendrogram.json`: for the viewer in the desktop app;
- `<pedigree>_dendrogram.nwk` (with `-nw`).

## all

Runs `distances`, `pairwise_mutation`, `pedigree_mutation` and `dendrograms` in order, each using the files of the
previous ones. It takes the options of those commands: `-t`, `-af`, `-pf`, `-mr`, `-mm`, `-th`, `-c`, `-md`, `-nw`.

```bash
mpt all -t examples/Mutation_rate_example/tgf -af examples/Mutation_rate_example/Alleles_example.csv -o results -n FamilyX -pf
```

## prediction (meiotic distance)

The relative likelihood of each meiotic distance k = 1 … G between the men of each pair, from the mutations between
them. See the [technical manual](technical-manual.md) for how it is calculated and how to read it.

```bash
mpt prediction -i results/pairwise_mutations/FamilyX_mutations_per_pair.csv \
    -r MalePedigreeToolbox/default_panels/RMplex.csv -g 50 -o results -n FamilyX
```

| Option | Meaning |
|---|---|
| `-i`, `--input` | Mutation counts, CSV or TSV: first column the pair name, then one column per marker (required). An empty cell is a marker not typed in one of the men; it is left out |
| `-r`, `--rates` | Panel file (or older rate file), see above (required) |
| `-g`, `--generations` | Maximum number of meioses G (default 50) |
| `-p`, `--plots` | Also write a PDF with a chart per pair |

Output: `meiotic_distance/<run>_meiotic_distance.csv`:
- `sample`: the pair;
- `1` … `G`: relative likelihoods, summing to 1;
- `85 likelihood interval`, `95 likelihood interval`, `99 likelihood interval`: the narrowest run of distances
  holding at least that share, written as `first-last(percentage)`, e.g. `8-20(95.89)`;
- `markers used`: the number of markers the result is based on.

Markers that are not in the rate file are skipped, with a warning in the log.
