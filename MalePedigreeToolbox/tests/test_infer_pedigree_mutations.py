"""Pedigree mutation inference must find the minimum number of mutations."""
import itertools
import random
import tempfile
from pathlib import Path
from unittest import TestCase

import pandas as pd

from MalePedigreeToolbox import main


def run_pedigree(edges, alleles, marker="M1"):
    """edges: [(parent, child)] by name; alleles: {name: [values] or []}. Returns (meioses, mutations)."""
    names = sorted({n for edge in edges for n in edge})
    ids = {name: str(i + 1) for i, name in enumerate(names)}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "tgf").mkdir()
        lines = [f"{ids[n]} {n}" for n in names] + ["#"] + [f"{ids[p]} {ids[c]}" for p, c in edges]
        (tmp / "tgf" / "P.tgf").write_text("\n".join(lines) + "\n")
        rows = [["P", n, marker] + list(v) + [""] * (6 - len(v)) for n, v in alleles.items()]
        pd.DataFrame(rows, columns=["Pedigree", "Sample", "Marker"] + [f"Allele_{i}" for i in range(1, 7)]) \
            .to_csv(tmp / "alleles.csv", index=False)
        main.main("-f", "-ll", "silent", "pedigree_mutation", "-t", str(tmp / "tgf"), "-af", str(tmp / "alleles.csv"),
                  "-o", str(tmp / "out"))
        result = pd.read_csv(tmp / "out" / "pedigree_mutations" / "P" / "P_mutations.csv")
    return int(result.Total_meioses[0]), int(result.Total_mutations[0])


def brute_force_minimum(edges, typed, values):
    """Single-copy minimum by trying every value for every untyped man that has a typed descendant."""
    children = {}
    for p, c in edges:
        children.setdefault(p, []).append(c)

    def informative(n):
        return n in typed or any(informative(c) for c in children.get(n, []))
    untyped = [n for n in {x for e in edges for x in e} if n not in typed and informative(n)]
    best = None
    for combo in itertools.product(values, repeat=len(untyped)):
        state = {**typed, **dict(zip(untyped, combo))}
        cost = sum(abs(state[p] - state[c]) for p, c in edges if p in state and c in state)
        best = cost if best is None else min(best, cost)
    return best


class TestMinimumMutations(TestCase):

    def test_value_not_carried_by_descendants(self):
        # grandfather 12, untyped father, sons 10 and 14: father = 12 gives 4 (old code: 6)
        edges = [("GF", "U"), ("U", "S1"), ("U", "S2")]
        self.assertEqual(run_pedigree(edges, {"GF": [12], "S1": [10], "S2": [14]})[1], 4)

    def test_choice_counts_all_sons(self):
        # grandfather 12, untyped father, sons 10, 10, 11: father = 10 gives 3 (old code: 5)
        edges = [("GF", "U"), ("U", "S1"), ("U", "S2"), ("U", "S3")]
        self.assertEqual(run_pedigree(edges, {"GF": [12], "S1": [10], "S2": [10], "S3": [11]}), (4, 3))

    def test_blank_alleles_are_untyped(self):
        # a man with all allele cells empty is untyped, not allele 0 (old code: 12 mutations)
        edges = [("GF", "U"), ("U", "S1"), ("U", "S2")]
        self.assertEqual(run_pedigree(edges, {"GF": [12], "S1": [12], "S2": []}), (2, 0))

    def test_random_pedigrees_reach_brute_force_minimum(self):
        rng = random.Random(7)
        for _ in range(60):
            n = rng.randint(4, 8)
            names = [f"N{i}" for i in range(n)]
            edges = [(names[rng.randrange(i)], names[i]) for i in range(1, n)]
            leaves = [x for x in names if x not in {p for p, _ in edges}]
            typed_names = set(leaves) | {x for x in names[:1] if rng.random() < 0.5}
            typed = {x: rng.randint(10, 14) for x in typed_names}
            expected = brute_force_minimum(edges, typed, range(10, 15))
            self.assertEqual(run_pedigree(edges, {x: [v] for x, v in typed.items()})[1], expected, (edges, typed))

    def test_multi_copy_genotype_nobody_carries(self):
        # father = (11, 13), a combination no typed man carries, gives 3
        edges = [("GF", "U"), ("U", "S1"), ("U", "S2")]
        self.assertEqual(run_pedigree(edges, {"GF": [12, 13], "S1": [11, 12], "S2": [10, 13]})[1], 3)

    def test_intermediate_alleles(self):
        # 11.1 -> 11 -> 12.1 / 10 under MPT's distance (non-whole differences rounded up) gives 3
        edges = [("GF", "U1"), ("U1", "U2"), ("U2", "S1"), ("U2", "S2")]
        self.assertEqual(run_pedigree(edges, {"GF": [11.1], "S1": [12.1], "S2": [10]})[1], 3)
