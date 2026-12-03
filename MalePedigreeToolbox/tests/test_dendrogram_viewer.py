from unittest import TestCase

from scipy.cluster.hierarchy import linkage

from MalePedigreeToolbox.gui.dendrogram_viewer import layout, MIXED


class TestLayout(TestCase):
    # A,B close (1); C,D close (2); the two pairs join at 10
    names = ["A", "B", "C", "D"]
    tree = linkage([1, 10, 10, 10, 10, 2], "complete").tolist()  # condensed distances AB AC AD BC BD CD
    clusters = {"A": 1, "B": 1, "C": 2, "D": 2}

    def test_full_tree(self):
        leaves, links = layout(self.tree, self.names, self.clusters)
        self.assertEqual(sorted(n for n, _ in leaves), self.names)
        heights = sorted(points[1][1] for _, points in links)
        self.assertEqual(heights, [1, 2, 10])
        self.assertEqual([c for c, p in links if p[1][1] == 10], [MIXED])  # joins two clusters

    def test_pruned_keeps_original_heights(self):
        leaves, links = layout(self.tree, self.names, self.clusters, keep={"C", "D"})
        self.assertEqual(sorted(n for n, _ in leaves), ["C", "D"])
        self.assertEqual([points[1][1] for _, points in links], [2])

    def test_one_man(self):
        self.assertEqual(layout([], ["A"], {"A": 1}), ([("A", 5)], []))
