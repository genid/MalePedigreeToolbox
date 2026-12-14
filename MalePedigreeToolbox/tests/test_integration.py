"""Testing of commands with inputs as a sanity check for command functionality"""

from unittest import TestCase

from MalePedigreeToolbox.tests.testing_utility import *


class Test(TestCase):

    def setUp(self) -> None:
        create_temp_out()

    def tearDown(self) -> None:
        clean_temp_out()
        # pass

    @classmethod
    def tearDownClass(cls):
        clean_log_files()
        # pass

    def test_distance_command(self):
        output_dir = TEMP_OUT_DIR / 'test_outdir'
        command = f'mpt -f -ll silent distances -t "{TEST_FILE_DIR / "small_TGFs"}" -o "{output_dir}"'
        run_command(command)
        self.assertTrue(confirm_files_exist(output_dir / "distances" / "test_outdir_distances.csv"))
        self.assertTrue(confirm_lines_equal(output_dir / "distances" / "test_outdir_distances.csv", TEST_FILE_DIR / 'expected_distance_out.csv'))

    def test_mutation_diff_command(self):
        output_dir = TEMP_OUT_DIR / 'test_outdir'
        command = f'mpt -f -ll silent pairwise_mutation -af "{TEST_FILE_DIR / "alleles_small.csv"}" -df ' \
                  f'"{TEST_FILE_DIR / "distances_mut_diff_test.csv"}" -o "{output_dir}"'
        run_command(command)
        self.assertTrue(confirm_files_exist(output_dir / "pairwise_mutations" / "test_outdir_mutations_full.csv",
                                            output_dir / "pairwise_mutations" / "test_outdir_mutations_summary.csv",
                                            output_dir / "pairwise_mutations" / "test_outdir_differentiation.csv"))
        self.assertTrue(confirm_columns_equal(output_dir / "pairwise_mutations" / "test_outdir_mutations_full.csv", TEST_FILE_DIR / "expected_fo.csv", [0]))
        self.assertTrue(confirm_columns_equal(output_dir / "pairwise_mutations" / "test_outdir_mutations_summary.csv", TEST_FILE_DIR / "expected_so.csv", [0]))
        self.assertTrue(confirm_lines_equal(output_dir / "pairwise_mutations" / "test_outdir_differentiation.csv", TEST_FILE_DIR / "expected_do.csv"))

    def test_infer_pedigree_mutations(self):
        output_dir = TEMP_OUT_DIR / 'test_outdir'
        command = f'mpt -f -ll silent pedigree_mutation -t "{TEST_FILE_DIR / "infer_pedigree_tgfs"}" -af ' \
                  f'"{TEST_FILE_DIR / "infer_ped_mut_alleles.csv"}"' \
                  f' -o "{output_dir}"'
        run_command(command)
        for name, expected in [["chained_mutations", ["6", "2"]],
                               ["correct_split", ["10", "7"]],
                               ["correct_start_allele", ["4", "4"]],
                               ["one_mutation", ["5", "3"]],
                               ["simple_no_mutation", ["1", "0"]]]:
            out_folder = output_dir / "pedigree_mutations" / name
            if name == "simple_no_mutation":
                self.assertTrue(confirm_files_exist(out_folder / f"{name}_mutations.csv",
                                                    out_folder / f"pedigree_{name}_all_marker_edge_info.csv",
                                                    out_folder / f"pedigree_{name}_all_markers.pdf"))
            else:
                self.assertTrue(confirm_files_exist(out_folder / f"{name}_mutations.csv",
                                                    out_folder / f"pedigree_{name}_all_marker_edge_info.csv",
                                                    out_folder / f"pedigree_{name}_all_markers.pdf",
                                                    out_folder / f"pedigree_{name}_marker_marker1.pdf"))
            with open(out_folder / f"{name}_mutations.csv") as f:
                lines = f.readlines()
                values = lines[1].split(",")
                self.assertEqual(values[1], expected[0])
                self.assertEqual(values[2], expected[1])

    def test_dendrogram_names_stay_in_outdir(self):
        # a pedigree name such as ../../../../x must not write files outside the output folder
        work = TEMP_OUT_DIR / "test_outdir" / "escape"  # removed again by tearDown
        output_dir = work / "a" / "b" / "out"
        output_dir.mkdir(parents=True, exist_ok=True)
        in_file = work / "fo.csv"
        in_file.write_text((TEST_FILE_DIR / "expected_fo.csv").read_text().replace("Draulans", "../../../../x"))
        run_command(f'mpt -f -ll silent dendrograms -fm "{in_file}" -o "{output_dir}"')
        escaped = [f for f in work.rglob("*_dendrogram*") if output_dir not in f.parents]
        self.assertEqual(escaped, [], "dendrogram files written outside the output folder")
        self.assertTrue((output_dir / "dendrograms" / "........x" / "........x_dendrogram.pdf").exists())

    def test_predict_pedigrees(self):
        output_dir = TEMP_OUT_DIR / 'test_outdir'
        command = f'mpt -f -ll silent dendrograms -c opt -fm "{TEST_FILE_DIR / "expected_fo.csv"}" ' \
                  f'-mr "{TEST_FILE_DIR / "marker_rates.csv"}" -o "{output_dir}"'
        run_command(command)
        self.assertTrue(confirm_files_exist(output_dir / "dendrograms" / "Draulans" / "Draulans_dendrogram_clusters.txt"),
                        "no clusters file")
        self.assertTrue(confirm_files_exist(output_dir / "dendrograms" / "Draulans" / "Draulans_dendrogram.pdf"),
                        "no dendrogram image file")
        self.assertTrue(confirm_lines_equal(output_dir / "dendrograms" / "Draulans" / "Draulans_dendrogram_clusters.txt",
                                            TEST_FILE_DIR / "expected_dendrogram_clusters.txt"))
        # the viewer file has the same clusters as the text file
        import json
        tree = json.loads((output_dir / "dendrograms" / "Draulans" / "Draulans_dendrogram.json").read_text())
        blocks = (output_dir / "dendrograms" / "Draulans" / "Draulans_dendrogram_clusters.txt").read_text().strip().split("\n\n")
        for block in blocks:
            header, *members = block.strip().splitlines()
            for name in members:
                self.assertEqual(tree["clusters"][name], int(header.split()[1].rstrip(":")))
        self.assertEqual(len(tree["linkage"]), len(tree["names"]) - 1)

    def test_all(self):
        output_dir = TEMP_OUT_DIR / 'test_outdir'
        command = f'mpt -f -ll silent all -c opt -t "{TEST_FILE_DIR / "infer_pedigree_tgfs"}" -af ' \
                  f'"{TEST_FILE_DIR / "infer_ped_mut_alleles.csv"}" -o "{output_dir}"'
        run_command(command)
        self.assertTrue(confirm_files_exist(output_dir / "pairwise_mutations" / "test_outdir_differentiation.csv",
                                            output_dir / "distances" / "test_outdir_distances.csv",
                                            output_dir / "pairwise_mutations" / "test_outdir_mutations_full.csv",
                                            output_dir / "pairwise_mutations" / "test_outdir_mutations_summary.csv",
                                            output_dir / "pedigree_mutations" / "test_outdir_pedigree_mutations.csv"))
        for name, expected in [["chained_mutations", ["6", "2"]],
                               ["correct_split", ["10", "7"]],
                               ["correct_start_allele", ["4", "4"]],
                               ["one_mutation", ["5", "3"]],
                               ["simple_no_mutation", ["1", "0"]]]:
            out_folder = output_dir / "pedigree_mutations" / name
            tree_folder = output_dir / "dendrograms" / name
            if name == "simple_no_mutation":
                self.assertTrue(confirm_files_exist(out_folder / f"{name}_mutations.csv",
                                                    out_folder / f"pedigree_{name}_all_marker_edge_info.csv",
                                                    out_folder / f"pedigree_{name}_all_markers.pdf",
                                                    tree_folder / f"{name}_dendrogram_clusters.txt",
                                                    tree_folder / f"{name}_dendrogram.pdf"))
            else:
                self.assertTrue(confirm_files_exist(out_folder / f"{name}_mutations.csv",
                                                    out_folder / f"pedigree_{name}_all_marker_edge_info.csv",
                                                    out_folder / f"pedigree_{name}_all_markers.pdf",
                                                    out_folder / f"pedigree_{name}_marker_marker1.pdf",
                                                    tree_folder / f"{name}_dendrogram_clusters.txt",
                                                    tree_folder / f"{name}_dendrogram.pdf"))
