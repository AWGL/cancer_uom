"""
Tests for uom.py. Run from the repository directory with:
	python -m unittest tests.py
They use the real reference standard files and fake pipeline output in a temporary directory,
so they do not need access to the results directories on wren.
"""

import os
import sys
import tempfile
import unittest
from unittest import mock

import pandas as pd
import yaml

import uom


class TestNaming(unittest.TestCase):

	def test_normalize_variant(self):
		self.assertEqual(uom.normalize_variant("14:105246551C>T"), "chr14:105246551C>T")
		self.assertEqual(uom.normalize_variant("chr14:105246551C>T"), "chr14:105246551C>T")
		self.assertEqual(uom.normalize_variant("GOPC;ROS1--CD74"), "GOPC;ROS1--CD74")
		self.assertIsNone(uom.normalize_variant(float("nan")))

	def test_fusion_matches_needs_both_partners(self):
		self.assertTrue(uom.fusion_matches("EML4--ALK", "EML4--ALK"))
		self.assertFalse(uom.fusion_matches("EML4--ALK", "KIF5B--ALK"))

	def test_fusion_matches_whole_gene_names_only(self):
		self.assertFalse(uom.fusion_matches("CCDC6--RET", "CCDC6--RETSAT"))

	def test_fusion_matches_alternative_genes_and_orientation(self):
		self.assertTrue(uom.fusion_matches("CD74--ROS1;GOPC", "CD74--ROS1"))
		self.assertTrue(uom.fusion_matches("GOPC;ROS1--CD74", "CD74--GOPC;ROS1"))

	def test_intragenic_event(self):
		self.assertTrue(uom.fusion_matches("EGFR--EGFR", "EGFR--EGFR"))
		self.assertFalse(uom.fusion_matches("EGFR--EGFR", "EGFR--SEPT14"))


class TestReferenceLoaders(unittest.TestCase):

	def test_ctdna_reference(self):
		ref = uom.load_reference_variants("reference_standards/rs_ctDNA.csv", "ctdna_csv")
		self.assertEqual(ref["chr14:105246551C>T"], 0.0049)
		self.assertIsNone(ref["chr17:41245586CT>C"])
		self.assertIn("GOPC;ROS1--CD74", ref)

	def test_truq_reference(self):
		ref = uom.load_reference_variants("reference_standards/TruQ1_RS_HD728.txt", "truq")
		self.assertEqual(len(ref), 14)
		self.assertEqual(ref["chr7:140453136A>T"], 0.077)
		self.assertEqual(ref["chr13:28592634CATG>C"], 0.05)

	def test_rna_reference(self):
		ref = uom.load_reference_variants("reference_standards/RS_rna.txt", "rna_fusions")
		self.assertEqual(len(ref), 18)
		self.assertIn("CCDC6--RET", ref)
		self.assertIn("CD74--ROS1;GOPC", ref)
		self.assertIn("AC016683.6;PAX8--PPARG", ref)
		self.assertIn("EGFR--EGFR", ref)
		self.assertTrue(all(v is None for v in ref.values()))

	def test_missing_reference_raises(self):
		with self.assertRaises(FileNotFoundError):
			uom.load_reference_variants("reference_standards/does_not_exist.csv")


class TestBuildFilePath(unittest.TestCase):

	config = {
		"name": "dna",
		"variant_file_path": "{base_dir}/{sample_id}_variants.tsv",
		"newer_run_database_dir": "/new/{run_str}",
		"archive_run_database_dir": "/archive/{year}/{month}/{run_str}",
	}

	def test_archive_and_newer(self):
		self.assertEqual(uom.build_file_path(self.config, "230612_X", "S1"), ("/archive/2023/06/230612_X/S1_variants.tsv", None))
		self.assertEqual(uom.build_file_path(self.config, "250101_X", "S1"), ("/new/250101_X/S1_variants.tsv", None))

	def test_cutoff_is_configurable(self):
		config = dict(self.config, newer_run_cutoff=2212)
		self.assertEqual(uom.build_file_path(config, "230612_X", "S1")[0], "/new/230612_X/S1_variants.tsv")


class TestEndToEnd(unittest.TestCase):
	"""Run main() against fake pipeline output in a temporary directory."""

	def setUp(self):
		self.tmp = tempfile.TemporaryDirectory()
		self.dir = self.tmp.name
		self.repo = os.path.dirname(os.path.abspath(__file__))

	def tearDown(self):
		self.tmp.cleanup()

	def write(self, relpath, text):
		path = os.path.join(self.dir, relpath)
		os.makedirs(os.path.dirname(path), exist_ok=True)
		with open(path, "w") as f:
			f.write(text)
		return path

	def run_main(self, assay, assay_config):
		config = {
			"reference_dir": os.path.join(self.repo, "reference_standards"),
			"samples_dir": self.dir,
			"output_dir": os.path.join(self.dir, "out"),
			"assays": {assay: dict(assay_config, name=assay,
				newer_run_database_dir=os.path.join(self.dir, "results", "{run_str}"),
				archive_run_database_dir="unused")},
		}
		config_path = self.write("config.yaml", yaml.safe_dump(config))
		with mock.patch.object(sys, "argv", ["uom.py", assay, "--config", config_path]), \
			mock.patch("builtins.print"):
			uom.main()
		out = os.path.join(self.dir, "out")
		return pd.read_csv(os.path.join(out, os.listdir(out)[0]))

	def test_dna_uses_reference_standard_per_sample(self):
		self.write("dna.csv",
			"sample_id,reference_standard,worksheet,run_id\n"
			"S1,HD728,WS1,250101_RUN\n"
			"S2,HD730,WS2,250101_RUN\n")
		self.write("results/250101_RUN/S1_variants.tsv", "chr\tpos\tref\talt\tvaf\n7\t140453136\tA\tT\t0.08\n")
		self.write("results/250101_RUN/S2_variants.tsv", "chr\tpos\tref\talt\tvaf\n")
		out = self.run_main("dna", {
			"reference_format": "truq",
			"reference_standards": {"HD728": "TruQ1_RS_HD728.txt", "HD730": "TruQ1_RS_HD730.txt"},
			"reference_samples": "dna.csv",
			"variant_file_path": "{base_dir}/{sample_id}_variants.tsv",
		})
		self.assertEqual(len(out), 28)
		self.assertEqual(set(out[out.sample_id == "S1"].reference_standard), {"HD728"})
		braf = out[(out.sample_id == "S1") & (out.variant == "chr7:140453136A>T")].iloc[0]
		self.assertTrue(braf.variant_in_sample)
		self.assertAlmostEqual(braf.difference, 0.003)
		self.assertEqual(out.variant_in_sample.sum(), 1)

	def test_dna_unknown_reference_standard_raises(self):
		self.write("dna.csv", "sample_id,reference_standard,worksheet,run_id\nS1,HD999,WS1,250101_RUN\n")
		with self.assertRaises(ValueError):
			self.run_main("dna", {
				"reference_format": "truq",
				"reference_standards": {"HD728": "TruQ1_RS_HD728.txt", "HD730": "TruQ1_RS_HD730.txt"},
				"reference_samples": "dna.csv",
				"variant_file_path": "{base_dir}/{sample_id}_variants.tsv",
			})

	def test_rna_fusions(self):
		self.write("rna.csv", "sample_id,worksheet,run_id\nSERA1,WS1,250101_RUN\n")
		self.write("results/250101_RUN/SERA1_fusion_check.csv", "fusion,reads\nEML4--ALK,100\nKIF5B--RET,50\n")
		out = self.run_main("rna", {
			"reference_format": "rna_fusions",
			"reference_standards": "RS_rna.txt",
			"reference_samples": "rna.csv",
			"fusion_file_path": "{base_dir}/{sample_id}_fusion_check.csv",
		})
		detected = set(out[out.variant_in_sample].variant)
		self.assertEqual(detected, {"EML4--ALK", "KIF5B--RET"})


if __name__ == "__main__":
	unittest.main()
