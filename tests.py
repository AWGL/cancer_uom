"""
Tests for uom.py. Run from the repository directory with:
	python -m unittest tests.py
They use the real reference standard files and fake pipeline output in a temporary directory,
so they do not need access to the results directories on wren.
"""

import gzip
import os
import shutil
import sys
import tempfile
import unittest
from datetime import datetime
from unittest import mock

import pandas as pd
import yaml

import uom


RNA_CONFIG = {"breakpoint_build": "GRCh37"}


def load(path, loader, config=None):
	with mock.patch("builtins.print"):
		return loader(path, config or {})


def by_label(references):
	return {r.label: r for r in references}


def call(name, vaf, hgvs_c=None):
	"""A SampleCall for tests. name is e.g. 'chr7:140753336A>T', hgvs_c as the pipeline writes it."""
	chrom, rest = name.split(":")
	pos = int("".join(ch for ch in rest if ch.isdigit()))
	cds = uom.normalize_cds(hgvs_c)
	return uom.SampleCall(
		name=name, chrom=chrom, pos=pos, vaf=vaf,
		cds=frozenset([cds]) if cds else frozenset(), hgvs_c=(hgvs_c,) if hgvs_c else (),
	)


def variant(label, vaf=None, gene=None):
	"""A ReferenceVariant from a label like 'chr7:140753336 c.1799T>A'."""
	position, cds = label.split(" ")
	chrom, pos = position.split(":")
	return uom.ReferenceVariant(gene=gene, chrom=chrom, pos=int(pos), cds=cds, vaf=vaf)


def fusion(name, breakpoints=None):
	genes_5, genes_3 = uom.gene_pair(name)
	return uom.ReferenceFusion(gene=name, genes_5=genes_5, genes_3=genes_3, breakpoints=breakpoints)


def sample_fusion(name, breakpoints=None):
	genes_5, genes_3 = uom.gene_pair(name)
	return uom.SampleFusion(name=name, genes_5=genes_5, genes_3=genes_3, breakpoints=breakpoints)


class TestParsing(unittest.TestCase):

	def test_parse_position(self):
		self.assertEqual(uom.parse_position("14:105246551C>T"), ("chr14", 105246551))
		self.assertEqual(uom.parse_position("chr10:61665880"), ("chr10", 61665880))
		self.assertEqual(uom.parse_position(" 7:140753336 "), ("chr7", 140753336))
		self.assertIsNone(uom.parse_position("NA"))
		self.assertIsNone(uom.parse_position(float("nan")))

	def test_normalize_cds(self):
		self.assertEqual(uom.normalize_cds("NM_006015.6:c.1015del"), "c.1015del")
		self.assertEqual(uom.normalize_cds(" c.1799T>A "), "c.1799T>A")
		self.assertIsNone(uom.normalize_cds(" NA "))
		self.assertIsNone(uom.normalize_cds(float("nan")))

	def test_normalize_cds_drops_del_dup_sequence(self):
		self.assertEqual(uom.normalize_cds("c.1961delA"), "c.1961del")
		self.assertEqual(uom.normalize_cds("c.2313_2324dupGCATACGTGATG"), "c.2313_2324dup")
		self.assertEqual(uom.normalize_cds("c.1798_1799delinsAA"), "c.1798_1799delinsAA")
		self.assertEqual(uom.normalize_cds("c.3204_3205insA"), "c.3204_3205insA")

	def test_gene_pair(self):
		self.assertEqual(uom.gene_pair("CCDC6::RET"), ({"CCDC6"}, {"RET"}))
		self.assertEqual(uom.gene_pair("CCDC6-RET"), ({"CCDC6"}, {"RET"}))
		self.assertEqual(uom.gene_pair("GOPC;ROS1--CD74"), ({"GOPC", "ROS1"}, {"CD74"}))
		self.assertEqual(uom.gene_pair("AC016683.6;PAX8-PPARG"), ({"AC016683.6", "PAX8"}, {"PPARG"}))
		self.assertEqual(uom.gene_pair("CD74-ROS1;GOPC"), ({"CD74"}, {"ROS1", "GOPC"}))
		self.assertEqual(uom.gene_pair("EGFR"), ({"EGFR"}, {"EGFR"}))


class TestReferenceLoaders(unittest.TestCase):

	def test_ctdna(self):
		refs = by_label(load("reference_standards/rs_ctDNA.csv", uom.load_ctdna_reference))
		self.assertEqual(len(refs), 22)
		self.assertEqual(refs["chr14:105246551 c.49G>A"], variant("chr14:105246551 c.49G>A", 0.0049, "AKT1"))
		self.assertIsNone(refs["chr17:41245586 c.1961del"].vaf)
		self.assertIn("chr17:37880981 c.2313_2324dup", refs)
		self.assertIsInstance(refs["GOPC;ROS1--CD74"], uom.ReferenceFusion)
		# corrected positions: T790M and L858R, G12D and G12C were swapped
		self.assertIn("chr7:55249071 c.2369C>T", refs)
		self.assertIn("chr7:55259515 c.2573T>G", refs)
		self.assertIn("chr12:25398284 c.35G>A", refs)
		self.assertIn("chr12:25398285 c.34G>T", refs)

	def test_ctdna_variant_without_nucleotide_change_raises(self):
		with tempfile.TemporaryDirectory() as tmp:
			path = os.path.join(tmp, "rs.csv")
			with open(path, "w") as f:
				f.write("Gene_ID, Nucleotide Change, AF%, VCF_description\nAKT1, NA, 0.49, 14:105246551C>T\n")
			with self.assertRaises(ValueError):
				load(path, uom.load_ctdna_reference)

	def test_truq_b38(self):
		for name in ("HD728", "HD730"):
			refs = by_label(load(f"reference_standards/TruQ1_RS_{name}_b38.txt", uom.load_truq_reference))
			self.assertEqual(len(refs), 14, name)
			self.assertEqual(refs["chr7:140753336 c.1799T>A"], variant("chr7:140753336 c.1799T>A", 0.077, "BRAF"))
			self.assertEqual(refs["chr3:179234297 c.3140A>G"].vaf, 0.3, name)

	def test_truq_b37(self):
		for name in ("HD728", "HD730"):
			refs = by_label(load(f"reference_standards/TruQ1_RS_{name}_b37.txt", uom.load_truq_reference))
			self.assertEqual(len(refs), 14, name)
			self.assertEqual(refs["chr7:140453136 c.1799T>A"], variant("chr7:140453136 c.1799T>A", 0.077, "BRAF"))

	def test_rna(self):
		refs = by_label(load("reference_standards/RS_rna.txt", uom.load_rna_fusion_reference, RNA_CONFIG))
		self.assertEqual(len(refs), 18)
		self.assertIn("CCDC6--RET chr10:61665880 chr10:43612032", refs)
		self.assertIn("EGFR--SEPTIN14 chr7:55268106 chr7:55863785", refs)
		# names without a gene pair take their genes from the partner exon columns
		self.assertEqual(refs["EGFR--EGFR chr7:55087058 chr7:55223523"].gene, "EGFR Variant III")
		self.assertEqual(refs["MET--MET chr7:116411708 chr7:116414935"].gene, "MET ex 14 Skipping")
		self.assertTrue(all(r.vaf is None for r in refs.values()))

	def test_rna_grch38_breakpoints(self):
		refs = by_label(load("reference_standards/RS_rna.txt", uom.load_rna_fusion_reference, {"breakpoint_build": "GRCh38"}))
		self.assertIn("CCDC6--RET chr10:59906122 chr10:43116584", refs)

	def test_missing_reference_raises(self):
		with self.assertRaises(FileNotFoundError):
			uom.load_reference("reference_standards/does_not_exist.csv", {"reference_format": "truq"})


class TestVariantMatching(unittest.TestCase):

	def compare(self, references, calls):
		with mock.patch("builtins.print"):
			return {r["variant"]: r for r in uom.compare_sample(references, calls, [])}

	def test_same_cds_near_position(self):
		refs = [variant("chr7:140753336 c.1799T>A", 0.077), variant("chr7:140753335 c.1798_1799delinsAA", 0.038)]
		calls = [
			call("chr7:140753336A>T", 0.08, "NM_004333.6:c.1799T>A"),
			call("chr7:140753336AC>TT", 0.04, "NM_004333.6:c.1798_1799delinsAA"),
		]
		out = self.compare(refs, calls)
		braf = out["chr7:140753336 c.1799T>A"]
		self.assertEqual(braf["sample_variant"], "chr7:140753336A>T")
		self.assertEqual(braf["sample_hgvs_c"], "NM_004333.6:c.1799T>A")
		self.assertAlmostEqual(braf["difference"], 0.003)
		# delins reported one base from the reference co-ordinate still matches
		self.assertEqual(out["chr7:140753335 c.1798_1799delinsAA"]["sample_variant"], "chr7:140753336AC>TT")

	def test_needs_same_cds(self):
		out = self.compare([variant("chr7:140753336 c.1799T>A", 0.077)], [call("chr7:140753336A>C", 0.08, "c.1799T>G")])
		self.assertFalse(out["chr7:140753336 c.1799T>A"]["variant_in_sample"])

	def test_needs_nearby_position_and_same_chromosome(self):
		calls = [call("chr7:55174014G>A", 0.1, "c.1799T>A"), call("chr12:140753336A>T", 0.1, "c.1799T>A")]
		out = self.compare([variant("chr7:140753336 c.1799T>A", 0.077)], calls)
		self.assertFalse(out["chr7:140753336 c.1799T>A"]["variant_in_sample"])

	def test_several_matches_uses_highest_vaf(self):
		calls = [call("chr7:140753336A>T", 0.02, "c.1799T>A"), call("chr7:140753340A>T", 0.07, "c.1799T>A")]
		out = self.compare([variant("chr7:140753336 c.1799T>A", 0.077)], calls)
		self.assertEqual(out["chr7:140753336 c.1799T>A"]["sample_variant"], "chr7:140753340A>T")

	def test_ctdna_dup_called_at_different_position(self):
		refs = load("reference_standards/rs_ctDNA.csv", uom.load_ctdna_reference)
		calls = [
			# ERBB2 called 5 bp from the reference position, with the duplicated sequence written out
			call("chr17:37880986A>AGCATACGTGATG", 0.004, "c.2313_2324dupGCATACGTGATG"),
			call("chr7:55249071C>T", 0.005, "c.2369C>T"),
		]
		out = self.compare(refs, calls)
		erbb2 = out["chr17:37880981 c.2313_2324dup"]
		self.assertTrue(erbb2["variant_in_sample"])
		self.assertEqual(erbb2["gene"], "ERBB2")
		self.assertEqual(erbb2["sample_hgvs_c"], "c.2313_2324dupGCATACGTGATG")
		self.assertAlmostEqual(out["chr7:55249071 c.2369C>T"]["difference"], -0.0001)
		self.assertIsNone(out["chr17:41245586 c.1961del"]["sample_hgvs_c"])
		self.assertEqual(sum(r["variant_in_sample"] for r in out.values()), 2)


class TestFusionMatching(unittest.TestCase):

	def test_needs_both_partners(self):
		self.assertTrue(uom.fusion_matches(fusion("EML4::ALK"), sample_fusion("EML4-ALK")))
		self.assertFalse(uom.fusion_matches(fusion("EML4::ALK"), sample_fusion("KIF5B-ALK")))

	def test_whole_gene_names_only(self):
		self.assertFalse(uom.fusion_matches(fusion("CCDC6::RET"), sample_fusion("CCDC6-RETSAT")))

	def test_alternative_genes_and_orientation(self):
		self.assertTrue(uom.fusion_matches(fusion("CD74::ROS1"), sample_fusion("CD74-ROS1;GOPC")))
		self.assertTrue(uom.fusion_matches(fusion("GOPC;ROS1--CD74"), sample_fusion("CD74-ROS1;GOPC")))

	def test_intragenic_event(self):
		self.assertTrue(uom.fusion_matches(fusion("EGFR"), sample_fusion("EGFR")))
		self.assertFalse(uom.fusion_matches(fusion("EGFR"), sample_fusion("EGFR-SEPT14")))

	def test_breakpoints_when_names_differ(self):
		ref = fusion("EGFR::SEPTIN14", (("chr7", 55268106), ("chr7", 55863785)))
		self.assertTrue(uom.fusion_matches(ref, sample_fusion("EGFR-SEPT14", (("chr7", 55268103), ("chr7", 55863785)))))
		self.assertTrue(uom.fusion_matches(ref, sample_fusion("X-Y", (("chr7", 55863785), ("chr7", 55268103)))))
		self.assertFalse(uom.fusion_matches(ref, sample_fusion("X-Y", (("chr7", 55268103), ("chr7", 55863885)))))
		self.assertFalse(uom.fusion_matches(ref, sample_fusion("X-Y")))


class TestBuildFilePath(unittest.TestCase):

	config = {
		"variant_file_path": "{base_dir}/{sample_id}_variants.tsv",
		"newer_run_cutoff": 2404,
		"newer_run_database_dir": "/new/{run_str}",
		"archive_run_database_dir": "/archive/{year}/{month}/{run_str}",
	}

	def test_archive_and_newer(self):
		self.assertEqual(uom.build_file_path(self.config, "230612_X", "S1"), ("/archive/2023/06/230612_X/S1_variants.tsv", None))
		self.assertEqual(uom.build_file_path(self.config, "250101_X", "S1"), ("/new/250101_X/S1_variants.tsv", None))

	def test_cutoff_is_configurable(self):
		config = dict(self.config, newer_run_cutoff=2212)
		self.assertEqual(uom.build_file_path(config, "230612_X", "S1")[0], "/new/230612_X/S1_variants.tsv")

	def test_240718_run(self):
		config = dict(self.config, **{"240718_database_dir": "/special/{run_str}"})
		self.assertEqual(uom.build_file_path(config, "240718_X", "S1")[0], "/special/240718_X/S1_variants.tsv")

	def test_vcf_used_up_to_vcf_run_cutoff(self):
		config = dict(self.config, vcf_run_cutoff=2605,
			vcf_file_path="/vcf/{run_str}/{run_str}_{sample_id}_annot_gnomad_filt.vcf.gz")
		self.assertEqual(uom.build_file_path(config, "260514_X", "S1")[0], "/vcf/260514_X/260514_X_S1_annot_gnomad_filt.vcf.gz")
		self.assertEqual(uom.build_file_path(config, "260612_X", "S1")[0], "/new/260612_X/S1_variants.tsv")


# A small VEP annotated VCF. Two samples, to check the right sample column is used.
# FILTER values as seen on wren: BRAF V600E/V600K 'multiallelic', KRAS 'clustered_events'
VCF_TEXT = """##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|SYMBOL|Feature|HGVSc|HGVSp">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNTC\tHD728-8
chr7\t140753336\t.\tA\tT\t50\tmultiallelic\tCSQ=T|missense_variant|BRAF|ENST00000646891.2|ENST00000646891.2:c.1799T>A|p.Val600Glu,T|missense_variant|BRAF|ENST00000496384.7|ENST00000496384.7:c.1919T>A|p.Val640Glu\tAD:AF\t100,0:0\t921,79:0.08
chr7\t140753336\t.\tAC\tTT\t50\tmultiallelic\tCSQ=TT|missense_variant|BRAF|ENST00000646891.2|ENST00000646891.2:c.1798_1799delinsAA|p.Val600Lys\tAD:AF\t100,0:0\t960,40:0.04
chr12\t25245347\t.\tC\tT\t50\tclustered_events\tCSQ=T|missense_variant|KRAS|ENST00000311936.8|ENST00000311936.8:c.38G>A|p.Gly13Asp\tAD\t100,0\t750,250
chr7\t55174014\t.\tG\tA\t50\tPASS\tCSQ=A|missense_variant|EGFR|ENST00000275493.7|ENST00000275493.7:c.2155G>A|p.Gly719Ser\tAF\t0\t0.167
chr12\t25245350\t.\tC\tG\t50\tclustered_events;weak_evidence\tCSQ=G|missense_variant|KRAS|ENST00000311936.8|ENST00000311936.8:c.35G>C|p.Gly12Ala\tAD\t100,0\t950,50
chr3\t179234297\t.\tA\tG\t50\tLowVF\tCSQ=G|missense_variant|PIK3CA|ENST00000263967.4|ENST00000263967.4:c.3140A>G|p.His1047Arg\tAD:AF\t100,0:0\t700,300:0.3
"""

ALLOWED = ["PASS", ".", "multiallelic", "clustered_events"]


class TestVcfLoader(unittest.TestCase):

	def setUp(self):
		self.tmp = tempfile.TemporaryDirectory()
		self.path = os.path.join(self.tmp.name, "260514_RUN_HD728-8_annot_gnomad_filt.vcf.gz")
		with gzip.open(self.path, "wt") as f:
			f.write(VCF_TEXT)

	def tearDown(self):
		self.tmp.cleanup()

	def load(self, allowed=ALLOWED):
		with mock.patch("builtins.print"):
			return {c.name: c for c in uom.load_sample_variants(self.path, "HD728-8", allowed)}

	def test_allowed_filters(self):
		# weak_evidence and LowVF are not allowed, even alongside an allowed flag
		self.assertEqual(set(self.load()), {
			"chr7:140753336A>T", "chr7:140753336AC>TT", "chr12:25245347C>T", "chr7:55174014G>A",
		})

	def test_default_is_pass_only(self):
		self.assertEqual(set(self.load(None)), {"chr7:55174014G>A"})

	def test_vaf_from_read_counts(self):
		calls = self.load()
		# AD 921,79 -> 0.079, not the rounded FORMAT AF of 0.08
		self.assertEqual(calls["chr7:140753336A>T"].vaf, 0.079)
		self.assertEqual(calls["chr12:25245347C>T"].vaf, 0.25)
		# no AD: falls back to AF
		self.assertEqual(calls["chr7:55174014G>A"].vaf, 0.167)

	def test_cds_from_all_transcripts(self):
		self.assertEqual(self.load()["chr7:140753336A>T"].cds, frozenset({"c.1799T>A", "c.1919T>A"}))

	def test_matches_truq_and_shows_matching_transcript(self):
		refs = [
			variant("chr7:140753336 c.1799T>A", 0.077), variant("chr7:140753335 c.1798_1799delinsAA", 0.038),
			variant("chr12:25245347 c.38G>A", 0.25), variant("chr12:25245350 c.35G>C", 0.05),
			variant("chr3:179234297 c.3140A>G", 0.3),
		]
		with mock.patch("builtins.print"):
			out = {r["variant"]: r for r in uom.compare_sample(refs, list(self.load().values()), [])}
		self.assertEqual({k: r["variant_in_sample"] for k, r in out.items()}, {
			"chr7:140753336 c.1799T>A": True, "chr7:140753335 c.1798_1799delinsAA": True,
			"chr12:25245347 c.38G>A": True, "chr12:25245350 c.35G>C": False, "chr3:179234297 c.3140A>G": False,
		})
		self.assertEqual(out["chr7:140753336 c.1799T>A"]["sample_hgvs_c"], "ENST00000646891.2:c.1799T>A")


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

	def run_main(self, assay, assay_config, extra_args=()):
		config = {
			"reference_dir": os.path.join(self.repo, "reference_standards"),
			"samples_dir": self.dir,
			"output_dir": os.path.join(self.dir, "out", "{year}", "{assay}"),
			"assays": {assay: dict(assay_config,
				newer_run_cutoff=2404,
				newer_run_database_dir=os.path.join(self.dir, "results", "{run_str}"),
				archive_run_database_dir="unused")},
		}
		config_path = self.write("config.yaml", yaml.safe_dump(config))
		with mock.patch.object(sys, "argv", ["uom.py", assay, "--config", config_path, *extra_args]), \
			mock.patch("builtins.print"):
			uom.main()
		self.out_files = [os.path.relpath(os.path.join(root, f), self.dir)
			for root, _, files in os.walk(os.path.join(self.dir, "out")) for f in files]
		self.assertEqual(len(self.out_files), 1)
		return pd.read_csv(os.path.join(self.dir, self.out_files[0]))

	DNA_CONFIG = {
		"reference_format": "truq",
		"reference_standards": {"HD728": "TruQ1_RS_HD728_b38.txt", "HD730": "TruQ1_RS_HD730_b38.txt"},
		"reference_samples": "dna.csv",
		"variant_file_path": "{base_dir}/{sample_id}_variants.tsv",
	}

	VARIANTS_HEADER = (
		"gene\tchr\tpos\tref\talt\tvaf\tdepth\thgvs_p\thgvs_c\tconsequence\texon\talt_reads\t"
		"in_ntc\tntc_vaf\tntc_depth\tntc_alt_reads\tgnomad_popmax_AF\n"
	)

	def test_dna_reference_standard_per_sample(self):
		self.write("dna.csv",
			"sample_id,reference_standard,worksheet,run_id\n"
			"S1,HD728,WS1,250101_RUN\n"
			"S2,HD730,WS2,250101_RUN\n")
		self.write("results/250101_RUN/S1_variants.tsv", self.VARIANTS_HEADER +
			"ARID1A\tchr1\t26697412\tTG\tT\t0.17391304347826086473816076249931938946247100830078125\t69\t"
			"NP_006006.3:p.Ala339LeufsTer24\tNM_006015.6:c.1015del\tframeshift_variant\t1/20\t12\tFalse\t\t\t\t1.9416700524743646e-05\n"
			"BRAF\tchr7\t140753336\tA\tT\t0.08\t500\tNP_004324.2:p.Val600Glu\tNM_004333.6:c.1799T>A\tmissense_variant\t15/18\t40\tFalse\t\t\t\t\n")
		self.write("results/250101_RUN/S2_variants.tsv", self.VARIANTS_HEADER)
		out = self.run_main("dna", self.DNA_CONFIG)

		self.assertEqual(len(out), 28)
		self.assertEqual(list(out.columns), [
			"run_id", "worksheet", "sample_id", "reference_standard", "gene", "variant", "sample_variant", "sample_hgvs_c",
			"reference_vaf", "sample_vaf", "difference", "percent_difference", "variant_in_sample",
		])
		self.assertEqual(set(out[out.sample_id == "S1"].reference_standard), {"HD728"})
		braf = out[(out.sample_id == "S1") & (out.variant == "chr7:140753336 c.1799T>A")].iloc[0]
		self.assertTrue(braf.variant_in_sample)
		self.assertEqual(braf.gene, "BRAF")
		self.assertEqual(braf.sample_variant, "chr7:140753336A>T")
		self.assertEqual(braf.sample_hgvs_c, "NM_004333.6:c.1799T>A")
		self.assertAlmostEqual(braf.difference, 0.003)
		self.assertEqual(out.variant_in_sample.sum(), 1)

	def test_output_filename_has_year_and_timestamp(self):
		self.write("dna.csv", "sample_id,reference_standard,worksheet,run_id\nS1,HD728,WS1,250101_RUN\n")
		self.write("results/250101_RUN/S1_variants.tsv", self.VARIANTS_HEADER)
		self.run_main("dna", self.DNA_CONFIG)
		year = datetime.now().year
		self.assertRegex(self.out_files[0], rf"^out/{year}/dna/{year}_dna_uom_results_\d{{8}}_\d{{6}}\.csv$")

		shutil.rmtree(os.path.join(self.dir, "out"))
		self.run_main("dna", self.DNA_CONFIG, ["--year", "2025"])
		self.assertRegex(self.out_files[0], r"^out/2025/dna/2025_dna_uom_results_\d{8}_\d{6}\.csv$")

	def test_dna_unknown_reference_standard_raises(self):
		self.write("dna.csv", "sample_id,reference_standard,worksheet,run_id\nS1,HD999,WS1,250101_RUN\n")
		with self.assertRaises(ValueError):
			self.run_main("dna", self.DNA_CONFIG)

	def test_rna_fusions(self):
		self.write("rna.csv", "sample_id,worksheet,run_id\nSERA1,WS1,250101_RUN\n")
		# header and rows from a real fusion_check.csv, plus a KIF5B-ALK decoy that shares one gene with two references
		self.write("results/250101_RUN/SERA1_fusion_check.csv",
			"fusion,exons,reference_reads_1,reference_reads_2,fusion_supporting_reads,left_breakpoint,right_breakpoint,type,in_ntc,"
			"spanning_reads,spanning_reads_dedup,split_reads,split_reads_dedup,fusion_caller,fusion_score\n"
			"TPM3-NTRK1,,0,6,35,chr1:154142876,chr1:156844361,Fusion,False,55,6,257,29,RnaFusionFilter,0.966\n"
			"AC016683.6;PAX8-PPARG,,0,6,135,chr2:113992971,chr3:12421199,Fusion,False,276,36,1659,99,RnaFusionFilter,0.866\n"
			"CD74-ROS1;GOPC,,4,0,42,chr5:149784243,chr6:117645578,Fusion,False,93,25,190,17,RnaFusionFilter,0.941\n"
			"EGFR-SEPT14,,0,0,9,chr7:55268103,chr7:55863785,Fusion,False,0,0,19,9,RnaFusionFilter,0.55\n"
			"KIF5B-ALK,,1,1,10,chr10:32306071,chr2:29446394,Fusion,False,1,1,1,1,RnaFusionFilter,0.5\n"
			"EGFR,2-7/28,0,,10,chr7:55087058,chr7:55223522,Splice,False,0,0,0,0,,\n"
			"MET,14/21,0,,12,chr7:116411708,chr7:116414934,Splice,False,0,0,0,0,,\n")
		out = self.run_main("rna", dict(RNA_CONFIG,
			reference_format="rna_fusions",
			reference_standards="RS_rna.txt",
			reference_samples="rna.csv",
			fusion_file_path="{base_dir}/{sample_id}_fusion_check.csv",
		))
		self.assertEqual(len(out), 18)
		detected = out[out.variant_in_sample]
		self.assertEqual(dict(zip(detected.gene, detected.sample_variant)), {
			"TPM3::NTRK1": "TPM3-NTRK1",
			"PAX8::PPARG": "AC016683.6;PAX8-PPARG",
			"CD74::ROS1": "CD74-ROS1;GOPC",
			"EGFR::SEPTIN14": "EGFR-SEPT14",  # gene renamed, matched on breakpoints
			"EGFR Variant III": "EGFR",
			"MET ex 14 Skipping": "MET",
		})


if __name__ == "__main__":
	unittest.main()
