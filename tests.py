"""
Tests for uom.py. Run from the repository directory with:
	python -m unittest tests.py
They use the real reference standard files and fake pipeline output in a temporary directory,
so they do not need access to the results directories on wren.
"""

import gzip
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

	def test_normalize_fusion_name(self):
		self.assertEqual(uom.normalize_fusion_name("CCDC6::RET"), "CCDC6--RET")
		self.assertEqual(uom.normalize_fusion_name("CCDC6-RET"), "CCDC6--RET")
		self.assertEqual(uom.normalize_fusion_name("AC016683.6;PAX8-PPARG"), "AC016683.6;PAX8--PPARG")
		self.assertEqual(uom.normalize_fusion_name("CD74-ROS1;GOPC"), "CD74--ROS1;GOPC")
		self.assertEqual(uom.normalize_fusion_name("EGFR"), "EGFR--EGFR")
		self.assertEqual(uom.normalize_fusion_name("GOPC;ROS1--CD74"), "GOPC;ROS1--CD74")

	def test_breakpoints_match(self):
		ref = (("chr7", 55268106), ("chr7", 55863785))
		self.assertTrue(uom.breakpoints_match(ref, (("chr7", 55268103), ("chr7", 55863785))))
		self.assertTrue(uom.breakpoints_match(ref, (("chr7", 55863785), ("chr7", 55268103))))
		self.assertFalse(uom.breakpoints_match(ref, (("chr7", 55268103), ("chr7", 55863885))))
		self.assertFalse(uom.breakpoints_match(ref, (("chr7", 55268103), None)))
		self.assertFalse(uom.breakpoints_match(None, (("chr7", 55268103), ("chr7", 55863785))))

	def test_intragenic_event(self):
		self.assertTrue(uom.fusion_matches("EGFR--EGFR", "EGFR--EGFR"))
		self.assertFalse(uom.fusion_matches("EGFR--EGFR", "EGFR--SEPT14"))


class TestReferenceLoaders(unittest.TestCase):

	def test_ctdna_reference(self):
		ref = uom.load_reference_variants("reference_standards/rs_ctDNA.csv", "ctdna_csv")
		self.assertEqual(len(ref), 22)
		self.assertEqual(ref["chr14:105246551 c.49G>A"], uom.ReferenceVariant(vaf=0.0049, gene="AKT1"))
		self.assertIsNone(ref["chr17:41245586 c.1961del"].vaf)
		self.assertIn("chr17:37880981 c.2313_2324dup", ref)
		# fusions have no c. change and keep their name
		self.assertIn("GOPC;ROS1--CD74", ref)
		# corrected positions: T790M and L858R, G12D and G12C were swapped
		self.assertIn("chr7:55249071 c.2369C>T", ref)
		self.assertIn("chr7:55259515 c.2573T>G", ref)
		self.assertIn("chr12:25398284 c.35G>A", ref)
		self.assertIn("chr12:25398285 c.34G>T", ref)

	def test_ctdna_reference_without_cds_column(self):
		with tempfile.TemporaryDirectory() as tmp:
			path = os.path.join(tmp, "rs.csv")
			with open(path, "w") as f:
				f.write("Gene_ID, AF%, VCF_description\nAKT1, 0.49, 14:105246551C>T\n")
			with mock.patch("builtins.print"):
				ref = uom.load_reference_variants(path, "ctdna_csv")
		self.assertEqual(ref, {"chr14:105246551C>T": uom.ReferenceVariant(vaf=0.0049, gene="AKT1")})

	def test_ctdna_matches_on_cds(self):
		ref = uom.load_reference_variants("reference_standards/rs_ctDNA.csv", "ctdna_csv")
		sample = {
			# ERBB2 called 5 bp from the COSMIC position, with the duplicated sequence written out
			**call("chr17:37880986A>AGCATACGTGATG", 0.004, "c.2313_2324dupGCATACGTGATG"),
			**call("chr7:55249071C>T", 0.005, "c.2369C>T"),
		}
		out = {r["variant"]: r for r in uom.compare_sample(ref, sample, [])}
		self.assertTrue(out["chr17:37880981 c.2313_2324dup"]["variant_in_sample"])
		self.assertEqual(out["chr17:37880981 c.2313_2324dup"]["gene"], "ERBB2")
		self.assertEqual(out["chr17:37880981 c.2313_2324dup"]["sample_hgvs_c"], "c.2313_2324dupGCATACGTGATG")
		self.assertIsNone(out["chr17:41245586 c.1961del"]["sample_hgvs_c"])
		self.assertAlmostEqual(out["chr7:55249071 c.2369C>T"]["difference"], -0.0001)
		self.assertEqual(sum(r["variant_in_sample"] for r in out.values()), 2)

	def test_truq_b37_reference(self):
		ref = uom.load_reference_variants("reference_standards/TruQ1_RS_HD728_b37.txt", "truq")
		self.assertEqual(len(ref), 14)
		self.assertEqual(ref["chr7:140453136A>T"], uom.ReferenceVariant(vaf=0.077, gene="BRAF"))
		self.assertEqual(ref["chr13:28592634CATG>C"].vaf, 0.05)

	def test_truq_b38_reference(self):
		for name in ("HD728", "HD730"):
			ref = uom.load_reference_variants(f"reference_standards/TruQ1_RS_{name}_b38.txt", "truq")
			self.assertEqual(len(ref), 14, name)
			self.assertEqual(ref["chr7:140753336 c.1799T>A"], uom.ReferenceVariant(vaf=0.077, gene="BRAF"), name)
			self.assertEqual(ref["chr3:179234297 c.3140A>G"].vaf, 0.3, name)

	def test_normalize_cds(self):
		self.assertEqual(uom.normalize_cds("NM_006015.6:c.1015del"), "c.1015del")
		self.assertEqual(uom.normalize_cds(" c.1799T>A "), "c.1799T>A")
		self.assertIsNone(uom.normalize_cds(float("nan")))
		self.assertIsNone(uom.normalize_cds(" NA "))

	def test_normalize_cds_drops_del_dup_sequence(self):
		self.assertEqual(uom.normalize_cds("c.1961delA"), "c.1961del")
		self.assertEqual(uom.normalize_cds("c.2313_2324dupGCATACGTGATG"), "c.2313_2324dup")
		self.assertEqual(uom.normalize_cds("c.1798_1799delinsAA"), "c.1798_1799delinsAA")
		self.assertEqual(uom.normalize_cds("c.3204_3205insA"), "c.3204_3205insA")


def call(variant, vaf, cds=None):
	"""Build a {variant: SampleCall} entry for tests. cds is the hgvs_c as the pipeline writes it."""
	chrom, rest = variant.split(":")
	pos = int("".join(ch for ch in rest.split(" ")[0] if ch.isdigit()))
	return {variant: uom.SampleCall(
		chrom=chrom, pos=pos, vaf=vaf,
		cds=frozenset([uom.normalize_cds(cds)]) if cds else frozenset(),
		hgvs_c=(cds,) if cds else (),
	)}


def refs(vafs):
	"""{variant: vaf} -> {variant: ReferenceVariant} for tests."""
	return {variant: uom.ReferenceVariant(vaf=vaf) for variant, vaf in vafs.items()}


class TestVariantMatching(unittest.TestCase):

	def test_cds_reference_matches_same_cds_near_position(self):
		ref = {"chr7:140753336 c.1799T>A": 0.077, "chr7:140753335 c.1798_1799delinsAA": 0.038}
		sample = {
			**call("chr7:140753336A>T", 0.08, "c.1799T>A"),
			**call("chr7:140753336AC>TT", 0.04, "c.1798_1799delinsAA"),
		}
		out = {r["variant"]: r for r in uom.compare_sample(refs(ref), sample, [])}
		self.assertEqual(out["chr7:140753336 c.1799T>A"]["sample_variant"], "chr7:140753336A>T")
		self.assertAlmostEqual(out["chr7:140753336 c.1799T>A"]["difference"], 0.003)
		# delins reported one base away from the reference co-ordinate still matches on CDS change
		self.assertEqual(out["chr7:140753335 c.1798_1799delinsAA"]["sample_variant"], "chr7:140753336AC>TT")

	def test_cds_reference_needs_same_base_change(self):
		sample = call("chr7:140753336A>C", 0.08, "c.1799T>G")
		out = list(uom.compare_sample(refs({"chr7:140753336 c.1799T>A": 0.077}), sample, []))
		self.assertFalse(out[0]["variant_in_sample"])

	def test_cds_reference_needs_nearby_position_and_same_chromosome(self):
		# same c. change in a different gene
		sample = {**call("chr7:55174014G>A", 0.1, "c.1799T>A"), **call("chr12:140753336A>T", 0.1, "c.1799T>A")}
		out = list(uom.compare_sample(refs({"chr7:140753336 c.1799T>A": 0.077}), sample, []))
		self.assertFalse(out[0]["variant_in_sample"])

	def test_position_only_reference_matches_any_call_at_that_position(self):
		ref = {"chr7:140753336": 0.077, "chr12:25245347": 0.25}
		sample = {**call("chr7:140753336A>T", 0.08), **call("chr7:140753337C>T", 0.04)}
		out = {r["variant"]: r for r in uom.compare_sample(refs(ref), sample, [])}
		self.assertEqual(out["chr7:140753336"]["sample_variant"], "chr7:140753336A>T")
		self.assertFalse(out["chr12:25245347"]["variant_in_sample"])

	def test_full_variant_needs_exact_match(self):
		out = list(uom.compare_sample(refs({"chr7:140453136A>T": 0.077}), call("chr7:140453136A>G", 0.08), []))
		self.assertFalse(out[0]["variant_in_sample"])

	def test_several_matching_calls_uses_highest_vaf(self):
		sample = {**call("chr7:140753336A>T", 0.02, "c.1799T>A"), **call("chr7:140753340A>T", 0.07, "c.1799T>A")}
		with mock.patch("builtins.print"):
			out = list(uom.compare_sample(refs({"chr7:140753336 c.1799T>A": 0.077}), sample, []))
		self.assertEqual(out[0]["sample_variant"], "chr7:140753340A>T")


class TestMoreReferenceLoaders(unittest.TestCase):

	def test_rna_reference_b37(self):
		ref = uom.load_reference_variants("reference_standards/RS_rna.txt", "rna_fusions", "b37")
		self.assertEqual(len(ref), 18)
		self.assertIn("CCDC6--RET chr10:61665880 chr10:43612032", ref)
		self.assertIn("EGFR--SEPTIN14 chr7:55268106 chr7:55863785", ref)
		# names without a gene pair take their genes from the partner exon columns
		self.assertIn("EGFR--EGFR chr7:55087058 chr7:55223523", ref)
		self.assertIn("MET--MET chr7:116411708 chr7:116414935", ref)
		self.assertTrue(all(v.vaf is None for v in ref.values()))
		self.assertEqual(ref["MET--MET chr7:116411708 chr7:116414935"].gene, "MET ex 14 Skipping")

	def test_rna_reference_b38(self):
		ref = uom.load_reference_variants("reference_standards/RS_rna.txt", "rna_fusions", "b38")
		self.assertIn("CCDC6--RET chr10:59906122 chr10:43116584", ref)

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
			return uom.load_sample_variants(self.path, "HD728-8", allowed)

	def test_allowed_filters(self):
		variants = self.load()
		# weak_evidence and LowVF are not allowed, even alongside an allowed flag
		self.assertEqual(set(variants), {
			"chr7:140753336A>T", "chr7:140753336AC>TT", "chr12:25245347C>T", "chr7:55174014G>A",
		})

	def test_default_is_pass_only(self):
		self.assertEqual(set(self.load(None)), {"chr7:55174014G>A"})

	def test_vaf_from_read_counts(self):
		variants = self.load()
		# AD 921,79 -> 0.079, not the rounded FORMAT AF of 0.08
		self.assertEqual(variants["chr7:140753336A>T"].vaf, 0.079)
		self.assertEqual(variants["chr12:25245347C>T"].vaf, 0.25)
		# no AD: falls back to AF
		self.assertEqual(variants["chr7:55174014G>A"].vaf, 0.167)

	def test_cds_from_all_transcripts(self):
		self.assertEqual(self.load()["chr7:140753336A>T"].cds, frozenset({"c.1799T>A", "c.1919T>A"}))

	def test_sample_hgvs_c_shows_matching_transcript(self):
		out = list(uom.compare_sample(refs({"chr7:140753336 c.1799T>A": 0.077}), self.load(), []))
		self.assertEqual(out[0]["sample_hgvs_c"], "ENST00000646891.2:c.1799T>A")

	def test_matches_b38_truq(self):
		ref = {
			"chr7:140753336 c.1799T>A": 0.077, "chr7:140753335 c.1798_1799delinsAA": 0.038,
			"chr12:25245347 c.38G>A": 0.25, "chr12:25245350 c.35G>C": 0.05, "chr3:179234297 c.3140A>G": 0.3,
		}
		out = {r["variant"]: r["variant_in_sample"] for r in uom.compare_sample(refs(ref), self.load(), [])}
		self.assertEqual(out, {
			"chr7:140753336 c.1799T>A": True, "chr7:140753335 c.1798_1799delinsAA": True,
			"chr12:25245347 c.38G>A": True, "chr12:25245350 c.35G>C": False, "chr3:179234297 c.3140A>G": False,
		})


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
			"output_dir": os.path.join(self.dir, "out"),
			"assays": {assay: dict(assay_config, name=assay,
				newer_run_database_dir=os.path.join(self.dir, "results", "{run_str}"),
				archive_run_database_dir="unused")},
		}
		config_path = self.write("config.yaml", yaml.safe_dump(config))
		with mock.patch.object(sys, "argv", ["uom.py", assay, "--config", config_path, *extra_args]), \
			mock.patch("builtins.print"):
			uom.main()
		out = os.path.join(self.dir, "out")
		return pd.read_csv(os.path.join(out, os.listdir(out)[0]))

	DNA_CONFIG = {
		"reference_format": "truq",
		"default_build": "b38",
		"reference_standards": {"HD728": "TruQ1_RS_HD728_{build}.txt", "HD730": "TruQ1_RS_HD730_{build}.txt"},
		"reference_samples": "dna.csv",
		"variant_file_path": "{base_dir}/{sample_id}_variants.tsv",
	}

	def write_dna_samples(self, s1_variants):
		self.write("dna.csv",
			"sample_id,reference_standard,worksheet,run_id\n"
			"S1,HD728,WS1,250101_RUN\n"
			"S2,HD730,WS2,250101_RUN\n")
		header = ("gene\tchr\tpos\tref\talt\tvaf\tdepth\thgvs_p\thgvs_c\tconsequence\texon\talt_reads\t"
			"in_ntc\tntc_vaf\tntc_depth\tntc_alt_reads\tgnomad_popmax_AF\n")
		self.write("results/250101_RUN/S1_variants.tsv", header + s1_variants)
		self.write("results/250101_RUN/S2_variants.tsv", header)

	def test_dna_b38_by_default_with_reference_standard_per_sample(self):
		self.write_dna_samples(
			"ARID1A\tchr1\t26697412\tTG\tT\t0.17391304347826086473816076249931938946247100830078125\t69\t"
			"NP_006006.3:p.Ala339LeufsTer24\tNM_006015.6:c.1015del\tframeshift_variant\t1/20\t12\tFalse\t\t\t\t1.9416700524743646e-05\n"
			"BRAF\tchr7\t140753336\tA\tT\t0.08\t500\tNP_004324.2:p.Val600Glu\tNM_004333.6:c.1799T>A\tmissense_variant\t15/18\t40\tFalse\t\t\t\t\n")
		out = self.run_main("dna", self.DNA_CONFIG)
		self.assertEqual(os.listdir(os.path.join(self.dir, "out")), [f"{pd.Timestamp.now().year}_dna_b38_uom_results.csv"])
		self.assertEqual(len(out), 28)
		self.assertEqual(set(out[out.sample_id == "S1"].reference_standard), {"HD728"})
		braf = out[(out.sample_id == "S1") & (out.variant == "chr7:140753336 c.1799T>A")].iloc[0]
		self.assertTrue(braf.variant_in_sample)
		self.assertEqual(braf.sample_variant, "chr7:140753336A>T")
		self.assertEqual(braf.gene, "BRAF")
		self.assertEqual(braf.sample_hgvs_c, "NM_004333.6:c.1799T>A")
		self.assertEqual(list(out.columns[:8]), [
			"run_id", "worksheet", "sample_id", "reference_standard", "gene", "variant", "sample_variant", "sample_hgvs_c",
		])
		self.assertAlmostEqual(braf.difference, 0.003)
		self.assertEqual(out.variant_in_sample.sum(), 1)

	def test_dna_b37_with_build_option(self):
		self.write_dna_samples("BRAF\t7\t140453136\tA\tT\t0.08\t500\t\t\t\t\t\t\t\t\t\t\n")
		out = self.run_main("dna", self.DNA_CONFIG, ["--build", "b37"])
		braf = out[(out.sample_id == "S1") & (out.variant == "chr7:140453136A>T")].iloc[0]
		self.assertTrue(braf.variant_in_sample)
		self.assertEqual(out.variant_in_sample.sum(), 1)

	def test_dna_unknown_reference_standard_raises(self):
		self.write("dna.csv", "sample_id,reference_standard,worksheet,run_id\nS1,HD999,WS1,250101_RUN\n")
		with self.assertRaises(ValueError):
			self.run_main("dna", self.DNA_CONFIG)

	# header and rows from a real fusion_check.csv
	FUSION_CHECK = (
		"fusion,exons,reference_reads_1,reference_reads_2,fusion_supporting_reads,left_breakpoint,right_breakpoint,type,in_ntc,"
		"spanning_reads,spanning_reads_dedup,split_reads,split_reads_dedup,fusion_caller,fusion_score\n"
		"TPM3-NTRK1,,0,6,35,chr1:154142876,chr1:156844361,Fusion,False,55,6,257,29,RnaFusionFilter,0.966\n"
		"AC016683.6;PAX8-PPARG,,0,6,135,chr2:113992971,chr3:12421199,Fusion,False,276,36,1659,99,RnaFusionFilter,0.866\n"
		"CD74-ROS1;GOPC,,4,0,42,chr5:149784243,chr6:117645578,Fusion,False,93,25,190,17,RnaFusionFilter,0.941\n"
		"EGFR-SEPT14,,0,0,9,chr7:55268103,chr7:55863785,Fusion,False,0,0,19,9,RnaFusionFilter,0.55\n"
		"KIF5B-ALK,,1,1,10,chr10:32306071,chr2:29446394,Fusion,False,1,1,1,1,RnaFusionFilter,0.5\n"
		"EGFR,2-7/28,0,,10,chr7:55087058,chr7:55223522,Splice,False,0,0,0,0,,\n"
		"MET,14/21,0,,12,chr7:116411708,chr7:116414934,Splice,False,0,0,0,0,,\n"
	)

	def test_rna_fusions(self):
		self.write("rna.csv", "sample_id,worksheet,run_id\nSERA1,WS1,250101_RUN\n")
		self.write("results/250101_RUN/SERA1_fusion_check.csv", self.FUSION_CHECK)
		out = self.run_main("rna", {
			"reference_format": "rna_fusions",
			"default_build": "b37",
			"reference_standards": "RS_rna.txt",
			"reference_samples": "rna.csv",
			"fusion_file_path": "{base_dir}/{sample_id}_fusion_check.csv",
		})
		self.assertEqual(len(out), 18)
		detected = dict(zip(out[out.variant_in_sample].variant.str.split().str[0], out[out.variant_in_sample].sample_variant))
		self.assertEqual(detected, {
			"TPM3--NTRK1": "TPM3-NTRK1",
			"PAX8--PPARG": "AC016683.6;PAX8-PPARG",
			"CD74--ROS1": "CD74-ROS1;GOPC",
			"EGFR--SEPTIN14": "EGFR-SEPT14",  # gene renamed, matched on breakpoints
			"EGFR--EGFR": "EGFR",
			"MET--MET": "MET",
		})


if __name__ == "__main__":
	unittest.main()
