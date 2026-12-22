#!/usr/bin/env python3

"""
Uncertainty of measurement for the TSO500 ctDNA, DNA and RNA assays.

Compares the variants and fusions called in reference standard samples with the expected reference standard
variants, writes a results table and prints VAF difference and sensitivity summaries. See README.md.

usage: python uom.py <assay> [--config CONFIG] [--samples SAMPLES] [--out OUT]
"""

import argparse
import csv
import gzip
import os
import re
from datetime import datetime
from typing import NamedTuple, Optional

import pandas as pd
import yaml
from scipy.stats import binomtest


# A reference SNV / indel matches a sample call on the same chromosome with the same c. change, within this many
# bases of the reference position (indel and delins positions can differ between the reference and the pipeline)
CDS_MATCH_WINDOW = 20

# A reference fusion whose gene names don't match (e.g. renamed genes such as SEPT14 / SEPTIN14) is still detected
# if a called fusion has both breakpoints within this many bases of the reference breakpoints
BREAKPOINT_MATCH_WINDOW = 10

# VCF FILTER values accepted as a call if the config has no vcf_allowed_filters
DEFAULT_VCF_ALLOWED_FILTERS = ("PASS", ".")


###########################
###  Data types         ###
###########################

class ReferenceVariant(NamedTuple):
	"""An expected SNV / indel in a reference standard."""
	gene: Optional[str]
	chrom: str             # 'chr7'
	pos: int
	cds: str               # c. change without transcript, e.g. 'c.1799T>A'
	vaf: Optional[float]   # expected VAF as a fraction, or None if not given

	@property
	def label(self):
		return f"{self.chrom}:{self.pos} {self.cds}"


class ReferenceFusion(NamedTuple):
	"""An expected fusion or splice event in a reference standard."""
	gene: Optional[str]
	genes_5: frozenset              # 5' gene(s), several if the name lists alternatives with ';'
	genes_3: frozenset
	breakpoints: Optional[tuple]    # (('chr10', 61665880), ('chr10', 43612032)) or None

	@property
	def label(self):
		label = f"{';'.join(sorted(self.genes_5))}--{';'.join(sorted(self.genes_3))}"
		if self.breakpoints:
			label += "".join(f" {chrom}:{pos}" for chrom, pos in self.breakpoints)
		return label

	vaf = None


class SampleCall(NamedTuple):
	"""One variant from a sample's *_variants.tsv or annotated VCF."""
	name: str        # as a genomic change, e.g. 'chr7:140753336A>T'
	chrom: str
	pos: int
	vaf: float
	cds: frozenset   # c. changes without transcript. A VCF can have several (one per transcript annotated by VEP)
	hgvs_c: tuple    # hgvs_c as written in the file, with transcript, for the output


class SampleFusion(NamedTuple):
	"""One fusion or splice event from a sample's *_fusion_check.csv."""
	name: str                       # as written by the pipeline, e.g. 'EGFR-SEPT14'
	genes_5: frozenset
	genes_3: frozenset
	breakpoints: Optional[tuple]


###########################
###  Parsing helpers    ###
###########################

def clean_text(value):
	"""Strip a text value. Returns None if empty, 'NA' or NaN."""
	if pd.isna(value):
		return None
	value = str(value).strip()
	return None if not value or value.upper() == "NA" else value


def with_chr(chrom):
	"""'7' or 'chr7' -> 'chr7'."""
	chrom = str(chrom).strip()
	return chrom if chrom.startswith("chr") else f"chr{chrom}"


def parse_position(value):
	"""'7:140453136A>T', '7:140753336' or 'chr10:61665880' -> ('chr7', 140453136). Returns None if not a position."""
	match = re.match(r"^\s*(?:chr)?([^:\s]+):(\d+)", str(value)) if clean_text(value) else None
	return (with_chr(match.group(1)), int(match.group(2))) if match else None


def normalize_cds(cds_str):
	"""
	'NM_004333.6:c.1799T>A' -> 'c.1799T>A'. Returns None if empty or 'NA'.
	Sequence after del / dup is removed, as VEP versions differ: 'c.1961delA' -> 'c.1961del',
	'c.2313_2324dupGCATACGTGATG' -> 'c.2313_2324dup'. delins keeps its inserted sequence.
	"""
	cds_str = clean_text(cds_str)
	if not cds_str:
		return None
	return re.sub(r"(del|dup)[ACGTN]+$", r"\1", cds_str.split(":")[-1].strip())


def parse_percent(value):
	"""'7.70%' or '7.7' -> 0.077. Returns None if not a number."""
	try:
		return round(float(str(value).strip().rstrip("%")) / 100, 5)
	except (ValueError, TypeError):
		return None


def gene_pair(name):
	"""
	Split a fusion name into (5' genes, 3' genes).
	'CCDC6::RET', 'CCDC6-RET' and 'CCDC6--RET' -> ({'CCDC6'}, {'RET'}). Alternatives separated by ';' are kept:
	'CD74-ROS1;GOPC' -> ({'CD74'}, {'ROS1', 'GOPC'}). A single gene (splice events such as 'EGFR' for EGFRvIII)
	-> ({'EGFR'}, {'EGFR'}). For '-' the last hyphen is used, as 5' partners are more likely to have hyphens (RP11-...).
	"""
	name = str(name).strip()
	if "--" in name:
		left, _, right = name.partition("--")
	elif "::" in name:
		left, _, right = name.partition("::")
	elif "-" in name:
		left, _, right = name.rpartition("-")
	else:
		left = right = name

	def genes(side):
		return frozenset(g.strip().upper() for g in side.split(";") if g.strip())

	return genes(left), genes(right)


###########################
###  Reference loaders  ###
###########################

def find_column(df, *words, startswith=""):
	"""First column of df whose (lower case) name starts with `startswith` and contains all `words`, or None."""
	return next((c for c in df.columns if c.startswith(startswith) and all(w in c for w in words)), None)


def require_columns(path, **columns):
	"""Raise a clear error if any expected column was not found."""
	missing = [name for name, column in columns.items() if column is None]
	if missing:
		raise ValueError(f"{path}: couldn't find column(s) for {missing}")


def load_ctdna_reference(rs_path, assay_config):
	"""
	Load a SeraSeq CSV (e.g. rs_ctDNA.csv) with 'Gene_ID', 'Nucleotide Change', 'AF%' and 'VCF_description' columns.
	AF% is a percentage. Rows whose VCF_description is a fusion ('GOPC;ROS1--CD74') are loaded as fusions;
	every other row needs a c. change and a position.
	"""
	df = pd.read_csv(rs_path, dtype=str)
	df.columns = [c.strip().lower() for c in df.columns]
	gene_col, cds_col = find_column(df, "gene"), find_column(df, "nucleotide")
	af_col, vcf_col = find_column(df, startswith="af"), find_column(df, "vcf")
	require_columns(rs_path, Gene_ID=gene_col, nucleotide_change=cds_col, AF=af_col, VCF_description=vcf_col)

	references = []
	for _, row in df.iterrows():
		gene, description = clean_text(row[gene_col]), clean_text(row[vcf_col])
		if description and "--" in description:
			genes_5, genes_3 = gene_pair(description)
			references.append(ReferenceFusion(gene=gene, genes_5=genes_5, genes_3=genes_3, breakpoints=None))
			continue
		position, cds = parse_position(description), normalize_cds(row[cds_col])
		if not (position and cds):
			raise ValueError(f"{rs_path}: {gene} needs a position in VCF_description and a nucleotide change")
		references.append(ReferenceVariant(
			gene=gene, chrom=position[0], pos=position[1], cds=cds, vaf=parse_percent(row[af_col]),
		))
	return references


def load_truq_reference(rs_path, assay_config):
	"""
	Load a Horizon TruQ reference file. Two layouts, detected from the first line:
	- with a header row (TruQ1_RS_*_b38.txt): 'Gene', 'CDS mutation', 'GRCh38 co-ordinates' (chrom:position) and
	  'Expected allelic frequency (%)'
	- no header (TruQ1_RS_*_b37.txt): column 1 gene, 3 CDS mutation, 4 chromosome, 5 position and base change,
	  8 expected VAF as a fraction
	"""
	with open(rs_path, encoding="utf-8", errors="replace") as f:
		has_header = f.readline().strip().lower().startswith("gene")
	df = pd.read_csv(rs_path, sep="\t", dtype=str, quoting=csv.QUOTE_NONE, encoding_errors="replace",
		header=0 if has_header else None)

	if has_header:
		df.columns = [c.strip().lower() for c in df.columns]
		gene_col, cds_col = find_column(df, startswith="gene"), find_column(df, "cds")
		coord_col, af_col = find_column(df, "co-ordinate"), find_column(df, "expected")
		require_columns(rs_path, Gene=gene_col, CDS_mutation=cds_col, co_ordinates=coord_col, expected_AF=af_col)
		rows = [(r[gene_col], r[cds_col], parse_position(r[coord_col]), parse_percent(r[af_col])) for _, r in df.iterrows()]
	else:
		rows = [
			(r[0], r[2], parse_position(f"{r[3]}:{r[4]}"), round(float(r[7]), 5) if clean_text(r[7]) else None)
			for _, r in df.iterrows()
		]

	references = []
	for gene, cds, position, vaf in rows:
		cds = normalize_cds(cds)
		if not (position and cds):
			raise ValueError(f"{rs_path}: {gene} needs a position and a CDS mutation")
		references.append(ReferenceVariant(gene=clean_text(gene), chrom=position[0], pos=position[1], cds=cds, vaf=vaf))
	return references


def load_rna_fusion_reference(rs_path, assay_config):
	"""
	Load an RNA fusion reference file (RS_rna.txt): tab separated, fusion name in the first column.
	- Names like 'CCDC6::RET' give the gene pair. Names without one ('EGFR Variant III', 'MET ex 14 Skipping')
	  take their genes from the "5' Partner Exon" / "3' Partner Exon" columns ('EGFR exon 1' -> EGFR)
	- Breakpoints come from the "5' Breakpoint <build>" / "3' Breakpoint <build>" columns, where <build> is the
	  assay's breakpoint_build in the config (e.g. GRCh37), which must match the pipeline's fusion_check breakpoints
	"""
	df = pd.read_csv(rs_path, sep="\t", dtype=str, quoting=csv.QUOTE_NONE)
	df.columns = [c.strip().lower() for c in df.columns]
	build = str(assay_config["breakpoint_build"]).lower()
	exon_5, exon_3 = find_column(df, "exon", startswith="5'"), find_column(df, "exon", startswith="3'")
	bp_5, bp_3 = find_column(df, "breakpoint", build, startswith="5'"), find_column(df, "breakpoint", build, startswith="3'")
	require_columns(rs_path, partner_exon_5=exon_5, partner_exon_3=exon_3, breakpoint_5=bp_5, breakpoint_3=bp_3)

	references = []
	for _, row in df.iterrows():
		name = clean_text(row[df.columns[0]])
		if not name:
			continue
		if "::" in name:
			genes_5, genes_3 = gene_pair(name)
		else:
			genes_5, genes_3 = gene_pair(f"{row[exon_5].split()[0]}::{row[exon_3].split()[0]}")
		breakpoints = (parse_position(row[bp_5]), parse_position(row[bp_3]))
		references.append(ReferenceFusion(
			gene=name, genes_5=genes_5, genes_3=genes_3, breakpoints=breakpoints if all(breakpoints) else None,
		))
	return references


REFERENCE_LOADERS = {
	"ctdna_csv": load_ctdna_reference,
	"truq": load_truq_reference,
	"rna_fusions": load_rna_fusion_reference,
}


def load_reference(rs_path, assay_config):
	"""Load a reference standard file with the loader for the assay's reference_format."""
	require_file(rs_path, "Reference standards file")
	reference_format = assay_config["reference_format"]
	if reference_format not in REFERENCE_LOADERS:
		raise ValueError(f"Unknown reference_format '{reference_format}', expected one of {list(REFERENCE_LOADERS)}")
	print(f"Reference file               : {rs_path}")
	return REFERENCE_LOADERS[reference_format](rs_path, assay_config)


###########################
###  Sample loaders     ###
###########################

def load_sample_variants(variant_path, sample_id, allowed_filters=None):
	"""Load a *_variants.tsv (or annotated VCF, see load_vcf_variants) as a list of SampleCall."""
	if not os.path.exists(variant_path):
		print(f"variant path does not exist  : {variant_path}")
		return []
	if variant_path.endswith((".vcf", ".vcf.gz")):
		return load_vcf_variants(variant_path, sample_id, allowed_filters)

	try:
		df = pd.read_csv(variant_path, sep="\t", dtype=str)
	except pd.errors.EmptyDataError:
		return []
	expected = ["chr", "pos", "ref", "alt", "vaf", "hgvs_c"]
	if not set(expected).issubset(df.columns):
		raise ValueError(f"{variant_path} must contain columns {expected}, found: {list(df.columns)}")

	calls = []
	for _, r in df.dropna(subset=["chr", "pos", "ref", "alt", "vaf"]).iterrows():
		hgvs_c, cds = clean_text(r["hgvs_c"]), normalize_cds(r["hgvs_c"])
		chrom = with_chr(r["chr"])
		calls.append(SampleCall(
			name=f"{chrom}:{r['pos']}{r['ref']}>{r['alt']}", chrom=chrom, pos=int(r["pos"]),
			vaf=round(float(r["vaf"]), 5),
			cds=frozenset([cds]) if cds else frozenset(), hgvs_c=(hgvs_c,) if hgvs_c else (),
		))
	return calls


def vcf_hgvsc_index(header_line):
	"""Index of the HGVSc field from a '##INFO=<ID=CSQ,...Format: Allele|...|HGVSc|...">' (VEP) line, or None."""
	match = re.match(r'^##INFO=<ID=CSQ,.*Format: ([^"]*)"', header_line)
	if not match:
		return None
	fields = [f.strip() for f in match.group(1).split("|")]
	return fields.index("HGVSc") if "HGVSc" in fields else None


def vcf_vaf(format_values, alt_index):
	"""
	VAF for the alt allele at alt_index: alt reads / total reads from FORMAT AD, as FORMAT AF is rounded.
	Falls back to AF if there is no usable AD. None if neither.
	"""
	try:
		depths = [int(d) for d in format_values["AD"].split(",")]
		if sum(depths):
			return depths[alt_index + 1] / sum(depths)
	except (KeyError, ValueError, IndexError):
		pass
	try:
		return float(format_values["AF"].split(",")[alt_index])
	except (KeyError, ValueError, IndexError):
		return None


def load_vcf_variants(vcf_path, sample_id, allowed_filters=None):
	"""
	Load a VEP annotated VCF (.vcf or .vcf.gz) as a list of SampleCall.
	- Records are used only if every flag in FILTER is in allowed_filters (default PASS or '.')
	- VAF from FORMAT AD (see vcf_vaf). c. changes from the HGVSc field of the CSQ annotation, for every transcript
	- The sample column whose name contains sample_id is used, otherwise the first sample column
	"""
	allowed_filters = set(allowed_filters or DEFAULT_VCF_ALLOWED_FILTERS)
	opener = gzip.open if vcf_path.endswith(".gz") else open
	hgvsc_index, sample_col, calls, no_vaf = None, 9, [], 0

	with opener(vcf_path, "rt") as f:
		for line in f:
			if line.startswith("##"):
				hgvsc_index = hgvsc_index if hgvsc_index is not None else vcf_hgvsc_index(line)
				continue
			if line.startswith("#"):
				samples = line.rstrip("\n").split("\t")[9:]
				sample_col = 9 + next((i for i, name in enumerate(samples) if sample_id in name), 0)
				continue

			chrom, pos, _, ref, alts, _, filt, info, fmt, *sample_values = line.rstrip("\n").split("\t")
			if not all(flag in allowed_filters for flag in filt.split(";")):
				continue

			hgvs_c = []
			csq = next((item[4:] for item in info.split(";") if item.startswith("CSQ=")), "")
			for entry in csq.split(","):
				fields = entry.split("|")
				if hgvsc_index is not None and hgvsc_index < len(fields) and fields[hgvsc_index] not in hgvs_c + [""]:
					hgvs_c.append(fields[hgvsc_index])

			format_values = dict(zip(fmt.split(":"), sample_values[sample_col - 9].split(":")))
			for alt_index, alt in enumerate(alts.split(",")):
				if alt in ("*", "."):  # spanning deletion / no alt
					continue
				vaf = vcf_vaf(format_values, alt_index)
				if vaf is None:
					no_vaf += 1
					continue
				calls.append(SampleCall(
					name=f"{with_chr(chrom)}:{pos}{ref}>{alt}", chrom=with_chr(chrom), pos=int(pos), vaf=round(vaf, 5),
					cds=frozenset(normalize_cds(h) for h in hgvs_c), hgvs_c=tuple(hgvs_c),
				))

	if hgvsc_index is None:
		print(f"⚠️ Warning: no CSQ annotation with HGVSc in {vcf_path}, variants can't be matched")
	if no_vaf:
		print(f"⚠️ Warning: {no_vaf} variants in {vcf_path} skipped, no AD or AF in FORMAT")
	return calls


def load_sample_fusions(fusion_path):
	"""Load the fusions and splice events from a *_fusion_check.csv ('fusion', 'left_breakpoint', 'right_breakpoint')."""
	if not os.path.exists(fusion_path):
		print(f"fusion path does not exist   : {fusion_path}")
		return []
	try:
		df = pd.read_csv(fusion_path, dtype=str)
	except pd.errors.EmptyDataError:
		return []
	if "fusion" not in df.columns:
		raise ValueError(f"{fusion_path} must contain a 'fusion' column, found: {list(df.columns)}")

	fusions = []
	for _, row in df.iterrows():
		name = clean_text(row["fusion"])
		if not name:
			continue
		genes_5, genes_3 = gene_pair(name)
		breakpoints = (parse_position(row.get("left_breakpoint")), parse_position(row.get("right_breakpoint")))
		fusions.append(SampleFusion(
			name=name, genes_5=genes_5, genes_3=genes_3, breakpoints=breakpoints if all(breakpoints) else None,
		))
	return fusions


###########################
###  Comparison         ###
###########################

def find_sample_call(reference, calls):
	"""
	The call matching a reference SNV / indel: same chromosome, same c. change and within CDS_MATCH_WINDOW bases.
	If several match, the highest VAF is used and a warning printed. None if not called.
	"""
	matches = [
		c for c in calls
		if c.chrom == reference.chrom and reference.cds in c.cds and abs(c.pos - reference.pos) <= CDS_MATCH_WINDOW
	]
	if len(matches) > 1:
		print(f"⚠️ Warning: {len(matches)} calls match {reference.label} ({', '.join(c.name for c in matches)}), using the highest VAF")
	return max(matches, key=lambda c: c.vaf, default=None)


def fusion_matches(reference, fusion):
	"""
	True if both reference genes are found in the called fusion (whole gene names, either orientation), or failing
	that, both breakpoints are within BREAKPOINT_MATCH_WINDOW bases (either orientation).
	"""
	def genes_match(a5, a3, b5, b3):
		return bool(a5 & b5) and bool(a3 & b3)

	if genes_match(reference.genes_5, reference.genes_3, fusion.genes_5, fusion.genes_3) or \
		genes_match(reference.genes_5, reference.genes_3, fusion.genes_3, fusion.genes_5):
		return True
	if not (reference.breakpoints and fusion.breakpoints):
		return False

	def close(a, b):
		return a[0] == b[0] and abs(a[1] - b[1]) <= BREAKPOINT_MATCH_WINDOW

	(r5, r3), (f5, f3) = reference.breakpoints, fusion.breakpoints
	return (close(r5, f5) and close(r3, f3)) or (close(r5, f3) and close(r3, f5))


def compare_sample(references, calls, fusions):
	"""Compare one sample with its reference standard. Yields one result dict per reference variant or fusion."""
	for reference in references:
		result = {
			"gene": reference.gene,
			"variant": reference.label,
			"sample_variant": None,
			"sample_hgvs_c": None,
			"reference_vaf": reference.vaf,
			"sample_vaf": None,
			"difference": None,
			"percent_difference": None,
			"variant_in_sample": False,
		}

		if isinstance(reference, ReferenceFusion):
			fusion = next((f for f in fusions if fusion_matches(reference, f)), None)
			if fusion:
				result.update(sample_variant=fusion.name, variant_in_sample=True)
			yield result
			continue

		call = find_sample_call(reference, calls)
		if call:
			# show only the transcript(s) with the reference c. change (a VCF has one per transcript)
			hgvs_c = [h for h in call.hgvs_c if normalize_cds(h) == reference.cds]
			result.update(sample_variant=call.name, sample_hgvs_c="; ".join(hgvs_c), sample_vaf=call.vaf, variant_in_sample=True)
			if reference.vaf:
				difference = round(call.vaf - reference.vaf, 5)
				result.update(difference=difference, percent_difference=round(difference / reference.vaf * 100, 3))
		yield result


def print_sensitivity(label, detected):
	"""Print detected/total and the Clopper-Pearson exact 95% CI for a boolean series."""
	total, found = int(detected.count()), int(detected.sum())
	if total == 0:
		print(f"{label}: no reference variants to assess")
		return
	ci = binomtest(found, total).proportion_ci(confidence_level=0.95, method="exact")
	print(f"{label}: {found}/{total} detected, sensitivity {found / total:.4f}, 95% CI ({ci.low:.4f}, {ci.high:.4f})")


def summarise(out_df):
	"""Print VAF difference stats (if any) and sensitivity, overall and per reference standard."""
	diffs = out_df.dropna(subset=["difference"])
	if diffs.empty:
		print("No VAF differences to summarise (no reference VAFs, or no variants detected)")
	else:
		summary = diffs.groupby("reference_standard")[["difference", "percent_difference"]].agg(["mean", "max", "min"])
		print(summary.round(4).to_string())

	print("\nSensitivity (Clopper-Pearson exact 95% CI)")
	print_sensitivity("Overall", out_df["variant_in_sample"].astype(bool))
	if out_df["reference_standard"].nunique() > 1:
		for rs_name, group in out_df.groupby("reference_standard"):
			print_sensitivity(f"  {rs_name}", group["variant_in_sample"].astype(bool))


###########################
###  Programme          ###
###########################

def require_file(path, description):
	"""Raise a clear error if a required input file is missing."""
	if not path or not os.path.isfile(path):
		raise FileNotFoundError(f"{description} does not exist: {path}")


def build_file_path(assay_config, run_id, sample_id):
	"""
	Return (variant_file, fusion_file) for a run and sample. Either is None if the assay config has no template for it.
	The results directory depends on the run date (first 4 digits of the run id, YYMM):
	- runs after newer_run_cutoff: newer_run_database_dir, otherwise archive_run_database_dir
	- ctDNA runs starting 240718: 240718_database_dir
	- runs up to vcf_run_cutoff: vcf_file_path replaces variant_file_path (DNA, out of panel variants were filtered)
	"""
	run_yymm = int(run_id[:4])
	if run_id.startswith("240718") and "240718_database_dir" in assay_config:
		base_dir = assay_config["240718_database_dir"].format(run_str=run_id)
	elif run_yymm > int(assay_config["newer_run_cutoff"]):
		base_dir = assay_config["newer_run_database_dir"].format(run_str=run_id)
	else:
		base_dir = assay_config["archive_run_database_dir"].format(
			year=2000 + int(run_id[:2]), month=run_id[2:4], run_str=run_id,
		)

	variant_template = assay_config.get("variant_file_path")
	if "vcf_file_path" in assay_config and run_yymm <= int(assay_config["vcf_run_cutoff"]):
		variant_template = assay_config["vcf_file_path"]
	fusion_template = assay_config.get("fusion_file_path")

	def fill(template):
		return template.format(base_dir=base_dir, run_str=run_id, sample_id=sample_id) if template else None

	return fill(variant_template), fill(fusion_template)


def reference_files(config, assay_config):
	"""
	{reference standard name: path}. The assay's reference_standards is one filename, or a mapping of
	name -> filename when samples use different reference standards (DNA: HD728 / HD730).
	"""
	rs_config = assay_config["reference_standards"]
	if isinstance(rs_config, str):
		rs_config = {os.path.splitext(rs_config)[0]: rs_config}
	return {name: os.path.join(config["reference_dir"], filename) for name, filename in rs_config.items()}


def reference_for_sample(srow, references):
	"""Name of the reference standard a sample is compared with: the only one, or its 'reference_standard' column."""
	if len(references) == 1:
		return next(iter(references))
	rs_name = clean_text(srow.get("reference_standard"))
	if rs_name not in references:
		raise ValueError(
			f"Sample {srow['sample_id']} (run {srow['run_id']}): reference standard '{rs_name}' "
			f"is not one of {list(references)}. Set the 'reference_standard' column in the samples CSV."
		)
	return rs_name


def main():
	parser = argparse.ArgumentParser(
		description="Uncertainty of measurement: compare reference standard samples with their expected variants.\n"
		"Inputs, matching rules and output columns are described in README.md.",
		formatter_class=argparse.RawTextHelpFormatter,
	)
	parser.add_argument("assay", choices=["ctdna", "dna", "rna"], help="Assay type")
	parser.add_argument("--config", default="config/config_wren.yaml", help="YAML config file")
	parser.add_argument("--samples", help="Samples CSV, instead of the assay's reference_samples in the config")
	parser.add_argument("--out", help="Output directory, instead of output_dir in the config")
	parser.add_argument("--year", type=int, default=datetime.now().year,
		help="Year for the output directory and filename (default: the current year),\n"
		"e.g. --year 2026 when running the 2026 UoM in January 2027")
	args = parser.parse_args()

	require_file(args.config, "Config file")
	with open(args.config) as f:
		config = yaml.safe_load(f)
	if args.assay not in config["assays"]:
		raise ValueError(f"No '{args.assay}' section under 'assays' in {args.config}")
	assay_config = config["assays"][args.assay]

	samples_path = args.samples or os.path.join(config["samples_dir"], assay_config["reference_samples"])
	require_file(samples_path, "Reference samples file")
	samples_df = pd.read_csv(samples_path, dtype=str, encoding="utf-8-sig")
	samples_df.columns = [c.strip() for c in samples_df.columns]
	if not {"run_id", "sample_id"}.issubset(samples_df.columns):
		raise ValueError(f"{samples_path} must contain 'run_id' and 'sample_id' columns")

	references = {name: load_reference(path, assay_config) for name, path in reference_files(config, assay_config).items()}

	results = []
	for _, srow in samples_df.iterrows():
		run_id, sample_id = srow["run_id"].strip(), srow["sample_id"].strip()
		rs_name = reference_for_sample(srow, references)
		variant_path, fusion_path = build_file_path(assay_config, run_id, sample_id)
		calls = load_sample_variants(variant_path, sample_id, assay_config.get("vcf_allowed_filters")) if variant_path else []
		fusions = load_sample_fusions(fusion_path) if fusion_path else []

		for result in compare_sample(references[rs_name], calls, fusions):
			results.append({
				"run_id": run_id, "worksheet": srow.get("worksheet"), "sample_id": sample_id,
				"reference_standard": rs_name, **result,
			})

	out_dir = args.out or config["output_dir"].format(year=args.year, assay=args.assay)
	os.makedirs(out_dir, exist_ok=True)
	timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
	out_path = os.path.join(out_dir, f"{args.year}_{args.assay}_uom_results_{timestamp}.csv")
	out_df = pd.DataFrame(results)
	out_df.to_csv(out_path, index=False)
	print(f"✅ Wrote {len(out_df)} rows to {out_path}\n")

	if out_df.empty:
		print("No results to summarise")
		return
	summarise(out_df)


if __name__ == "__main__":
	main()
