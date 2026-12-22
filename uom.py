#!/usr/bin/env python3

"""
Uncertainty of measurement for the TSO500 ctDNA, DNA and RNA assays.

usage: python uom.py <assay> [-h] [--config CONFIG] [--rs RS] [--samples SAMPLES] [--out OUT]
use help flag for more info
"""

import argparse
import csv
import gzip
import os
import re
from typing import NamedTuple, Optional

import numpy as np
import pandas as pd
import yaml
from scipy.stats import binomtest


DEFAULT_NEWER_RUN_CUTOFF = 2404

# A reference variant given as position + CDS change (TruQ b38) matches a sample call on the same chromosome
# with the same CDS change, within this many bases of the reference position (indel / delins positions can differ)
CDS_MATCH_WINDOW = 20


# A reference fusion whose gene names don't match (e.g. renamed genes such as SEPT14 / SEPTIN14) is still detected
# if a called fusion has both breakpoints within this many bases of the reference breakpoints
BREAKPOINT_MATCH_WINDOW = 10


class SampleFusion(NamedTuple):
	"""One fusion or splice event from a sample's *_fusion_check.csv."""
	name: str                     # as written by the pipeline, e.g. 'EGFR-SEPT14'
	partners: str                 # normalised, e.g. 'EGFR--SEPT14'
	left_breakpoint: Optional[tuple]   # ('chr7', 55268103) or None
	right_breakpoint: Optional[tuple]


class SampleCall(NamedTuple):
	"""One variant from a sample's *_variants.tsv or annotated VCF."""
	chrom: str
	pos: int
	vaf: float
	# c. changes without the transcript, e.g. {'c.1799T>A'}. Empty if the file has no HGVS c. annotation.
	# A VCF can have several (one per transcript annotated by VEP)
	cds: frozenset = frozenset()
	# hgvs_c as written in the file, with transcript, e.g. ('NM_004333.6:c.1799T>A',), for the output
	hgvs_c: tuple = ()


class ReferenceVariant(NamedTuple):
	"""Expected VAF (fraction, or None) and gene of one reference standard variant."""
	vaf: Optional[float]
	gene: Optional[str] = None


def clean_text(value):
	"""Strip a text value from a reference file. Returns None if empty or NaN."""
	if pd.isna(value):
		return None
	return str(value).strip() or None


###########################
###  File paths         ###
###########################

def build_file_path(assay_config, run_id, sample_id):
	"""
	Return (variant_file, fusion_file) for a given run_id and sample_id.
	Either is None if the assay config has no template for it (e.g. no fusions for DNA, no variants for RNA).
	"""
	assay_name = assay_config.get("name")
	run_str = str(run_id)
	try:
		numeric_part = int(run_str[:4])
	except ValueError:
		numeric_part = 0
	cutoff = int(assay_config.get("newer_run_cutoff", DEFAULT_NEWER_RUN_CUTOFF))

	if "240718" in run_str and assay_name == "ctdna" and assay_config.get("240718_database_dir"):
		base_dir = assay_config["240718_database_dir"].format(run_str=run_str)
	elif numeric_part > cutoff:
		base_dir = assay_config["newer_run_database_dir"].format(run_str=run_str)
	else:
		year = 2000 + int(run_str[:2])
		month = run_str[2:4]
		base_dir = assay_config["archive_run_database_dir"].format(year=year, month=month, run_str=run_str)

	variant_template = assay_config.get("variant_file_path")
	fusion_template = assay_config.get("fusion_file_path")

	# Runs up to vcf_run_cutoff (YYMM) use the annotated VCF, as *_variants.tsv had out of panel variants filtered out
	vcf_template = assay_config.get("vcf_file_path")
	if vcf_template and numeric_part <= int(assay_config.get("vcf_run_cutoff", 0)):
		variant_template = vcf_template
	variant_file = variant_template.format(base_dir=base_dir, run_str=run_str, sample_id=sample_id) if variant_template else None
	fusion_file = fusion_template.format(base_dir=base_dir, sample_id=sample_id) if fusion_template else None
	return variant_file, fusion_file


def require_file(path, description):
	"""Raise a clear error if a required input file is missing."""
	if not path or not os.path.isfile(path):
		raise FileNotFoundError(f"{description} does not exist: {path}")


###########################
###  Variant naming     ###
###########################

def normalize_variant(variant_str):
	"""Normalize variant like '14:105246551C>T' -> 'chr14:105246551C>T'. Fusions are returned as-is."""
	if pd.isna(variant_str):
		return None
	variant_str = str(variant_str).strip()
	if not variant_str:
		return None
	if "--" in variant_str:
		return variant_str
	if not variant_str.startswith("chr"):
		variant_str = "chr" + variant_str
	return variant_str


def normalize_cds(cds_str):
	"""
	'NM_004333.6:c.1799T>A' or ' c.1799T>A ' -> 'c.1799T>A'. Returns None if empty or 'NA'.
	Sequence after del / dup is removed, as VEP versions differ: 'c.1961delA' -> 'c.1961del',
	'c.2313_2324dupGCATACGTGATG' -> 'c.2313_2324dup'. delins keeps its inserted sequence.
	"""
	if pd.isna(cds_str):
		return None
	cds_str = str(cds_str).strip().split(":")[-1].strip()
	if not cds_str or cds_str.upper() == "NA":
		return None
	return re.sub(r"(del|dup)[ACGTN]+$", r"\1", cds_str)


def normalize_fusion_name(name):
	"""
	Convert a fusion name to 'GENE1--GENE2'.
	'CCDC6::RET', 'CCDC6-RET' and 'CCDC6--RET' -> 'CCDC6--RET'. A single gene (splice events such as 'EGFR'
	for EGFRvIII or 'MET' for exon 14 skipping) -> 'EGFR--EGFR'. Alternatives separated by ';' are kept.
	For '-', the last hyphen is used, as 5' partners are more likely to have hyphens in their names (e.g. RP11-...).
	"""
	name = str(name).strip()
	if "--" in name:
		return name
	if "::" in name:
		left, _, right = name.partition("::")
	elif "-" in name:
		left, _, right = name.rpartition("-")
	else:
		left = right = name
	return f"{left.strip()}--{right.strip()}"


def parse_breakpoint(value):
	"""'10:61665880' or 'chr10:61665880' -> ('chr10', 61665880). Returns None if not a breakpoint."""
	match = re.match(r"^\s*(?:chr)?([^:\s]+):(\d+)\s*$", str(value)) if not pd.isna(value) else None
	return (f"chr{match.group(1)}", int(match.group(2))) if match else None


def parse_reference_fusion(variant):
	"""
	Split a reference fusion key into (partners, breakpoints).
	'CCDC6--RET chr10:61665880 chr10:43612032' -> ('CCDC6--RET', (('chr10', 61665880), ('chr10', 43612032)))
	'GOPC;ROS1--CD74' -> ('GOPC;ROS1--CD74', None)
	"""
	partners, *breakpoints = variant.split()
	parsed = [parse_breakpoint(b) for b in breakpoints]
	if len(parsed) == 2 and all(parsed):
		return partners, tuple(parsed)
	return partners, None


def breakpoints_match(reference_breakpoints, called_breakpoints, window=BREAKPOINT_MATCH_WINDOW):
	"""True if both breakpoints are on the same chromosomes and within `window` bases, in either order."""
	if not reference_breakpoints or not all(called_breakpoints):
		return False

	def close(a, b):
		return a[0] == b[0] and abs(a[1] - b[1]) <= window

	(r5, r3), (c5, c3) = reference_breakpoints, called_breakpoints
	return (close(r5, c5) and close(r3, c3)) or (close(r5, c3) and close(r3, c5))


def fusion_partners(fusion_name):
	"""
	Split a fusion name into (5' genes, 3' genes).
	Each side may list alternative genes separated by ';', e.g. 'GOPC;ROS1--CD74'.
	"""
	left, _, right = str(fusion_name).partition("--")
	split_side = lambda side: frozenset(g.strip().upper() for g in side.split(";") if g.strip())
	return split_side(left), split_side(right)


def fusion_matches(reference_fusion, called_fusion):
	"""
	True if both partners of the reference fusion are found in the called fusion, matching whole gene names.
	Orientation is not enforced, as reference standards and the pipeline do not always list partners in the same order.
	"""
	ref_left, ref_right = fusion_partners(reference_fusion)
	called_left, called_right = fusion_partners(called_fusion)
	if not (ref_left and ref_right and called_left and called_right):
		return False
	same_order = bool(ref_left & called_left) and bool(ref_right & called_right)
	swapped = bool(ref_left & called_right) and bool(ref_right & called_left)
	return same_order or swapped


###########################
###  Reference loaders  ###
###########################

def load_ctdna_reference(rs_path, build=None):
	"""
	Load a SeraSeq-style CSV (e.g. rs_ctDNA.csv) with 'VCF_description' and 'AF%' columns.
	AF% is a percentage and is converted to a fraction. Returns {variant: ReferenceVariant}, gene from 'Gene_ID'.
	If there is a 'Nucleotide Change' column, variants that have one are keyed by position and c. change
	(e.g. 'chr7:140453136 c.1799T>A') and matched to the sample's hgvs_c near that position, like TruQ b38.
	Rows without one (fusions, 'NA') are keyed by the VCF description as before.
	"""
	df = pd.read_csv(rs_path)
	df.columns = [c.strip().lower().replace(" ", "_") for c in df.columns]

	vcf_col = next((c for c in df.columns if "vcf" in c and "desc" in c), None)
	cds_col = next((c for c in df.columns if "nucleotide" in c or "cds" in c), None)
	af_col = next((c for c in df.columns if c.startswith("af")), None)
	gene_col = next((c for c in df.columns if "gene" in c), None)

	if vcf_col is None:
		raise ValueError(f"Couldn't find 'VCF_description'-like column in {rs_path}")
	if af_col is None:
		print(f"⚠️ Warning: no AF column found in {rs_path}, reference VAFs will be empty")

	ref_dict = {}
	for _, row in df.iterrows():
		variant = normalize_variant(row[vcf_col])
		try:
			vaf = np.round(float(row[af_col]) / 100, 5) if af_col else None
		except (ValueError, TypeError):
			vaf = None
		cds = normalize_cds(row[cds_col]) if cds_col else None
		if variant and cds and "--" not in variant:
			location = re.match(r"^(chr[^:]+:\d+)", variant)
			if location:
				variant = f"{location.group(1)} {cds}"
		if variant:
			ref_dict[variant] = ReferenceVariant(
				vaf=None if vaf is None or np.isnan(vaf) else vaf,
				gene=clean_text(row[gene_col]) if gene_col else None,
			)
	return ref_dict


def parse_percent(value):
	"""'7.70%' or '7.7' -> 0.077. Returns None if not a number."""
	try:
		return np.round(float(str(value).strip().rstrip("%")) / 100, 5)
	except (ValueError, TypeError):
		return None


def load_truq_reference(rs_path, build=None):
	"""
	Load a Horizon TruQ reference file. Two layouts are supported, detected from the first line:
	- with a header row (e.g. TruQ1_RS_HD728_b38.txt): 'GRCh38 co-ordinates' as chrom:position (no base change)
	  and 'Expected allelic frequency (%)' as a percentage
	- no header (e.g. TruQ1_RS_HD728_b37.txt): column 4 = chromosome, 5 = position and base change,
	  8 = expected VAF as a fraction
	Returns {variant: ReferenceVariant}. Variants without a base change are matched to samples on position only.
	"""
	with open(rs_path, encoding="utf-8", errors="replace") as f:
		first_line = f.readline()
	if first_line.strip().lower().startswith("gene"):
		return load_truq_reference_with_header(rs_path)

	df = pd.read_csv(rs_path, sep="\t", header=None, dtype=str, quoting=csv.QUOTE_NONE, encoding_errors="replace")
	ref_dict = {}
	for _, row in df.iterrows():
		if pd.isna(row[3]) or pd.isna(row[4]):
			continue
		variant = normalize_variant(f"{row[3].strip()}:{row[4].strip()}")
		try:
			vaf = np.round(float(row[7]), 5)
		except (ValueError, TypeError):
			vaf = None
		if variant:
			ref_dict[variant] = ReferenceVariant(vaf=vaf, gene=clean_text(row[0]))
	return ref_dict


def load_truq_reference_with_header(rs_path):
	"""Load a TruQ reference file with a header row (see load_truq_reference)."""
	df = pd.read_csv(rs_path, sep="\t", dtype=str, quoting=csv.QUOTE_NONE, encoding_errors="replace")
	df.columns = [c.strip().lower() for c in df.columns]

	coord_col = next((c for c in df.columns if "co-ordinate" in c or "coordinate" in c), None)
	cds_col = next((c for c in df.columns if "cds" in c), None)
	af_col = next((c for c in df.columns if "expected" in c), None)
	gene_col = next((c for c in df.columns if c.startswith("gene")), None)
	if coord_col is None:
		raise ValueError(f"Couldn't find a 'co-ordinates' column in {rs_path}, found: {list(df.columns)}")
	if cds_col is None:
		print(f"⚠️ Warning: no 'CDS mutation' column found in {rs_path}, variants will be matched on position only")
	if af_col is None:
		print(f"⚠️ Warning: no 'Expected allelic frequency' column found in {rs_path}, reference VAFs will be empty")

	ref_dict = {}
	for _, row in df.iterrows():
		variant = normalize_variant(row[coord_col])
		if not variant:
			continue
		cds = normalize_cds(row[cds_col]) if cds_col else None
		if cds:
			# e.g. 'chr7:140753336 c.1799T>A'
			variant = f"{variant} {cds}"
		ref_dict[variant] = ReferenceVariant(
			vaf=parse_percent(row[af_col]) if af_col else None,
			gene=clean_text(row[gene_col]) if gene_col else None,
		)
	return ref_dict


BUILD_COLUMN_LABELS = {"b37": "grch37", "b38": "grch38"}


def load_rna_fusion_reference(rs_path, build=None):
	"""
	Load an RNA fusion reference file (e.g. RS_rna.txt): tab separated, fusion name in the first column.
	- Names like 'CCDC6::RET' are converted to 'CCDC6--RET'. Names without a gene pair ('EGFR Variant III',
	  'MET ex 14 Skipping') take their genes from the "5' Partner Exon" / "3' Partner Exon" columns ('EGFR--EGFR')
	- If the file has "5' Breakpoint GRCh37" / "3' Breakpoint GRCh37" columns (or GRCh38, chosen by build),
	  they are added to the key, e.g. 'CCDC6--RET chr10:61665880 chr10:43612032', for breakpoint matching
	Returns {fusion: ReferenceVariant} with no expected VAF; the gene is the fusion name as written in the file.
	"""
	df = pd.read_csv(rs_path, sep="\t", dtype=str, quoting=csv.QUOTE_NONE)
	df.columns = [c.strip().lower() for c in df.columns]
	name_col = df.columns[0]

	def find_col(side, *words):
		return next((c for c in df.columns if c.startswith(side) and all(w in c for w in words)), None)

	exon_5, exon_3 = find_col("5'", "exon"), find_col("3'", "exon")
	build_label = BUILD_COLUMN_LABELS.get(build, "grch37")
	bp_5, bp_3 = find_col("5'", "breakpoint", build_label), find_col("3'", "breakpoint", build_label)
	if any("breakpoint" in c for c in df.columns) and not (bp_5 and bp_3):
		print(f"⚠️ Warning: no {build_label} breakpoint columns in {rs_path}, fusions will be matched on gene names only")

	def first_word(value):
		return str(value).split()[0] if not pd.isna(value) and str(value).strip() else None

	ref_dict = {}
	for _, row in df.iterrows():
		name = row[name_col]
		if pd.isna(name) or not str(name).strip():
			continue
		name = str(name).strip()

		gene_5 = first_word(row[exon_5]) if exon_5 else None
		gene_3 = first_word(row[exon_3]) if exon_3 else None
		if "::" in name or "--" in name or not (gene_5 and gene_3):
			fusion = normalize_fusion_name(name)
		else:
			fusion = f"{gene_5}--{gene_3}"

		breakpoints = [parse_breakpoint(row[bp_5]), parse_breakpoint(row[bp_3])] if bp_5 and bp_3 else []
		if len(breakpoints) == 2 and all(breakpoints):
			fusion += "".join(f" {chrom}:{pos}" for chrom, pos in breakpoints)
		ref_dict[fusion] = ReferenceVariant(vaf=None, gene=name)
	return ref_dict


REFERENCE_LOADERS = {
	"ctdna_csv": load_ctdna_reference,
	"truq": load_truq_reference,
	"rna_fusions": load_rna_fusion_reference,
}


def load_reference_variants(rs_path, reference_format="ctdna_csv", build=None):
	"""Load a reference standard file using the loader for its format. Returns {variant: ReferenceVariant}."""
	require_file(rs_path, "Reference standards file")
	if reference_format not in REFERENCE_LOADERS:
		raise ValueError(f"Unknown reference_format '{reference_format}', expected one of {list(REFERENCE_LOADERS)}")
	print(f"Reference file               : {rs_path}")
	return REFERENCE_LOADERS[reference_format](rs_path, build=build)


###########################
###  Sample loaders     ###
###########################

def load_sample_variants(variant_path, sample_id=None, allowed_filters=None):
	"""
	Load one *_variants.tsv file (or annotated VCF, see load_vcf_variants) → dict {variant: SampleCall},
	where variant is e.g. 'chr7:140753336A>T'. The CDS change comes from the 'hgvs_c' column if the file has one.
	"""

	if not os.path.exists(variant_path):
		print(f"variant path does not exist  : {variant_path}")
		return {}

	if variant_path.endswith((".vcf", ".vcf.gz")):
		return load_vcf_variants(variant_path, sample_id, allowed_filters)

	try:
		df = pd.read_csv(variant_path, sep="\t", dtype=str)
	except pd.errors.EmptyDataError:
		return {}

	if not {"chr", "pos", "ref", "alt", "vaf"}.issubset(df.columns):
		raise ValueError(
			f"{variant_path} must contain 'chr', 'pos', 'ref', 'alt', and 'vaf' columns, found: {list(df.columns)}"
		)

	df = df.dropna(subset=["chr", "pos", "ref", "alt", "vaf"])
	has_cds = "hgvs_c" in df.columns
	variants = {}
	for _, r in df.iterrows():
		variant = normalize_variant(f"{r['chr']}:{r['pos']}{r['ref']}>{r['alt']}")
		try:
			vaf = np.round(float(r["vaf"]), 5)
			pos = int(r["pos"])
		except (ValueError, TypeError):
			continue
		raw_hgvs_c = clean_text(r["hgvs_c"]) if has_cds else None
		cds = normalize_cds(raw_hgvs_c)
		variants[variant] = SampleCall(
			chrom=variant.split(":")[0], pos=pos, vaf=vaf,
			cds=frozenset([cds]) if cds else frozenset(),
			hgvs_c=(raw_hgvs_c,) if raw_hgvs_c else (),
		)
	return variants


VCF_VAF_FIELDS = ("AF", "VF", "VAF")  # FORMAT fields tried in turn for the VAF if there is no AD
# FILTER values accepted as a call if the config has no vcf_allowed_filters
DEFAULT_VCF_ALLOWED_FILTERS = ("PASS", ".")


def parse_vcf_annotation_header(line):
	"""
	From a '##INFO=<ID=CSQ,...Format: Allele|Consequence|...">' (VEP) or '##INFO=<ID=ANN,...>' (snpEff) header line,
	return (info_id, index of the HGVS c. field), or None if the line is not one of those.
	"""
	match = re.match(r'^##INFO=<ID=(CSQ|ANN),.*Description="(.*)">\s*$', line)
	if not match:
		return None
	info_id, description = match.groups()
	fields_part = description.split("Format:")[-1] if "Format:" in description else description.split(":", 1)[-1]
	fields = [f.strip().strip("'") for f in fields_part.split("|")]
	for name in ("HGVSc", "HGVS.c"):
		if name in fields:
			return info_id, fields.index(name)
	return None


def vcf_vaf(format_values, alt_index):
	"""
	VAF for the alt allele at alt_index from a {FORMAT key: value} dict, or None.
	Calculated from read counts (alt reads in AD / total of AD), as FORMAT AF is rounded (e.g. to 3 decimal places).
	Falls back to the AF, VF or VAF field if there is no usable AD.
	"""
	try:
		depths = [int(d) for d in format_values.get("AD", "").split(",")]
		total = sum(depths)
		if total:
			return depths[alt_index + 1] / total
	except (ValueError, IndexError):
		pass
	for key in VCF_VAF_FIELDS:
		values = format_values.get(key, "").split(",")
		if alt_index < len(values):
			try:
				return float(values[alt_index])
			except ValueError:
				pass
	return None


def filter_allowed(filter_value, allowed_filters):
	"""True if every flag in a VCF FILTER value (e.g. 'clustered_events;multiallelic') is in allowed_filters."""
	return all(flag in allowed_filters for flag in filter_value.split(";"))


def load_vcf_variants(vcf_path, sample_id=None, allowed_filters=None):
	"""
	Load an annotated VCF (.vcf or .vcf.gz) → dict {variant: SampleCall}.
	- VAF is alt reads / total reads from FORMAT AD (or the AF, VF or VAF field if there is no AD)
	- CDS changes come from the HGVSc field of the VEP CSQ annotation (or HGVS.c of snpEff ANN), for every transcript
	- Records are only used if every flag in FILTER is in allowed_filters (default PASS or '.'), e.g. to accept
	  Mutect2's multiallelic and clustered_events flags, which are expected in reference standards
	- The sample column whose name contains sample_id is used, otherwise the first sample column
	"""
	allowed_filters = set(allowed_filters or DEFAULT_VCF_ALLOWED_FILTERS)
	opener = gzip.open if vcf_path.endswith(".gz") else open
	annotation = None
	sample_col = 9
	variants = {}
	no_vaf = 0

	with opener(vcf_path, "rt") as f:
		for line in f:
			if line.startswith("##"):
				annotation = annotation or parse_vcf_annotation_header(line)
				continue
			if line.startswith("#"):
				header = line.rstrip("\n").split("\t")
				matching = [i for i, name in enumerate(header[9:], start=9) if sample_id and sample_id in name]
				sample_col = matching[0] if matching else 9
				continue

			cols = line.rstrip("\n").split("\t")
			if len(cols) <= sample_col:
				continue
			chrom, pos, _, ref, alts, _, filt, info, fmt = cols[:9]
			if not filter_allowed(filt, allowed_filters):
				continue

			cds = set()
			raw_hgvs_c = []
			if annotation:
				info_id, hgvsc_index = annotation
				for item in info.split(";"):
					if item.startswith(f"{info_id}="):
						for entry in item[len(info_id) + 1:].split(","):
							fields = entry.split("|")
							if hgvsc_index < len(fields):
								c = normalize_cds(fields[hgvsc_index])
								if c:
									cds.add(c)
									if fields[hgvsc_index] not in raw_hgvs_c:
										raw_hgvs_c.append(fields[hgvsc_index])

			format_values = dict(zip(fmt.split(":"), cols[sample_col].split(":")))
			for alt_index, alt in enumerate(alts.split(",")):
				if alt in ("*", "."):
					continue
				vaf = vcf_vaf(format_values, alt_index)
				if vaf is None:
					no_vaf += 1
					continue
				variant = normalize_variant(f"{chrom}:{pos}{ref}>{alt}")
				variants[variant] = SampleCall(
					chrom=variant.split(":")[0], pos=int(pos), vaf=np.round(vaf, 5), cds=frozenset(cds),
					hgvs_c=tuple(raw_hgvs_c),
				)

	if annotation is None:
		print(f"⚠️ Warning: no CSQ/ANN annotation with HGVSc in {vcf_path}, b38 TruQ variants can't be matched")
	if no_vaf:
		print(f"⚠️ Warning: {no_vaf} variants in {vcf_path} skipped, no VAF found in FORMAT fields {VCF_VAF_FIELDS} or AD")
	return variants


def load_fusion_names(fusion_path):
	"""
	Load all fusions and splice events from a *_fusion_check.csv as a list of SampleFusion.
	Uses the 'fusion' column (or the first column if there is no header), plus 'left_breakpoint' and
	'right_breakpoint' if present. Splice events are named with a single gene, e.g. 'EGFR' -> 'EGFR--EGFR'.
	"""

	if not os.path.exists(fusion_path):
		print(f"fusion path does not exist   : {fusion_path}")
		return []

	try:
		df = pd.read_csv(fusion_path, sep=",", dtype=str)
	except pd.errors.EmptyDataError:
		return []

	if "fusion" not in df.columns:
		df = pd.read_csv(fusion_path, sep=",", dtype=str, header=None)
		df = df.rename(columns={0: "fusion"})

	fusions = []
	for _, row in df.dropna(subset=["fusion"]).iterrows():
		name = str(row["fusion"]).strip()
		if not name:
			continue
		fusions.append(SampleFusion(
			name=name,
			partners=normalize_fusion_name(name),
			left_breakpoint=parse_breakpoint(row.get("left_breakpoint")),
			right_breakpoint=parse_breakpoint(row.get("right_breakpoint")),
		))
	return fusions


###########################
###  Comparison         ###
###########################

def find_sample_call(variant, sample_variants):
	"""
	Return (sample_variant, SampleCall) for a reference variant, or (None, None) if not called.
	Three kinds of reference variant:
	- position and CDS change (TruQ b38, e.g. 'chr7:140753336 c.1799T>A'): a call on the same chromosome with the
	  same hgvs_c, within CDS_MATCH_WINDOW bases of the position
	- position and base change (ctDNA, TruQ b37, e.g. 'chr7:140453136A>T'): an exact match
	- position only (e.g. 'chr7:140753336'): any call at that position
	If several calls match, the highest VAF is used and a warning printed.
	"""
	location, _, ref_cds = variant.partition(" ")
	if not ref_cds and ">" in variant:
		call = sample_variants.get(variant)
		return (variant, call) if call else (None, None)

	match = re.match(r"^(chr[^:]+):(\d+)$", location)
	if not match:
		raise ValueError(f"Can't read reference variant '{variant}'")
	ref_chrom, ref_pos = match.group(1), int(match.group(2))

	if ref_cds:
		candidates = [
			(called, call) for called, call in sample_variants.items()
			if call.chrom == ref_chrom and ref_cds in call.cds and abs(call.pos - ref_pos) <= CDS_MATCH_WINDOW
		]
	else:
		candidates = [
			(called, call) for called, call in sample_variants.items()
			if call.chrom == ref_chrom and call.pos == ref_pos
		]

	if not candidates:
		return None, None
	if len(candidates) > 1:
		print(f"⚠️ Warning: {len(candidates)} calls match {variant} ({', '.join(c for c, _ in candidates)}), using the highest VAF")
	return max(candidates, key=lambda c: c[1].vaf)


def sample_hgvs_c(call, ref_cds):
	"""
	The hgvs_c to show for a matched call: the annotation(s) with the reference c. change if there is one
	(a VCF can have one per transcript), otherwise all of them. '; ' separated, or None.
	"""
	if not call or not call.hgvs_c:
		return None
	shown = [h for h in call.hgvs_c if ref_cds and normalize_cds(h) == ref_cds] or list(call.hgvs_c)
	return "; ".join(shown)


def compare_sample(ref_variants, sample_variants, sample_fusions):
	"""Compare one sample against its reference standard. Yields one result dict per reference variant."""
	for variant, ref in ref_variants.items():
		ref_vaf = ref.vaf
		if "--" in variant:
			partners, breakpoints = parse_reference_fusion(variant)
			matched = next((f for f in sample_fusions if fusion_matches(partners, f.partners)), None)
			if matched is None:
				matched = next((f for f in sample_fusions
					if breakpoints_match(breakpoints, (f.left_breakpoint, f.right_breakpoint))), None)
			yield {
				"gene": ref.gene,
				"variant": variant,
				"sample_variant": matched.name if matched else None,
				"sample_hgvs_c": None,
				"reference_vaf": ref_vaf,
				"sample_vaf": None,
				"difference": None,
				"percent_difference": None,
				"variant_in_sample": matched is not None,
			}
			continue

		sample_variant, call = find_sample_call(variant, sample_variants)
		sample_vaf = call.vaf if call else None
		if sample_vaf is not None and ref_vaf is not None:
			diff = np.round(sample_vaf - ref_vaf, 5)
			pct_diff = np.round((diff / ref_vaf * 100) if ref_vaf != 0 else 0, 3)
		else:
			diff = pct_diff = None

		yield {
			"gene": ref.gene,
			"variant": variant,
			"sample_variant": sample_variant,
			"sample_hgvs_c": sample_hgvs_c(call, variant.partition(" ")[2]),
			"reference_vaf": ref_vaf,
			"sample_vaf": sample_vaf,
			"difference": diff,
			"percent_difference": pct_diff,
			"variant_in_sample": sample_variant is not None,
		}


def print_sensitivity(label, detected):
	"""Print detected/total and the Clopper-Pearson exact 95% CI for a boolean series."""
	total = int(detected.count())
	found = int(detected.sum())
	if total == 0:
		print(f"{label}: no reference variants to assess")
		return
	ci = binomtest(found, total).proportion_ci(confidence_level=0.95, method="exact")
	print(f"{label}: {found}/{total} detected, sensitivity {found / total:.4f}, 95% CI ({ci.low:.4f}, {ci.high:.4f})")


def summarise(out_df):
	"""Print VAF difference stats (if any) and sensitivity, overall and per reference standard."""
	group_cols = ["Assay", "reference_standard"]

	diffs = out_df.dropna(subset=["difference"])
	if not diffs.empty:
		summary = diffs.groupby(group_cols).agg(
			Difference_Average=("difference", "mean"),
			Difference_Maximum=("difference", "max"),
			Difference_Minimum=("difference", "min"),
			Pct_Difference_Average=("percent_difference", "mean"),
			Pct_Difference_Maximum=("percent_difference", "max"),
			Pct_Difference_Minimum=("percent_difference", "min"),
		).reset_index()
		summary = summary.round({
			"Difference_Average": 5,
			"Difference_Maximum": 4,
			"Difference_Minimum": 4,
			"Pct_Difference_Average": 3,
			"Pct_Difference_Maximum": 2,
			"Pct_Difference_Minimum": 2,
		})
		print(summary.to_string(index=False))
	else:
		print("No VAF differences to summarise (no reference VAFs, or no variants detected)")

	print("\nSensitivity (Clopper-Pearson exact 95% CI)")
	detected = out_df["variant_in_sample"].astype(bool)
	print_sensitivity("Overall", detected)
	if out_df["reference_standard"].nunique() > 1:
		for rs_name, group in out_df.groupby("reference_standard"):
			print_sensitivity(f"  {rs_name}", group["variant_in_sample"].astype(bool))


###########################
###  Programme          ###
###########################

def resolve_reference_files(config, assay_config, rs_override, build=None):
	"""
	Return {reference_standard_name: path}.
	The assay's 'reference_standards' config is either one filename, or a mapping of
	reference standard name -> filename (DNA, where each sample uses HD728 or HD730).
	Filenames may contain '{build}', which is filled in with the genome build (e.g. b38).
	"""
	if rs_override:
		return {os.path.splitext(os.path.basename(rs_override))[0]: rs_override}

	reference_dir = config.get("reference_dir", "")

	def path_for(filename):
		if "{build}" in filename:
			if not build:
				raise ValueError(f"Reference file '{filename}' needs a genome build: set 'default_build' in the config or use --build")
			filename = filename.format(build=build)
		return os.path.join(reference_dir, filename)

	rs_config = assay_config.get("reference_standards")
	if isinstance(rs_config, dict):
		return {name: path_for(filename) for name, filename in rs_config.items()}
	return {os.path.splitext(rs_config)[0]: path_for(rs_config)}


def reference_for_sample(srow, references):
	"""Pick which reference standard a sample row is compared against."""
	if len(references) == 1:
		return next(iter(references))
	rs_name = srow.get("reference_standard")
	if pd.isna(rs_name) or not str(rs_name).strip():
		# fall back to the sample_id, in case the sample is named after its reference standard (e.g. HD728)
		rs_name = srow["sample_id"]
	rs_name = str(rs_name).strip()
	if rs_name not in references:
		raise ValueError(
			f"Sample {srow['sample_id']} (run {srow['run_id']}): reference standard '{rs_name}' "
			f"is not one of {list(references)}. Set the 'reference_standard' column in the samples CSV."
		)
	return rs_name


def main():
	parser = argparse.ArgumentParser(
		description=
		"Compare reference variants with sample variants.\n\n"
		"Reference standard formats (set per assay with 'reference_format' in the config):\n"
		"- ctdna_csv:   CSV with columns 'AF%', 'VCF_description' and optionally 'Nucleotide Change' - see reference_standards/rs_ctDNA.csv\n"
		"               (with a c. change: matched to the sample's hgvs_c near the position; otherwise exact position and base change)\n"
		"- truq:        Horizon TruQ tab separated file - see reference_standards/TruQ1_RS_HD728_b38.txt\n"
		"               (b38: CDS mutation matched to the sample's hgvs_c near the position; b37: exact position and base change)\n"
		"- rna_fusions: tab separated, fusion name in first column - see reference_standards/RS_rna.txt\n"
		"               (matched on gene names, or on both breakpoints if the names differ; --build picks the breakpoint columns)\n\n"
		"Samples csv must have columns 'sample_id', 'worksheet' and 'run_id' - see reference_samples/ctdna.csv\n"
		"For DNA it also needs 'reference_standard' (HD728 or HD730) - see reference_samples/dna.csv\n\n"
		"Summary stats printed to terminal, full variants table saved to output/<year>/<assay>/<year>_<assay>[_<build>]_uom_results.csv",
		formatter_class=argparse.RawTextHelpFormatter
	)
	parser.add_argument("assay", choices=["ctdna", "dna", "rna"], help="Assay type, required")
	parser.add_argument("--config", default="config/config_wren.yaml", help="YAML config file")
	parser.add_argument("--rs", help="Reference standards file, overrides the config (used for every sample)")
	parser.add_argument("--samples", help="Samples CSV, overrides the config")
	parser.add_argument("--out", help="Output directory")
	parser.add_argument("--build", choices=["b37", "b38"],
		help="Genome build of the reference standards: chooses the TruQ files for DNA and the breakpoint columns for RNA.\n"
		"Defaults to the assay's 'default_build' in the config (b38 for DNA, b37 for RNA)")
	args = parser.parse_args()

	require_file(args.config, "Config file")
	with open(args.config, "r") as f:
		config = yaml.safe_load(f)

	year = pd.Timestamp.now().year
	assay_config = config.get("assays", {}).get(args.assay)
	if assay_config is None:
		raise ValueError(f"No '{args.assay}' section under 'assays' in {args.config}")

	if args.samples is None:
		args.samples = os.path.join(config.get("samples_dir", ""), assay_config.get("reference_samples"))
	require_file(args.samples, "Reference samples file")

	reference_format = assay_config.get("reference_format", "ctdna_csv")
	build = args.build or assay_config.get("default_build")
	reference_files = resolve_reference_files(config, assay_config, args.rs, build)
	if build and not args.rs:
		print(f"Genome build                 : {build}")
	references = {
		name: load_reference_variants(path, reference_format, build)
		for name, path in reference_files.items()
	}

	if args.out is None:
		args.out = config.get("output_dir").format(year=year, assay=args.assay)
	os.makedirs(args.out, exist_ok=True)

	samples_df = pd.read_csv(args.samples, encoding="utf-8-sig")
	samples_df.columns = [c.strip() for c in samples_df.columns]
	if not {"run_id", "sample_id"}.issubset(samples_df.columns):
		raise ValueError(f"{args.samples} must contain 'run_id' and 'sample_id' columns")

	results = []
	for _, srow in samples_df.iterrows():
		run_id = str(srow["run_id"]).strip()
		sample_id = str(srow["sample_id"]).strip()
		worksheet = srow.get("worksheet", "")
		rs_name = reference_for_sample(srow, references)

		variant_path, fusion_path = build_file_path(assay_config, run_id, sample_id)
		sample_variants = (
			load_sample_variants(variant_path, sample_id, assay_config.get("vcf_allowed_filters")) if variant_path else {}
		)
		sample_fusions = load_fusion_names(fusion_path) if fusion_path else []

		for result in compare_sample(references[rs_name], sample_variants, sample_fusions):
			results.append({
				"run_id": run_id,
				"worksheet": worksheet,
				"sample_id": sample_id,
				"reference_standard": rs_name,
				**result,
			})

	out_df = pd.DataFrame(results)
	build_suffix = f"_{build}" if build and not args.rs else ""
	filepath = os.path.join(args.out, f"{year}_{args.assay}{build_suffix}_uom_results.csv")
	out_df.to_csv(filepath, index=False)
	print(f"✅ Wrote {len(out_df)} rows to {filepath}\n")

	if out_df.empty:
		print("No results to summarise")
		return
	out_df["Assay"] = args.assay
	summarise(out_df)


if __name__ == "__main__":
	main()
