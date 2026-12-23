# Cancer Uncertainty of Measurement
Uncertainty of measurement calculations for cancer NGS assays

### Setup
   Log into wren. If you have SSH set up you can clone the repo as follows:
   ```
   git clone git@github.com:AWGL/cancer_uom.git
   cd cancer_uom
   ```
   Otherwise use:
   ```
   cd /home/transfer/Ant_Analysis/cancer_uom
   ```
   Activate the conda environment
   ```
   conda activate somatic_enrichment_nextflow
   ```
   This has Python 3.7.12, pandas, scipy and PyYAML. The code must stay compatible with Python 3.7 (no `X | None` type hints,
   walrus operator, `str.removeprefix` etc.) and pandas 1.3 / scipy 1.7.

   For local development, `uv sync` creates a virtual environment from `pyproject.toml` / `uv.lock`.

### Run
   While in the repository directory, run as follows:
   ```
   python uom.py <assay>
   ```
   Where assay is one of ctdna, dna, rna

   Optional arguments: `--config` (default `config/config_wren.yaml`), `--samples` (samples CSV instead of the one in the config),
   `--out` (output directory instead of the one in the config) and `--year` (year used in the output directory and filename,
   default the current year - e.g. `--year 2026` when running the 2026 UoM in January 2027).

### Output
   The full results table is written to `output/<year>/<assay>/<year>_<assay>_uom_results_<YYYYMMDD_HHMMSS>.csv`, with the date and
   time of the run, so repeat runs don't overwrite earlier results. VAF difference stats and
   sensitivity (with Clopper-Pearson exact 95% CI, overall and per reference standard) are printed to the terminal.

   | Column | Meaning |
   |--------|---------|
   | `gene` | gene from the reference standard (for RNA, the fusion name as written in `RS_rna.txt`) |
   | `variant` | reference variant: position and c. change, or fusion gene pair with breakpoints |
   | `sample_variant` | the call that matched, as written by the pipeline (genomic, forward strand) |
   | `sample_hgvs_c` | the pipeline's `hgvs_c` for that call, with transcript. For a VCF, the transcript(s) with the reference c. change |
   | `reference_vaf` / `sample_vaf` | expected and observed VAF as fractions |
   | `difference` / `percent_difference` | sample minus reference VAF, and as a percentage of the reference VAF |
   | `variant_in_sample` | True if detected |

   The c. change is on the gene's own strand, so for reverse strand genes (e.g. ALK, AKT1, KRAS, NRAS, BRAF, BRCA1) the bases are the
   complement of the genomic base change in `sample_variant` (e.g. ALK `c.3522C>A` is `chr2:29443695G>T`).

### Instructions for yearly update
   - Add the year's runs to the samples CSV for each assay in `reference_samples/` (columns `sample_id`, `worksheet`, `run_id`)
   - DNA samples also need a `reference_standard` column (`HD728` or `HD730`), which chooses which TruQ file each sample is compared against
   - If a pipeline's output directory changed during the year, update `newer_run_cutoff` (YYMM) and the directory paths for that assay in the config.
     The settings are described at the top of `config/config_wren.yaml`

### Reference standards
   | Assay | File(s) in `reference_standards/` | `reference_format` | Pipeline files compared |
   |-------|-----------------------------------|--------------------|-------------------------|
   | ctdna | `rs_ctDNA.csv` (SeraSeq): `Gene_ID`, `Nucleotide Change`, `AF%` (percentage), `VCF_description` | `ctdna_csv` | `_variants.tsv` and `_fusion_check.csv` |
   | dna   | `TruQ1_RS_HD728_b38.txt`, `TruQ1_RS_HD730_b38.txt` (Horizon TruQ): `Gene`, `CDS mutation`, `GRCh38 co-ordinates`, `Expected allelic frequency (%)` | `truq` | `_variants.tsv` (or the annotated VCF, see below) |
   | rna   | `RS_rna.txt` (SeraSeq RNA): fusion name, partner exons and GRCh37 / GRCh38 breakpoints | `rna_fusions` | `_fusion_check.csv` |

   - The `_b37` TruQ files (no header row; gene, CDS mutation, chromosome, position and base change, VAF as a fraction) are kept for
     checking old GRCh37 samples: point `reference_standards` for DNA in the config at them. The loader detects which layout a file has
   - RNA has no expected VAFs, so only sensitivity is reported

### Variant matching (SNVs and indels)
   - A reference variant is detected if the sample has a call on the same chromosome whose `hgvs_c` has the same c. change (transcript
     ignored), within 20 bp of the reference position (`CDS_MATCH_WINDOW` in uom.py), as indel and delins positions can differ
     slightly between the reference and the pipeline. This is not affected by how the pipeline writes the base change, or by genome build
   - Sequence after `del` / `dup` is ignored when comparing c. changes, so `c.1961delA` matches `c.1961del`
   - If several calls match, the highest VAF is used and a warning printed
   - If a known variant is consistently missed, compare its `hgvs_c` in the sample's `_variants.tsv` with the reference c. change:
     the reference must use the same transcript numbering as the pipeline

### DNA runs up to May 2026 (run ids starting 2605 and below)
   - Before June 2026 the DNA pipeline filtered out of panel variants from `*_variants.tsv`, so for these runs the annotated VCF is read instead:
     `/Output/results/<run_id>/TSO500/DNA_Analysis/results/annotation/<run_id>_<sample_id>_annot_gnomad_filt.vcf.gz`
     (`vcf_run_cutoff` and `vcf_file_path` in the config; the `newer_run_cutoff` rule for `*_variants.tsv` is unchanged)
   - VAF is calculated from read counts (alt reads / total reads in FORMAT `AD`), as the FORMAT `AF` field is rounded to 3 decimal
     places. `AF` is only used if there is no `AD`. The c. change comes from the VEP `CSQ` `HGVSc` field, for every annotated transcript
   - A record is used only if every flag in its FILTER column is in `vcf_allowed_filters` in the config, currently
     `PASS`, `.`, `multiallelic` and `clustered_events`. The last two are Mutect2 flags that are expected in the TruQ standards
     (BRAF V600E and V600K share a position; KRAS G12A, G12R and G13D are within 5 bp) and are kept by the pipeline in
     `*_variants.tsv`. Other flags (e.g. `weak_evidence`) are not counted as calls
   - The sample column whose name contains the sample id is used, otherwise the first sample column

### Fusion matching
   - Fusion names are split into 5' and 3' genes: `CCDC6::RET` (reference) and `CCDC6-RET` (pipeline) both give CCDC6 and RET
   - A reference fusion is detected when both genes match a called fusion, using whole gene names (e.g. `EML4::ALK` is not matched by `KIF5B-ALK`)
   - Alternative genes separated by `;` (e.g. `CD74-ROS1;GOPC`, `AC016683.6;PAX8-PPARG`) match any of the listed genes, and partner order is not enforced
   - RNA reference entries without a gene pair (`EGFR Variant III`, `MET ex 14 Skipping`) take their genes from the partner exon
     columns, giving EGFR / EGFR and MET / MET. These match the pipeline's splice events, which are named with one gene (`EGFR`, `MET`)
   - If the gene names don't match, a fusion is still detected when both breakpoints are within 10 bp of the reference breakpoints
     (`BREAKPOINT_MATCH_WINDOW` in uom.py). This catches renamed genes, e.g. reference `EGFR::SEPTIN14` vs pipeline `EGFR-SEPT14`
   - The reference breakpoints are included in the `variant` column of the output, and the called fusion that matched is in `sample_variant`

### Genome builds
   - ctDNA: the reference standard and pipeline output are both GRCh37
   - DNA: pipeline output is GRCh38 and the config uses the `_b38` TruQ files
   - RNA: pipeline fusion breakpoints are GRCh37, so the config uses the GRCh37 breakpoint columns of `RS_rna.txt` (`breakpoint_build`)

### Sera seq ctDNA control variant list
   - See reference table here https://www.seracare.com/globalassets/seracare-resources/tpr-0710-0672-seraseq-ctdna-complete-rm-af0.5-10690580.pdf
   - `Nucleotide Change` is taken from the SeraSeq table
   - In practise, the ERBB2 variant 17:37880986A>ACGTGATGGCCTC is called as 17:37880981A>AGCATACGTGATG. The `VCF_description` was changed
     to reflect this; with c. matching (`c.2313_2324dup`) either position now matches
   - Dec 2026: the `VCF_description` of EGFR L858R / T790M and KRAS G12D / G12C were swapped and have been corrected
     (T790M c.2369C>T is 7:55249071C>T, L858R c.2573T>G is 7:55259515T>G, G12D c.35G>A is 12:25398284C>T, G12C c.34G>T is 12:25398285C>A)
   - BRCA1 chr17:41245586CT>C is sometimes called as a variant, sometimes filtered out as noise as it falls in a 'noisy' region. Scientists perform a manual check for this in any panels with BRCA1. So that may be artificially inflating the 'False' count - consider reporting without this variant.

### Tests
   ```
   python -m unittest tests.py
   ```

### Troubleshooting missing paths
   - Check the information in the reference samples file is correct.
   - ```ls``` the filepath printed to the terminal. If no file is found:
      - find the true path and update `newer_run_database_dir` / `archive_run_database_dir` / `newer_run_cutoff` in the relevant config section
      - if a single run needs a one-off path, add an elif rule to the build_file_path function following the existing `240718_database_dir` convention
