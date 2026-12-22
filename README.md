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

### Run
   While in the repository directory, run as follows:
   ```
   python uom.py <assay>
   ```
   Where assay is one of ctdna, dna, rna

   The full results table is written to `output/<year>/<assay>/<year>_<assay>_uom_results.csv`
   (for DNA and RNA the build is included, e.g. `2026_dna_b38_uom_results.csv`). VAF difference
   stats and sensitivity (with Clopper-Pearson exact 95% CI, overall and per reference standard) are printed to the terminal.

   Results table columns:
   | Column | Meaning |
   |--------|---------|
   | `gene` | gene from the reference standard (for RNA, the fusion name as written in `RS_rna.txt`) |
   | `variant` | reference variant: position and c. change, position and base change, or fusion with breakpoints |
   | `sample_variant` | the call that matched, as written by the pipeline (genomic, forward strand) |
   | `sample_hgvs_c` | the pipeline's `hgvs_c` for that call, with transcript. For a VCF, the transcript(s) with the reference c. change |
   | `reference_vaf` / `sample_vaf` | expected and observed VAF as fractions |
   | `difference` / `percent_difference` | sample minus reference VAF, and as a percentage of the reference VAF |
   | `variant_in_sample` | True if detected |

   The c. change is on the gene's own strand, so for reverse strand genes (e.g. ALK, AKT1, KRAS, NRAS, BRAF, BRCA1) the bases are the
   complement of the genomic base change in `sample_variant` (e.g. ALK `c.3522C>A` is `chr2:29443695G>T`).

### Instructions for yearly update
   Run the following for instructions
   ```
   python uom.py -h
   ```
   - Add the year's runs to the samples CSV for each assay in `reference_samples/` (columns `sample_id`, `worksheet`, `run_id`)
   - DNA samples also need a `reference_standard` column (`HD728` or `HD730`), which chooses which TruQ file each sample is compared against
   - If a pipeline's output directory changed during the year, update `newer_run_cutoff` (YYMM) and the directory paths for that assay in the config

### Per assay setup
   | Assay | Reference standard | Format (`reference_format`) | Pipeline files compared |
   |-------|--------------------|-----------------------------|-------------------------|
   | ctdna | `rs_ctDNA.csv` (SeraSeq) | `ctdna_csv` - AF% is a percentage, matched on c. change | `_variants.tsv` and `_fusion_check.csv` |
   | dna   | `TruQ1_RS_HD728_b38.txt`, `TruQ1_RS_HD730_b38.txt` (b37 versions kept) | `truq` - layout detected from the file | `_variants.tsv` only |
   | rna   | `RS_rna.txt` (SeraSeq RNA) | `rna_fusions` - no VAF, sensitivity only, GRCh37 breakpoints by default | `_fusion_check.csv` only |

### DNA genome build
   - DNA uses the GRCh38 (b38) TruQ files by default (`default_build` in the config)
   - To check an old sample against the GRCh37 files, run `python uom.py dna --build b37`
   - The b38 files give a position (e.g. `7:140753336`), the `CDS mutation` (e.g. `c.1799T>A`) and expected AF as a percentage.
     A reference variant is detected if the sample has a call on the same chromosome whose `hgvs_c` has the same c. change
     (transcript ignored), within 20 bp of the reference position (`CDS_MATCH_WINDOW` in uom.py), as indel and delins
     positions can differ slightly from the reference co-ordinate
   - The call that matched is shown in the `sample_variant` column. If several calls match, the highest VAF is used and a warning printed
   - The b37 files give position and base change (e.g. `7:140453136A>T`) and VAF as a fraction, so must match exactly

### DNA runs up to May 2026 (run ids starting 2605 and below)
   - Before June 2026 the DNA pipeline filtered out of panel variants from `*_variants.tsv`, so for these runs the annotated VCF is read instead:
     `/Output/results/<run_id>/TSO500/DNA_Analysis/results/annotation/<run_id>_<sample_id>_annot_gnomad_filt.vcf.gz`
     (`vcf_run_cutoff` and `vcf_file_path` in the config; the `newer_run_cutoff` rule for `*_variants.tsv` is unchanged)
   - VAF is calculated from read counts (alt reads / total reads in FORMAT `AD`), as the FORMAT `AF` field is rounded to 3 decimal
     places. `AF`, `VF` or `VAF` is only used if there is no `AD`. The c. change comes from the VEP `CSQ` `HGVSc` field, for every
     annotated transcript
   - A record is used only if every flag in its FILTER column is in `vcf_allowed_filters` in the config, currently
     `PASS`, `.`, `multiallelic` and `clustered_events`. The last two are Mutect2 flags that are expected in the TruQ standards
     (BRAF V600E and V600K share a position; KRAS G12A, G12R and G13D are within 5 bp) and are kept by the pipeline in
     `*_variants.tsv`. Other flags (e.g. `weak_evidence`) are not counted as calls
   - The sample column whose name contains the sample id is used, otherwise the first sample column

### Fusion matching
   - Fusion names are converted to one format before comparing: `CCDC6::RET` (reference) and `CCDC6-RET` (pipeline) both become `CCDC6--RET`
   - A reference fusion is detected when both partner genes match a called fusion, using whole gene names (e.g. `EML4--ALK` is not matched by `KIF5B--ALK`)
   - Alternative genes separated by `;` (e.g. `CD74-ROS1;GOPC`, `AC016683.6;PAX8-PPARG`) match any of the listed genes, and partner order is not enforced
   - RNA reference entries without a gene pair (`EGFR Variant III`, `MET ex 14 Skipping`) take their genes from the partner exon
     columns, giving `EGFR--EGFR` / `MET--MET`. These match the pipeline's splice events, which are named with one gene (`EGFR`, `MET`)
   - If the gene names don't match, a fusion is still detected when both breakpoints are within 10 bp of the reference breakpoints
     (`BREAKPOINT_MATCH_WINDOW` in uom.py). This catches renamed genes, e.g. reference `EGFR::SEPTIN14` vs pipeline `EGFR-SEPT14`
   - The pipeline's fusion breakpoints are GRCh37, so the GRCh37 columns of `RS_rna.txt` are used (`default_build: b37` in the config,
     `--build b38` to use the GRCh38 columns)
   - The reference breakpoints are included in the `variant` column of the output, and the called fusion that matched is in `sample_variant`

### Tests
   ```
   python -m unittest tests.py
   ```

### Sera seq ctDNA control variant list
   - See reference table here https://www.seracare.com/globalassets/seracare-resources/tpr-0710-0672-seraseq-ctdna-complete-rm-af0.5-10690580.pdf
   - `Nucleotide Change` is taken from the SeraSeq table. Variants are matched on this c. change against the sample's `hgvs_c`, on the
     same chromosome and within 20 bp of the `VCF_description` position, as for DNA b38. Fusions (`NA`) are matched as before
   - Sequence after `del` / `dup` is ignored when comparing c. changes, so `c.1961delA` matches `c.1961del`
   - In practise, the ERBB2 variant 17:37880986A>ACGTGATGGCCTC is called as 17:37880981A>AGCATACGTGATG. The `VCF_description` was changed
     to reflect this; with c. matching (`c.2313_2324dup`) either position now matches
   - Dec 2026: the `VCF_description` of EGFR L858R / T790M and KRAS G12D / G12C were swapped and have been corrected
     (T790M c.2369C>T is 7:55249071C>T, L858R c.2573T>G is 7:55259515T>G, G12D c.35G>A is 12:25398284C>T, G12C c.34G>T is 12:25398285C>A)
   - BRCA1 chr17:41245586CT>C is sometimes called as a variant, sometimes filtered out as noise as it falls in a 'noisy' region. Scientists perform a manual check for this in any panels with BRCA1. So that may be artificially inflating the 'False' count - consider reporting without this variant.


### Filepaths
   - By default, filepaths for the reference standards, reference samples and output are set in config_wren.yaml
   - These can be overriden using the relevant optional argument (see help)
   
### Genome builds
   - ctDNA: the reference standard and pipeline output are both GRCh37
   - DNA: pipeline output is GRCh38 and the `_b38` TruQ files are used by default. Use `--build b37` to check old GRCh37 samples against the `_b37` files
   - RNA: pipeline fusion breakpoints are GRCh37, so the GRCh37 breakpoint columns of `RS_rna.txt` are used by default
   - ctDNA and b38 DNA variants are matched on the c. change, so they are not affected by how the base change is written. b37 DNA variants
     must match position and base change exactly - if a known variant is consistently missed, check how the pipeline writes it
  
### Troubleshooting missing paths
   - Check the information in the reference samples file is correct.
   - ```ls``` the filepath printed to the terminal. If no file is found:
      - find the true path and update `newer_run_database_dir` / `archive_run_database_dir` / `newer_run_cutoff` in the relevant config section
      - if a single run needs a one-off path, add an elif rule to the build_file_path function following the existing `240718_database_dir` convention
