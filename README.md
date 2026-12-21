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

   The full results table is written to `output/<year>/<assay>/<year>_<assay>_uom_results.csv`. VAF difference
   stats and sensitivity (with Clopper-Pearson exact 95% CI, overall and per reference standard) are printed to the terminal.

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
   | ctdna | `rs_ctDNA.csv` (SeraSeq) | `ctdna_csv` - AF% is a percentage | `_variants.tsv` and `_fusion_check.csv` |
   | dna   | `TruQ1_RS_HD728.txt`, `TruQ1_RS_HD730.txt` | `truq` - VAF is a fraction | `_variants.tsv` only |
   | rna   | `RS_rna.txt` (SeraSeq RNA) | `rna_fusions` - no VAF, sensitivity only | `_fusion_check.csv` only |

### Fusion matching
   - A reference fusion is detected when both partner genes match a called fusion, using whole gene names (e.g. `EML4--ALK` is not matched by `KIF5B--ALK`)
   - Alternative genes separated by `;` (e.g. `CD74--ROS1;GOPC`) match any of the listed genes, and partner order is not enforced
   - RNA reference names like `CCDC6-RET` are converted to the pipeline's `CCDC6--RET` format. Single gene entries (EGFR exon deletion, MET exon 14 skipping) become `EGFR--EGFR` / `MET--MET` - check how the pipeline reports these and amend if needed

### Tests
   ```
   python -m unittest tests.py
   ```

### Sera seq ctDNA control variant list
   - See reference table here https://www.seracare.com/globalassets/seracare-resources/tpr-0710-0672-seraseq-ctdna-complete-rm-af0.5-10690580.pdf
   - In practise, the ERBB2 variant 17:37880986A>ACGTGATGGCCTC is called as 17:37880981A>AGCATACGTGATG. The ctDNA reference standard has been changed to reflect this.
   - BRCA1 chr17:41245586CT>C is sometimes called as a variant, sometimes filtered out as noise as it falls in a 'noisy' region. Scientists perform a manual check for this in any panels with BRCA1. So that may be artificially inflating the 'False' count - consider reporting without this variant.

### Find which samples correspond to which reference standard in shire 
   HD728, HD730 or RNA

### Filepaths
   - By default, filepaths for the reference standards, reference samples and output are set in config_wren.yaml
   - These can be overriden using the relevant optional argument (see help)
   
### Reference standard (RS) and uncertainty of measurement sample run files are not in the same build 
   - As of Dec 2022, RS files are in build 38 and the uncertainty of measurement sample files are in build 37. tso500_automation_reference_controls file has the conversion.
   - The base changes recorded may differ between the reference standard and the sample run files. E.g. position_del in RS may be position_basechanges in sample.
  
### Troubleshooting missing paths
   - Check the information in the reference samples file is correct.
   - ```ls``` the filepath printed to the terminal. If no file is found:
      - find the true path and update `newer_run_database_dir` / `archive_run_database_dir` / `newer_run_cutoff` in the relevant config section
      - if a single run needs a one-off path, add an elif rule to the build_file_path function following the existing `240718_database_dir` convention
