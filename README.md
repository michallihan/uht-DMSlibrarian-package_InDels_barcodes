# uht-DMSlibrarian

## Interactive GUI
The package includes a  web browser-based GUI for running the complete pipeline workflow interactively. Launch it with:

```bash
umic-seq-pacbio gui
```

This opens a web interface in your browser with three tabs:
- **Dictionary**: Run the complete UMIC-seq PacBio (or ONT) pipeline from raw reads to variant analysis
- **NGS Count**: Count Illumina reads per variant via UMI matching
- **Fitness Analysis**: Calculate fitness from input/output pool comparisons

**Options:**
```bash
umic-seq-pacbio gui --host 0.0.0.0 --port 7860  # Accessible from other devices
umic-seq-pacbio gui --share  # Create a public share link (temporary)
```

## Complete Pipeline

For dictionary generation from long reads, use the complete pipeline entry-point that handles the entire workflow from UMI extraction to final variant analysis:

**Example with custom parameters:**
```bash
umic-seq-pacbio all \
  --input reads.fastq.gz \
  --probe probe.fasta \
  --reference reference.fasta \
  --output_dir /path/to/output \
  --umi_len 52 \
  --umi_loc up \
  --min_probe_score 30 \
  --identity 0.95 \
  --size_thresh 15 \
  --max_reads 30 \
  --max_workers 8 \
  --report pipeline_report.txt
```

**External dependencies:**
- `CD-HIT` - UMI clustering
- `Abpoa` - Consensus generation
- `minimap2` - Sequence alignment for variant calling
- `bcftools` - Optional VCF tooling for external post-processing

Please install all of these and ensure they are in the PATH of your environment. Use e.g. conda to install these:
```bash
conda install -c bioconda cd-hit abpoa minimap2 bcftools
``` 

**Required Arguments:**
- `--input`: Input FASTQ file (can be .gz compressed)
- `--probe`: Probe FASTA file containing an approximately 50 bp sequence adjacent to the UMI
- `--reference`: Reference FASTA file containing 1 or more reference gene sequences. For multi-gene experiments, include multiple sequences in a single FASTA; the pipeline will automatically match each consensus to its best-matching reference with a tolerance of 5% sequence identity.
- `--output_dir`: Output directory where all results will be written

**Optional Arguments (with defaults):**

**UMI Extraction:**
- `--umi_len` (default: 52): Length of the UMI in base pairs
- `--umi_loc` (default: 'up'): Location of UMI relative to probe. Options: 'up' (upstream) or 'down' (downstream)
- `--min_probe_score` (default: 15): Minimum alignment score required for probe matching (inclusive). A perfect match scores the probe length (e.g. 50 for a 50 bp probe); each mismatch costs 2 and each indel 3-4, so lower values accept more sequencing errors in the probe. Setting it to the probe length accepts exact matches only. Probe-free reads score well below half the probe length.

**Clustering:**
- `--fast` (default: True): Use fast CD-HIT clustering (recommended)
- `--slow`: Use slow alignment-based clustering (alternative to --fast, legacy, no need to use)
- `--identity` (default: 0.90): Sequence identity threshold for fast clustering (0-1). 0.90 = 90% identity = allows up to 10% mismatch. For a 52bp UMI, this allows ~5 mismatches. 0.9 is sensible to start with for ONT data.
- `--aln_thresh` (default: 0.47, only used with --slow i.e. legacy): Alignment score threshold for slow clustering. Converts to integer score: 0.47 → 47. For a 52bp UMI with perfect match ≈ 104, threshold 47 ≈ 45% of perfect. **Note**: This is legacy and will be removed in future versions.
- **Orientation normalization**: When `--probe` is provided during clustering, sequences are automatically normalized to forward orientation based on probe alignment before being written to cluster files. This ensures all sequences in a cluster have the same orientation, improving consensus quality. If `--probe` is not provided, sequences are written as-is (backward compatible).

**Cluster Filtering:**
- `--size_thresh` (default: 10): Minimum number of long reads required per cluster. Clusters with fewer reads are discarded. Lower values = more sensitive (detects rare variants), higher values = more conservative (only high-confidence variants).

**Consensus Generation:**
- `--max_reads` (default: 20): Maximum number of reads per cluster used for consensus generation. Uses first N reads from each cluster. More reads = better consensus quality (this return of course diminishes) but slower. Fewer reads = faster.
- `--max_seq_len` (default: 15000): Maximum sequence length (bp) allowed for consensus input. Sequences longer than this are skipped to avoid memory spikes.

**Performance:**
- `--max_workers` (default: 4): Number of parallel workers for consensus generation and variant calling. Increase for faster processing if you have more CPU cores available.
- `--memory_monitor`: Enable memory monitoring during consensus generation and variant calling. When enabled, the pipeline will dynamically adjust worker count and batch sizes based on system memory pressure, pause when memory is critically high, and display memory usage in progress output. Requires `psutil` package (`pip install psutil`). Disabled by default.
- `--include_indels`: Include insertion/deletion variants during variant calling (default: enabled). Use `--no_indels` to restrict variant calling to SNPs only.
- `--barcodes` (optional): FASTA of expected barcode sequences. Sequence headers are used as barcode labels; matching label is written as `BARCODE_ID` in VCF INFO.
- `--barcode_mismatches` (default: 0): Maximum number of mismatches allowed when matching barcodes to consensus sequences (applies in both forward and reverse-complement directions).

**Reporting:**
- `--report` (optional): Path to output report file. If provided, generates a comprehensive summary report including execution time, input parameters, pipeline statistics (UMIs extracted, clusters generated, consensus sequences, variants called), and output file locations. Should be a .txt file, not a directory.


### Pipeline Steps

The `all` command runs the complete pipeline:

1. **UMI Extraction**: Extract UMIs from long reads using probe alignment
2. **Clustering**: Cluster similar UMIs using ultra-fast hash-based algorithm. Sequences are normalized to forward orientation (based on probe alignment) to ensure consistent orientation within clusters.
3. **Consensus Generation**: Generate consensus sequences using abpoa from consistently oriented sequences
4. **Variant Calling**: Call variants using minimap2 and sensitive SAM parsing
5. **Analysis**: Generate detailed CSV with mutation analysis

### Multi-Reference Support

The pipeline supports experiments with multiple gene variants (1-6 reference sequences) in a single analysis run. This is useful for:
- Multi-gene DMS experiments targeting several homologs
- Experiments with multiple protein domains
- Libraries containing distinct sequence variants

**How it works:**
1. Include multiple reference sequences in a single FASTA file (maximum 6 sequences)
2. During variant calling, each consensus sequence is aligned against all references using minimap2
3. The best-matching reference is automatically assigned to each consensus
4. Reference IDs are propagated through all downstream outputs

**Reference FASTA format:**
```
>gene_A
ATGCGATCGATCG...
>gene_B
ATGCGATCGATCG...
```

**Output integration:**
- `detailed_mutations.csv`: Contains `reference_id` column indicating which reference was used for each consensus
- `pool_haplotype_counts.csv`: Contains `REFERENCE_ID` and full variant `AA_SEQUENCE` for each haplotype
- `merged_on_nonsyn_counts.csv`: Groups by (REFERENCE_ID, AA_MUTATIONS) to keep genes separate

For single-reference experiments, the pipeline works as before with no changes required.

### Individual Commands

You can also run individual steps. The `variants` and `analyze` commands fully support multi-reference FASTA files - each consensus will be automatically matched to its best-matching reference:

```bash
# Extract UMIs
umic-seq-pacbio extract \
  --input reads.fastq.gz \
  --probe probe.fasta \
  --umi_len 52 \
  --output ExtractedUMIs.fasta \
  --umi_loc up \
  --min_probe_score 15

# Cluster UMIs
umic-seq-pacbio cluster \
  --input_umi ExtractedUMIs.fasta \
  --input_reads reads.fastq.gz \
  --output_dir UMIclusterfull_fast \
  --probe probe.fasta \
  --identity 0.90 \
  --size_thresh 10

# Generate consensus sequences
umic-seq-pacbio consensus \
  --input_dir UMIclusterfull_fast \
  --output_dir consensus_results \
  --max_reads 20 \
  --max_seq_len 15000 \
  --max_workers 4

# Call variants
umic-seq-pacbio variants \
  --input_dir consensus_results \
  --reference reference.fasta \
  --output_dir variant_results \
  --combined_vcf combined_variants.vcf \
  --max_workers 4 \
  --include_indels

# Analyze variants
umic-seq-pacbio analyze \
  --input_vcf combined_variants.vcf \
  --reference reference.fasta \
  --output final_results.csv

# Merge two completed dictionary outputs
umic-seq-pacbio merge \
  --input_dir_a /path/to/dictionary_a \
  --input_dir_b /path/to/dictionary_b \
  --output_dir /path/to/merged_dictionary
```

The `merge` command expects each input directory to contain a `consensus/` folder, a `variants/` folder, a `combined_variants.vcf`, and any CSV outputs you want carried forward. The larger dictionary keeps its existing cluster numbering; the smaller one is renumbered and appended. The merged output directory contains new `consensus/` and `variants/` folders, a rebuilt `combined_variants.vcf`, and merged CSV files with the renamed cluster IDs propagated into `name` and `cluster_name` columns.

### NGS Pool Counting (Illumina) with UMI matching and haplotypes

This repository includes an NGS pooling/counting module to match Illumina paired-end or single-end reads back to consensus haplotypes and count per-variant and per-haplotype occurrences per pool.

Key features:
- Paired-end mode: PEAR-based merging of R1/R2 per pool (fallback to on-the-fly merge)
- UMI extraction from assembled reads by taking the internal window (ignores first 22 and last 24 bases by default, these numbers should be configured for your reads)
- Single-end mode: direct FASTQ scanning (no PEAR required)
- Circular, strand-aware UMI-to-consensus matching
- Optional mismatch tolerance for UMI matching
- Per-variant counts (rows = VCF entries; columns = pools)
- Per-haplotype counts that preserve multi-mutations with amino acid mutations (non-synonymous only)
- Deduplicated by non-synonamous amino acid mutational identity

Requirements:
- PEAR installed and available in PATH for `--reads paired` mode (e.g., `conda install -c bioconda pear`)
- PEAR is not required for `--reads single` mode

Usage:
```bash
umic-seq-pacbio ngs_count \
  --pools_dir /path/to/NGS_data \
  --consensus_dir /path/to/consensus \
  --variants_dir /path/to/variants \
  --probe /path/to/probe.fasta \
  --reference /path/to/reference.fasta \
  --umi_len 52 \
  --umi_loc up \
  --umi_mismatches 0 \
  --reads paired \
  --left_ignore 22 \
  --right_ignore 24 \
  --pear_min_overlap 20 \
  --output /path/to/pool_variant_counts.csv
```

Inputs:
- `pools_dir`: directory containing one subfolder per pool; each subfolder has paired fastqs (`*_R1*.fastq.gz` and `*_R2*.fastq.gz`). You can have more than one pair in each subfolder. '*' indicates any valid character - the R1/R2 pairs are detected so e.g. L001_R1_001.fastq.gz and L001_R2_001.fastq.gz and L002_R1_001.fastq.gz and L002_R2_001.fastq.gz are a compatible 'pair of pairs' that will be easily detected. 
- `consensus_dir`: the consensus sequences directory (one FASTA per cluster)
- `variants_dir`: per-consensus VCFs generated by the variant calling step
- `probe`: probe FASTA (used only for logging; UMI extraction for Illumina uses your defined trimming rules)
- `reference`: reference FASTA for amino acid mapping (fasta should be bases)
- `--umi_mismatches` (default: 0): Max mismatches allowed when matching UMI to consensus (0 for exact matching)
- `--reads` (default: paired): Read layout for pool FASTQs. Use `paired` for R1/R2 data (PEAR/on-the-fly merge) or `single` for single-end FASTQs.
- `--pear_min_overlap` (default: 20): Minimum overlap length for PEAR read merging. Lower values allow merging of reads with shorter overlaps.
- `--pear_yolo`: Maximally permissive PEAR settings. Disables the p-value statistical test (`-p 1.0`) and sets minimum overlap to 1 unless `--pear_min_overlap` is explicitly specified. Useful when reads have very short or variable overlaps.

Outputs:
- `pool_variant_counts.csv`: wide table, rows = VCF entries (CHROM, POS, REF, ALT), columns = pools
- `pool_haplotype_counts.csv`: rows = consensus haplotypes (cluster), columns = pools
  - Columns: `CONSENSUS`, `REFERENCE_ID`, `MUTATIONS` (nucleotide, position-sorted), `AA_MUTATIONS` (non-synonymous only, grouped by codon), `AA_SEQUENCE`, plus per-pool count columns
  - Example AA format: `S45F+Y76P` or in-frame indels like `T241del`, `T241insAT`; wild type is `WT`
- `merged_on_nonsyn_counts.csv`: haplotype counts merged by identical (REFERENCE_ID, AA_MUTATIONS) patterns
  - Columns: `REFERENCE_ID`, `AA_MUTATIONS`, `AA_SEQUENCE`, `CONSENSUS_IDS`, `NUC_MUTATIONS`, plus per-pool count columns
  - Keeps genes separate when using multi-reference mode

Notes:
- For Illumina reads, UMIs are taken from the internal region of merged reads (default first 22 and last 24 bases ignored, change this for your UMIs).
- If `--umi_mismatches` is > 0, a fast approximate matcher is used after exact matching fails.
- Amino acid numbering is 1-indexed; multiple nucleotide changes within a codon are combined into a single AA mutation.

### Fitness Analysis

The fitness analysis module processes `merged_on_nonsyn_counts.csv` to calculate fitness from input/output pool comparisons and generate comprehensive visualizations.

**Key Features:**
- Filters variants by minimum input count threshold
- Calculates relative frequencies (column normalization)
- Computes log fitness ratios: `log(rel_output / rel_input)` for each input/output pair
- Calculates average fitness across all pairs
- Supports multiple error models for uncertainty (including mechanistic droplet-stage modeling)
- Optional normal-prior shrinkage for fitness point estimates
- Generates mutability, epistasis, fitness distribution, reproducibility, and substitution matrix plots

**Usage:**
```bash
umic-seq-pacbio fitness \
  --input merged_on_nonsyn_counts.csv \
  --output_dir fitness_results/ \
  --input_pools pool1 pool2 \
  --output_pools pool3 pool4 \
  --min_input 10 \
  --aa_filter 'S'
```

**Arguments:**
- `--input`: Path to `merged_on_nonsyn_counts.csv` (from ngs_count step)
- `--output_dir`: Directory to save plots and processed data
- `--input_pools`: Space-separated list of input pool names (e.g., `pool1 pool2`)
- `--output_pools`: Space-separated list of output pool names, paired with inputs (e.g., `pool3 pool4`)
- `--min_input` (default: 10): Minimum count threshold in input pools; variants below this in any input are filtered out
- `--pseudocount`, `--pseudocounts` (default: `1e-10`): Pseudocount added to each relative frequency before computing `log((rel_output + pseudocount) / (rel_input + pseudocount))`. With `0`, a replicate with zero input or output reads is undefined (`#NA` in CSV) and excluded from `fitness_avg`
- `--aa_filter` (optional): Filter mutability plot to specific mutant amino acid (e.g., `S` for serine, `P` for proline, `*` for stop codons)
- `--group_by_reference` (optional): Generate separate plots and analysis per reference template. Requires `REFERENCE_ID` column in input (created automatically when using multi-reference mode)
- `--error_model` (default: `bootstrap`): Error model for uncertainty (`bootstrap`, `dimsum_analog`, `droplet_full`)
  - `droplet_full` uses a mechanistic droplet-stage decomposition (library, prep/PCR, sorting, dictionary, sequencing, residual)
- `--error_model_config` (optional): YAML/JSON file with model parameters
- `--single_rep_mode` (default: `fallback`): Behavior for single input/output pair (`fallback`, `fail`, `force`)
- `--report_html` (default: `true`): Generate a self-contained HTML model report
- `--report_html_path` (optional): Custom path for HTML report file
- `--stage_metrics_json` (optional): JSON file with upstream stage metrics (e.g. UMI match stats) for refined stage attribution
- `--attribution_scale` (default: `both`): Output stage attribution as `variance`, `fraction`, or both
- `--shrinkage` (default: `none`): Optional post-fit fitness correction (`none`, `normal_prior`)
- `--shrinkage_prior_mean` (default: `0.0`): Prior mean used when shrinkage is enabled
- `--shrinkage_prior_var` (default: `1.0`): Prior variance used when shrinkage is enabled
- `--diagnostics_distance` (default: `hamming`): Distance metric for diagnostics plots (`hamming`, `levenshtein`, `aa_event_distance`)

**Outputs:**
- `fitness_analysis_results.csv`: Processed data with fitness calculations, relative frequencies, mutation annotations, propagated `AA_SEQUENCE`, uncertainty columns, optional shrinkage columns, and distance metrics (`hamming`, `levenshtein`, `aa_event_distance`)
- `error_model_report.html`: Detailed visual report of model fit, diagnostics, and per-variant uncertainty (if `--report_html true`)
  - Includes model workflow, stage variance composition, stage glossary, identifiability diagnostics, and shrinkage visuals
- `error_model_parameters.csv`: Fitted model parameter estimates
- `error_model_diagnostics.json`: Model diagnostics and convergence metadata
- `error_model_variant_metrics.csv`: Per-variant uncertainty metrics
  - Includes `fitness_shrunk`, `fitness_shrinkage_delta`, `fitness_shrinkage_factor` when shrinkage is enabled
- `error_model_stage_contributions_variant.csv`: Per-variant stage attribution (absolute variance and fractions)
- `error_model_stage_contributions_global.csv`: Global stage attribution summary across all variants
- `error_model_identifiability.json`: Boundaries and identifiability diagnostics from model fitting
- `mutability_plot.png`: Average fitness at each position for distance-1 mutants (based on `--diagnostics_distance`), relative to WT
- `mutability_plot_{AA}.png`: Mutability plot filtered to specific amino acid (if `--aa_filter` used)
- `mutability_plot_shrunk.png`: Same mutability plot computed from `fitness_shrunk` (when available)
- `mutability_plot_{AA}_shrunk.png`: Amino-acid-filtered shrinkage mutability plot (when available)
- `epistasis_plot.png`: Scatter plot of sum of single mutant fitnesses (x-axis) vs double mutant fitness (y-axis)
  - Only includes double mutants where both constituent singles are present in the dataset
  - Includes additivity line and correlation coefficient
- `epistasis_plot_shrunk.png`: Same epistasis plot using shrinkage-corrected fitness (generated when shrinkage outputs are available)
- `fitness_distributions.png`: Overlaid KDE plots for single mutants:
  - Stop codons
  - Proline mutations
  - All other mutations
  - Frameshifts
- `fitness_distributions_shrunk.png`: Same single-mutant KDEs using `fitness_shrunk` (when available)
- `hamming_distributions.png`: Overlaid KDE plots for fitness distributions at distances 1-5 using `--diagnostics_distance` (filename kept for compatibility)
- `hamming_distributions_shrunk.png`: Same distance KDEs using `fitness_shrunk` (when available)
- `reproducibility_plot.png`: Pairwise comparison heatmaps of fitness across replicate pairs (only generated if ≥2 replicates)
  - Shows correlation between replicates with density heatmaps (blue→red color scheme)
- `reproducibility_plot_shrunk.png`: Shrinkage-adjusted replicate comparison heatmaps (when available)
- `substitution_matrix.png`: Heatmap showing average fitness for each amino acid substitution type (21×21 matrix including stop codons)
  - Amino acids arranged by similarity (hydrophobic, polar, charged, etc.)
  - Red = beneficial, Blue = deleterious
- `substitution_matrix.csv`: Full substitution matrix data for further analysis
- `substitution_matrix_shrunk.png`: Substitution matrix using `fitness_shrunk` (when available)
- `substitution_matrix_shrunk.csv`: Shrunk substitution matrix data for further analysis
- `ref_*/` (with `--group_by_reference`): Per-reference subdirectories containing reference-specific plots and `fitness_analysis_{ref_id}.csv`

**Example with multiple input/output pairs:**
```bash
umic-seq-pacbio fitness \
  --input merged_on_nonsyn_counts.csv \
  --output_dir fitness_results/ \
  --input_pools input_pool1 input_pool2 \
  --output_pools output_pool1 output_pool2 \
  --min_input 15
```

**Notes:**
- Fitness is calculated as `log(rel_output / rel_input)` where relative frequencies are column-normalized
- Average fitness is the mean across all input/output pairs
- Uncertainty (`fitness_sigma`, CI bounds) is produced by the selected error model
- Optional shrinkage uses a normal-prior update:
  - `weight_obs = tau^2 / (tau^2 + sigma^2)`
  - `fitness_shrunk = weight_obs * fitness_avg + (1 - weight_obs) * mu0`
- Epistasis analysis requires both single and double mutants to be present in the dataset
- Mutability plots show average fitness aggregated across all distance-1 mutants at each position, relative to WT
- `aa_event_distance` counts AA-level edit events from WT to variant (including whole-codon indel events)
- Reproducibility plot requires at least 2 replicate pairs
- When using `--group_by_reference`, all plots are generated twice: once for the combined dataset and once per reference template in subdirectories

### Threshold Selection Guide

**Quick reference:**
- **Probe score**: Probe length minus 4 tolerates two mismatches or one indel (e.g. `--min_probe_score 23` for a 27 bp probe, 46 for a 50 bp probe)
- **Q30+ data**: Use `--identity 0.85-0.90`
- **Rare variant detection**: Lower `--size_thresh` (e.g., 3)
- **High-confidence only**: Higher `--size_thresh` (e.g., 20)

### Output Files

The pipeline generates:
- `ExtractedUMIs.fasta`: Extracted UMI sequences
- `pipeline_report.txt`: Execution report (if `--report` specified) containing summary statistics, execution time, and parameters used
- `UMIclusterfull_fast/`: Cluster files (cluster_1.fasta, cluster_2.fasta, ...)
- `consensus_results/`: Consensus sequences per cluster
- `variant_results/`: Individual VCF files per cluster
- `combined_variants.vcf`: Combined variant calls (includes `INFO` tags such as `CLUSTER`, `REFERENCE_ID`, and optional `BARCODE_ID`)
- `merged_dictionary/`: Output from `umic-seq-pacbio merge`, containing merged `consensus/`, merged `variants/`, a rebuilt `combined_variants.vcf`, and merged CSV analysis tables
- `detailed_mutations.csv`: Detailed analysis with columns including `name`, `reference_id`, `barcode_id`, `consensus_sequence`, `mutations`, `hamming_distance`, `event_distance`, `premature_stop`, `indelsyn`, `indel_frameshifting`
- `pool_variant_counts.csv`: wide table, rows = VCF entries (CHROM, POS, REF, ALT), columns = pools
- `pool_haplotype_counts.csv`: rows = consensus haplotypes (cluster), columns = pools
  - Columns: `CONSENSUS`, `REFERENCE_ID`, `MUTATIONS` (nucleotide, position-sorted), `AA_MUTATIONS` (non-synonymous only, grouped by codon), `AA_SEQUENCE`, plus per-pool count columns
  - Example AA format: `S45F+Y76P` or in-frame indels like `T241del`, `T241insAT`; wild type is `WT`
- `merged_on_nonsyn_counts.csv`: haplotype counts merged by identical (REFERENCE_ID, AA_MUTATIONS) patterns
  - Columns: `REFERENCE_ID`, `AA_MUTATIONS`, `AA_SEQUENCE`, `CONSENSUS_IDS`, `NUC_MUTATIONS`, plus per-pool count columns
- `fitness_analysis_results.csv`: Processed fitness data with log ratios, annotations, propagated `AA_SEQUENCE`, model-derived uncertainty, and optional shrinkage outputs (from fitness analysis step)
- `error_model_report.html`: Self-contained error model report HTML (if enabled)
- `error_model_parameters.csv`: Fitted error model parameters
- `error_model_diagnostics.json`: Error model diagnostics metadata
- `error_model_variant_metrics.csv`: Per-variant uncertainty metrics
- `error_model_stage_contributions_variant.csv`: Per-variant stage attribution
- `error_model_stage_contributions_global.csv`: Global stage attribution summary
- `error_model_identifiability.json`: Parameter boundary/identifiability diagnostics
- `mutability_plot.png`: Average fitness by position for single mutants (from fitness analysis step)
- `mutability_plot_shrunk.png`: Shrinkage-based mutability plot (when available)
- `epistasis_plot.png`: Epistasis analysis plot (from fitness analysis step)
- `epistasis_plot_shrunk.png`: Shrinkage-based epistasis plot (when available)
- `fitness_distributions.png`: Fitness distributions by mutation type (from fitness analysis step)
- `fitness_distributions_shrunk.png`: Shrinkage-based fitness distributions (when available)
- `hamming_distributions.png`: Fitness distributions by Hamming distance (from fitness analysis step)
- `hamming_distributions_shrunk.png`: Shrinkage-based Hamming distributions (when available)
- `reproducibility_plot.png`: Replicate comparison heatmaps (from fitness analysis step, if ≥2 replicates)
- `reproducibility_plot_shrunk.png`: Shrinkage-adjusted replicate heatmaps (when available)
- `substitution_matrix.png`: Amino acid substitution fitness heatmap (from fitness analysis step)
- `substitution_matrix.csv`: Substitution matrix data (from fitness analysis step)
- `substitution_matrix_shrunk.png`: Shrinkage-based substitution matrix heatmap (when available)
- `substitution_matrix_shrunk.csv`: Shrinkage-based substitution matrix data (when available)

Note that this pipeline has been used for both PacBio and ONT data.

OS requirements: Unix (MacOS or Linux)

Estimated wallclock runtime benchmarks:
- Generates a dictionary and UMI-gene counts in ~2h on an Apple M2 for library size 200k unique variants
- Integrates approx 25 M illumina reads to the same dictionary in around 1 h
- Fitness analysis runs in seconds
