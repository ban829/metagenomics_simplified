# Metagenomics coding exercise: results summary

## 1. Overview

This report summarises the archived outputs included with this four-sample toy paired-end metagenomics exercise. The workflow demonstrates raw-read quality control, trimming, host-read removal, independent mapping to three toy microbial references, spike-in mapping, and exploratory visualisation.

The supplied dataset contains two Case samples (S1 and S3) and two Control samples (S2 and S4).

## 2. Methods represented in the workflow

- Raw and trimmed-read quality control: FastQC, with MultiQC aggregation.
- Trimming: Trimmomatic paired-end mode.
- Host-read filtering: Bowtie2 against `Host_X`.
- Taxonomic profiling: independent Bowtie2 mapping against `Microbe_A`, `Microbe_B`, and `Microbe_C`.
- Spike-in check: independent Bowtie2 mapping against `SpikeIn_Y`.
- Summary and plots: SAMtools, Python, pandas, and matplotlib.

The portable execution instructions are in the repository `README.md`; the workflow is `run_pipeline.sh`.

## 3. Results

### 3.1 Read quality control

The archived MultiQC summary reports 4,000 sequences for each raw read file. FastQC reports a per-sequence GC-content **FAIL** for both S2 read files and a **WARN** for S1_R1, S1_R2, and S4_R1. The other listed FastQC modules pass in the archived reports. These flags should be reviewed in the context of the toy reference composition; they should not be described as uniformly passing QC.

Raw-read FastQC HTML reports are in `results/qc/`, trimmed-read FastQC HTML reports are in `results/qc_trimmomatic/`, and the archived MultiQC report is in `results/multiqc/multiqc_report.html`.

### 3.2 Mapped alignment-record counts

| Sample | Group | Microbe A | Microbe B | Microbe C | Spike-in Y |
|---|---|---:|---:|---:|---:|
| S1 | Case | 2,749 | 778 | 303 | 77 |
| S2 | Control | 388 | 3,131 | 310 | 76 |
| S3 | Case | 1,403 | 624 | 1,796 | 80 |
| S4 | Control | 158 | 233 | 392 | 0 |

These are mapped alignment-record counts, not unique read-pair counts. Each microbial reference was mapped independently, so the microbial columns are not mutually exclusive taxonomic assignments.

![Share of microbial-reference mapped alignments](../results/plots/relative_abundance.png)

The plot shows each reference's share of the microbial-reference mapped alignment records within each sample. It is a descriptive comparison, not a definitive estimate of community relative abundance.

### 3.3 Spike-in check and normalised index

Spike-in mapped alignment-record counts were 77 (S1), 76 (S2), 80 (S3), and 0 (S4). The included `spikein_normalised_index.tsv` reports microbial mapped alignment records per 1,000 spike-in mapped alignment records. S4 is `NA` because its spike-in count is zero.

![Spike-in mapped alignment records](../results/plots/spikein_counts.png)

This is a rough comparative index only. The spike-in input quantity is not provided, so absolute microbial abundance cannot be inferred.

### 3.4 Case-versus-Control comparison

![Case versus Control comparison](../results/plots/case_vs_control.png)

The plot compares group means of mapped alignment-record counts. In these four toy samples, Microbe A has higher counts in the Case samples, while Microbe B has higher counts in the Control samples. Microbe C counts are higher in Case than Control in this small set. These are descriptive patterns only: there are two samples per group, and no statistical test or causal inference is supported.

## 4. Limitations

1. Only four toy samples are available.
2. Microbial references are mapped independently; a competitive classifier and ambiguity resolution are not implemented.
3. Alignment-record counts are not equivalent to unique fragments or absolute abundance.
4. The spike-in concentration/input quantity is unspecified, and S4 has zero spike-in alignments.
5. Case-versus-Control differences are exploratory and are not statistically tested.
6. The archived reports and tables are supplied outputs. The updated portable pipeline was not rerun during packaging; a fresh execution should be performed to validate reproducibility in the user's environment.

## 5. Conclusion

The supplied outputs demonstrate the main stages of a small metagenomics workflow and provide QC summaries, mapped-count tables, spike-in counts, and exploratory plots. Interpretation should remain limited to this toy dataset and the methodological constraints listed above.
