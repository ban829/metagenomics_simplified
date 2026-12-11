#!/usr/bin/env bash
# End-to-end toy paired-end metagenomics workflow.
set -Eeuo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
DATA_DIR="data/short"
REF_DIR="references"
RESULTS_DIR="results"
RAW_QC_DIR="$RESULTS_DIR/qc"
TRIM_DIR="$RESULTS_DIR/qc_trimmomatic"
HOST_DIR="$RESULTS_DIR/host_removed"
MAP_DIR="$RESULTS_DIR/mapping"
ABUNDANCE_DIR="$RESULTS_DIR/abundance"
MULTIQC_DIR="$RESULTS_DIR/multiqc"
INDEX_DIR="$RESULTS_DIR/reference_indexes"
THREADS="${THREADS:-4}"
SAMPLESHEET="metadata/samplesheet.csv"

for tool in fastqc trimmomatic bowtie2 bowtie2-build samtools multiqc python; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: required tool not found: $tool" >&2; exit 1; }
done
[[ -f "$SAMPLESHEET" ]] || { echo "ERROR: missing $SAMPLESHEET" >&2; exit 1; }

# Locate the adapter FASTA from the active Conda environment or an explicit path.
ADAPTERS="${TRIMMOMATIC_ADAPTERS:-}"
if [[ -z "$ADAPTERS" && -n "${CONDA_PREFIX:-}" ]]; then
  ADAPTERS="$CONDA_PREFIX/share/trimmomatic/adapters/TruSeq3-PE.fa"
fi
[[ -f "$ADAPTERS" ]] || {
  echo "ERROR: Trimmomatic adapter file not found. Set TRIMMOMATIC_ADAPTERS to TruSeq3-PE.fa." >&2
  exit 1
}

mkdir -p "$RAW_QC_DIR" "$TRIM_DIR" "$HOST_DIR" "$MAP_DIR" "$ABUNDANCE_DIR" "$MULTIQC_DIR" "$INDEX_DIR"

index_prefix() {
  local name="$1"
  local fasta="$REF_DIR/${name}.fna"
  local prefix="$INDEX_DIR/${name}"
  [[ -s "$fasta" ]] || { echo "ERROR: missing reference $fasta" >&2; exit 1; }
  if [[ ! -s "${prefix}.1.bt2" && ! -s "${prefix}.1.bt2l" ]]; then
    bowtie2-build "$fasta" "$prefix"
  fi
  printf '%s' "$prefix"
}

HOST_INDEX="$(index_prefix Host_X)"
A_INDEX="$(index_prefix Microbe_A)"
B_INDEX="$(index_prefix Microbe_B)"
C_INDEX="$(index_prefix Microbe_C)"
SPIKE_INDEX="$(index_prefix SpikeIn_Y)"

printf 'sample\tMicrobe_A\tMicrobe_B\tMicrobe_C\n' > "$ABUNDANCE_DIR/species_abundance.tsv"
printf 'sample\tSpikeIn_Y\n' > "$ABUNDANCE_DIR/spikein_summary.tsv"

# Read the portable sample sheet. Input paths are relative to the project root.
tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample condition batch r1_rel r2_rel; do
  [[ -n "$sample" ]] || continue
  r1="$ROOT/$r1_rel"
  r2="$ROOT/$r2_rel"
  [[ -s "$r1" && -s "$r2" ]] || { echo "ERROR: missing paired reads for $sample: $r1 / $r2" >&2; exit 1; }

  echo "[$sample] Raw-read FastQC"
  fastqc "$r1" "$r2" --outdir "$RAW_QC_DIR"

  echo "[$sample] Trimming"
  trimmomatic PE -threads "$THREADS" -phred33 \
    "$r1" "$r2" \
    "$TRIM_DIR/${sample}_R1_paired.fastq.gz" "$TRIM_DIR/${sample}_R1_unpaired.fastq.gz" \
    "$TRIM_DIR/${sample}_R2_paired.fastq.gz" "$TRIM_DIR/${sample}_R2_unpaired.fastq.gz" \
    "ILLUMINACLIP:${ADAPTERS}:2:30:10" LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

  fastqc "$TRIM_DIR/${sample}_R1_paired.fastq.gz" "$TRIM_DIR/${sample}_R2_paired.fastq.gz" --outdir "$TRIM_DIR"

  echo "[$sample] Host-read removal"
  bowtie2 -x "$HOST_INDEX" \
    -1 "$TRIM_DIR/${sample}_R1_paired.fastq.gz" \
    -2 "$TRIM_DIR/${sample}_R2_paired.fastq.gz" \
    --very-sensitive -p "$THREADS" \
    --un-conc-gz "$HOST_DIR/${sample}_nonhost.fastq.gz" \
    -S /dev/null 2> "$MAP_DIR/${sample}.Host_X.log"
  nonhost_r1="$HOST_DIR/${sample}_nonhost.fastq.1.gz"
  nonhost_r2="$HOST_DIR/${sample}_nonhost.fastq.2.gz"
  [[ -s "$nonhost_r1" && -s "$nonhost_r2" ]] || { echo "ERROR: host-removal output missing for $sample" >&2; exit 1; }

  echo "[$sample] Taxonomic and spike-in mapping"
  counts=()
  for spec in "Microbe_A:$A_INDEX" "Microbe_B:$B_INDEX" "Microbe_C:$C_INDEX"; do
    name="${spec%%:*}"; idx="${spec#*:}"
    mapped=$(bowtie2 -x "$idx" -1 "$nonhost_r1" -2 "$nonhost_r2" \
      --very-sensitive -p "$THREADS" 2> "$MAP_DIR/${sample}.${name}.log" \
      | samtools view -c -F 4 -)
    counts+=("$mapped")
  done
  printf '%s\t%s\t%s\t%s\n' "$sample" "${counts[0]}" "${counts[1]}" "${counts[2]}" >> "$ABUNDANCE_DIR/species_abundance.tsv"

  spike=$(bowtie2 -x "$SPIKE_INDEX" -1 "$nonhost_r1" -2 "$nonhost_r2" \
    --very-sensitive -p "$THREADS" 2> "$MAP_DIR/${sample}.SpikeIn_Y.log" \
    | samtools view -c -F 4 -)
  printf '%s\t%s\n' "$sample" "$spike" >> "$ABUNDANCE_DIR/spikein_summary.tsv"
done

multiqc "$RAW_QC_DIR" "$TRIM_DIR" "$MAP_DIR" --outdir "$MULTIQC_DIR" --filename multiqc_report.html --force
python scripts/plot_results.py

echo "Pipeline complete. Main outputs are in $RESULTS_DIR/"
