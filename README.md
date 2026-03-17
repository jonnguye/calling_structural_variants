# calling_structural_variants

A [Nextflow](https://www.nextflow.io/) DSL2 pipeline that:

1. **Aligns** paired-end short reads to a reference genome (BWA-MEM)
2. **Sorts, deduplicates, and indexes** the resulting BAM (samtools)
3. **Calls structural variants twice** using [DELLY](https://github.com/dellytools/delly):
   - **default** – standard DELLY parameters, best for ≥20× coverage
   - **permissive** – relaxed thresholds for low-coverage (≤10×) or sparse datasets
4. **Compares** the two call-sets with [SURVIVOR](https://github.com/fritzsedlazeck/SURVIVOR)
5. **Scores** congruency between the two call-sets (Jaccard, sensitivity, precision, F1 per SV type)

---

## Table of contents

- [Quick start](#quick-start)
- [Pipeline overview](#pipeline-overview)
- [Parameters](#parameters)
- [Default vs. permissive settings](#default-vs-permissive-settings)
- [Output](#output)
- [Congruency metrics](#congruency-metrics)
- [Samplesheet format](#samplesheet-format)
- [Software requirements](#software-requirements)

---

## Quick start

```bash
# 1. Install Nextflow (≥23.04)
curl -s https://get.nextflow.io | bash

# 2. Run with Docker (recommended)
nextflow run main.nf \
  -profile docker \
  --input  assets/samplesheet.csv \
  --genome /path/to/reference.fa \
  --outdir results
```

---

## Pipeline overview

```
reads (FASTQ pairs)
       │
       ▼
  BWA_INDEX ──────────────────────────────────┐
       │                                       │ (index)
       ▼                                       │
   BWA_MEM ◄──────────────────────────────────┘
       │
       ▼
 SAMTOOLS_SORT
       │
       ▼
SAMTOOLS_MARKDUP
       │
       ▼
SAMTOOLS_INDEX
       │
       ├──────────────────────┐
       ▼                      ▼
DELLY_CALL (default)   DELLY_CALL (permissive)
       │                      │
       ▼                      ▼
BCFTOOLS_SORT          BCFTOOLS_SORT
 (VCF.gz + TBI)         (VCF.gz + TBI)
       │                      │
       └──────────┬───────────┘
                  ▼
          SURVIVOR_MERGE
          (merged VCF with SUPP_VEC)
                  │
                  ▼
            SCORE_SVS
        (congruency TSV + JSON)
```

---

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input` | `null` | Path to samplesheet CSV (`sample,fastq_1,fastq_2`) |
| `--reads` | `null` | Glob pattern alternative to `--input`, e.g. `"data/*_{1,2}.fastq.gz"` |
| `--genome` | `null` | Path to reference genome FASTA |
| `--outdir` | `results` | Output directory |
| `--bwa_sort_mem` | `2G` | Per-thread memory for `samtools sort` |
| `--delly_permissive_min_mapq` | `0` | Min mapping quality for permissive DELLY |
| `--delly_permissive_min_clique` | `1` | Min clique size for permissive DELLY |
| `--survivor_dist` | `1000` | Max breakpoint distance (bp) to merge overlapping calls |
| `--survivor_minsize` | `30` | Minimum SV size to include (bp) |
| `--max_cpus` | `16` | Maximum CPUs per process |
| `--max_memory` | `128.GB` | Maximum memory per process |
| `--max_time` | `240.h` | Maximum wall time per process |

---

## Default vs. permissive settings

The key sensitivity knobs in DELLY that differ between the two modes:

| Parameter | Default mode | Permissive mode | Effect |
|-----------|-------------|-----------------|--------|
| `--qual-tra` (min mapping quality) | 1 (DELLY default) | 0 | Accept reads with any mapping quality |
| `--min-clique-size` | 2 (DELLY default) | 1 | Accept single-read evidence clusters |

Permissive mode is designed for samples where coverage is low or read quality is
variable.  It will typically call more SVs than default mode, but with a higher
false-positive rate.  The congruency scores help quantify this trade-off.

---

## Output

```
results/
├── reference/
│   └── bwa_index/              BWA genome index
└── {SAMPLE}/
    ├── alignment/
    │   ├── {SAMPLE}.markdup.bam        Aligned, sorted, deduplicated BAM
    │   ├── {SAMPLE}.markdup.bam.bai    BAM index
    │   └── {SAMPLE}.markdup.stats      Duplicate statistics
    ├── sv_calls/
    │   ├── default/
    │   │   └── {SAMPLE}.default.vcf.gz[.tbi]   Default SV calls
    │   └── permissive/
    │       └── {SAMPLE}.permissive.vcf.gz[.tbi] Permissive SV calls
    └── comparison/
        ├── {SAMPLE}.survivor_merged.vcf         Merged VCF
        ├── {SAMPLE}.sv_congruency.tsv           Congruency scores (tab-delimited)
        └── {SAMPLE}.sv_congruency.json          Congruency scores (JSON)
```

---

## Congruency metrics

The scoring script (`bin/score_svs.py`) parses the SURVIVOR-merged VCF and
reports the following metrics globally and per SV type
(DEL, DUP, INV, INS, BND, …):

| Metric | Formula | Interpretation |
|--------|---------|----------------|
| `total_default` | concordant + default_only | All SVs in the default call-set |
| `total_permissive` | concordant + permissive_only | All SVs in the permissive call-set |
| `concordant` | SVs with SUPP=2 | SVs detected by **both** methods |
| `default_only` | SUPP_VEC=10 | SVs found only in default calls |
| `permissive_only` | SUPP_VEC=01 | SVs found only in permissive calls |
| `jaccard_index` | concordant / (concordant + default_only + permissive_only) | Overall overlap; 1.0 = perfect agreement |
| `sensitivity` | concordant / total_default | Fraction of default calls recovered by permissive |
| `precision` | concordant / total_permissive | Fraction of permissive calls confirmed by default |
| `f1_score` | 2·sensitivity·precision / (sensitivity + precision) | Harmonic mean of sensitivity and precision |

---

## Samplesheet format

The input samplesheet is a comma-separated file with **no spaces around commas**
and a mandatory header row:

```csv
sample,fastq_1,fastq_2
SAMPLE1,/data/SAMPLE1_R1.fastq.gz,/data/SAMPLE1_R2.fastq.gz
SAMPLE2,/data/SAMPLE2_R1.fastq.gz,/data/SAMPLE2_R2.fastq.gz
```

A template is provided at [`assets/samplesheet.csv`](assets/samplesheet.csv).

---

## Software requirements

All tools are pulled automatically when running with `-profile docker` or
`-profile singularity`.  Container images are defined in
[`conf/docker.config`](conf/docker.config).

| Tool | Version | Purpose |
|------|---------|---------|
| [BWA](https://github.com/lh3/bwa) | 0.7.17 | Short-read alignment |
| [samtools](https://www.htslib.org/) | 1.18 | BAM processing |
| [DELLY](https://github.com/dellytools/delly) | 1.2.6 | SV calling |
| [bcftools](https://www.htslib.org/) | 1.18 | BCF → VCF conversion |
| [SURVIVOR](https://github.com/fritzsedlazeck/SURVIVOR) | 1.0.7 | VCF comparison / merging |
| Python | 3.11 | Congruency scoring |

---

## Profiles

| Profile | Description |
|---------|-------------|
| `standard` | Local executor, no container |
| `docker` | Docker containers (recommended) |
| `singularity` | Singularity/Apptainer containers |
| `conda` | Conda environments |
| `test` | Small test dataset for pipeline validation |
