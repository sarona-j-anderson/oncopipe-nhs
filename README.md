# OncoPipe-NHS: germline variant calling, validated against a truth set

A small, reproducible germline variant-calling pipeline, run on a laptop and benchmarked against the Genome in a Bottle (GIAB) truth set. It follows the steps a clinical genomics lab uses to turn sequencing reads into validated, annotated variants, at a scale one laptop can handle.

**Research and educational use only. Not a clinical tool.**

## At a glance

| | |
|---|---|
| Sample | GIAB HG002 (NA24385), Illumina HiSeq 2 × 148 bp |
| Region | Chromosome 20, GRCh38 (64.4 Mb) |
| Depth | ~30× (60× GIAB BAM, 50% of read pairs kept, seed 42) |
| Pipeline | FastQC → BWA-MEM → samtools sort/index → GATK MarkDuplicates → GATK HaplotypeCaller → rtg vcfeval → bcftools csq + ClinVar |
| Truth set | GIAB v4.2.1 small-variant benchmark, `noinconsistent` confident regions |
| Hardware | Laptop: WSL2 Ubuntu 22.04, 11 GB RAM, 12 cores |

## Results (December 2026)

**Accuracy against GIAB v4.2.1, confident regions only (88% of chr20):**

| Variant type | True positives | False positives | False negatives | Precision | Recall | F1 |
|---|---|---|---|---|---|---|
| SNVs | 70,962 | 730 | 400 | 0.9898 | 0.9944 | 0.9921 |
| Indels | 11,015 | 140 | 241 | 0.9875 | 0.9786 | 0.9830 |
| **All** | **81,949** | **870** | **640** | **0.9895** | **0.9923** | **0.9909** |

**Other quality measures:**

| Measure | Value |
|---|---|
| Read pairs | 6,626,040 |
| FastQC | All checks pass; GC-content warning expected for a single chromosome |
| Primary reads mapped | 99.74% |
| Properly paired | 98.65% |
| Duplicate rate | 0.47% |
| Variants called (all chr20) | 128,138 (107,880 SNPs, 20,376 indels) |
| Ts/Tv, all calls | 1.88 |
| Ts/Tv, confident regions | 2.29 (truth set: 2.31) |
| Protein-changing (missense) | 182 (+29 on NMD transcripts) |
| ClinVar Pathogenic / Likely pathogenic | 0 (2 with conflicting classifications) |

The overall Ts/Tv of 1.88 was lower than expected. Restricting to GIAB's confident regions raised it to 2.29, matching the truth set, which shows the drop came from unfiltered calls in difficult regions.

## How to run

```bash
mamba env create -f environment.lock.yml
conda activate oncopipe
bash run_pipeline.sh
```

`config.sh` holds the GIAB data URLs and thread count. Tool versions: bwa 0.7.18, samtools/bcftools/htslib 1.20, GATK 4.5.0.0, rtg-tools 3.12.1, FastQC 0.13.0; full pinned versions in `environment.lock.yml`.

## Design choices

- **Chromosome 20 only**, so the pipeline runs on a laptop in under two hours.
- **Reads extracted from a GIAB whole-genome alignment** rather than random subsampling, which would leave under 1× coverage on chr20.
- **Read groups added at alignment** (`bwa mem -R`), because the source BAM had none and GATK requires them.
- **Germline first**; somatic calling is the planned next stage.
- **bcftools csq instead of VEP** for consequence annotation, because VEP's offline cache (~20 GB) is too large for this setup.

## Limitations

- One chromosome, one sample, germline only.
- Reads were pre-selected by Novoalign's chr20 alignment, so this inherits its mapping decisions; reads from other chromosomes cannot mismap here as they would in a whole genome.
- Benchmarking covers only GIAB's confident regions (88% of chr20).
- No base quality score recalibration (BQSR) or variant filtering yet.
- GIAB has released a newer HG002 benchmark (v5.0q); this uses v4.2.1.

## Next steps

- Variant filtering, then re-measure precision and Ts/Tv.
- Investigate where false positives and false negatives fall (repeats, low coverage).
- Wrap the steps in a Nextflow workflow.
- Somatic calling on SEQC2 HCC1395 tumour/normal data.

## Acknowledgements

Data from the Genome in a Bottle Consortium (NIST), Ensembl and NCBI ClinVar. Scripts were drafted with AI assistance; every step was run, checked and documented by me.

## Hard filtering experiment

GATK's recommended hard filters (QD, QUAL, FS, SOR, MQ, MQRankSum, ReadPosRankSum) were applied with bcftools and accuracy re-measured with vcfeval.

| | Unfiltered | Hard-filtered |
|---|---|---|
| False positives | 870 | 544 |
| False negatives | 640 | 1,276 |
| Precision | 0.9895 | 0.9934 |
| Recall | 0.9923 | 0.9846 |
| F1 | 0.9909 | 0.9889 |
| Ts/Tv | 1.88 | 1.99 |

Filtering removed 326 false positives but also 636 true variants: precision rose, recall fell, and F1 dropped slightly. For diagnostic use, where a missed variant matters most, thresholds should be tuned against a truth set (or a model-based filter used) rather than applied generically.
