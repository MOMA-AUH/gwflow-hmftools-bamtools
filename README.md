# gwflow-hmftools-bamtools

Use `bamtools` to collect alignment and coverage statistics for one
GRCh38 whole-genome BAM. This package runs HMF BamMetrics from
[HMFtools bam-tools](https://github.com/hartwigmedical/hmftools/tree/master/bam-tools)
1.6.1. Run one task for each member of a tumor and normal pair.

## Inputs and outputs

Pass a `BamSample` with its BAI. Each read group must identify the sample
in its SM field. Supply a `BamToolsReference` with the FASTA, FAI,
sequence dictionary, HMF Ensembl gene and transcript/exon tables, and
driver panel TSV. The gene cache must cover all standard chromosomes.
Use matching GRCh38 resources. See [the workflow](example/workflow.py)
and its separate [resource budget](example/profile.toml).

Each task retains seven files named `<sample>.bam_metric.<key>.tsv`.
Use `summary` and `coverage` for aggregate metrics, `flag_counts` for
read flags, `frag_length` for the fragment histogram, `partition_stats`
for regional totals and timing, and `gene_coverage` and `exon_coverage`
for the panel. The flag counts file contains human-readable text.

## Install and test

On x86-64 Linux with Apptainer, use the Conda command in the release notes.
Released packages select the runtime by digest. For a development build,
set `WORKFLOW_SIF` to an absolute SIF path when running the example.

From `example`, run `python prepare.py` with Samtools 1.25 available.
Start `gwflow -b local workers -n 2 --max-memory 4g` in another terminal
in the same directory. Run `gwflow -b local run` and `gwflow -b local wait`.
Check `results/tumor` for 240 reads and 120 fragments of length 350.
The simulated BAM contains only chromosome 21. Missing chromosome
warnings are expected and genome-wide coverage uses a full GRCh38
denominator. The fixture checks software behavior only.

Run `python -m unittest discover -s tests/unit` with the package installed.
See [release instructions](docs/releasing.md) for native image qualification.
