# Genome Annotation — P05

## Demonstrated results

Two synthetic coding transcripts extracted on opposite strands; proteins t1 ME* and t2 MT*; zero flagged transcripts.

**[Browse actual demonstration outputs](evidence/README.md)** · [Technical validation](docs/VALIDATION.md) · [Source code and examples](#quick-start)


> **Development preview — v0.1.0.** Server validation: 25/25 unit tests passed. Synthetic annotation QC and translation demo passed. BRAKER3 gene prediction was not run. See [validation evidence](docs/VALIDATION.md).


Development preview v0.1.0. Evidence-supported eukaryotic structural gene prediction and standalone GFF3/CDS quality assessment. Linux, Bash and Python >=3.10 (standard library).

## Quick start

```bash
python3 -m unittest discover -s tests -v
bash scripts/run_demo.sh /path/to/new/demo-output
```

The synthetic demo checks spliced CDS extraction, phase continuity, both genomic strands and exact protein translation. No external tools are required for the audit module.

```bash
bash scripts/genome-annotation audit --genome genome.fa --gff genes.gff3 --out new_qc
```

Outputs: CDS and protein FASTA (terminal stop retained as `*`), transcript QC TSV, summary JSON, HTML and SHA-256 manifest. Exit codes: 0 PASS, 1 WARN (translation flags), 2 FAIL. PASS means checks passed, not biological completeness. Use unique output directories; inputs are read-only. Genome sequences and features are loaded in memory; large genomes are not yet benchmarked.

## Prediction (external integration pending)

Requires a working BRAKER3 installation, including its documented dependencies and writable AUGUSTUS configuration, plus SAMtools. Consult https://github.com/Gaius-Augustus/BRAKER and use an authorized, versioned environment/container. Prepare a softmasked nuclear genome, a coordinate-sorted RNA-seq BAM mapped to that exact reference, and a suitable protein evidence FASTA. This release does not perform repeat masking or RNA-seq mapping itself. Supply a unique species name to avoid collisions in AUGUSTUS training state. Check reference/BAM identity and evidence quality separately; quickcheck is not exhaustive. The wrapper does not guarantee that BRAKER will accept a particular dataset.

```bash
bash scripts/genome-annotation predict --genome masked.fa --bam rnaseq.bam --proteins evidence.faa --species unique_run_01 --threads 8 --out new_prediction --plan
```

Remove `--plan` to execute. The plan verifies inputs but does not execute external tools. The real invocation writes a manifest and log, runs BRAKER3 and attempts the standalone audit on `braker/braker.gff3`. If the audit rejects a valid but unsupported GFF3 construct, retain the original prediction and report the limitation. BRAKER output may omit a stop codon from CDS; interpret translation warnings in light of the annotation convention.

## Scope and limitations

Strict subset: separate DNA FASTA and GFF3 v3, explicit gene/transcript/CDS hierarchy, linear coordinates, strand and CDS phase. Supports multi-exon and multi-parent CDS, forward/reverse strand, and ambiguous DNA bases. Shared discontinuous CDS/exon IDs are accepted only with consistent attributes used by this parser. Nonstandard feature hierarchies, embedded FASTA, circular features, alternative genetic codes, programmed frameshifts, translational exceptions and full SO ontology validation are not supported. Initial nonzero phase is trimmed; internal phase is checked without dropping bases at splice junctions. Translation uses standard nuclear code (ambiguous codons become X); start/stop flags are diagnostic, not gene rejection. This is not BUSCO, contamination QC, functional annotation or complete GFF3 compliance testing. The prediction path remains untested with real BRAKER3. No commercial readiness claim.
