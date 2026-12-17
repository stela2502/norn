# Norn — single-cell and bulk sequencing

Norn is a deliberately small Nextflow DSL2 workflow around the current Lumrik command-line programs. It is not yet an nf-core pipeline.

The normal Norn input is raw reference material plus authoritative persistent locations for the Lumrik indexes:

```text
genome.fa + annotation.gtf
          |
          +--> BUILD_STAR_INDEX   --> results/reference/star/star_index/
          |
          +--> BUILD_SPLICE_INDEX --> --splice_index
          |
          +--> BUILD_VDJ_INDEX    --> --vdj_index
```

The Lumrik splice and VDJ indexes are reference infrastructure, not analysis results. Norn reuses or rebuilds them at the explicitly configured paths and never creates fallback copies below `--outdir`.

## Sequencing workflows

```text
                  Samplesheet
                       |
              --analysis_type
               /             \
       single-cell           bulk
            |                 |
     NELRUNE_PREPARE          |
            |                 |
        STAR_ALIGN        STAR_BULK
            |                 |
            +--------+--------+
                     |
             Persistent BAMs
                     |
           All bulk samples ready
                     |
           Optional SC_MUT_SEARCH
                     |
                 targets.vcf
                     |
              NELRUNE_QUANT
               /          \
      single-cell          bulk
      SC_ANALYSE           expression/SNPs
```

Single-cell VDJ and ONT workflows remain available. Bulk uses raw gzipped FASTQs without barcode preparation or mandatory trimming; STAR BAMs are name-collated and checked before publication. Bulk disables VDJ and SC_ANALYSE.

## Samplesheet

CSV or TSV (use a `.tsv` extension) columns: `sample` (unique ID), `r1`, `r2` (semicolon-separated lanes), and `chemistry` (required only for single-cell). Bulk permits single-end input by leaving r2 empty.

Optional `discover_mutations` column: `true` or `false` (case insensitive). If absent, every sample participates. When global `--discover_mutations true` is enabled, Norn waits for all BAMs, then passes only selected BAM paths to one scanner invocation; all samples still receive the same target VCF for quantification. An empty selection or invalid flag is an error. The selected IDs are published in `results/mutations/discovery-samples.txt`. Global discovery disabled means no scanner invocation.

## Bulk restart workflow

Use the same samplesheet, genome, GTF and output directory for each stage. First map all samples:

```bash
nextflow run main.nf -profile condor,singularity \
  --samplesheet bulk.csv --genome genome.fa --gtf genes.gtf \
  --mapper_index /refs/star_index --outdir results \
  --analysis_type bulk --skip_quant true
```

Then discover mutations without remapping (repeat the common arguments above):

```bash
--analysis_type bulk --reuse_bam true --skip_quant true \
--discover_mutations true --mutation_substitutions C:T,G:A
```

Discovery waits for every expected BAM, and publishes `results/mutations/targets.vcf`. Additional scanner flags can be supplied with `--mutation_options`. Use a Lumrik runtime containing `sc-mut-search` and samtools. A failed scanner does not remove published BAMs. Do not combine discovery with `--vcf`.

Finally quantify with the same common arguments and an authoritative splice index:

```bash
--analysis_type bulk --reuse_bam true \
--splice_index /refs/reference.splice.idx --vcf results/mutations/targets.vcf
```

Alternatively enable discovery and quantification in one invocation. Bulk quantification uses `nelrune bam-quant --mapped-bam ... --analysis-type bulk --min-umi-count 0`, bypassing preparation and barcode-rank cell calling. Use a Lumrik runtime containing both `bam-quant` and `sc-mut-search`. STAR mismatch tuning is available through `--mapper_options`; defaults are unchanged. Reuse assumes BAMs correspond to the same samples and reference. For partially failed mapping runs, use `-resume` with the original mapping command before switching to `--reuse_bam`.

## Normal first run

Supply the genome and annotation plus authoritative persistent paths for the Lumrik splice and VDJ indexes:

```bash
nextflow run main.nf \
  -profile local \
  --samplesheet assets/samplesheet.example.csv \
  --gtf /refs/genes.gtf \
  --genome /refs/genome.fa \
  --splice_index /refs/lumrik/reference.splice.idx \
  --vdj_index /refs/lumrik/reference.vdjidx \
  --mapper star \
  --mapper_threads 18 \
  --nelrune_prepare_threads 18 \
  --nelrune_quant_threads 18 \
  --vdj_threads 18 \
  --min_umi_counts 400 \
  --outdir results
```

The first run builds the STAR, Lumrik splice and VDJ references. Repeating the run with `-resume` reuses those tasks unless their actual inputs or process definitions changed:

```bash
nextflow run main.nf \
  -profile local \
  --samplesheet assets/samplesheet.example.csv \
  --gtf /refs/genes.gtf \
  --genome /refs/genome.fa \
  --splice_index /refs/lumrik/reference.splice.idx \
  --vdj_index /refs/lumrik/reference.vdjidx \
  --min_umi_counts 400 \
  --outdir results \
  -resume
```

`--splice_index` is required. `--vdj_index` is required when `--run_vdj` is enabled. These paths are the authoritative Lumrik indexes across runs; changing `--outdir` does not create or select another copy.

For BD chemistries, Norn derives the matching `nelrune vdj --bd-cell-version` automatically from the samplesheet chemistry (`bd-v1`, `bd-v2-96`, or `bd-v2-384`). This keeps the canonical corrected 27-base barcode and the positional BD/Rustody cell id in the same namespace without carrying the old `cell_barcode_len` workaround.

## Reference locations

STAR may still be built below `--outdir` when no `--mapper_index` is supplied. Lumrik splice and VDJ indexes are different: they live only at the configured `--splice_index` and `--vdj_index` paths. They are never published below the analysis results directory.

## Deliberate milestone-1 limits

- STAR is the only mapper for which Norn currently builds the mapper index itself. Other mapper backends can still be used by supplying `--mapper_index` until they get their own reference module.
- ONT/BAM sample mode is not wired yet.
- Additional-feature FASTA/built-in wiring and standalone `lumrik-guides` orchestration are not wired yet.
- No downstream R/Seurat/reporting yet.
- No nf-core schema/templates/modules yet.
- Container configuration hooks exist, but no canonical Lumrik container URI is invented here.

The important milestone-1 property is that **reference generation, expensive primary mapping, and VDJ analysis are distinct cache boundaries**.


## Containerized execution

Norn uses the Lumrik runtime image declared by `params.container`. The intended
production image contains STAR plus static Lumrik musl binaries. For Singularity
on an HPC system:

    nextflow run main.nf -profile slurm,singularity \
      --samplesheet samples.csv \
      --genome /path/reference.fa \
      --gtf /path/annotation.gtf \
      -resume

Pin `params.container` to a released image tag (or, for maximum reproducibility,
an OCI digest) rather than `latest`. Public GHCR images can be pulled anonymously
by Singularity/Nextflow.

To reuse a locally downloaded Lumrik v1.0.4 image on Condor:

```bash
nextflow run main.nf -profile condor,singularity \
  --container "$HOME/containers/lumrik-v1.0.4.sif" \
  --samplesheet samples.csv --genome /refs/genome.fa --gtf /refs/genes.gtf \
  --splice_index /refs/lumrik/reference.splice.idx \
  --min_umi_counts 400 --run_vdj false
```

Use `nextflow run -help` for Nextflow runner options. Pipeline parameters are
listed in `nextflow.config`. Norn's current VDJ branch uses the same mapper BAM
as GEX; it does not yet orchestrate separate 10x BCR/TCR FASTQ libraries.

## Testing

Norn uses [nf-test](https://www.nf-test.com/) with the same process/pipeline testing model used by nf-core.

Fast wiring smoke test (no bioinformatics tools or containers required):

```bash
nf-test test --tag stub
```


## Reference-backed ONT transcript integration test

The non-stub `tests/run_ont_reference_fixture.sh` reuses the 43-read synthetic
Lumrik experiment (`tests/data/ont_reference_fixture/`). It builds the
minimap2, STAR and Lumrik splice indexes, runs Norn with `--quant_mode transcript`
and a VCF, then checks the **published** Nelrune outputs: novel exon chain,
cell/UMI-resolved SNP evidence, supported molecules and expression count 2.
Both ONT mapper branches (minimap2 and STAR) are checked against the same
novel-transcript, SNP/UMI and matrix-expression truth. STAR indexing uses
small-genome parameters only in this test. Use `--ont true` with `--mapper star`
for ONT BAM inputs; existing paired-FASTQ STAR behavior is unchanged.
The test skips downstream `sc-analyse` because this one-cell fixture is for
transcript discovery, not clustering. Normal Norn runs still include it.

Requires `nextflow`, `samtools`, `python3`, and a local `nelrune` executable
for materializing the fixture. Use the newly released Lumrik image:

```bash
LUMRIK_IMAGE=ghcr.io/stela2502/lumrik:<new-tag> \
  NELRUNE_BIN=~/git_Projects/lumrik/target/release/nelrune \
  NORN_PROFILE=local,apptainer \
  bash tests/run_ont_reference_fixture.sh
```

Set `NORN_PROFILE=local,docker` when using Docker instead. Generated assets
are retained under `target/ont-reference-fixture/` and excluded from Git.

### Pipeline help

Run `norn --help` or `nextflow run . --help` to display Norn parameters without starting an analysis. Native Nextflow runner help remains available via `nextflow run -help`.

Test pipeline help with `bash tests/test_help_cli.sh` in addition to `nf-test test`.

## Published sample outputs

Each enabled stage publishes directly into its sample directory, without an
additional command-output wrapper:

```text
results/<sample>/
  prepare/
  star/
  nelrune/
    raw/
    filtered/
  vdj/
  clonomap/
  sc_analysis/
```

The complete tool output is published for Nelrune and Clonomap. Internal task
paths and downstream channels are unchanged. Explicit preparation reuse accepts
both `prepare/` and the legacy `prepare/prepare_out/` layout. Existing published
results are not migrated or deleted; use a fresh output directory for a clean
layout.

### Real bulk mutation integration test (not a stub)

Run `bash tests/run_bulk_fixture.sh` with Nextflow and Apptainer installed.
Set `NORN_PROFILE=local,docker` or `local,singularity` for another runtime,
or `local` for installed binaries. The test uses the configured Lumrik image
unless `LUMRIK_IMAGE` explicitly overrides it. Run against the old image first
and then the new release, for example:

```bash
LUMRIK_IMAGE=ghcr.io/stela2502/lumrik:v1.4.1 bash tests/run_bulk_fixture.sh
LUMRIK_IMAGE=ghcr.io/stela2502/lumrik:v1.5.1 bash tests/run_bulk_fixture.sh
```

The fixture generates a small genome, annotation and two paired-end samples.
Only treated reads contribute to discovery; a control-only substitution must
not enter the VCF. Both samples must yield 24 expression fragments and exact
REF/ALT counts (16/8 and 24/0). A second invocation reuses the published BAMs
and VCF without remapping. Temporary artifacts are retained for diagnosis.
This test is separate from the fast `nf-test test` stub suite.

### Functional test runtime selection

`make test` retains the pure nf-test suite. The real fixtures run independently:

```bash
make test-functional-local FUNCTIONAL_CASES='bulk ont' LUMRIK_BIN_DIR=../lumrik/target/release
make test-functional-container FUNCTIONAL_CASES='bulk ont' LUMRIK_IMAGE=ghcr.io/stela2502/lumrik:v1.5.2
make test-functional-container CONTAINER_PROFILE=local,singularity FUNCTIONAL_CASES=bulk
make test-all DREAM_OMMVERSE_INDEX=/absolute/path/to/ommverse.index
```

The default functional cases are `bulk ont dream`. Bulk and ONT generate reads
on demand; DREAM uses `sc-simulate --dream` and requires an Ommverse index
(and optionally `DREAM_IMGT`). Its referenced resources must be accessible to
the container; alternatively set `DREAM_FIXTURE` to an existing complete fixture.
Local mode requires local STAR, minimap2 and samtools as appropriate, plus the
Lumrik release binaries. Container mode uses the selected image for simulation
and direct tool calls as well as Nextflow tasks. Python and Nextflow are host
requirements in both modes. Nextflow container downloads use a shared cache
(`NORN_CONTAINER_CACHE`, or the standard NXF cache environment variables).
Each run uses a fresh temporary directory and retains artifacts for diagnosis.
