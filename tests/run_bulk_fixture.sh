#!/usr/bin/env bash
# Real integration test: intentionally no -stub and no -resume.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PROFILE=${NORN_PROFILE:-local,apptainer}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/norn-bulk.XXXXXXXX")
echo "Bulk test artifacts: $OUT"
python3 "$ROOT/tests/bulk_fixture.py" generate "$OUT"
cat > "$OUT/test.config" <<CONFIG
process {
    withName: /BUILD_.*|STAR_BULK|SC_MUT_SEARCH|NELRUNE_BULK_QUANT/ {
        errorStrategy = 'terminate'
        cpus = 2
        memory = '4 GB'
        time = '30m'
    }
}
CONFIG
cd "$OUT"
image_args=()
if [[ -n ${LUMRIK_IMAGE:-} ]]; then image_args=(--container "$LUMRIK_IMAGE"); fi
common=( -profile "$PROFILE" -c "$OUT/test.config" "${image_args[@]}"
    --samplesheet "$OUT/samples.tsv" --genome "$OUT/genome.fa" --gtf "$OUT/genes.gtf"
    --analysis_type bulk --mapper star --mapper_index "$OUT/indexes/star"
    --splice_index "$OUT/indexes/splice.idx" --run_vdj false --skip_quant false
    --star_index_extra_args '--genomeSAindexNbases 4 --genomeChrBinNbits 10 --sjdbOverhang 99'
    --mapper_options '--outSAMmapqUnique 60' --mapper_threads 2 --nelrune_quant_threads 2
    --health_server false --publish_mode copy --reference_publish_mode copy )
nextflow run "$ROOT/main.nf" "${common[@]}" --outdir "$OUT/results" \
    --discover_mutations true --mutation_substitutions C:T,G:A
python3 "$ROOT/tests/bulk_fixture.py" check "$OUT/results"
# Independent invocation, no cache: reuse the published BAMs and discovered VCF.
nextflow run "$ROOT/main.nf" "${common[@]}" --outdir "$OUT/reused" \
    --reuse_bam true --reuse_from "$OUT/results" --discover_mutations false \
    --vcf "$OUT/results/mutations/targets.vcf" -with-trace "$OUT/reuse.trace"
python3 "$ROOT/tests/bulk_fixture.py" check "$OUT/reused" --reuse
if grep -Eq 'STAR_BULK|SC_MUT_SEARCH|NELRUNE_PREPARE' "$OUT/reuse.trace"; then
    echo 'Unexpected mapping, preparation or discovery during reuse' >&2; exit 1
fi
echo 'Real bulk integration passed'
