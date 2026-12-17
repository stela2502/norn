#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$ROOT/tests/functional_common.sh"
functional_init dream sc-simulate vdj-index nelrune gtf-splice-index clonomap sc-analyse
FIXTURE="$OUT/generated"
mkdir -p "$FIXTURE"
if [[ -n ${DREAM_FIXTURE:-} ]]; then
    cp -a "$DREAM_FIXTURE/." "$FIXTURE/"
else
    : "${DREAM_OMMVERSE_INDEX:?Set DREAM_OMMVERSE_INDEX to generate DREAM reads}"
    index=$(realpath "$DREAM_OMMVERSE_INDEX")
    args=(--dream --ommverse-index "$index" --out "$FIXTURE")
    generator=("${runtime[@]}")
    if [[ "$PROFILE" != local ]]; then
        generator=("${runtime[@]:0:2}" --bind "$(dirname "$index"):$(dirname "$index")" "${runtime[@]:2}")
    fi
    if [[ -n ${DREAM_IMGT:-} ]]; then
        imgt=$(realpath "$DREAM_IMGT")
        args+=(--imgt "$imgt")
        if [[ "$PROFILE" != local ]]; then
            generator=("${generator[@]:0:2}" --bind "$(dirname "$imgt"):$(dirname "$imgt")" "${generator[@]:2}")
        fi
    fi
    "${generator[@]}" sc-simulate "${args[@]}"
fi
if [[ ! -s "$FIXTURE/imgt.fa" && -s "$FIXTURE/imgt.fa.gz" ]]; then
    gzip -dc "$FIXTURE/imgt.fa.gz" > "$FIXTURE/imgt.fa"
fi
for f in genome.fa.gz genes.gtf.gz imgt.fa R1.fastq.gz R2.fastq.gz cells.tsv expression.tsv receptors.tsv; do
    test -s "$FIXTURE/$f" || { echo "Missing $FIXTURE/$f" >&2; exit 1; }
done
# IMGT index stores an absolute reference path. Keep it in the same bound directory
# for index construction and all consumers, rather than a transient task directory.
mkdir -p "$OUT/indexes"
"${runtime[@]}" vdj-index --gtf "$FIXTURE/genes.gtf.gz" --genome "$FIXTURE/genome.fa.gz" --imgt "$FIXTURE/imgt.fa" --species 'Homo sapiens' --out "$OUT/indexes/vdj.idx"
printf '%s\n' "$IMAGE" > "$OUT/indexes/vdj.idx.lumrik-runtime"
printf 'sample,r1,r2,chemistry\ndream,%s,%s,tenx-five-prime\n' "$FIXTURE/R1.fastq.gz" "$FIXTURE/R2.fastq.gz" > "$OUT/samplesheet.csv"
# Explicit bind also makes the IMGT sidecar visible to the VDJ task.
cat > "$OUT/dream.config" <<CONFIG
process {
    errorStrategy = 'terminate'
    withName: /BUILD_.*|NELRUNE_.*|STAR_ALIGN|CLONOMAP|SC_ANALYSE/ {
        errorStrategy = 'terminate'
        cpus = 2
        memory = '4 GB'
        time = '30m'
    }
}
apptainer.runOptions = '--bind $OUT:$OUT'
singularity.runOptions = '--bind $OUT:$OUT'
CONFIG
cd "$OUT"
nextflow run "$ROOT/main.nf" -profile "$PROFILE" -c "$OUT/dream.config" \
    --container "$IMAGE" --samplesheet "$OUT/samplesheet.csv" \
    --genome "$FIXTURE/genome.fa.gz" --gtf "$FIXTURE/genes.gtf.gz" \
    --mapper star --mapper_index "$OUT/indexes/star" --splice_index "$OUT/indexes/splice.idx" \
    --vdj_index "$OUT/indexes/vdj.idx" --run_vdj true   \
    --star_index_extra_args '--genomeSAindexNbases 5 --genomeChrBinNbits 12 --sjdbOverhang 99' \
    --min_umi_counts 1 --health_server false --clonomap_plots false \
    --mapper_threads 2 --nelrune_prepare_threads 2 --nelrune_quant_threads 2 --vdj_threads 2 \
    --publish_mode copy --reference_publish_mode copy --outdir "$OUT/results" "$@"
H5AD="$OUT/results/dream/sc_analysis/analysis.h5ad"
test -s "$H5AD"
"${runtime[@]}" sc-analyse annotate --data "$H5AD" --annotations "$FIXTURE/cells.tsv" --match-by _index --key-column cell --columns cell_type,sample,group --replace
python3 "$ROOT/tests/assert_dream_fixture.py" "$FIXTURE" "$OUT/results/dream"
