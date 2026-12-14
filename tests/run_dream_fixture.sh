#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
FIXTURE=${DREAM_FIXTURE:-$ROOT/tests/data/dream}
FIXTURE=$(cd "$FIXTURE" && pwd)
IMAGE=${LUMRIK_IMAGE:-ghcr.io/stela2502/lumrik:v1.4.1}
PROFILE=${NORN_PROFILE:-local,apptainer}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/norn-dream.XXXXXXXX")


echo "Dream test artifacts: $OUT"
for f in genome.fa.gz genes.gtf.gz imgt.fa R1.fastq.gz R2.fastq.gz cells.tsv expression.tsv receptors.tsv; do
    test -s "$FIXTURE/$f" || { echo "Missing $FIXTURE/$f" >&2; exit 1; }
done
# IMGT index stores an absolute reference path. Keep it in the same bound directory
# for index construction and all consumers, rather than a transient task directory.
mkdir -p "$OUT/indexes"
case ",$PROFILE," in
    *,apptainer,*) runtime=(apptainer exec --bind "$OUT:$OUT,$FIXTURE:$FIXTURE" "docker://$IMAGE");;
    *,singularity,*) runtime=(singularity exec --bind "$OUT:$OUT,$FIXTURE:$FIXTURE" "docker://$IMAGE");;
    *,local,*) runtime=();;
    *) echo "Unsupported test profile: $PROFILE" >&2; exit 1;;
esac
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
    --vdj_index "$OUT/indexes/vdj.idx" --run_vdj true --skip_quant false --skip_sc_analyse false \
    --star_index_extra_args '--genomeSAindexNbases 5 --genomeChrBinNbits 12 --sjdbOverhang 99' \
    --min_umi_counts 1 --health_server false --clonomap_plots false \
    --mapper_threads 2 --nelrune_prepare_threads 2 --nelrune_quant_threads 2 --vdj_threads 2 \
    --publish_mode copy --reference_publish_mode copy --outdir "$OUT/results" "$@"
H5AD="$OUT/results/dream/sc_analysis/analysis.h5ad"
test -s "$H5AD"
"${runtime[@]}" sc-analyse annotate --data "$H5AD" --annotations "$FIXTURE/cells.tsv" --match-by _index --key-column cell --columns cell_type,sample,group --replace
python3 "$ROOT/tests/assert_dream_fixture.py" "$FIXTURE" "$OUT/results/dream"
