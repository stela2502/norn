# Shared runtime selection for real functional fixtures (source from Bash).
functional_init() {
    local fixture=$1
    PROFILE=${NORN_PROFILE:-local,apptainer}
    OUT=$(mktemp -d "${TMPDIR:-/tmp}/norn-${fixture}.XXXXXXXX")
    echo "Functional test artifacts: $OUT"
    trap 'rc=$?; if (( rc != 0 )); then echo "Functional test failed; artifacts: $OUT" >&2; fi' EXIT
    runtime=()
    image_args=()
    case "$PROFILE" in
        local)
            local bin=${LUMRIK_BIN_DIR:-$ROOT/../lumrik/target/release}
            bin=$(cd "$bin" && pwd) || return 1
            export PATH="$bin:$PATH"
            shift
            local name
            for name in "$@"; do
                [[ -x "$bin/$name" && $(command -v "$name") == "$bin/$name" ]] || {
                    echo "Missing local Lumrik executable: $bin/$name" >&2; return 1;
                }
            done
            IMAGE="local:$bin"
            image_args=(--container "$IMAGE")
            ;;
        local,apptainer|local,singularity)
            local engine=${PROFILE#local,}
            local cache=${NORN_CONTAINER_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/norn/containers}
            mkdir -p "$cache"
            export NXF_APPTAINER_CACHEDIR=${NXF_APPTAINER_CACHEDIR:-$cache}
            export NXF_SINGULARITY_CACHEDIR=${NXF_SINGULARITY_CACHEDIR:-$cache}
            IMAGE=${LUMRIK_IMAGE:-$(sed -n "s/^[[:space:]]*container[[:space:]]*=[[:space:]]*'\([^']*\)'.*/\1/p" "$ROOT/nextflow.config" | head -n1)}
            [[ -n "$IMAGE" ]] || { echo 'Set LUMRIK_IMAGE' >&2; return 1; }
            image_args=(--container "$IMAGE")
            local uri=$IMAGE
            [[ "$uri" == /* || "$uri" == *://* ]] || uri="docker://$uri"
            runtime=("$engine" exec --bind "$OUT:$OUT" "$uri")
            ;;
        *) echo "Unsupported functional profile: $PROFILE" >&2; return 1;;
    esac
    command -v nextflow >/dev/null
    command -v python3 >/dev/null
}
