include { NELRUNE_BULK_QUANT } from './modules/local/nelrune_bulk_quant'
include { STAR_BULK } from './modules/local/star_bulk'
include { SC_MUT_SEARCH } from './modules/local/sc_mut_search'
include { BUILD_STAR_INDEX }   from './modules/local/build_star_index'
include { BUILD_SPLICE_INDEX } from './modules/local/build_splice_index'
include { BUILD_VDJ_INDEX }    from './modules/local/build_vdj_index'
include { NELRUNE_PREPARE }    from './modules/local/nelrune_prepare'
include { STAR_ALIGN }         from './modules/local/star'
include { NELRUNE_QUANT }      from './modules/local/nelrune_quant'
include { NELRUNE_VDJ }        from './modules/local/nelrune_vdj'
include { CLONOMAP }           from './modules/local/clonomap'
include { BUILD_MINIMAP2_INDEX } from './modules/local/build_minimap2_index'
include { NELRUNE_ONT } from './modules/local/nelrune_ont'
include { SC_ANALYSE }          from './modules/local/sc_analyse'

nextflow.enable.dsl=2

def requireFile(value, label) {
    if (!value) error("Missing required parameter: ${label}")
    file(value, checkIfExists: true)
}


def starIndexState(value) {
    if (!value) return [path: null, exists: false, empty: true, valid: false]

    def p = java.nio.file.Paths.get(value.toString()).toAbsolutePath().normalize()
    def exists = java.nio.file.Files.exists(p)
    def empty = true

    if (exists) {
        if (!java.nio.file.Files.isDirectory(p)) {
            return [path: p, exists: true, empty: false, valid: false]
        }
        empty = p.toFile().list().length == 0
    }

    def required = ['Genome', 'SA', 'SAindex', 'genomeParameters.txt']
    def valid = exists && required.every { java.nio.file.Files.isRegularFile(p.resolve(it)) }
    [path: p, exists: exists, empty: empty, valid: valid]
}


def lumrikIndexState(value, runtimeId) {
    if (!value) return [path: null, exists: false, empty: true, valid: false, runtimeMatch: false]

    def p = java.nio.file.Paths.get(value.toString()).toAbsolutePath().normalize()
    def exists = java.nio.file.Files.exists(p)
    def regular = exists && java.nio.file.Files.isRegularFile(p)
    def size = regular ? java.nio.file.Files.size(p) : 0L
    def marker = java.nio.file.Paths.get(p.toString() + '.lumrik-runtime')
    def markerExists = java.nio.file.Files.isRegularFile(marker)
    def recordedRuntime = markerExists ? java.nio.file.Files.readString(marker).trim() : null
    def runtimeMatch = markerExists && recordedRuntime == runtimeId.toString()

    [path: p, marker: marker, exists: exists, empty: !exists || (regular && size == 0L),
     valid: regular && size > 0L && runtimeMatch, runtimeMatch: runtimeMatch,
     recordedRuntime: recordedRuntime]
}

def sampleChannel(samplesheet, reuseInputs = false) {
    Channel
        .fromPath(samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: samplesheet.toString().toLowerCase().endsWith('.tsv') ? '\t' : ',')
        .map { row ->
            def id = row.sample?.trim()
            if (!id) error('samplesheet contains an empty sample value')
            if (params.analysis_type == 'bulk' && !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error('Invalid bulk sample ID')

            def chemistry = row.chemistry?.trim()
            if (!chemistry && params.analysis_type != 'bulk') error("sample ${id}: chemistry is required")

            def discover = true
            if (row.containsKey('discover_mutations')) {
                def flag = row.discover_mutations?.trim()?.toLowerCase()
                if (!(flag in ['true', 'false'])) error("sample ${id}: discover_mutations must be true or false")
                discover = flag == 'true'
            }
            def meta = [id: id, chemistry: chemistry]
            if (params.analysis_type == 'bulk') meta.discover_mutations = discover

            if (reuseInputs) {
                if (row.bam?.trim()) error("sample ${id}: reuse supports STAR FASTQ samples only")
                return tuple(meta, [], [])
            }

            if (row.bam?.trim()) {
                if (row.r1?.trim() || row.r2?.trim()) error("sample ${id}: BAM and FASTQ inputs are mutually exclusive")
                return tuple([id: id, chemistry: chemistry, ont: true], [file(row.bam.trim(), checkIfExists: true)], [])
            }
            if (!row.r1?.trim() || (!row.r2?.trim() && params.analysis_type != 'bulk')) error("sample ${id}: provide bam or both r1 and r2")
            def r1s = row.r1.split(';').collect { file(it.trim(), checkIfExists: true) }
            def r2s = row.r2?.trim() ? row.r2.split(';').collect { file(it.trim(), checkIfExists: true) } : []
            if (r2s && r1s.size() != r2s.size()) error("sample ${id}: r1/r2 lane counts differ")

            tuple(meta, r1s, r2s)
        }
}


def nornHelp() {
    log.info """Norn - single-cell and bulk sequencing workflow

Usage: nextflow run stela2502/norn [options] --samplesheet samples.csv ...
       norn --help

Required pipeline parameters:
  --samplesheet FILE       CSV: sample,r1,r2,chemistry (paired FASTQ)
                           or sample,bam,chemistry (ONT BAM)
                           Separate multiple FASTQs in a field with semicolons.
                           Chemistry is the exact Lumrik CLI value, e.g. tenx-five-prime.
  --genome FILE            Reference genome FASTA
  --gtf FILE               Matching gene annotation GTF
  --splice_index PATH      Persistent Lumrik splice index (built if needed)
  --min_umi_counts N       Explicit minimum UMI count for cell calling
  --vdj_index PATH         Persistent VDJ index (required if VDJ is enabled)

Common options:
  --outdir PATH            Results directory (default: ${params.outdir})
  --container IMAGE        Lumrik image URI or local SIF (default: ${params.container})
  --mapper star|minimap2   Mapper (default: ${params.mapper}); minimap2 is for ONT
  --mapper_index PATH      Reusable mapper index; built if needed
  --ont true               ONT BAM input with STAR
  --run_vdj false          Disable VDJ (default: ${params.run_vdj})
                           Current VDJ branch uses the GEX mapper BAM.
                           Required for ONT; separate VDJ FASTQs are not supported.
  --skip_sc_analyse true   Skip downstream expression analysis
  --skip_quant true        Skip quantification and expression analysis
  --reuse_prepared true    Reuse published prepared FASTQs
  --reuse_bam true         Reuse published STAR BAM (also preparation if quantifying)
  --reuse_from PATH        Intermediate results root (default: outdir)
  --mapper_threads N       Mapper threads (default: ${params.mapper_threads})
  --nelrune_prepare_threads N  Preparation threads (default: ${params.nelrune_prepare_threads})
  --nelrune_quant_threads N    Quantification threads (default: ${params.nelrune_quant_threads})
  --vdj_threads N          VDJ threads (default: ${params.vdj_threads})
  --max_reads N            Limit reads for a diagnostic run
  --analysis_type bulk|single-cell  Select input processing
  --discover_mutations true  Discover targets across selected samples
  --mutation_substitutions C:T,G:A  Required discovery substitutions
  --mutation_options STRING  Additional scanner options
  --vcf FILE               Optional variant reference
  --health_server false    Disable live dashboards
  --help                   Show this help and exit

Nextflow options (single dash):
  -profile local|condor|slurm     Execution backend
  -profile condor,singularity     Example combined executor/container profile
  -resume                         Reuse completed tasks
  -work-dir PATH                  Intermediate files
  -with-report                    Execution report

Example (GEX only):
  norn -profile condor,singularity --samplesheet samples.csv
       --genome genome.fa --gtf genes.gtf --splice_index reference.splice.idx
       --container /path/to/lumrik-v1.0.4.sif
       --min_umi_counts 400 --run_vdj false --outdir results
  (Enter the example on one line.)

Advanced parameters: nextflow.config and README.md in the Norn repository.
""".stripIndent()
}

workflow {
    if (params.help) {
        nornHelp()
        exit(0)
    }
    if (!params.samplesheet) error('Use --samplesheet samples.csv')
    def bulk = params.analysis_type == 'bulk'
    if (!['bulk', 'single-cell'].contains(params.analysis_type)) error('Invalid analysis_type')
    if (bulk && (params.ont || params.mapper != 'star' || params.reuse_prepared)) error('Bulk requires STAR FASTQs or reused STAR BAMs')
    if (params.discover_mutations && (!bulk || params.vcf || !params.mutation_substitutions)) error('Discovery requires bulk, explicit mutation_substitutions and no input VCF')
    if (params.discover_mutations && !(params.mutation_substitutions ==~ /[ACGT]:[ACGT](,[ACGT]:[ACGT])*/)) error('Invalid mutation_substitutions')
    if (!bulk && !params.skip_quant && params.min_umi_counts == null) error('Use --min_umi_counts <UMIs>; the GEX cell-depth threshold is an explicit required input')

    // Genome + annotation are Norn's primary reference inputs. By default Norn
    // turns them into all reusable indexes and publishes those as first-class results.
    def gtf = requireFile(params.gtf, '--gtf')
    def genome = requireFile(params.genome, '--genome')

    samples_ch = sampleChannel(params.samplesheet, params.reuse_prepared || params.reuse_bam)
    def ontMode = params.mapper == 'minimap2' || params.ont
    if (ontMode && (params.reuse_prepared || params.reuse_bam || params.skip_quant)) error('Reuse and skip_quant currently support the STAR FASTQ workflow only')
    def runVdj = !bulk && params.run_vdj.toString().toBoolean()
    if (ontMode && runVdj) log.warn('ONT VDJ analysis is currently untested; results have not been validated.')
    if (ontMode && params.mapper_paired) error('ONT genomic mapping requires single-read mapping; disable --mapper_paired')
    if (!['star', 'minimap2'].contains(params.mapper)) error('Norn supports --mapper star or minimap2')
    samples_ch = samples_ch.map { meta, reads, mates ->
        if (ontMode != (meta.ont == true)) error("sample ${meta.id}: --mapper ${params.mapper} does not match input type (ONT BAM vs paired FASTQ)")
        tuple(meta, reads, mates)
    }
    gtf_ch = Channel.value(gtf)
    genome_ch = Channel.value(genome)
    // One optional VCF input for both ONT and FASTQ; path inputs stage it into each task.
    vcf_ch = Channel.value(params.vcf ? [requireFile(params.vcf, '--vcf')] : [])

    // Mapper reference. For STAR, --mapper_index is a persistent index location:
    // reuse a complete index there, or build/publish one there when the path is
    // missing or empty. Without --mapper_index, keep the normal result location.
    if (params.reuse_bam) {
        log.info '  STAR mapping: reusing published BAMs'
    } else if (ontMode && params.mapper == 'minimap2') {
        def indexPath = params.mapper_index ?: "${params.outdir}/reference/minimap2/GRCh38.splice.mmi"
        def idx = java.nio.file.Paths.get(indexPath.toString()).toAbsolutePath().normalize()
        if (java.nio.file.Files.isRegularFile(idx) && java.nio.file.Files.size(idx) > 0L) {
            log.info "  minimap2 splice index: reusing ${idx}"
            mapper_idx_ch = Channel.value(file(idx.toString(), checkIfExists: true))
        } else {
            if (java.nio.file.Files.exists(idx)) error("minimap2 index path exists but is not a non-empty file: ${idx}")
            log.info "  minimap2 splice index: building ${idx}"
            BUILD_MINIMAP2_INDEX(genome_ch, Channel.value(idx.parent.toString()), Channel.value(idx.fileName.toString()))
            mapper_idx_ch = BUILD_MINIMAP2_INDEX.out.index
        }
    } else {
        def requestedMapperIndex = params.mapper_index ?: "${params.outdir}/reference/star/star_index"
        def mapperState = starIndexState(requestedMapperIndex)

        if (mapperState.valid) {
            log.info "  STAR index: reusing ${mapperState.path}"
            mapper_idx_ch = Channel.value(file(mapperState.path.toString(), checkIfExists: true))
        } else {
            if (mapperState.exists && !mapperState.empty) {
                error("STAR index path exists but is incomplete: ${mapperState.path}. Remove/rename it or provide a valid STAR index.")
            }

            def indexPath = mapperState.path
            def indexParent = indexPath.parent
            if (indexParent == null) {
                error("Unable to determine parent directory for STAR index: ${indexPath}")
            }

            log.info "  STAR index: building ${indexPath}"
            BUILD_STAR_INDEX(
                genome_ch,
                gtf_ch,
                Channel.value(indexParent.toString()),
                Channel.value(indexPath.fileName.toString())
            )
            mapper_idx_ch = BUILD_STAR_INDEX.out.index
        }
    }

    // Lumrik indexes are persistent reference infrastructure, never analysis outputs.
    // Their configured locations are authoritative: reuse them when valid or rebuild
    // them in place when missing/stale, but never fall back to params.outdir.
    if (!params.skip_quant) {
        if (!params.splice_index) {
            error("--splice_index is required; provide the authoritative persistent Lumrik splice-index path")
        }
        def requestedSpliceIndex = params.splice_index
        def spliceState = lumrikIndexState(requestedSpliceIndex, params.container)
        if (spliceState.valid) {
            log.info "  splice index: reusing ${spliceState.path} (${spliceState.recordedRuntime})"
            splice_idx_ch = Channel.value(file(spliceState.path.toString(), checkIfExists: true))
        } else {
            if (spliceState.exists && !spliceState.empty && !spliceState.runtimeMatch) {
                log.info "  splice index: rebuilding ${spliceState.path} (missing/stale Lumrik runtime marker; current ${params.container})"
            } else if (spliceState.exists && !spliceState.empty) {
                error("Splice index path exists but is not a regular non-empty file: ${spliceState.path}. Remove/rename it or provide a valid splice index.")
            }
            def indexPath = spliceState.path
            def indexParent = indexPath.parent
            if (indexParent == null) error("Unable to determine parent directory for splice index: ${indexPath}")

            log.info "  splice index: building ${indexPath}"
            BUILD_SPLICE_INDEX(
                gtf_ch,
                Channel.value(indexParent.toString()),
                Channel.value(indexPath.fileName.toString()),
                Channel.value(params.container.toString())
            )
            splice_idx_ch = BUILD_SPLICE_INDEX.out.index
        }
    }

    // VDJ reference follows the same authoritative persistent-index semantics.
    if (runVdj) {
        if (!params.vdj_index) {
            error("--vdj_index is required when --run_vdj is enabled; provide the authoritative persistent Lumrik VDJ-index path")
        }
        def requestedVdjIndex = params.vdj_index
        def vdjState = lumrikIndexState(requestedVdjIndex, params.container)
        if (vdjState.valid) {
            log.info "  VDJ index: reusing ${vdjState.path} (${vdjState.recordedRuntime})"
            vdj_idx_ch = Channel.value(file(vdjState.path.toString(), checkIfExists: true))
        } else {
            if (vdjState.exists && !vdjState.empty && !vdjState.runtimeMatch) {
                log.info "  VDJ index: rebuilding ${vdjState.path} (missing/stale Lumrik runtime marker; current ${params.container})"
            } else if (vdjState.exists && !vdjState.empty) {
                error("VDJ index path exists but is not a regular non-empty file: ${vdjState.path}. Remove/rename it or provide a valid VDJ index.")
            }
            def indexPath = vdjState.path
            def indexParent = indexPath.parent
            if (indexParent == null) error("Unable to determine parent directory for VDJ index: ${indexPath}")

            log.info "  VDJ index: building ${indexPath}"
            BUILD_VDJ_INDEX(
                gtf_ch,
                genome_ch,
                Channel.value(indexParent.toString()),
                Channel.value(indexPath.fileName.toString()),
                Channel.value(params.container.toString())
            )
            vdj_idx_ch = BUILD_VDJ_INDEX.out.index
        }
    }

    if (ontMode) {
        ont_input_ch = samples_ch.map { meta, bams, unused -> tuple(meta, bams[0]) }
        NELRUNE_ONT(ont_input_ch, mapper_idx_ch, splice_idx_ch, genome_ch, vcf_ch)
        bam_ch = NELRUNE_ONT.out.bam
        exprs_ch = NELRUNE_ONT.out.filtered_exprs
    } else if (bulk) {
        def reuseRoot = params.reuse_from ?: params.outdir
        if (params.reuse_bam) {
            bam_ch = samples_ch.map { meta, reads, mates ->
                tuple(meta, requireFile("${reuseRoot}/${meta.id}/star/nelrune.mapper.bam", 'published STAR BAM'))
            }
        } else {
            STAR_BULK(samples_ch, mapper_idx_ch)
            bam_ch = STAR_BULK.out.bam
        }
        if (params.discover_mutations) {
            expected_ch = samples_ch.map { meta, reads, mates -> meta.id }.toList()
            all_bams_ch = bam_ch.toList().map { rows -> tuple([rows: rows]) }.combine(expected_ch.map { ids -> tuple([ids: ids]) }).map { observed, planned ->
                def rows = observed.rows
                def expected = planned.ids
                if (!expected || expected.toSet().size() != expected.size() || rows.collect { it[0].id }.sort() != expected.sort())
                    error('Mutation discovery blocked: missing or duplicate sample BAMs; reuse completed mappings after fixing failures')
                def ordered = rows.findAll { it[0].discover_mutations }.sort { it[0].id }
                if (!ordered) error('Mutation discovery enabled but no samples selected (discover_mutations=true)')
                tuple(ordered.collect { it[0].id }, ordered.collect { it[1] })
            }
            SC_MUT_SEARCH(all_bams_ch, genome_ch)
            vcf_ch = SC_MUT_SEARCH.out.vcf.first()
        }
        if (!params.skip_quant) {
            NELRUNE_BULK_QUANT(bam_ch, splice_idx_ch, genome_ch, vcf_ch)
        }
    } else {
        def reuseRoot = params.reuse_from ?: params.outdir
        if (params.reuse_prepared || params.reuse_bam) {
            if (!params.reuse_bam || !params.skip_quant) {
                prepared_ch = samples_ch.map { meta, reads, mates ->
                    def publicDir = "${reuseRoot}/${meta.id}/prepare"
                    // Prefer the normalized layout; accept results from older Norn releases.
                    def dir = requireFile(file("${publicDir}/prepared_fastqs").isDirectory()
                        ? publicDir : "${publicDir}/prepare_out", 'published preparation directory')
                    def shards = file("${dir}/prepared_fastqs/prepared.thread-*.fastq.gz", checkIfExists: true)
                    if (!params.skip_quant) {
                        requireFile("${dir}/prepare-manifest.tsv", 'prepare manifest')
                        requireFile("${dir}/feature_observations.bin", 'feature observations')
                    }
                    tuple(meta, dir)
                }
            }
        } else {
            NELRUNE_PREPARE(samples_ch)
            prepared_ch = NELRUNE_PREPARE.out.prepared
        }
        if (params.reuse_bam) {
            bam_ch = samples_ch.map { meta, reads, mates ->
                tuple(meta, requireFile("${reuseRoot}/${meta.id}/star/nelrune.mapper.bam", 'published STAR BAM'))
            }
        } else {
            STAR_ALIGN(prepared_ch, mapper_idx_ch)
            bam_ch = STAR_ALIGN.out.bam
        }
        if (!params.skip_quant) {
            quant_input_ch = bam_ch.join(prepared_ch, by: 0)
                .map { meta, bam, prepare_dir -> tuple(meta, bam, prepare_dir) }
            NELRUNE_QUANT(quant_input_ch, splice_idx_ch, genome_ch, vcf_ch)
        }

        if (!params.skip_quant) exprs_ch = NELRUNE_QUANT.out.filtered_exprs
    }

    if (runVdj) {
        clonomap_vault_ch = Channel.value(params.clonomap_vault
            ? [requireFile(params.clonomap_vault, '--clonomap_vault')]
            : [])
        NELRUNE_VDJ(bam_ch, vdj_idx_ch)
        CLONOMAP(NELRUNE_VDJ.out.tables, clonomap_vault_ch)
    }
    if (!bulk && !params.skip_quant && !params.skip_sc_analyse) {
        if (runVdj) {
            analysis_input_ch = exprs_ch.join(CLONOMAP.out.cells, by: 0)
                .map { meta, exprs, cells -> tuple(meta, exprs, cells) }
        } else {
            analysis_input_ch = exprs_ch.map { meta, exprs -> tuple(meta, exprs, exprs) }
        }
        SC_ANALYSE(analysis_input_ch)
    }
}
