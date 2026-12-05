
include { COGAPS_ADATA2DGC;
          COGAPS as COGAPS_MAIN;
          COGAPS_PREPROCESS;
          COGAPS_RDS2MTX } from '../../../modules/local/cogaps/main'
include { CELL_TYPES_FROM_COGAPS as COGAPS_CELL_TYPES } from '../../../modules/local/util/'

workflow COGAPS {
    take:
        ch_adata // channel of [meta, adata]

    main:

    def convertToMtx = params.convert_to_mtx.toString().toLowerCase()
    if (!(convertToMtx in ['true', 'false']))
        error "convert_to_mtx must be true or false"

    def patterns = params.npatterns.toString().split(',').collect { it -> it.trim() }.findAll { it }.collect { it -> it.toInteger() }
    ch_patterns = channel.from(patterns)
    versions = channel.empty()

    //example channel with cparams
    ch_fixed_params = channel.of([seed: params.seed, niterations: params.niterations, sparse: params.sparse, distributed: params.distributed, nsets:params.nsets, nthreads:1, asynchronous_updates:params.asynchronous_updates])

    ch_cparams = ch_patterns
      .combine(ch_fixed_params)
      .map { it -> tuple([id:it[0].toString(), npatterns:it[0], seed:it[1].seed, niterations:it[1].niterations, sparse:it[1].sparse, distributed:it[1].distributed, nsets:it[1].nsets, nthreads:it[1].nthreads, asynchronous_updates:it[1].asynchronous_updates]) }

    // convert adata to dgCMatrix
    COGAPS_ADATA2DGC(ch_adata)
    versions = versions.mix(COGAPS_ADATA2DGC.out.versions)


    // drop preprocess dgCMatrix we preprocess outside of COGAPS main workflow
    ch_preprocess = COGAPS_ADATA2DGC.out.dgCMatrix
      .map { it -> tuple(it[0], it[1]) }

    COGAPS_PREPROCESS(ch_preprocess)
    versions = versions.mix(COGAPS_PREPROCESS.out.versions)

    if (convertToMtx == 'true') {
        COGAPS_RDS2MTX(COGAPS_PREPROCESS.out.dgCMatrix,
            file("${projectDir}/modules/local/cogaps/inst/scripts/rdsToMtx.R"))
        versions = versions.mix(COGAPS_RDS2MTX.out.versions)
        ch_input = COGAPS_RDS2MTX.out.mtx
          .map { meta, data, genes, barcodes -> tuple(meta, [data, genes, barcodes]) }
    } else {
        ch_input = COGAPS_PREPROCESS.out.dgCMatrix
          .map { meta, data -> tuple(meta, [data]) }
    }

    ch_input = ch_input.combine(ch_cparams)

    COGAPS_MAIN(ch_input)
    versions = versions.mix(COGAPS_MAIN.out.versions)
    ch_cogaps = COGAPS_MAIN.out.cogapsResult.map { it -> tuple(it[0], it[1]) }

    COGAPS_CELL_TYPES(ch_cogaps)
    versions = versions.mix(COGAPS_CELL_TYPES.out.versions)
    ch_deconvolved = COGAPS_CELL_TYPES.out.cogaps_cell_types.map { it -> tuple(it[0], it[1]) }

    emit:
        ch_deconvolved
        feature_patterns = COGAPS_CELL_TYPES.out.patterns
        versions
}