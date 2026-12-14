include { ATLAS_GET;
          ATLAS_MATCH;
          ATLAS_REMAP;
          ADATA_FROM_VISIUM;
          ADATA_FROM_VISIUM_HD;
          ADATA_FROM_SEGMENTED_VISIUM;
          ADATA_FROM_XENIUM;
          ADATA_ADD_METADATA;
          ADATA_PREPROCESS } from '../../modules/local/util/'


workflow LOAD_DATASET {
    take:
        ch_input // channel of tuples: (meta, data_directory, expression_profiles, ...)

    main:
        versions = channel.empty() // channel to collect versions of the tools used
        ch_report = channel.empty()

        // Load visium HD or standard data
        if(params.visium_hd) {

            if(params.visium_hd == 'cell_segmentations'){
            //use Spaceranger4.0 segmented outputs
                ADATA_FROM_SEGMENTED_VISIUM( ch_input.map {it -> tuple(it.meta, it.data_directory) } )
                ch_raw_adata = ADATA_FROM_SEGMENTED_VISIUM.out.adata
                data_directory = ch_input.map{ it -> tuple(it.meta, it.data_directory) }
                versions = versions.mix(ADATA_FROM_SEGMENTED_VISIUM.out.versions)

            } else {
                ADATA_FROM_VISIUM_HD( ch_input.map {it -> tuple(it.meta, it.data_directory) } )
                ch_raw_adata = ADATA_FROM_VISIUM_HD.out.adata
                // update data dir for spacemarkers
                data_directory = ch_input.map{ it -> tuple(it.meta, it.data_directory + "/binned_outputs/${params.visium_hd}") }
                versions = versions.mix(ADATA_FROM_VISIUM_HD.out.versions)
            }

        } else if (params.xenium) {
            ADATA_FROM_XENIUM( ch_input.map {it -> tuple(it.meta, it.data_directory) } )
            ch_raw_adata = ADATA_FROM_XENIUM.out.adata
            data_directory = ch_input.map{ it -> tuple(it.meta, it.data_directory) }
            versions = versions.mix(ADATA_FROM_XENIUM.out.versions)

        } else if (params.anndata) {
            // in this case data_directory is the actual path to anndata file
            ch_raw_adata = ch_input.map {it -> tuple(it.meta, it.data_directory) }
            data_directory = ch_input.map{ it -> tuple(it.meta, it.data_directory) }

        }  else if (params.visium) {
            ADATA_FROM_VISIUM( ch_input.map {it -> tuple(it.meta, it.data_directory) } )
            ch_raw_adata = ADATA_FROM_VISIUM.out.adata
            data_directory = ch_input.map{ it -> tuple(it.meta, it.data_directory) }
            versions = versions.mix(ADATA_FROM_VISIUM.out.versions)

        } else {
            // duplicate to keep the default behavior (standard Visium) for now
            ADATA_FROM_VISIUM( ch_input.map {it -> tuple(it.meta, it.data_directory) } )
            ch_raw_adata = ADATA_FROM_VISIUM.out.adata
            data_directory = ch_input.map{ it -> tuple(it.meta, it.data_directory) }
            versions = versions.mix(ADATA_FROM_VISIUM.out.versions)
        }

        //report stats after reading
        ch_report = ch_report.mix( ch_raw_adata.map {it -> tuple(it[0], it[1], 'adata_input')} )

        // preprocess
        if (params.drop_genes_prefix) {
            ADATA_PREPROCESS( ch_raw_adata )
            ch_processed_adata = ADATA_PREPROCESS.out.adata
            versions = versions.mix(ADATA_PREPROCESS.out.versions)
        } else {
            ch_processed_adata = ch_raw_adata
        }

        // If an atlas has been provided download and prepare it
        if (params.ref_scrna) {
            ATLAS_GET(params.ref_scrna)
            ch_scrna = ATLAS_GET.out.atlas.map { it -> tuple([id:it.baseName], it) }
            versions = versions.mix(ATLAS_GET.out.versions)

            ch_report = ch_report.mix(ATLAS_GET.out.atlas.map { it -> tuple([id:it.baseName], it, 'atlas_input') })
            if (!params.ref_scrna_type_map) {
                ch_report = ch_report.mix(ATLAS_GET.out.atlas.map { it -> tuple([id:it.baseName], it, 'atlas_counts') })
            }

        } else{
        // Use the matched scrna per sample
            expression_profiles = ch_input.map { it -> tuple(it.meta, it.expression_profile) }
            ch_scrna = expression_profiles.filter { it -> it[1]!=null && it[1]!='' && it[1]!=[] }

            ch_report = ch_report.mix(ch_scrna.map {it -> tuple(it[0], it[1], 'atlas_input')} )
            if (!params.ref_scrna_type_map) {
                ch_report = ch_report.mix(ch_scrna.map {it -> tuple(it[0], it[1], 'atlas_counts')} )
            }

        }

        if (params.ref_scrna_type_map) {
            ATLAS_REMAP(ch_scrna)
            ch_scrna = ATLAS_REMAP.out.atlas
            versions = versions.mix(ATLAS_REMAP.out.versions)
            ch_report = ch_report.mix(ch_scrna.map {it -> tuple(it[0], it[1], 'atlas_counts')} )
        }

        if (params.ref_scrna) {
            ch_scrna = ch_input.map { it -> tuple(it.meta) }
                .combine(ch_scrna.map { it -> it[1] })
        }

        // attach metadata fields for downstream analysis
        ADATA_ADD_METADATA( ch_processed_adata )
        versions = versions.mix(ADATA_ADD_METADATA.out.versions)
        ch_adata = ADATA_ADD_METADATA.out.adata

        // match scRNA atlas to spatial data
        ATLAS_MATCH(ch_scrna.join( ch_adata ))
        
        versions = versions.mix(ATLAS_MATCH.out.versions)
        ch_matched_adata = ATLAS_MATCH.out.adata_matched


    emit:
        ch_adata
        ch_matched_adata
        ch_scrna
        data_directory
        versions
        ch_report
}