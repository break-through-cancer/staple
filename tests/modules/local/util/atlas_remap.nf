include { ATLAS_REMAP } from '../../../../modules/local/util/main'
include { QC } from '../../../../modules/local/util/main'
include { LOAD_DATASET } from '../../../../subworkflows/local/load_dataset'

process CREATE_ATLAS_REMAP_FIXTURE {
    container "ghcr.io/break-through-cancer/btc-containers/scverse@sha256:ed44380c6e6e73fc575b743eba864941c26880053e50c3d70b5c9bfc526c0520"

    output:
    path 'atlas.h5ad'

    script:
    """
    python - <<'PY'
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy.sparse import csr_matrix

    obs = pd.DataFrame({
        'custom': pd.Categorical(['CD4', 'CD8', 'B cell', 'Unknown', None, 'T cell']),
        'cell_type': ['other'] * 6,
    }, index=['a', 'b', 'c', 'd', 'e', 'f'])
    atlas = ad.AnnData(csr_matrix(np.arange(12).reshape(6, 2)), obs=obs)
    atlas.layers['counts'] = atlas.X.copy()
    atlas.raw = atlas.copy()
    atlas.write_h5ad('atlas.h5ad')
    PY
    """
}

process CHECK_ATLAS_REMAP {
    container "ghcr.io/break-through-cancer/btc-containers/scverse@sha256:ed44380c6e6e73fc575b743eba864941c26880053e50c3d70b5c9bfc526c0520"

    input:
    tuple val(meta), path(atlas)
    output:
    path 'checked.txt'

    script:
    """
    python - <<'PY'
    import anndata as ad
    import numpy as np

    atlas = ad.read_h5ad('$atlas')
    assert atlas.obs_names.tolist() == ['a', 'b', 'c', 'f']
    assert atlas.obs['custom'].tolist() == ['T_cell', 'T_cell', 'B cell', 'CD4']
    assert atlas.obs['cell_type'].tolist() == ['other'] * 4
    expected = np.array([[0, 1], [2, 3], [4, 5], [10, 11]])
    np.testing.assert_array_equal(atlas.X.toarray(), expected)
    np.testing.assert_array_equal(atlas.layers['counts'].toarray(), expected)
    np.testing.assert_array_equal(atlas.raw.X.toarray(), expected)
    with open('checked.txt', 'w') as f:
        f.write('ok')
    PY
    """
}

process CHECK_SHARED_ATLAS_REMAP {
    container "ghcr.io/break-through-cancer/btc-containers/scverse@sha256:ed44380c6e6e73fc575b743eba864941c26880053e50c3d70b5c9bfc526c0520"

    input:
    tuple val(meta), path(atlas)
    output:
    path "${meta.id}_checked.txt"

    script:
    """
    python - <<'PY'
    import anndata as ad

    atlas = ad.read_h5ad('$atlas')
    labels = atlas.obs['cell_type'].tolist()
    assert 'unknown' not in labels
    assert 'endocrine' in labels
    assert 'type A enteroendocrine cell' not in labels
    with open('${meta.id}_checked.txt', 'w') as f:
        f.write('ok')
    PY
    """
}

process CHECK_ORIGINAL_ATLAS {
    container "ghcr.io/break-through-cancer/btc-containers/scverse@sha256:ed44380c6e6e73fc575b743eba864941c26880053e50c3d70b5c9bfc526c0520"

    input:
    tuple val(meta), path(atlas)
    output:
    path 'original_checked.txt'

    script:
    """
    python - <<'PY'
    import anndata as ad

    atlas = ad.read_h5ad('$atlas')
    assert atlas.obs_names.tolist() == ['a', 'b', 'c', 'd', 'e', 'f']
    assert atlas.obs['custom'].iloc[[0, 1, 2, 3, 5]].tolist() == ['CD4', 'CD8', 'B cell', 'Unknown', 'T cell']
    assert atlas.obs['custom'].isna().sum() == 1
    with open('original_checked.txt', 'w') as f:
        f.write('ok')
    PY
    """
}

workflow ATLAS_REMAP_TEST {
    main:
    CREATE_ATLAS_REMAP_FIXTURE()
    ATLAS_REMAP(CREATE_ATLAS_REMAP_FIXTURE.out.map { atlas -> tuple([id: 'sample'], atlas) })
    CHECK_ATLAS_REMAP(ATLAS_REMAP.out.atlas)
    emit:
    checked = CHECK_ATLAS_REMAP.out
}

workflow LOAD_DATASET_REMAP_TEST {
    main:
    CREATE_ATLAS_REMAP_FIXTURE()
    if (params.ref_scrna) {
        ch_input = channel.of('sample1', 'sample2')
            .map { id -> [meta: [id: id], data_directory: file(params.ref_scrna), expression_profile: null] }
    } else {
        ch_input = CREATE_ATLAS_REMAP_FIXTURE.out
            .map { atlas -> [meta: [id: 'sample'], data_directory: atlas, expression_profile: atlas] }
    }
    LOAD_DATASET(ch_input)
    if (params.ref_scrna) {
        CHECK_SHARED_ATLAS_REMAP(LOAD_DATASET.out.ch_scrna)
        ch_checked = CHECK_SHARED_ATLAS_REMAP.out
    } else if (params.ref_scrna_type_map) {
        CHECK_ATLAS_REMAP(LOAD_DATASET.out.ch_scrna)
        ch_checked = CHECK_ATLAS_REMAP.out
    } else {
        CHECK_ORIGINAL_ATLAS(LOAD_DATASET.out.ch_scrna)
        ch_checked = CHECK_ORIGINAL_ATLAS.out
    }
    QC(LOAD_DATASET.out.ch_report.filter { it[2] == 'atlas_counts' })

    emit:
    checked = ch_checked
    report = QC.out.report
}
