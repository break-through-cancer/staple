#!/usr/bin/env python
import anndata as ad
import pandas as pd
import os
import logging
from importlib.metadata import version

logging.basicConfig(level=logging.INFO)
log = logging.getLogger()


def to_object_strings(df, name):
    """Convert pandas nullable string dtypes to plain object strings, in place.

    AnnData files written with newer pandas/anndata (e.g. by cellconsensus) store
    obs/var names and text columns as nullable strings. anndata refuses to write
    those back without an opt-in, and downstream tools expect object strings, so
    normalise them once here, at the point every sample enters the pipeline.
    """
    converted = []
    if isinstance(df.index.dtype, pd.StringDtype):
        df.index = pd.Index(df.index.to_numpy(dtype=object, na_value=None), name=df.index.name)
        converted.append("index")
    for col in df.columns:
        dtype = df[col].dtype
        if isinstance(dtype, pd.StringDtype):
            df[col] = df[col].to_numpy(dtype=object, na_value=None)
            converted.append(col)
        elif isinstance(dtype, pd.CategoricalDtype) and isinstance(dtype.categories.dtype, pd.StringDtype):
            df[col] = df[col].cat.set_categories(dtype.categories.to_numpy(dtype=object))
            converted.append(col)
    if converted:
        log.info(f"converted nullable strings to object in .{name}: {converted}")

adata_path = "${adata}"
sample = "${meta.id}"
metadata = "${meta}"

#output directory
os.makedirs(sample, exist_ok=True)

#read inputs
adata = ad.read_h5ad(adata_path)
to_object_strings(adata.obs, "obs")
to_object_strings(adata.var, "var")

#when deconvolution is skipped, downstream steps (QC counts, squidpy) read obs['cell_type'];
#make the user's cell type column that column, once, here where every sample enters
skip_deconvolution = "${params.deconvolve.skip}".lower() == "true"
cell_type_col = "${params.analyze.cell_type_col}"
if skip_deconvolution and cell_type_col not in ("", "null", "cell_type"):
    if cell_type_col not in adata.obs.columns:
        raise ValueError(f"cell type column '{cell_type_col}' not found in adata.obs: {adata.obs.columns.tolist()}")
    if "cell_type" in adata.obs.columns:
        log.warning(f"keeping existing 'cell_type' as 'cell_type_prev' in favor of '{cell_type_col}'")
        adata.obs["cell_type_prev"] = adata.obs["cell_type"]
    log.info(f"using '{cell_type_col}' as cell_type")
    adata.obs["cell_type"] = adata.obs[cell_type_col].astype("category")
    adata.uns["staple_cell_type_col"] = cell_type_col

#parse groovy meta map to dict, example map: metadata="[response:, id:sample1]"
flist = metadata.replace("[","").replace("]","").strip()
fdict = {x.split(":",1)[0].strip():x.split(":",1)[1].strip() for x in flist.split(",")}

#attach metadata to obs if not blank
for key in fdict:
    if key in adata.obs.columns:
        log.warning(f"metadata {key} already exists in adata.obs, skipping")
        continue
    else:
        if(fdict[key] != ""):
            log.info(f"attaching metadata {key}: {fdict[key]} to adata.obs")
            adata.obs[key] = fdict[key]
        else:
            log.warning(f"metadata {key} is blank, skipping")

#save added fields to uns
field_list = list(fdict.keys())
adata.uns['staple_meta_fields'] = field_list
log.info(f"added metadata fields: {field_list} to '.obs' and recorded in '.uns[staple_meta_fields]'")

#save
log.info(f"saving adata with attached metadata to {sample}/adata.h5ad")
adata.write_h5ad(f"{sample}/adata.h5ad", compression='gzip')

#versions
with open("versions.yml", "w") as f:
    f.write("${task.process}:\\n")
    f.write("    anndata: {}\\n".format(version("anndata")))
