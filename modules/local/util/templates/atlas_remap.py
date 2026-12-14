#!/usr/bin/env python
import base64
import json
import logging
import os
from importlib.metadata import version

import anndata as ad

logging.basicConfig(level=logging.INFO)
log = logging.getLogger()


def remap_atlas(adata, cell_type_col, mapping):
    if not isinstance(mapping, dict) or any(
        not isinstance(key, str) or not isinstance(value, str)
        for key, value in mapping.items()
    ):
        raise ValueError("ref_scrna_type_map must be a JSON object with string keys and values")
    if cell_type_col not in adata.obs:
        raise ValueError(f"Reference cell type column {cell_type_col!r} not found in atlas")

    labels = adata.obs[cell_type_col].astype(object)
    missing = labels.isna()
    labels = labels.where(missing, labels.astype(str))
    drop = labels.isin([key for key, value in mapping.items() if value == ""])
    log.info("Dropping %d cells with missing annotations and %d with mapped empty labels", missing.sum(), drop.sum())
    keep = ~(missing | drop)
    if not keep.any():
        raise ValueError("No reference cells remain after applying ref_scrna_type_map")

    result = adata[keep].to_memory()
    result.obs[cell_type_col] = labels[keep].map(lambda label: mapping.get(label, label))
    log.info("Retained %d of %d reference cells", result.n_obs, adata.n_obs)
    return result


if __name__ == "__main__":
    mapping = json.loads(base64.b64decode("${params.ref_scrna_type_map.toString().getBytes('UTF-8').encodeBase64().toString()}"))
    cell_type_col = base64.b64decode("${params.ref_scrna_type_col.toString().getBytes('UTF-8').encodeBase64().toString()}").decode("utf-8")
    adata = ad.read_h5ad("${adata_sc}", backed="r")
    result = remap_atlas(adata, cell_type_col, mapping)
    adata.file.close()
    os.makedirs("${prefix}", exist_ok=True)
    result.write_h5ad("${prefix}/atlas_remapped.h5ad", compression="gzip")

    with open("versions.yml", "w") as f:
        f.write("${task.process}:\\n")
        f.write("    anndata: {}\\n".format(version("anndata")))
