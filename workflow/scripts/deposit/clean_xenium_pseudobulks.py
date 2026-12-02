"""Keep only the metadata the workflow needs in the Xenium pseudobulks (data/xenium/*.h5ad), with public sample IDs.

Run once by hand from the repository root (not part of the workflow, which never writes to data/):
    python workflow/scripts/deposit/clean_xenium_pseudobulks.py <original folder> data/xenium

The pseudobulks as received (26-27 Oct 2026, archived in data/archive/2026-12-02/xenium/) name each core by its
internal CK number and hold clinical metadata (eGFR, IFTA, eGFR slope, progression class). Here each core gets the
public sample ID of Supplementary Data 1 (column sample_id, matched by xenium_core_id), and only these columns
are kept:
  sample_id       public sample ID (K.., L..); disease and eGFR come from results/metadata/sample_metadata_public.csv
  xenium_core_id  Xenium TMA core
  cell_type       MCFA view
  psbulk_cells, psbulk_counts   cells and transcripts per pseudobulk (QC filters)
  xenium_run      Xenium slide and region (whole-cell pseudobulks only; tested as a batch effect)
Pseudobulks are renamed <sample_id>_<cell_type>. Counts, genes and layers are unchanged. The files are written
anew (no deleted data left in them).
"""
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd

SD1 = "data/metadata/Supplementary Data 1.csv"
FILES = {"pseudobulk_mcfa_view_unfiltered.h5ad": ["xenium_run"],
         "pseudobulk_nuclear_mcfa_view_unfiltered.h5ad": []}
KEEP = ["sample_id", "xenium_core_id", "cell_type", "psbulk_cells", "psbulk_counts"]


def main(in_dir, out_dir):
    whole = ad.read_h5ad(os.path.join(in_dir, "pseudobulk_mcfa_view_unfiltered.h5ad"))
    nuclear = ad.read_h5ad(os.path.join(in_dir, "pseudobulk_nuclear_mcfa_view_unfiltered.h5ad"))
    if list(whole.obs_names) != list(nuclear.obs_names) or not whole.obs["sample_id"].equals(nuclear.obs["sample_id"]):
        sys.exit("Whole-cell and nuclear pseudobulks are not in the same order")

    # Internal sample ID -> Xenium core (nuclear file) -> public sample ID (Supplementary Data 1)
    core = nuclear.obs[["sample_id", "xenium_core_id"]].astype(str).drop_duplicates()
    if core["sample_id"].duplicated().any() or core["xenium_core_id"].duplicated().any():
        sys.exit("Sample and Xenium core are not one-to-one")
    sd1 = pd.read_csv(SD1, sep=";", dtype=str).dropna(subset=["xenium_core_id"])
    if sd1["xenium_core_id"].duplicated().any():
        sys.exit(f"Duplicated xenium_core_id in {SD1}")
    public = sd1.set_index("xenium_core_id")["sample_id"]
    missing = sorted(set(core["xenium_core_id"]) - set(public.index))
    if missing:
        sys.exit(f"Xenium cores not in {SD1}: {missing}")
    to_core = core.set_index("sample_id")["xenium_core_id"]
    print(f"INFO: {len(core)} cores matched to public sample IDs in {SD1}")

    for name, extra in FILES.items():
        adata = whole if name.startswith("pseudobulk_mcfa") else nuclear
        obs = adata.obs.copy()
        obs["xenium_core_id"] = obs["sample_id"].astype(str).map(to_core)
        obs["sample_id"] = obs["xenium_core_id"].map(public)
        columns = KEEP + extra
        absent = [c for c in columns if c not in obs]
        if absent or obs[["sample_id", "xenium_core_id"]].isna().any().any():
            sys.exit(f"{name}: missing columns {absent} or unmatched pseudobulks")
        obs = obs[columns]
        obs.index = (obs["sample_id"].astype(str) + "_" + obs["cell_type"].astype(str)).to_numpy()
        if obs.index.duplicated().any():
            sys.exit(f"{name}: duplicated pseudobulk names")
        out = ad.AnnData(X=adata.X, obs=obs, var=adata.var.copy(),
                         layers={k: v for k, v in adata.layers.items()})
        dropped = sorted(set(adata.obs.columns) - set(columns))
        print(f"INFO: {name}: {out.n_obs} pseudobulks x {out.n_vars} genes; kept obs {columns}; dropped {dropped}; "
              f"var columns {list(out.var.columns)}; layers {list(out.layers)}; uns and obsm dropped "
              f"({list(adata.uns)}, {list(adata.obsm)})")
        dense = lambda m: m.toarray() if hasattr(m, "toarray") else np.asarray(m)
        if not np.array_equal(dense(out.X), dense(adata.X)):
            sys.exit(f"{name}: counts changed")
        out_path = os.path.join(out_dir, name)
        if os.path.exists(out_path):
            os.remove(out_path)
        out.write_h5ad(out_path)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
