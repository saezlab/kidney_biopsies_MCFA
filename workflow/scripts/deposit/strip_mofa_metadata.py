"""Rewrite a MOFA model file (HDF5) keeping only the sample metadata columns named in KEEP.

    python workflow/scripts/deposit/strip_mofa_metadata.py <model.h5ad> <output.h5ad>

For deposited model files that were fitted before create_mdata.py stored only `disease` (2 Dec 2026). The model
itself (factors, weights, data, training statistics) is copied unchanged. The file is written anew instead of
deleting the columns in place, because HDF5 does not free deleted data: the values would stay in the file. The
output keeps the modification time of the input, so that Snakemake does not see a changed file.
"""
import os
import sys

import h5py

KEEP = "disease"


def keep(name):
    return name == KEEP or name.endswith(":" + KEEP)


def copy(src, dest):
    for key, value in src.attrs.items():
        dest.attrs[key] = value
    for name, item in src.items():
        if isinstance(item, h5py.Group):
            copy(item, dest.create_group(name))
        else:
            src.copy(item, dest, name=name)


def main(in_path, out_path):
    if os.path.exists(out_path):
        sys.exit(f"{out_path} exists; write to a new path")
    with h5py.File(in_path, "r") as src, h5py.File(out_path, "w") as dest:
        if "samples_metadata" not in src:
            sys.exit(f"No samples_metadata in {in_path}")
        for key, value in src.attrs.items():
            dest.attrs[key] = value
        for name, item in src.items():
            if name != "samples_metadata":
                if isinstance(item, h5py.Group):
                    copy(item, dest.create_group(name))
                else:
                    src.copy(item, dest, name=name)
        meta = dest.create_group("samples_metadata")
        for group_name, group in src["samples_metadata"].items():
            out_group = meta.create_group(group_name)
            for key, value in group.attrs.items():
                out_group.attrs[key] = value
            kept = [n for n in group if keep(n) or n in ("sample", "group")]
            for n in kept:
                group.copy(group[n], out_group, name=n)
            dropped = sorted(set(group) - set(kept))
            print(f"samples_metadata/{group_name}: kept {kept}; dropped {len(dropped)} columns: {dropped}")
    mtime = os.path.getmtime(in_path)
    os.utime(out_path, (mtime, mtime))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
