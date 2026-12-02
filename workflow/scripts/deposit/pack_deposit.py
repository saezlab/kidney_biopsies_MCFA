"""Pack the deposit (config/deposit.tsv) into one tarball per group, with md5 checksums.

Run from the repository root:
    python workflow/scripts/deposit/pack_deposit.py <output folder> [--list]

Each group except `external` (public files obtained from their source) becomes <output folder>/<group>.tar.gz
(the snRNA-seq object, already compressed, goes into an uncompressed <group>.tar). Paths in the tarballs are
relative to the repository root, so `tar -xf <file>` in the repository folder puts every file in place;
modification times are kept. Subfolders in the `exclude` column are left out. The script also writes
<output folder>/md5sums.txt (for `md5sum -c`) and <output folder>/files.tsv (every packed file, its group and
size). With --list, it only prints the files and sizes per group.
The output folder must be outside data/ and results/ of the repository and must not exist yet.
"""
import csv
import hashlib
import os
import sys
import tarfile

DEPOSIT = "config/deposit.tsv"
UNCOMPRESSED = {"rna"}


def files_of(row):
    path = row["path"]
    if os.path.isfile(path):
        return [path]
    skip = [os.path.join(path, s) for s in row["exclude"].split(",") if s]
    found = []
    for d, subdirs, names in os.walk(path):
        subdirs[:] = sorted(s for s in subdirs if os.path.join(d, s) not in skip)
        found.extend(os.path.join(d, n) for n in sorted(names))
    return found


def md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    return digest.hexdigest()


def main(out_dir, list_only):
    with open(DEPOSIT) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    groups = {}
    for row in rows:
        if row["group"] == "external":
            continue
        if not os.path.exists(row["path"]):
            sys.exit(f"{row['path']} in {DEPOSIT} not found")
        groups.setdefault(row["group"], []).extend(files_of(row))
    for group, files in groups.items():
        print(f"{group}: {len(files)} files, {sum(os.path.getsize(f) for f in files) / 1e9:.2f} GB")
    if list_only:
        return
    real_out = os.path.realpath(out_dir)
    if any(real_out.startswith(os.path.realpath(d)) for d in ("data", "results")):
        sys.exit("The output folder must be outside data/ and results/")
    os.makedirs(out_dir)
    sums, listing = [], []
    for group, files in groups.items():
        name = f"{group}.tar" if group in UNCOMPRESSED else f"{group}.tar.gz"
        target = os.path.join(out_dir, name)
        with tarfile.open(target, "w" if group in UNCOMPRESSED else "w:gz") as tar:
            for path in files:
                tar.add(path, arcname=path, recursive=False)
                listing.append((path, group, os.path.getsize(path)))
        sums.append(f"{md5(target)}  {name}")
        print(f"wrote {target}")
    with open(os.path.join(out_dir, "md5sums.txt"), "w") as handle:
        handle.write("\n".join(sums) + "\n")
    with open(os.path.join(out_dir, "files.tsv"), "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["path", "group", "size_bytes"])
        writer.writerows(listing)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--list"]
    if len(args) != 1:
        sys.exit(__doc__)
    main(args[0], "--list" in sys.argv)
