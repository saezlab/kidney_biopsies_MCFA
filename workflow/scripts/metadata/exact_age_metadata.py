# The public sample metadata plus the exact age at biopsy and biopsy age in years (not published). Read only by the
# exact-age versions of the figures, which cannot be rebuilt from the published files; the published route uses the
# binned versions.
import csv

if "snakemake" in locals():
    public_csv = snakemake.input["public"]
    ages_csv = snakemake.input["ages"]
    out_csv = snakemake.output["csv"]
else:
    public_csv = "results/metadata/sample_metadata_public.csv"
    ages_csv = "results/metadata/sample_ages_private.csv"
    out_csv = "results/metadata/sample_metadata_exact_ages.csv"

public = list(csv.DictReader(open(public_csv, newline="")))
ages = {r["sample"]: r for r in csv.DictReader(open(ages_csv, newline=""))}
if set(ages) != {r["sample"] for r in public}:
    raise ValueError("the public metadata and the private ages list different samples")
age_cols = [c for c in next(iter(ages.values())) if c != "sample"]
clash = set(age_cols) & set(public[0])
assert not clash, f"columns in both tables: {clash}"
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(public[0]) + age_cols)
    w.writeheader()
    for r in public:
        w.writerow({**r, **{c: ages[r["sample"]][c] for c in age_cols}})
print(f"Wrote {out_csv}: {len(public)} samples; added {age_cols}")
