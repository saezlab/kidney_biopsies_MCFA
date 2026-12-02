# Sample metadata from published inputs only: Supplementary Data 1 (SD1) plus the companion table
# (split_private_metadata.py). Columns carry the internal names of results/metadata/sample_metadata_final.csv, so
# the downstream scripts read either table. Exact age at biopsy and biopsy age in years are not included (only
# SD1's age groups and biopsy age in 5-year bins); there are no dates.
#   patient_ID: the smaller sample ID of a pair given in SD1 same_donor_as, otherwise the sample ID
#   disease:    SD1's control_Xenium is the internal control_preKTX
#   logicals:   written TRUE/FALSE, missing values NA, as in sample_metadata_final.csv
import csv
import re

if "snakemake" in locals():
    sd1_csv = snakemake.input["sd1"]
    companion_csv = snakemake.input["companion"]
    out_csv = snakemake.output["csv"]
else:
    sd1_csv = "data/metadata/Supplementary Data 1.csv"
    companion_csv = "results/metadata/sample_metadata_companion.csv"
    out_csv = "results/metadata/sample_metadata_public.csv"

# Internal column name -> SD1 column
FROM_SD1 = {
    "disease": "disease", "sex_clinical": "sex", "age_group": "age_group", "IFTA": "IFTA_pct",
    "ace_inhibition": "ace_inhibition", "angiotensin_ii_inhibition": "arb", "statin": "statin",
    "corticosteroids_clinical": "corticosteroids", "eGFR_slope_plot_marker": "eGFR_slope_plot_marker",
    "disease_progression": "disease_progression", "endpoint_krt": "endpoint_krt",
    "endpoint_egfr40_decline": "endpoint_egfr40_decline", "endpoint_crea_doubling": "endpoint_crea_doubling",
    "endpoint_pcr_increase": "endpoint_pcr_increase", "endpoint_composite_4y": "endpoint_composite_4y",
    "proteinuria_over_time_clinical": "proteinuria_over_time_clinical", "rna": "snRNA_seq", "atac": "snATAC_seq",
    "xenium": "xenium", "ck_number_rna": "snRNA_library_id", "ck_number_atac": "snATAC_library_id",
    "xenium_core_ids": "xenium_core_id", "followup_total_years": "followup_total_years",
}
DISEASE_LABELS = {"control_Xenium": "control_preKTX"}
LOGICAL = {"ace_inhibition", "angiotensin_ii_inhibition", "statin", "corticosteroids_clinical", "rna", "atac", "xenium"}
ACCESSION = re.compile(r"(?<![A-Za-z0-9])[A-Z]?\d{2}-\d{4,5}(?![0-9])")


def sample_order(s):
    m = re.fullmatch(r"([A-Za-z]+)(\d+)", s)
    return (m.group(1), int(m.group(2))) if m else (s, 0)


sd1 = list(csv.DictReader(open(sd1_csv, encoding="utf-8-sig", newline=""), delimiter=";"))
companion = {r["sample"]: r for r in csv.DictReader(open(companion_csv, newline=""))}
ids = [r["sample_id"] for r in sd1]
if set(ids) != set(companion):
    raise ValueError("SD1 and the companion table list different samples")
missing = [c for c in list(FROM_SD1.values()) + ["sample_id", "same_donor_as"] if c not in sd1[0]]
assert not missing, f"columns missing from Supplementary Data 1: {missing}"

companion_cols = [c for c in next(iter(companion.values())) if c != "sample"]
columns = ["sample", "patient_ID"] + list(FROM_SD1) + companion_cols
rows = []
for r in sd1:
    sid = r["sample_id"]
    donor = r["same_donor_as"].strip()
    if donor and donor not in companion:
        raise ValueError(f"{sid}: same_donor_as {donor!r} is not an SD1 sample")
    out = {"sample": sid, "patient_ID": min([sid, donor] if donor else [sid], key=sample_order)}
    for col, src in FROM_SD1.items():
        v = r[src].strip()
        if col == "disease":
            v = DISEASE_LABELS.get(v, v)
        if col in LOGICAL and v:
            if v.lower() not in ("true", "false"):
                raise ValueError(f"{sid}: {src} = {v!r} is not a logical")
            v = v.upper()
        out[col] = v if v else "NA"
    for col in companion_cols:
        out[col] = companion[sid][col]
    rows.append(out)

donors = {}
for r in rows:
    donors.setdefault(r["patient_ID"], []).append(r["sample"])
print(f"Samples: {len(rows)}; patients: {len(donors)}; patients with several samples: "
      f"{ {p: s for p, s in donors.items() if len(s) > 1} }")

with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=columns)
    w.writeheader()
    w.writerows(rows)

text = open(out_csv).read()
assert not ACCESSION.search(text), "the public table contains an accession-like ID"
assert not re.search(r"\d{4}-\d{2}-\d{2}", text), "the public table contains a date"
assert not {"age_at_biopsy", "biopsy_age_years", "date_of_biopsy"} & set(columns), "private column in public table"
print(f"Wrote {out_csv}: {len(rows)} samples x {len(columns)} columns")
