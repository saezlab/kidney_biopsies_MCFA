# Split the internal sample metadata (results/metadata/sample_metadata_final.csv, made from the clinical workbook,
# which cannot be published) into
#   companion: per Supplementary Data 1 (SD1) sample, the values the workflow needs that SD1 does not give or gives
#              rounded: dialysis, transplant, biopsy age in 5-year bins, full-precision eGFR at biopsy, eGFR slope,
#              uPCR, glomerulosclerosis, and the composite endpoint (blank in SD1 for the Xenium-only
#              cohort). Published; no dates, no exact ages, no internal or accession IDs. Follow-up is given only
#              as a 5-year bin of completed years (followup_bin, "5-10" = 5 to 9 years), computed from the exact
#              follow-up: SD1's years are rounded to 0.1, which moves values just below a bin edge (e.g. 4.98)
#              into the next bin.
#   ages:      exact age at biopsy and biopsy age in years per SD1 sample. Not published; read only by the
#              exact-age versions of the figures.
# Samples are keyed by the SD1 sample ID. K samples share their ID; the Xenium-only samples (L01-L32 in SD1) are
# matched by their Xenium core ID. Every other column that the workflow reads is compared between SD1 and the
# internal table; the script fails if one of them differs, so the public table cannot silently diverge.
import csv
import math
import re

if "snakemake" in locals():
    final_csv = snakemake.input["metadata"]
    sd1_csv = snakemake.input["sd1"]
    companion_csv = snakemake.output["companion"]
    ages_csv = snakemake.output["ages"]
else:
    final_csv = "results/metadata/sample_metadata_final.csv"
    sd1_csv = "data/metadata/Supplementary Data 1.csv"
    companion_csv = "results/metadata/sample_metadata_companion.csv"
    ages_csv = "results/metadata/sample_ages_private.csv"

# Columns of the companion table, with their internal names; values are copied as written in final_csv
COMPANION = ["dialysis", "transplant", "biopsy_age_bin", "egfr_at_biopsy_final", "eGFR_slope_plot",
             "proteinuria_at_biopsy_final_gg", "prop_gs", "endpoint_composite"]
AGES = ["age_at_biopsy", "biopsy_age_years"]
# SD1 column -> internal column, for the columns that must agree between the two tables
MUST_AGREE = {
    "sex": "sex_clinical", "IFTA_pct": "IFTA", "ace_inhibition": "ace_inhibition", "arb": "angiotensin_ii_inhibition",
    "statin": "statin", "corticosteroids": "corticosteroids_clinical", "eGFR_slope_plot_marker": "eGFR_slope_plot_marker",
    "disease_progression": "disease_progression", "endpoint_krt": "endpoint_krt",
    "endpoint_egfr40_decline": "endpoint_egfr40_decline", "endpoint_crea_doubling": "endpoint_crea_doubling",
    "endpoint_pcr_increase": "endpoint_pcr_increase", "endpoint_composite_4y": "endpoint_composite_4y",
    "proteinuria_over_time_clinical": "proteinuria_over_time_clinical", "snRNA_seq": "rna", "snATAC_seq": "atac",
    "xenium": "xenium", "snRNA_library_id": "ck_number_rna", "snATAC_library_id": "ck_number_atac",
    "xenium_core_id": "xenium_core_ids",
}
# SD1 disease label -> internal label (same samples, renamed in SD1)
DISEASE_LABELS = {"control_Xenium": "control_preKTX"}
# Rounded in SD1: largest allowed difference to the full-precision value (a check that the samples are matched)
ROUNDED = {"egfr_at_biopsy": ("egfr_at_biopsy_final", 0.5), "eGFR_slope": ("eGFR_slope", 0.05),
           "uPCR_at_biopsy_g_g": ("proteinuria_at_biopsy_final_gg", 0.05),
           "glomerulosclerosis_pct": ("prop_gs", 0.05)}
# Given in other units in SD1: SD1 column -> (internal column, divisor, largest allowed difference)
CONVERTED = {"followup_total_years": ("followup_total_days", 365.25, 0.05)}
BIN_WIDTH = 5


def followup_bin(days):
    """5-year bin of completed years of follow-up, labelled like biopsy_age_bin ("0-5" = 0 to 4 years)."""
    if norm(days) == "":
        return "NA"
    lower = math.floor(math.floor(float(days) / 365.25) / BIN_WIDTH) * BIN_WIDTH
    return f"{lower}-{lower + BIN_WIDTH}"

ACCESSION = re.compile(r"(?<![A-Za-z0-9])[A-Z]?\d{2}-\d{4,5}(?![0-9])")


def norm(x):
    x = (x or "").strip()
    if x in ("", "NA", "nan"):
        return ""
    if x.lower() in ("true", "false"):
        return x.lower()
    try:
        return f"{float(x):.6g}"
    except ValueError:
        return x


final = list(csv.DictReader(open(final_csv, newline="")))
by_id = {r["sample"]: r for r in final}
assert len(by_id) == len(final), "duplicated sample IDs in the internal metadata"
missing = [c for c in COMPANION + AGES + list(MUST_AGREE.values()) + [b for b, _ in ROUNDED.values()] + [b for b, _, _ in CONVERTED.values()] + ["disease"]
           if c not in final[0]]
assert not missing, f"columns missing from {final_csv}: {missing}"

sd1 = list(csv.DictReader(open(sd1_csv, encoding="utf-8-sig", newline=""), delimiter=";"))
sd1_ids = [r["sample_id"] for r in sd1]
assert len(set(sd1_ids)) == len(sd1_ids), "duplicated sample IDs in Supplementary Data 1"

# Match SD1 samples to internal samples: same ID, otherwise the Xenium core ID
by_core = {}
for r in final:
    for core in r["xenium_core_ids"].replace(";", ",").split(","):
        core = core.strip()
        if core and core != "NA":
            by_core.setdefault(core, []).append(r["sample"])
internal_of = {}
n_same = n_core = 0
for r in sd1:
    sid = r["sample_id"]
    if sid in by_id:
        internal_of[sid] = sid
        n_same += 1
        continue
    hits = by_core.get(r["xenium_core_id"].strip(), [])
    if len(hits) != 1:
        raise ValueError(f"SD1 sample {sid}: {len(hits)} internal samples with Xenium core {r['xenium_core_id']!r}")
    internal_of[sid] = hits[0]
    n_core += 1
assert len(set(internal_of.values())) == len(internal_of), "two SD1 samples matched to the same internal sample"
unmatched_internal = sorted(set(by_id) - set(internal_of.values()))
print(f"SD1 samples: {len(sd1)}; matched by ID: {n_same}; by Xenium core: {n_core}; "
      f"internal samples not in SD1: {len(unmatched_internal)}")
for s in unmatched_internal:
    r = by_id[s]
    if any(r[m] == "TRUE" for m in ("rna", "atac", "xenium")):
        raise ValueError("an internal sample with data is missing from Supplementary Data 1")

# Columns that must agree, the disease label and the rounded columns
problems = []
for r in sd1:
    i = by_id[internal_of[r["sample_id"]]]
    for a, b in MUST_AGREE.items():
        if norm(r[a]) != norm(i[b]):
            problems.append(f"{r['sample_id']}: {a}")
    if DISEASE_LABELS.get(r["disease"], r["disease"]) != i["disease"]:
        problems.append(f"{r['sample_id']}: disease")
    for a, (b, tol) in ROUNDED.items():
        x, y = norm(r[a]), norm(i[b])
        if (x == "") != (y == "") or (x and abs(float(x) - float(y)) > tol + 1e-9):
            problems.append(f"{r['sample_id']}: {a} (rounded)")
    for a, (b, divisor, tol) in CONVERTED.items():
        x, y = norm(r[a]), norm(i[b])
        if (x == "") != (y == "") or (x and abs(float(x) - float(y) / divisor) > tol + 1e-9):
            problems.append(f"{r['sample_id']}: {a} (converted)")
if problems:
    raise ValueError(f"{len(problems)} values differ between SD1 and the internal metadata, e.g. {problems[:5]}")
print("All compared columns agree between SD1 and the internal metadata")

with open(companion_csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["sample"] + COMPANION + ["followup_bin"])
    for sid in sd1_ids:
        internal = by_id[internal_of[sid]]
        w.writerow([sid] + [internal[c] for c in COMPANION] + [followup_bin(internal["followup_total_days"])])
with open(ages_csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["sample"] + AGES)
    for sid in sd1_ids:
        w.writerow([sid] + [by_id[internal_of[sid]][c] for c in AGES])

text = open(companion_csv).read()
assert not ACCESSION.search(text), "the companion table contains an accession-like ID"
assert not re.search(r"\d{4}-\d{2}-\d{2}", text), "the companion table contains a date"
print(f"Wrote {companion_csv} and {ages_csv}: {len(sd1_ids)} samples")
