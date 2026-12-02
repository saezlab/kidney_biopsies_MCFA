"""Write the reviewer profile and check that the deposit (config/deposit.tsv) rebuilds the figures with it.

Run from the repository root, in the Snakemake environment:
    python workflow/scripts/deposit/check_deposit.py [--keep]

Reviewer profile (profiles/reviewer/config.yaml). Starting from the inputs of `from_published`, inputs are followed
upstream to the rules that make them, stopping at deposited files. The rules met on the way are the rules a run
from the deposit needs; the profile passes them as --allowed-rules, so that no other rule runs (for example a rule
that would remake a missing file upstream of a deposited one, and then the deposited file). Files that are neither
deposited, nor made by a rule, nor tracked in git are reported as missing.

Check. The script copies the tracked files of the working tree into a temporary directory and adds an empty stand-in for
every deposited file (folders file by file, without the subfolders in the `exclude` column), with the modification
time of the original. It then dry-runs `from_published` there, as a reviewer would run it after extracting the
deposit, without --allowed-rules. This runs twice:
  as deposited  modification times as on this machine (tar keeps them)
  reversed      modification times reversed in order among the deposited files (the oldest file gets the newest
                time), the worst case for an extraction that does not keep them: every deposited file that was
                made from another deposited file is then older than it
The check fails if a dry run stops on a missing input, or if it would rebuild a deposited file (the file's rule
would run, overwriting it). It prints the jobs that a reviewer runs, per rule, with their declared memory.
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter

DEPOSIT = "config/deposit.tsv"
TARGET = "from_published"
GROUPS = ["rna", "atac", "mcfa", "inputs", "processed", "external"]
PROFILE = "profiles/reviewer/config.yaml"


def read_deposit():
    with open(DEPOSIT) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for column in ("path", "group", "exclude", "description"):
        if rows and column not in rows[0]:
            sys.exit(f"Column '{column}' missing in {DEPOSIT}")
    paths = [row["path"] for row in rows]
    duplicated = sorted({p for p in paths if paths.count(p) > 1})
    if duplicated:
        sys.exit(f"Duplicated paths in {DEPOSIT}: {duplicated}")
    problems = []
    for row in rows:
        if row["group"] not in GROUPS:
            problems.append(f"{row['path']}: unknown group '{row['group']}' (one of {GROUPS})")
        if not row["description"].strip():
            problems.append(f"{row['path']}: no description")
        if not os.path.exists(row["path"]):
            problems.append(f"{row['path']}: not found")
        if row["exclude"] and not os.path.isdir(row["path"]):
            problems.append(f"{row['path']}: exclude is set but the path is not a folder")
        inside = [p for p in paths if p != row["path"] and row["path"].startswith(p + "/")]
        if inside:
            problems.append(f"{row['path']}: inside the listed folder {inside[0]}")
    if problems:
        sys.exit("Problems in " + DEPOSIT + ":\n  " + "\n  ".join(problems))
    return rows


def deposited_files(rows):
    """Every deposited file (folders expanded, excluded subfolders left out)."""
    files = []
    for row in rows:
        path = row["path"]
        if os.path.isfile(path):
            files.append(path)
            continue
        skip = [os.path.join(path, s) for s in row["exclude"].split(",") if s]
        for d, subdirs, names in os.walk(path):
            subdirs[:] = [s for s in subdirs if os.path.join(d, s) not in skip]
            files.extend(os.path.join(d, n) for n in names)
    return files


def dag_jobs():
    """Every job in the DAG of from_published: rule, input and output files."""
    from pathlib import Path
    from snakemake.api import SnakemakeApi
    from snakemake.settings.types import DAGSettings, OutputSettings, Quietness, ResourceSettings, StorageSettings

    with SnakemakeApi(OutputSettings(quiet={Quietness.ALL})) as api:
        workflow_api = api.workflow(resource_settings=ResourceSettings(cores=1), storage_settings=StorageSettings(),
                                    snakefile=Path("workflow/Snakefile"), workdir=Path.cwd())
        dag_api = workflow_api.dag(dag_settings=DAGSettings(targets={TARGET}))
        workflow = dag_api.workflow_api._workflow
        workflow.dag_settings = dag_api.dag_settings
        workflow._prepare_dag(forceall=False, ignore_incomplete=True, lock_warn_only=True)
        workflow._build_dag()
        return [{"rule": job.rule.name, "input": [str(f) for f in job.input], "output": [str(f) for f in job.output]}
                for job in workflow.dag.jobs]


def reviewer_rules(jobs, deposited):
    """Rules needed to make the inputs of from_published from the deposit, and files that cannot be obtained."""
    tracked = set(subprocess.run(["git", "ls-files"], capture_output=True, text=True, check=True).stdout.split())
    producer = {}
    for i, job in enumerate(jobs):
        for path in job["output"]:
            producer[path] = i
    folders = [p for p in deposited if os.path.isdir(p)]
    is_deposited = lambda p: p in deposited or any(p.startswith(f + "/") for f in folders)
    start = next(i for i, job in enumerate(jobs) if job["rule"] == TARGET)
    needed, queue, missing = {start}, [start], set()
    while queue:
        for path in jobs[queue.pop()]["input"]:
            if is_deposited(path) or path in tracked:
                continue
            if path not in producer:
                missing.add(path)
            elif producer[path] not in needed:
                needed.add(producer[path])
                queue.append(producer[path])
    rules = sorted({jobs[i]["rule"] for i in needed})
    # Rules a reviewer runs that also make deposited files (in other jobs): only the modification times keep
    # these files from being remade
    at_risk = sorted({(job["rule"], o) for job in jobs if job["rule"] in rules
                      for o in job["output"] if is_deposited(o)})
    return rules, sorted(missing), at_risk


def write_profile(rules):
    os.makedirs(os.path.dirname(PROFILE), exist_ok=True)
    with open(PROFILE, "w") as handle:
        handle.write("# Written by workflow/scripts/deposit/check_deposit.py from config/deposit.tsv; do not edit.\n"
                     "# Run from the deposit: snakemake --profile profiles/reviewer from_published\n"
                     "# allowed-rules: the rules needed to rebuild the figures from the deposited files.\n")
        handle.write("cores: 8\nrerun-triggers: mtime\nsoftware-deployment-method:\n  - conda\n  - apptainer\n")
        handle.write("allowed-rules:\n" + "".join(f"  - {rule}\n" for rule in rules))


def build_checkout(workdir, files, mtimes):
    tracked = subprocess.run(["git", "ls-files", "-z", "-co", "--exclude-standard"],
                             capture_output=True, text=True, check=True).stdout
    for path in filter(None, tracked.split("\0")):
        if not os.path.exists(path):
            continue  # deleted in the working tree
        dest = os.path.join(workdir, path)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        shutil.copy2(path, dest)
    for path, mtime in zip(files, mtimes):
        dest = os.path.join(workdir, path)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        open(dest, "w").close()
        os.utime(dest, (mtime, mtime))


def parse_jobs(text):
    """Jobs of a dry run: rule, outputs, reason, declared memory."""
    jobs = []
    for block in re.split(r"\n(?=\[[^\]]+\]\n(?:local)?rule )", text):
        match = re.search(r"^(?:local)?rule (\S+):$", block, re.M)
        if not match:
            continue
        field = lambda name: (re.search(rf"^\s+{name}: (.*)$", block, re.M) or [None, ""])[1]
        mem = re.search(r"mem_mb=(\d+)", field("resources"))
        jobs.append({"rule": match[1], "output": [o.strip() for o in field("output").split(",") if o.strip()],
                     "reason": field("reason"), "mem_mb": int(mem[1]) if mem else None})
    return jobs


def dry_run(workdir):
    result = subprocess.run(["snakemake", "--profile", os.path.dirname(PROFILE), TARGET, "-n"],
                            cwd=workdir, capture_output=True, text=True)
    text = result.stdout + result.stderr
    if result.returncode != 0:
        tail = "\n".join(text.splitlines()[-25:])
        return None, f"dry run failed (exit {result.returncode}):\n{tail}"
    return parse_jobs(text), None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--keep", action="store_true", help="keep the temporary checkouts")
    args = parser.parse_args()

    rows = read_deposit()
    files = deposited_files(rows)
    mtimes = [os.path.getmtime(f) for f in files]
    deposited = set(files)
    print(f"{DEPOSIT}: {len(rows)} entries, {len(files)} files, "
          + ", ".join(f"{g} {sum(r['group'] == g for r in rows)}" for g in GROUPS))

    rules, missing, at_risk = reviewer_rules(dag_jobs(), {r["path"] for r in rows})
    if missing:
        sys.exit("Needed but neither deposited, made by a rule nor tracked:\n  " + "\n  ".join(missing))
    write_profile(rules)
    print(f"{PROFILE}: {len(rules)} allowed rules")
    for rule, path in at_risk:
        print(f"  allowed rule {rule} also makes the deposited file {path}")

    ranked = sorted(range(len(files)), key=lambda i: mtimes[i])
    reversed_times = [0.0] * len(files)
    for i, j in zip(ranked, reversed(ranked)):
        reversed_times[i] = mtimes[j]
    failed = False
    for label, times in [("as deposited", mtimes), ("reversed", reversed_times)]:
        workdir = tempfile.mkdtemp(prefix="deposit_check_")
        build_checkout(workdir, files, times)
        jobs, error = dry_run(workdir)
        print(f"\n== {label} ({workdir})")
        if error:
            print(error)
            failed = True
        else:
            rebuilt = [(j["rule"], o, j["reason"]) for j in jobs for o in j["output"] if o in deposited]
            for rule, output, reason in rebuilt:
                print(f"  REBUILDS DEPOSITED FILE {output} (rule {rule}; {reason})")
            failed |= bool(rebuilt)
            counts = Counter(j["rule"] for j in jobs if j["rule"] != TARGET)
            mem = {}
            for j in jobs:
                mem[j["rule"]] = max(mem.get(j["rule"]) or 0, j["mem_mb"] or 0)
            print(f"  {sum(counts.values())} jobs, {len(counts)} rules; rules declaring >= 32 GB:")
            for rule in sorted(r for r in counts if mem[r] >= 32000):
                print(f"    {rule}: {counts[rule]} job(s), mem_mb={mem[rule]}")
            if label == "as deposited":
                with open(os.path.join(workdir, "jobs.tsv"), "w") as handle:
                    handle.write("rule\tjobs\tmem_mb\n")
                    for rule in sorted(counts):
                        handle.write(f"{rule}\t{counts[rule]}\t{mem[rule] or ''}\n")
        if not args.keep:
            shutil.rmtree(workdir)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
