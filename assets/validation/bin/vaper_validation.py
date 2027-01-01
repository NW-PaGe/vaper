#!/usr/bin/env python3

# vaper_validation.py
# Steps of the VAPER validation workflow (see ../README.md):
#   plan    choose the VAPER assembly for each truth row and group the samples of each id
#   report  judge every comparison and write the result tables
# The sequences themselves are aligned and compared by ../validate.py.

import argparse
import csv
import itertools
import json
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

SAMPLE_COLUMNS = ["sample", "id", "run", "replicate"]
TRUTH_COLUMNS = ["id", "species", "taxon", "segment", "assembly"]
SUMMARY_COLUMNS = ["id", "species", "reference", "assembly_qc", "assembly_genome_fraction", "assembly_read_depth"]

CORRECT, INCORRECT, NOT_EVALUATED = "correct", "incorrect", "not_evaluated"
SPECIES_ONLY = "species_only"  # the truth row has no assembly, so only the species is judged


# --------------------------
# Helpers
# --------------------------

def read_csv(path, columns):
    """Rows of a CSV file with surrounding spaces removed; stops if a column is missing."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, skipinitialspace=True)
        reader.fieldnames = [(name or "").strip() for name in reader.fieldnames or []]
        missing = [name for name in columns if name not in reader.fieldnames]
        if missing:
            sys.exit(f"Error: {Path(path).name} has no column {', '.join(missing)}")
        rows = [{name: (row.get(name) or "").strip() for name in columns} for row in reader]
    return [row for row in rows if any(row.values())]


def write_csv(path, columns, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def split_species(text):
    return [name.strip() for name in text.split(";") if name.strip()]


def shared_species(first, second):
    """Species in both semicolon-separated lists, ignoring case."""
    other = {name.casefold() for name in split_species(second)}
    return [name for name in split_species(first) if name.casefold() in other]


def reference_key(taxon, segment):
    """Comparable form of a taxon and segment. VAPER replaces special characters in names with '_'."""
    return tuple(re.sub(r"[^A-Za-z0-9._-]+", "_", part).casefold() for part in (taxon, segment))


def parse_reference(name):
    """(taxon, segment) key of a reference named <taxon>-<segment>-<variant>, or None."""
    parts = name.rsplit("-", 2)
    return reference_key(parts[0], parts[1]) if len(parts) == 3 and all(parts) else None


def number(text):
    try:
        return float(text)
    except ValueError:
        return 0.0


# --------------------------
# Plan
# --------------------------

def load_samples(path):
    samples = read_csv(path, SAMPLE_COLUMNS)
    if not samples:
        sys.exit("Error: the samplesheet has no samples")
    for row in samples:
        if not row["sample"] or not row["id"]:
            sys.exit(f"Error: every samplesheet row needs a sample and an id: {row}")
    repeated = [name for name, n in Counter(row["sample"] for row in samples).items() if n > 1]
    if repeated:
        sys.exit(f"Error: sample names must be unique in the samplesheet: {', '.join(repeated)}")
    return samples


def load_truth(path):
    """Truth rows by id. Each row gets a label that is unique within its id."""
    truth = defaultdict(list)
    seen = set()
    for row in read_csv(path, TRUTH_COLUMNS):
        blank = [name for name in TRUTH_COLUMNS if name != "assembly" and not row[name]]
        if blank:
            sys.exit(f"Error: truth row without {', '.join(blank)}: {row}")
        if tuple(row.values()) in seen:
            sys.exit(f"Error: repeated truth row: {row}")
        seen.add(tuple(row.values()))

        # Two viruses of the same taxon in one sample need separate labels
        row["label"] = "-".join(reference_key_text(row))
        n = sum(other["label"].split("~")[0] == row["label"] for other in truth[row["id"]])
        if n:
            row["label"] += f"~{n + 1}"
        truth[row["id"]].append(row)
    if not truth:
        sys.exit("Error: the truth CSV has no rows")
    return truth


def reference_key_text(row):
    return [re.sub(r"[^A-Za-z0-9._]+", "_", row[name]) for name in ("taxon", "segment")]


def load_assemblies(list_path, summary_path, samples):
    """
    VAPER's assemblies by sample: file name, reference, species and QC.
    Returns these and the set of samples that VAPER has any result for.
    """
    summary = {}
    processed = set()
    for row in read_csv(summary_path, SUMMARY_COLUMNS):
        summary[(row["id"], row["reference"])] = row
        processed.add(row["id"])

    # A sample name can start with another one plus '_', so the longest match is used
    names = sorted((row["sample"] for row in samples), key=len, reverse=True)
    assemblies = defaultdict(list)
    for filename in Path(list_path).read_text().split("\n"):
        filename = filename.strip()
        if not filename:
            continue
        sample = next((name for name in names if filename.startswith(name + "_")), None)
        if sample is None:
            continue
        reference = filename[len(sample) + 1:].removesuffix(".fa.gz")
        row = summary.get((sample, reference), {})
        processed.add(sample)
        assemblies[sample].append({
            "file": filename,
            "reference": reference,
            "key": parse_reference(reference),
            "species": row.get("species", ""),
            "qc": row.get("assembly_qc", ""),
            "genome_fraction": row.get("assembly_genome_fraction", ""),
            "read_depth": row.get("assembly_read_depth", ""),
        })
    return assemblies, processed


def choose_assembly(candidates, species):
    """
    The assembly to compare when a sample has several for one taxon and segment: a matching species,
    then the most complete, then the deepest. Identity to the truth is never considered.
    """
    return min(candidates, key=lambda a: (
        not shared_species(a["species"], species),
        -number(a["genome_fraction"]),
        -number(a["read_depth"]),
        a["reference"],
    ))


def check_runs(samples, assemblies, processed, ntc_pattern):
    """
    QC of each run from its no-template controls (NTCs). A run fails if any of its NTCs has an assembly
    that passes VAPER QC. Returns {run: row of run_qc.csv} and the names of the NTC samples.
    """
    try:
        pattern = re.compile(ntc_pattern, re.IGNORECASE)
    except re.error as e:
        sys.exit(f"Error: --ntc_pattern is not a valid regular expression: {e}")
    ntcs = [row for row in samples if pattern.search(row["sample"]) or pattern.search(row["id"])]
    for row in ntcs:
        if not row["run"]:
            sys.exit(f"Error: NTC {row['sample']} needs a run in the samplesheet")

    runs = {}
    for run in dict.fromkeys(row["run"] for row in samples):
        members = [row["sample"] for row in ntcs if row["run"] == run]
        passing = [f"{name}: {a['reference']}" for name in members for a in assemblies[name] if a["qc"] == "PASS"]
        absent = [name for name in members if name not in processed]
        if passing:
            status, note = "FAIL", "NTC has an assembly that passes VAPER QC"
        elif not members:
            status, note = "NO_NTC", "no NTC in the samplesheet for this run"
        elif absent:
            status, note = "PASS", f"no VAPER results for {'; '.join(absent)}"
        else:
            status, note = "PASS", ""
        runs[run] = {
            "run": run, "run_qc": status, "ntc_samples": "; ".join(members),
            "ntc_passing_assemblies": "; ".join(passing),
            "samples": sum(row["run"] == run for row in samples) - len(members), "note": note,
        }
    return runs, {row["sample"] for row in ntcs}


def plan(args):
    samples = load_samples(args.samplesheet)
    truth = load_truth(args.truth)
    assemblies, processed = load_assemblies(args.assemblies, args.summary, samples)

    if not any(row["sample"] in processed for row in samples):
        sys.exit("Error: VAPER has no results for any sample in the samplesheet")

    # Samples and ids left out of the validation, and assemblies that no truth row asks for
    not_compared, additional = [], []

    runs, ntcs = check_runs(samples, assemblies, processed, args.ntc_pattern)

    def add_additional(member, assembly, reason):
        if assembly["qc"] == "PASS":
            additional.append({**member, **assembly, "run_qc": runs[member["run"]]["run_qc"], "reason": reason})

    # A sample without any VAPER results stays in: its expected assemblies were not recovered
    by_id = defaultdict(list)
    for row in samples:
        if row["id"] in truth and row["sample"] not in ntcs:
            by_id[row["id"]].append(row)
        else:
            reason = "NTC, used only for run QC" if row["sample"] in ntcs else "id is not in the truth CSV"
            not_compared.append({**row, "reason": reason})
            for a in assemblies[row["sample"]]:
                add_additional(row, a, reason)
    for id_ in truth:
        if not any(row["id"] == id_ for row in samples):
            not_compared.append({"id": id_, "reason": "id is not in the samplesheet"})

    targets, groups = [], []
    used = defaultdict(set)
    for id_, members in by_id.items():
        rows, files = [], []

        def add(label, source, name, is_truth):
            files.append({"name": name, "truth": is_truth})
            path = f"assemblies/{len(files)}/{name.rsplit('/', 1)[-1]}"
            rows.append(f"{id_},{label},{source},{path}")

        for entry in truth[id_]:
            key = reference_key(entry["taxon"], entry["segment"])
            results = []
            for member in members:
                free = [a for a in assemblies[member["sample"]]
                        if a["key"] == key and a["file"] not in used[member["sample"]]]
                passing = [a for a in free if a["qc"] == "PASS"]
                excluded = ""
                if runs[member["run"]]["run_qc"] == "FAIL":
                    excluded = "run failed: NTC has a passing assembly"
                elif free and not passing:
                    excluded = "assembly fails VAPER QC"
                chosen = choose_assembly(passing, entry["species"]) if passing and not excluded else None
                if chosen:
                    used[member["sample"]].add(chosen["file"])
                results.append({
                    **member,
                    "assembly": chosen,
                    "processed": member["sample"] in processed,
                    # Failing QC counts against recovery, but the species and sequence are not judged
                    "excluded": excluded,
                })
            targets.append({**entry, "results": results})

            present = [r for r in results if r["assembly"]]
            if len(present) + bool(entry["assembly"]) >= 2 and present:
                if entry["assembly"]:
                    add(entry["label"], "truth", entry["assembly"], True)
                for r in present:
                    add(entry["label"], r["sample"], r["assembly"]["file"], False)
        if rows:
            groups.append({"id": id_, "rows": rows, "files": files})

        for member in members:
            keys = {reference_key(t["taxon"], t["segment"]) for t in truth[id_]}
            for a in assemblies[member["sample"]]:
                if a["file"] in used[member["sample"]]:
                    continue
                if a["key"] in keys and runs[member["run"]]["run_qc"] == "FAIL":
                    continue  # expected, and already reported as missing because the run failed
                elif a["key"] is None:
                    reason = "reference is not named <taxon>-<segment>-<variant>"
                elif a["key"] in keys:
                    reason = "another assembly of this taxon and segment was used"
                else:
                    reason = "taxon and segment are not in the truth CSV for this id"
                add_additional(member, a, reason)

    if not targets:
        sys.exit("Error: nothing to compare. No sample has an id in the truth CSV.")

    with open("plan.json", "w", encoding="utf-8") as f:
        json.dump({"targets": targets, "groups": groups,
                   "not_compared": not_compared, "additional": additional,
                   "runs": list(runs.values())}, f, indent=1)


# --------------------------
# Report
# --------------------------

def load_metrics(directory):
    """validate.py's rows, and the same rows by (id, label, {source, source})."""
    rows, columns = [], []
    for path in sorted(Path(directory).glob("*/*.csv"), key=lambda p: int(p.parent.name)):
        with open(path, newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            columns += [name for name in reader.fieldnames if name not in columns]
            rows += list(reader)
    rows.sort(key=lambda r: (r["sample"], r["segment"], r["seq1"], r["seq2"]))
    index = {(r["sample"], r["segment"], frozenset((r["seq1"], r["seq2"]))): r for r in rows}
    return rows, columns, index


def judge_assembly(row, score, args):
    """Result columns for one pair of sequences, from validate.py's metrics."""
    if row is None:
        sys.exit("Error: validate.py reported no metrics for a planned comparison")
    bases = int(row["valid"]) - int(row["ins"]) - int(row["del"])
    # The truth's length for accuracy, the longer replicate's for precision
    sides = {row["seq1"]: int(row["length_s1"]), row["seq2"]: int(row["length_s2"])}
    length = sides["truth"] if "truth" in sides else max(sides.values())
    compared = bases / length if length else 0.0

    out = {
        "fraction_compared": f"{compared:.4f}",
        "substitutions": row["sub"],
        "mixed_sites": row["match_iupac"],
        "internal_indels": int(row["ins_internal"]) + int(row["del_internal"]),
        "terminal_indels": int(row["ins_terminal"]) + int(row["del_terminal"]),
    }
    if bases == 0:
        return {**out, "assembly_result": INCORRECT, "assembly_reason": "no comparable positions"}

    identity = float(row[score])
    out["identity"] = f"{identity:.6f}"
    if identity < args.min_identity:
        return {**out, "assembly_result": INCORRECT, "assembly_reason": f"identity < {args.min_identity:g}"}
    if compared < args.min_compared:
        return {**out, "assembly_result": INCORRECT, "assembly_reason": f"fraction compared < {args.min_compared:g}"}
    return {**out, "assembly_result": CORRECT}


def accuracy_row(target, result, index, args):
    a = result["assembly"]
    missing = None
    if a is None:
        missing = result["excluded"] or ("no VAPER assembly" if result["processed"] else "no VAPER results for this sample")
    row = {
        **{name: target[name] for name in ("id", "taxon", "segment")},
        **{name: result[name] for name in ("sample", "run", "replicate")},
        "truth_species": target["species"],
        "truth_assembly": target["assembly"],
        "recovery_result": INCORRECT if missing else CORRECT,
        "recovery_reason": missing or "",
    }
    if a is None:
        outcome = NOT_EVALUATED if result["excluded"] else INCORRECT
        row.update(species_result=outcome, species_reason=missing, assembly_result=outcome, assembly_reason=missing)
        if not target["assembly"]:
            row.update(assembly_result=SPECIES_ONLY, assembly_reason="")
        return row

    row.update(vaper_species=a["species"], vaper_reference=a["reference"])
    if shared_species(a["species"], target["species"]):
        row["species_result"] = CORRECT
    else:
        row["species_result"] = INCORRECT
        row["species_reason"] = "species not in the truth list" if a["species"] else "VAPER reported no species"

    if not target["assembly"]:
        row["assembly_result"] = SPECIES_ONLY
    else:
        metrics = index.get((target["id"], target["label"], frozenset(("truth", result["sample"]))))
        row.update(judge_assembly(metrics, "accuracy", args))
    return row


def precision_row(target, first, second, index, args):
    a, b = first["assembly"], second["assembly"]
    row = {
        **{name: target[name] for name in ("id", "taxon", "segment")},
        "sample_a": first["sample"], "sample_b": second["sample"],
        "run_a": first["run"], "run_b": second["run"],
        "replicate_a": first["replicate"], "replicate_b": second["replicate"],
        **{f"{column}_{side}": (x or {}).get(name, "")
           for side, x in (("a", a), ("b", b))
           for column, name in (("species", "species"), ("reference", "reference"))},
    }
    if a and b:
        if shared_species(a["species"], b["species"]):
            row["species_result"] = CORRECT
        else:
            row.update(species_result=INCORRECT, species_reason="no species in common")
        metrics = index.get((target["id"], target["label"], frozenset((first["sample"], second["sample"]))))
        row.update(judge_assembly(metrics, "precision", args))
        return row

    if first["excluded"] or second["excluded"]:
        outcome, reason = NOT_EVALUATED, first["excluded"] or second["excluded"]
    elif a or b:
        outcome, reason = INCORRECT, "only one replicate has an assembly"
    else:
        outcome, reason = NOT_EVALUATED, "neither replicate has an assembly"
    row.update(species_result=outcome, species_reason=reason, assembly_result=outcome, assembly_reason=reason)
    return row


def summarize(component, rows, metrics, sample_columns, args):
    out = []
    for metric in metrics:
        counts = Counter(row[f"{metric}_result"] for row in rows)
        evaluated = [row for row in rows if row[f"{metric}_result"] in (CORRECT, INCORRECT)]
        out.append({
            "component": component,
            "metric": metric,
            "correct": counts[CORRECT],
            "comparisons": len(evaluated),
            "percent_correct": f"{100 * counts[CORRECT] / len(evaluated):.2f}" if evaluated else "",
            "samples": len({row[column] for row in evaluated for column in sample_columns}),
            "not_evaluated": counts[NOT_EVALUATED],
            "species_only": counts[SPECIES_ONLY],
            "min_identity": f"{args.min_identity:g}" if metric == "assembly" else "",
        })
    return out


def report(args):
    with open(args.plan, encoding="utf-8") as f:
        data = json.load(f)
    metrics, metric_columns, index = load_metrics(args.metrics_dir)

    accuracy, precision = [], []
    for target in data["targets"]:
        accuracy += [accuracy_row(target, result, index, args) for result in target["results"]]
        precision += [precision_row(target, a, b, index, args)
                      for a, b in itertools.combinations(target["results"], 2)]
    summary = summarize("accuracy", accuracy, ["recovery", "species", "assembly"], ["sample"], args) \
        + summarize("precision", precision, ["species", "assembly"], ["sample_a", "sample_b"], args)

    sequence_columns = ["assembly_result", "assembly_reason", "identity", "fraction_compared",
                        "substitutions", "mixed_sites", "internal_indels", "terminal_indels"]
    os.makedirs(args.outdir, exist_ok=True)
    out = Path(args.outdir)
    write_csv(out / "validation_summary.csv", list(summary[0]), summary)
    write_csv(out / "accuracy_results.csv", [
        "id", "sample", "run", "replicate", "taxon", "segment",
        "recovery_result", "species_result", "species_reason", "truth_species", "vaper_species",
        *sequence_columns, "truth_assembly", "vaper_reference"], accuracy)
    write_csv(out / "precision_results.csv", [
        "id", "sample_a", "sample_b", "run_a", "run_b", "replicate_a", "replicate_b", "taxon", "segment",
        "species_result", "species_reason", "species_a", "species_b",
        *sequence_columns, "reference_a", "reference_b"], precision)
    missing = [{**row, "reason": row["recovery_reason"]} for row in accuracy if row["recovery_result"] == INCORRECT]
    write_csv(out / "missing_assemblies.csv", [
        "id", "sample", "run", "replicate", "taxon", "segment", "truth_species", "truth_assembly", "reason"], missing)
    write_csv(out / "additional_assemblies.csv", [
        "id", "sample", "run", "run_qc", "replicate", "reference", "species", "genome_fraction", "read_depth",
        "reason"], data["additional"])
    write_csv(out / "run_qc.csv", list(data["runs"][0]), data["runs"])
    write_csv(out / "not_compared.csv", ["id", "sample", "run", "replicate", "reason"], data["not_compared"])
    if metrics:
        write_csv(out / "all_metrics.csv", metric_columns, metrics)

    print(f"{'':<22}{'correct':>12}{'percent':>10}{'not evaluated':>16}{'species only':>15}")
    for row in summary:
        counts = f"{row['correct']}/{row['comparisons']}"
        print(f"{row['component'] + ' ' + row['metric']:<22}{counts:>12}{row['percent_correct'] or '-':>10}"
              f"{row['not_evaluated']:>16}{row['species_only']:>15}")

    flagged = [run for run in data["runs"] if run["run_qc"] != "PASS" or run["note"]]
    if flagged:
        print("\nRun QC:")
    for run in flagged:
        found = f" ({run['ntc_passing_assemblies']})" if run["ntc_passing_assemblies"] else ""
        print(f"  {run['run'] or '(blank)'}  {run['run_qc']}: {run['note']}{found}")

    if missing:
        print("\nNot recovered:")
    for row in missing:
        print(f"  {row['sample']}  {row['taxon']}-{row['segment']}: {row['reason']}")

    # Missing assemblies are already listed above
    wrong = [(row, name) for row in accuracy + precision for name in ("species", "assembly")
             if row[f"{name}_result"] == INCORRECT and row.get("recovery_result") != INCORRECT]
    if wrong:
        print("\nIncorrect:")
    for row, name in wrong:
        who = row.get("sample") or f"{row['sample_a']} vs {row['sample_b']}"
        detail = f" ({row['identity']})" if name == "assembly" and row.get("identity") else ""
        print(f"  {who}  {row['taxon']}-{row['segment']}  {name}: {row[name + '_reason']}{detail}")

    if data["additional"]:
        print(f"\n{len(data['additional'])} additional assemblies, not counted above: see additional_assemblies.csv")


# --------------------------
# Main
# --------------------------

def main():
    parser = argparse.ArgumentParser(description="Steps of the VAPER validation workflow.")
    steps = parser.add_subparsers(dest="step", required=True)

    p = steps.add_parser("plan", help="Choose what is compared; writes plan.json")
    p.add_argument("--samplesheet", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--summary", required=True, help="VAPER-summary.csv")
    p.add_argument("--assemblies", required=True, help="Text file with one VAPER assembly file name per line")
    p.add_argument("--ntc-pattern", required=True, help="Regular expression that finds NTCs by sample or id")
    p.set_defaults(run=plan)

    p = steps.add_parser("report", help="Judge the comparisons and write the result tables")
    p.add_argument("--plan", required=True)
    p.add_argument("--metrics-dir", required=True, help="Directory with <n>/<validate.py metrics>.csv")
    p.add_argument("--min-identity", type=float, required=True)
    p.add_argument("--min-compared", type=float, required=True)
    p.add_argument("--outdir", required=True)
    p.set_defaults(run=report)

    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
