from __future__ import annotations

from scan_config import load_config
import argparse
import csv
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import xml.etree.ElementTree as ET


META = ["study", "group_id", "cell", "peak_type", "strand_group", "g4_group", "n_tss", "n_parent", "n_locus"]
CANDIDATE_FIELDS = META + [
    "motif_id", "motif_label", "consensus", "width", "train_target_n", "train_background_n",
    "holdout_target_n", "holdout_background_n", "train_target_hits", "train_background_hits",
    "holdout_target_hits", "holdout_background_hits", "train_p", "holdout_p", "holdout_E",
    "holdout_log10_p_from_streme", "holdout_log10_E_from_streme", "holdout_significant",
    "significance_flag", "min_holdout_n", "has_Tomtom_match", "n_Tomtom_matches",
    "top_Tomtom_target_id", "top_Tomtom_target_label", "top_Tomtom_match_q",
    "top_Tomtom_match_p", "top_Tomtom_match_E", "streme_html", "tomtom_html", "source_xml"]
MATCH_FIELDS = META + ["motif_id", "target_id", "target_label", "match_p", "match_E", "match_q",
                      "overlap", "optimal_offset", "query_consensus", "target_consensus", "orientation",
                      "source_tsv"]
STATUS_FIELDS = META + ["status", "reason", "n_candidates", "n_Tomtom_matches", "output_dir"]


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    with temp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def write_json(path, value):
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n")
    temp.replace(path)


def read_tsv(path):
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader((line for line in handle if line.strip() and not line.startswith("#")),
                                   delimiter="\t"))


def probability(text):
    try:
        value = Decimal(text)
    except (InvalidOperation, ValueError, TypeError):
        return None
    return value if value.is_finite() and value >= 0 else None


def comparison_key(row):
    def number(key):
        value = probability(row.get(key, ""))
        return value if value is not None else Decimal("Infinity")
    return number("q-value"), number("p-value"), row.get("Target_ID", "")


def motif_labels(path):
    labels = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("MOTIF "):
                fields = line.split(maxsplit=2)
                labels[fields[1]] = fields[2].strip() if len(fields) == 3 else fields[1]
    return labels


def element_count(model, tag):
    element = model.find(tag)
    return int(element.get("count", 0)) if element is not None else 0


def significance(holdout_target_n, holdout_background_n, p_text, e_text, minimum=20, alpha="0.05"):
    if min(holdout_target_n, holdout_background_n) < minimum:
        return "", "insufficient_holdout_n"
    p_value, e_value = probability(p_text), probability(e_text)
    if p_value is None or e_value is None:
        return "", "holdout_statistics_unavailable"
    if e_value <= Decimal(alpha):
        return "true", "exploratory_holdout_E_le_0.05"
    return "false", "not_holdout_significant"


def summarize_group(output, group, labels, minimum=20):
    """Read one complete, nonhidden group; never filter by candidate significance."""
    xml_path = output / "streme/streme.xml"
    tree = ET.parse(xml_path).getroot()
    model = tree.find("model")
    if model is None:
        raise ValueError(f"Missing STREME model metadata: {xml_path}")
    numbers = {
        "train_target_n": element_count(model, "train_positives"),
        "train_background_n": element_count(model, "train_negatives"),
        "holdout_target_n": element_count(model, "test_positives"),
        "holdout_background_n": element_count(model, "test_negatives")}
    source_tsv = output / "tomtom/tomtom.tsv"
    tomtom = read_tsv(source_tsv)
    matches = []
    by_query = {}
    for row in tomtom:
        if "Query_ID" not in row or "Target_ID" not in row:
            raise ValueError(f"Unexpected Tomtom columns: {source_tsv}")
        by_query.setdefault(row["Query_ID"], []).append(row)
        target = row["Target_ID"]
        matches.append({**group, "motif_id": row["Query_ID"], "target_id": target,
            "target_label": labels.get(target, target), "match_p": row.get("p-value", ""),
            "match_E": row.get("E-value", ""), "match_q": row.get("q-value", ""),
            "overlap": row.get("Overlap", ""), "optimal_offset": row.get("Optimal_offset", ""),
            "query_consensus": row.get("Query_consensus", ""), "target_consensus": row.get("Target_consensus", ""),
            "orientation": row.get("Orientation", ""), "source_tsv": str(source_tsv)})
    candidates = []
    for element in tree.findall("motifs/motif"):
        motif = element.attrib
        motif_id = motif["id"]
        hit_list = sorted(by_query.get(motif_id, []), key=comparison_key)
        top = hit_list[0] if hit_list else {}
        sig, flag = significance(numbers["holdout_target_n"], numbers["holdout_background_n"],
                                 motif.get("test_pvalue", ""), motif.get("test_evalue", ""), minimum)
        consensus = motif_id.split("-", 1)[-1]
        candidates.append({**group, **numbers, "motif_id": motif_id, "motif_label": motif.get("alt", motif_id),
            "consensus": consensus, "width": motif["width"],
            "train_target_hits": motif.get("train_pos_count", ""),
            "train_background_hits": motif.get("train_neg_count", ""),
            "holdout_target_hits": motif.get("test_pos_count", ""),
            "holdout_background_hits": motif.get("test_neg_count", ""),
            "train_p": motif.get("train_pvalue", ""), "holdout_p": motif.get("test_pvalue", ""),
            "holdout_E": motif.get("test_evalue", ""),
            "holdout_log10_p_from_streme": motif.get("test_log_pvalue", ""),
            "holdout_log10_E_from_streme": motif.get("test_log_evalue", ""),
            "holdout_significant": sig, "significance_flag": flag, "min_holdout_n": minimum,
            "has_Tomtom_match": "true" if hit_list else "false", "n_Tomtom_matches": len(hit_list),
            "top_Tomtom_target_id": top.get("Target_ID", ""),
            "top_Tomtom_target_label": labels.get(top.get("Target_ID", ""), top.get("Target_ID", "")),
            "top_Tomtom_match_q": top.get("q-value", ""), "top_Tomtom_match_p": top.get("p-value", ""),
            "top_Tomtom_match_E": top.get("E-value", ""),
            "streme_html": str(output / "streme/streme.html"), "tomtom_html": str(output / "tomtom/tomtom.html"),
            "source_xml": str(xml_path)})
    return candidates, matches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--study", choices=["1TSS", "2TSSG4"], required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    config = load_config(root)
    minimum = int(config.get("min_holdout_n", 20))
    if minimum < 1:
        raise ValueError("min_holdout_n must be positive")
    paths = config.get("paths", config)
    labels = motif_labels(Path(paths["meme_db"]))
    groups = {row["group_id"]: row for row in read_tsv(root / "0shared/groups.tsv") if row["study"] == args.study}
    if not groups:
        raise ValueError(f"No group metadata for {args.study}")
    results_dir = root / args.study / "4denovo"
    for output in sorted(results_dir.iterdir()) if results_dir.exists() else []:
        if not output.is_dir() or output.name.startswith(".") or output.name in groups:
            continue
        marker = output / "run_complete.json"
        if marker.exists():
            groups[output.name] = json.loads(marker.read_text()).get("group", {"group_id": output.name, "study": args.study})
    existing_status = {row["group_id"]: row for row in read_tsv(root / args.study / "5tables/denovo_run_status.tsv")}
    candidates, matches, statuses = [], [], []
    for gid, group in sorted(groups.items()):
        output = results_dir / gid
        marker = output / "run_complete.json"
        if gid.startswith("."):
            continue
        if not marker.exists():
            old = existing_status.get(gid, {})
            statuses.append({**group, "status": old.get("status", "no_completed_output"),
                "reason": old.get("reason", "No completed nonhidden result; not interpreted as analysis failure"),
                "n_candidates": "", "n_Tomtom_matches": "", "output_dir": str(output)})
            continue
        completed = json.loads(marker.read_text())
        if completed.get("status") != "complete":
            statuses.append({**group, "status": "no_completed_output", "reason": "Completion marker does not declare complete",
                             "output_dir": str(output)})
            continue
        if not (output / "streme/streme.xml").exists():
            statuses.append({**group, "status": "completed_xml_unavailable", "reason": "Native XML missing; cannot report holdout evidence",
                             "output_dir": str(output)})
            continue
        run_group = completed.get("group", group)
        rows, alignments = summarize_group(output, run_group, labels, minimum)
        candidates.extend(rows)
        matches.extend(alignments)
        statuses.append({**run_group, "status": "complete" if rows else "complete_no_candidates",
            "reason": "All native candidates retained; no significance filtering", "n_candidates": len(rows),
            "n_Tomtom_matches": len(alignments), "output_dir": str(output)})
    table_dir = root / args.study / "5tables"
    write_tsv(table_dir / "denovo_candidates.tsv", candidates, CANDIDATE_FIELDS)
    write_tsv(table_dir / "denovo_Tomtom_matches.tsv", matches, MATCH_FIELDS)
    write_tsv(table_dir / "denovo_summary_status.tsv", statuses, STATUS_FIELDS)
    write_json(table_dir / "denovo_summary_methods.json", {
        "software": "STREME 5.5.4 followed by Tomtom against frozen JASPAR2022 vertebrate PWMs",
        "candidate_generation": "--nmotifs 3 forces up to three candidates and overrides the stopping significance threshold; all are retained",
        "background": "Five dinucleotide-preserving shuffles per oriented TSS window; order-1 sequence background model",
        "holdout": "Native STREME sequence-random 10% holdout, read from train/test counts in XML; later whole-data rescan does not replace these counts",
        "significance_flag": f"Exploratory holdout E <= 0.05 only if each holdout class contains >= {minimum} sequences; otherwise not declared",
        "minimum_holdout_policy": "The minimum is a conservative reporting filter, not a claim of adequate statistical power or independent replicates",
        "statistical_units": "Sequence windows; bidirectional parent peaks can contribute two overlapping windows",
        "dependence": "Holdout is not blocked by parent peak, overlapping genomic locus, or original-window/shuffled-copy family. Related windows may cross train/test; heldout values remain exploratory",
        "multiple_testing": "Native STREME holdout E values are distinct from BH q values and are not adjusted across all study groups here",
        "Tomtom": "All reported motif matrix similarity matches are saved separately. Match q is not a sequence enrichment q value or evidence of binding",
        "top_Tomtom": "Smallest native match q, then match p, then target ID. Multiple homologous TF matches can remain ambiguous",
        "probability_encoding": "Original scientific notation preserved; Decimal comparison prevents floating-point underflow. STREME XML test_log_pvalue/test_log_evalue are base-10 logs",
        "negative_results": "Nonsignificant candidates and empty match sets are retained; absence of a completed result is not automatically called failure",
        "created_utc": datetime.now(timezone.utc).isoformat()})
    print(f"{args.study}: {len(candidates)} de novo candidates, {len(matches)} Tomtom matches; tables: {table_dir}")


if __name__ == "__main__":
    main()
