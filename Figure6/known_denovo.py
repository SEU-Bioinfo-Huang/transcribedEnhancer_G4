from __future__ import annotations

from scan_config import load_config
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import threading
import time


SCHEMA_VERSION = "homer-streme-v1"
STOP = threading.Event()
HASH_CACHE = {}
HASH_LOCK = threading.Lock()
STATUS_FIELDS = ["study", "group_id", "cell", "peak_type", "strand_group", "g4_group",
                 "n_tss", "step", "status", "reason", "output", "signature"]
SUMMARY_FIELDS = ["group_id", "cell", "peak_type", "strand_group", "g4_group", "n_tss",
                  "motif_id", "motif_label", "consensus", "target_percent",
                  "background_percent", "log2_enrichment", "log_p", "neglog10_q",
                  "q_value", "target_motif_count", "background_motif_count",
                  "source_table"]


def now():
    return datetime.now(timezone.utc).isoformat()


def setting(config, key, default=None):
    return config.get("paths", {}).get(key, config.get(key, default))


def sha256(path):
    path = Path(path).resolve()
    stat = path.stat()
    key = (str(path), stat.st_size, stat.st_mtime_ns)
    with HASH_LOCK:
        cached = HASH_CACHE.get(key)
    if cached:
        return cached
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    result = digest.hexdigest()
    with HASH_LOCK:
        HASH_CACHE[key] = result
    return result


def write_json(path, data):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(path)


def write_tsv(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def read_groups(root, study):
    with (root / "0shared/groups.tsv").open(newline="") as handle:
        groups = [r for r in csv.DictReader(handle, delimiter="\t") if r["study"] == study]
    seen = set()
    for group in groups:
        gid = group["group_id"]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", gid) or gid in seen:
            raise ValueError(f"Invalid or duplicate group_id: {gid!r}")
        seen.add(gid)
        group["n_tss"] = int(group["n_tss"])
    if not groups:
        raise ValueError(f"No groups for {study} in {root / '0shared/groups.tsv'}")
    return groups


def signature_record(config, group, step, commands):
    keys = ["homer", "homer_db"] if step == "homer" else ["streme", "tomtom", "meme_db"]
    paths = [Path(group["fasta"]), Path(group["background"])]
    paths += [Path(setting(config, key)) for key in keys]
    inputs = [{"path": str(p.resolve()), "sha256": sha256(p), "bytes": p.stat().st_size} for p in paths]
    payload = {"schema": SCHEMA_VERSION, "script_sha256": sha256(__file__),
               "config": config, "group": group, "step": step,
               "canonical_commands": commands, "inputs": inputs}
    payload["signature"] = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    return payload


def run_command(command, workdir, env, label):
    if STOP.is_set():
        raise RuntimeError("Cancelled after another analysis failed")
    record = {"command": command, "shell_command": shlex.join(command),
              "cwd": str(workdir), "started_utc": now()}
    print(f"[{label}] {shlex.join(command)}", flush=True)
    with (workdir / "commands.sh").open("a") as handle:
        handle.write(shlex.join(command) + "\n")
    with (workdir / f"{label}.log").open("w") as logfile:
        process = subprocess.Popen(command, cwd=workdir, env=env, stdout=logfile,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        while process.poll() is None:
            if STOP.wait(0.25):
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                break
        record.update(exit_code=process.returncode, completed_utc=now())
    with (workdir / "command_execution.jsonl").open("a") as handle:
        handle.write(json.dumps(record) + "\n")
    if process.returncode != 0:
        raise RuntimeError(f"{label} exit={process.returncode}; see {workdir / (label + '.log')}")
    if STOP.is_set():
        raise RuntimeError("Cancelled after another analysis failed")


def known_rows(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    required = {"Motif Name", "Consensus", "Log P-value", "% of Target Sequences with Motif",
                "% of Background Sequences with Motif"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"Missing/incomplete HOMER knownResults.txt: {path}")
    for row in rows:
        p = float(row["Log P-value"])
        if not math.isfinite(p) or p > 1e-8:
            raise ValueError(f"Invalid natural-log P in {path}: {p}")
    return rows


def validate_known(output, config):
    rows = known_rows(output / "knownResults.txt")
    with Path(setting(config, "homer_db")).open() as handle:
        expected = sum(line.startswith(">") for line in handle)
    if len(rows) != expected:
        raise ValueError(f"HOMER produced {len(rows)} motifs; expected {expected} from frozen database")
    return rows


def count_meme_motifs(path):
    with Path(path).open() as handle:
        return sum(line.startswith("MOTIF ") for line in handle)


def valid_output(output, config, step):
    if step == "homer":
        validate_known(output, config)
    else:
        streme_file = output / "streme/streme.txt"
        if not streme_file.exists() or "MEME version" not in streme_file.read_text()[:4096]:
            raise ValueError(f"Missing/incomplete STREME output: {streme_file}")
        if count_meme_motifs(streme_file) and not (output / "tomtom/tomtom.tsv").exists():
            raise ValueError(f"Missing Tomtom output under {output}")


def commands_for(config, group, step, output):
    if step == "homer":
        return [[str(setting(config, "homer")), group["fasta"], "fasta", str(output),
                 "-fasta", group["background"], "-nomotif", "-noweight", "-p",
                 str(min(4, max(1, int(setting(config, "threads", 4))))),
                 "-mknown", str(setting(config, "homer_db"))]]
    return [[str(setting(config, "streme")), "--p", group["fasta"], "--n", group["background"],
             "--oc", str(output / "streme"), "--dna", "--order", "1", "--notrim", "--no-pgc",
             "--minw", "6", "--maxw", "15", "--nmotifs", "3", "--hofract", "0.1", "--seed",
             str(setting(config, "seed", 20261126))],
            [str(setting(config, "tomtom")), "-oc", str(output / "tomtom"), "-dist", "pearson",
             "-thresh", "0.1", "-min-overlap", "5", str(output / "streme/streme.txt"),
             str(setting(config, "meme_db"))]]


def run_group(root, study, config, group, step):
    output = root / study / ("3HOMER" if step == "homer" else "4denovo") / group["group_id"]
    status = {**group, "step": step, "output": str(output), "signature": ""}
    minimum = int(setting(config, "min_n_enrichment" if step == "homer" else "min_n_denovo",
                          20 if step == "homer" else 100))
    if step == "denovo" and (group["strand_group"] != "all" or
            group["g4_group"] not in ({"all"} if study == "1TSS" else {"G4any", "none"})):
        return {**status, "status": "skipped", "reason": "Exploratory de novo restricted to pooled-strand primary groups"}
    if group["n_tss"] < minimum:
        return {**status, "status": "skipped", "reason": f"n_tss={group['n_tss']} < minimum={minimum}"}
    for key in ("fasta", "background"):
        if not Path(group[key]).is_file() or not Path(group[key]).stat().st_size:
            raise ValueError(f"Missing/empty {key}: {group[key]}")
    record = signature_record(config, group, step, commands_for(config, group, step, output))
    status["signature"] = record["signature"]
    marker = output / "run_complete.json"
    if marker.exists():
        previous = json.loads(marker.read_text())
        if previous.get("signature") == record["signature"]:
            try:
                valid_output(output, config, step)
            except (ValueError, OSError):
                pass
            else:
                return {**status, "status": "cached", "reason": "Input/configuration signature and output validation passed"}
    output.parent.mkdir(parents=True, exist_ok=True)
    stamp = f"{time.time_ns()}_{os.getpid()}"
    staging = output.with_name(f".{output.name}.running_{stamp}")
    staging.mkdir()
    write_json(staging / "run_signature.json", record)
    env = os.environ.copy()
    homer_parent = str(Path(setting(config, "homer")).resolve().parent)
    env["PATH"] = homer_parent + os.pathsep + env.get("PATH", "")
    env["LC_ALL"] = "C"
    env["PYTHONNOUSERSITE"] = "1"
    actual_commands = commands_for(config, group, step, staging)
    try:
        if step == "homer":
            run_command(actual_commands[0], staging, env, "homer")
        else:
            run_command(actual_commands[0], staging, env, "streme")
            n_motifs = count_meme_motifs(staging / "streme/streme.txt")
            if n_motifs:
                run_command(actual_commands[1], staging, env, "tomtom")
            else:
                write_json(staging / "tomtom_skipped.json", {"reason": "No STREME motifs discovered"})
        valid_output(staging, config, step)
        write_json(staging / "run_complete.json", {**record, "completed_utc": now(), "status": "complete"})
        if output.exists():
            output.rename(output.with_name(f".{output.name}.previous_{stamp}"))
        staging.rename(output)
        return {**status, "status": "complete", "reason": "Validated successful run"}
    except BaseException as exc:
        write_json(staging / "run_failed.json", {"error": str(exc), "time_utc": now(), "signature": record["signature"]})
        failed = staging.with_name(f".{output.name}.failed_{stamp}")
        staging.rename(failed)
        raise RuntimeError(f"Group {group['group_id']} failed; diagnostics {failed}: {exc}") from exc


def bh_log(log_p):
    """Benjamini-Hochberg across all tested motifs, without P-value underflow."""
    n = len(log_p)
    order = sorted(range(n), key=lambda i: log_p[i])
    out = [0.0] * n
    bound = 0.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        bound = min(bound, log_p[idx] + math.log(n / rank))
        out[idx] = bound
    return out


def decimal_probability(log_probability):
    """Scientific notation remains informative even for q < 1e-308."""
    if log_probability >= 0:
        return "1"
    exponent = math.floor(log_probability / math.log(10))
    mantissa = math.exp(log_probability - exponent * math.log(10))
    return f"{mantissa:.8g}e{exponent:+d}"


def percent(value):
    return float(value.rstrip("%"))


def summarize(root, study, config, groups):
    summaries, status = [], []
    minimum = int(setting(config, "min_n_enrichment", 20))
    for group in groups:
        output = root / study / "3HOMER" / group["group_id"]
        base = {**group, "step": "summarize", "output": str(output), "signature": ""}
        if group["n_tss"] < minimum:
            status.append({**base, "status": "skipped", "reason": f"n_tss < {minimum}"})
            continue
        if not (output / "run_complete.json").exists():
            raise ValueError(f"No successful HOMER run for {group['group_id']}; run --step homer first")
        record = signature_record(config, group, "homer", commands_for(config, group, "homer", output))
        completed = json.loads((output / "run_complete.json").read_text())
        if record["signature"] != completed.get("signature"):
            raise ValueError(f"Stale HOMER signature for {group['group_id']}; rerun --step homer")
        rows = validate_known(output, config)
        logs = [float(row["Log P-value"]) for row in rows]
        log_q = bh_log(logs)
        for row, lp, lq in zip(rows, logs, log_q):
            target = percent(row["% of Target Sequences with Motif"])
            background = percent(row["% of Background Sequences with Motif"])
            fold = (math.log2(target / background) if target > 0 and background > 0 else
                    (math.inf if target > 0 else (-math.inf if background > 0 else 0.0)))
            tcol = next(k for k in row if k.startswith("# of Target Sequences with Motif"))
            bcol = next(k for k in row if k.startswith("# of Background Sequences with Motif"))
            name = row["Motif Name"]
            summaries.append({**group, "motif_id": name, "motif_label": name.split("/")[0],
                "consensus": row["Consensus"], "target_percent": target, "background_percent": background,
                "log2_enrichment": fold, "log_p": lp, "neglog10_q": -lq / math.log(10),
                "q_value": decimal_probability(lq), "target_motif_count": row[tcol],
                "background_motif_count": row[bcol], "source_table": str(output / "knownResults.txt")})
        status.append({**base, "status": "complete", "reason": f"All {len(rows)} motifs; BH from natural-log P",
                       "signature": record["signature"]})
    tables = root / study / "5tables"
    write_tsv(tables / "homer_known_enrichment.tsv", summaries, SUMMARY_FIELDS)
    write_tsv(tables / "homer_summary_status.tsv", status, STATUS_FIELDS)
    write_json(tables / "homer_summary_methods.json", {
        "software": "HOMER known motifs; findMotifs.pl FASTA mode -nomotif -noweight",
        "background": "Pre-generated five-copy dinucleotide shuffles of foreground windows",
        "motif_scan": "Both DNA strands; input FASTA oriented relative to TSS transcription",
        "multiple_testing": "BH over all database motifs separately within each group; computed in log space",
        "log_p": "Natural logarithm from HOMER Log P-value (HOMER prints this to 4 significant figures)",
        "q_value": "Scientific notation retained below floating-point underflow; neglog10_q is plot-ready",
        "log2_enrichment": "log2(target percent / background percent); zero frequencies produce explicit infinities",
        "raw_tables": "Unmodified per-group 3HOMER/<group_id>/knownResults.txt, alongside HTML and logos",
        "interpretation": "Sequence motif enrichment is not evidence of actual TF binding or TF-specific activity",
        "created_utc": now()})
    print(f"Summarized {len(summaries)} motif/group results into {tables}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--study", required=True, choices=["1TSS", "2TSSG4"])
    parser.add_argument("--step", required=True, choices=["homer", "denovo", "summarize"])
    args = parser.parse_args()
    root = args.root.resolve()
    config = load_config(root)
    groups = read_groups(root, args.study)
    if args.step == "summarize":
        summarize(root, args.study, config, groups)
        return
    tables = root / args.study / "5tables"
    rows = []
    with ThreadPoolExecutor(max_workers=2) as executor:
        futures = {executor.submit(run_group, root, args.study, config, group, args.step): group for group in groups}
        try:
            for future in as_completed(futures):
                group = futures[future]
                try:
                    result = future.result()
                except BaseException as exc:
                    rows.append({**group, "step": args.step, "status": "failed", "reason": str(exc)})
                    STOP.set()
                    for pending in futures:
                        pending.cancel()
                    raise
                rows.append(result)
                print(f"{args.step}: {result['group_id']}: {result['status']}", flush=True)
                write_tsv(tables / f"{args.step}_run_status.tsv", sorted(rows, key=lambda r: r["group_id"]), STATUS_FIELDS)
        finally:
            write_tsv(tables / f"{args.step}_run_status.tsv", sorted(rows, key=lambda r: r["group_id"]), STATUS_FIELDS)


if __name__ == "__main__":
    main()
