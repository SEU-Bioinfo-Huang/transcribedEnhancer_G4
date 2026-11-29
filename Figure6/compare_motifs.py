from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import PerfectSeparationError


MIN_ARM = 20
MIN_OUTCOME = 10
MAX_ABS_BETA = 20.0
MAX_BETA_SE = 10.0
LOG2 = np.log(2.0)
Z_975 = 1.959963984540054
BASE_MODEL = "binomial_logit; GC + GC_squared + CpG; cluster_robust(locus_id)"
FREQUENCY_COLUMNS = [
    "group_id", "cell", "peak_type", "strand_group", "g4_group", "motif_id",
    "motif_label", "n_tss", "n_hit", "percent_hit",
]
DIFFERENTIAL_COLUMNS = [
    "contrast_id", "cell", "peak_type", "strand_group", "case_group",
    "control_group", "motif_id", "motif_label", "n_case", "n_control",
    "n_case_hit", "n_control_hit", "n_case_loci", "n_control_loci", "n_loci",
    "case_percent", "control_percent", "log2_odds_ratio", "ci_low", "ci_high",
    "p_value", "q_value", "q_value_global", "status", "model",
    "effective_covariates", "iterations", "diagnostic",
]


def require_columns(frame: pd.DataFrame, required: set[str], name: str) -> None:
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"{name}: missing columns: {', '.join(sorted(missing))}")


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """BH adjustment over finite, estimable tests only; preserve missing values."""
    p = np.asarray(p, dtype=float)
    result = np.full(len(p), np.nan)
    valid = np.flatnonzero(np.isfinite(p))
    if not len(valid):
        return result
    if np.any((p[valid] < 0) | (p[valid] > 1)):
        raise ValueError("P-values must lie in [0, 1].")
    order = np.argsort(p[valid], kind="stable")
    sorted_indices = valid[order]
    adjusted = p[sorted_indices] * len(valid) / np.arange(1, len(valid) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result[sorted_indices] = np.minimum(adjusted, 1.0)
    return result


def read_inputs(root: Path, study: str):
    shared = root / "0shared"
    metadata = pd.read_csv(shared / "tss_metadata.tsv", sep="\t", dtype={
        "seq_id": str, "cell": str, "peak_type": str, "strand": str,
        "relative_status": str, "locus_id": str,
    })
    required = {"seq_id", "cell", "peak_type", "strand", "relative_status",
                "gc_fraction", "cpg_fraction", "locus_id", "valid"}
    require_columns(metadata, required, "tss_metadata.tsv")
    if metadata.seq_id.duplicated().any() or metadata.seq_id.isna().any():
        raise ValueError("Metadata seq_id must be nonmissing and globally unique.")
    valid = pd.to_numeric(metadata.valid, errors="raise")
    if not valid.isin([0, 1]).all():
        raise ValueError("Metadata valid must contain only 0 or 1.")
    metadata = metadata.loc[valid.eq(1)].copy()
    for column in ("gc_fraction", "cpg_fraction"):
        metadata[column] = pd.to_numeric(metadata[column], errors="raise")
        if not np.isfinite(metadata[column]).all() or not metadata[column].between(0, 1).all():
            raise ValueError(f"Valid TSSs contain invalid {column} values.")
    if metadata.locus_id.isna().any() or metadata.locus_id.eq("").any():
        raise ValueError("Every valid TSS must have a locus_id for robust inference.")
    if not metadata.strand.isin(["plus", "minus"]).all():
        raise ValueError("Metadata strand must be plus or minus.")
    if not metadata.relative_status.isin(["same_only", "opposite_only", "both", "none"]).all():
        raise ValueError("Unexpected G4 classification in metadata.")
    groups = pd.read_csv(shared / "groups.tsv", sep="\t", dtype=str, keep_default_na=False)
    require_columns(groups, {"study", "group_id", "cell", "peak_type", "strand_group",
                             "g4_group", "n_tss", "fasta", "background"}, "groups.tsv")
    groups = groups.loc[groups.study.eq(study)].copy()
    if groups.empty or groups.group_id.duplicated().any():
        raise ValueError(f"{study}: groups must be present and group_id must be unique.")
    return metadata, groups


def select_group(frame: pd.DataFrame, peak_type: str, strand: str, g4: str) -> np.ndarray:
    mask = np.ones(len(frame), dtype=bool)
    if peak_type != "all":
        mask &= frame.peak_type.eq(peak_type).to_numpy()
    if strand != "all":
        if strand not in ("plus", "minus"):
            raise ValueError(f"Unexpected strand group: {strand}")
        mask &= frame.strand.eq(strand).to_numpy()
    if g4 == "G4any":
        mask &= frame.relative_status.ne("none").to_numpy()
    elif g4 != "all":
        if g4 not in ("same_only", "opposite_only", "both", "none"):
            raise ValueError(f"Unexpected G4 group: {g4}")
        mask &= frame.relative_status.eq(g4).to_numpy()
    return mask


def load_presence(root: Path, cell: str, metadata: pd.DataFrame):
    path = root / "0shared" / f"{cell}_motif_presence.npz"
    with np.load(path, allow_pickle=False) as data:
        for key in ("matrix", "seq_ids", "motif_ids", "motif_labels"):
            if key not in data:
                raise ValueError(f"{path}: missing {key}")
        matrix = data["matrix"]
        seq_ids = data["seq_ids"].astype(str)
        motif_ids = data["motif_ids"].astype(str)
        labels = data["motif_labels"].astype(str)
    if matrix.ndim != 2 or matrix.shape != (len(seq_ids), len(motif_ids)):
        raise ValueError(f"{path}: matrix shape does not match sequence/motif arrays.")
    if matrix.dtype != bool:
        if not np.isin(matrix, [0, 1]).all():
            raise ValueError(f"{path}: matrix must contain boolean motif presence.")
        matrix = matrix.astype(bool)
    if len(labels) != len(motif_ids) or len(set(motif_ids)) != len(motif_ids):
        raise ValueError(f"{path}: invalid motif labels or duplicate motif IDs.")
    if len(set(seq_ids)) != len(seq_ids):
        raise ValueError(f"{path}: duplicate sequence IDs.")
    frame = metadata.loc[metadata.cell.eq(cell)].copy()
    positions = pd.Index(seq_ids).get_indexer(frame.seq_id)
    if np.any(positions < 0):
        missing = frame.seq_id.to_numpy()[positions < 0][:5]
        raise ValueError(f"{path}: valid metadata sequences absent from matrix: {missing}")
    return frame.reset_index(drop=True), matrix[positions], motif_ids, labels


def make_design(frame: pd.DataFrame, case: np.ndarray):
    """Drop only constant/exactly redundant nuisance terms, never the group term."""
    values = [np.ones(len(frame)), case.astype(float)]
    names = ["intercept", "group"]
    gc = frame.gc_fraction.to_numpy(dtype=float)
    cpg = frame.cpg_fraction.to_numpy(dtype=float)
    gc_sd = gc.std()
    gc_z = (gc - gc.mean()) / gc_sd if gc_sd > 1e-12 else np.zeros(len(gc))
    for name, column in (("GC_z", gc_z), ("GC_z_squared", gc_z ** 2), ("CpG_z", cpg)):
        sd = column.std()
        if sd <= 1e-12:
            continue
        standardized = (column - column.mean()) / sd
        candidate = np.column_stack(values + [standardized])
        if np.linalg.matrix_rank(candidate, tol=1e-9) < candidate.shape[1]:
            continue
        values.append(standardized)
        names.append(name)
    return np.column_stack(values), names


def contrasts(study: str, frame: pd.DataFrame):
    for strand in ("plus", "minus"):
        if study == "1TSS":
            yield ("bidirectional_vs_unidirectional", strand, "bidirectional", "unidirectional",
                   select_group(frame, "bidirectional", strand, "all"),
                   select_group(frame, "unidirectional", strand, "all"))
        else:
            for peak_type in ("bidirectional", "unidirectional"):
                for case, control in (("G4any", "none"), ("same_only", "none"),
                                      ("opposite_only", "none"), ("both", "none"),
                                      ("same_only", "opposite_only")):
                    yield (peak_type, strand, case, control,
                           select_group(frame, peak_type, strand, case),
                           select_group(frame, peak_type, strand, control))


def fit_contrast(cell, spec, frame, presence, motif_ids, motif_labels):
    peak_type, strand, case_name, control_name, case_mask, control_mask = spec
    if np.any(case_mask & control_mask):
        raise ValueError("Case and control must be disjoint TSS sets.")
    contrast_id = f"{cell}_{peak_type}_{strand}_{case_name}_vs_{control_name}"
    indices = np.flatnonzero(case_mask | control_mask)
    data = frame.iloc[indices].reset_index(drop=True)
    y_all = presence[indices]
    is_case = case_mask[indices]
    n_case, n_control = int(is_case.sum()), int((~is_case).sum())
    n_case_loci = data.loc[is_case, "locus_id"].nunique()
    n_control_loci = data.loc[~is_case, "locus_id"].nunique()
    n_loci = data.locus_id.nunique()
    global_status = "ok"
    design, design_names, locus_groups = None, [], None
    if min(n_case, n_control) < MIN_ARM:
        global_status = "insufficient_n"
    elif n_loci < 2:
        global_status = "insufficient_clusters"
    else:
        design, design_names = make_design(data, is_case)
        if len(data) <= design.shape[1] or n_loci <= design.shape[1]:
            global_status = "insufficient_clusters"
        locus_groups = pd.factorize(data.locus_id, sort=True)[0]
    case_hits = y_all[is_case].sum(axis=0)
    control_hits = y_all[~is_case].sum(axis=0)
    records = []
    for j, (motif_id, motif_label) in enumerate(zip(motif_ids, motif_labels)):
        a, c = int(case_hits[j]), int(control_hits[j])
        record = dict(
            contrast_id=contrast_id, cell=cell, peak_type=peak_type, strand_group=strand,
            case_group=case_name, control_group=control_name, motif_id=motif_id,
            motif_label=motif_label, n_case=n_case, n_control=n_control,
            n_case_hit=a, n_control_hit=c, n_case_loci=n_case_loci,
            n_control_loci=n_control_loci, n_loci=n_loci,
            case_percent=(100.0 * a / n_case if n_case else np.nan),
            control_percent=(100.0 * c / n_control if n_control else np.nan),
            log2_odds_ratio=np.nan, ci_low=np.nan, ci_high=np.nan,
            p_value=np.nan, q_value=np.nan, q_value_global=np.nan,
            status=global_status, model=BASE_MODEL,
            effective_covariates=";".join(design_names[2:]), iterations=np.nan,
            diagnostic="",
        )
        if global_status != "ok":
            records.append(record)
            continue
        n_hit = a + c
        if min(n_hit, n_case + n_control - n_hit) < MIN_OUTCOME:
            record["status"] = "insufficient_outcome_count"
        elif a in (0, n_case) or c in (0, n_control):
            record["status"] = "separation"
            record["diagnostic"] = "At least one arm has only hits or only non-hits."
        else:
            try:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    result = sm.GLM(y_all[:, j].astype(float), design,
                                    family=sm.families.Binomial()).fit(
                        maxiter=100, tol=1e-8, cov_type="cluster",
                        cov_kwds={"groups": locus_groups, "use_correction": True},
                        use_t=False,
                    )
                record["iterations"] = result.fit_history.get("iteration", np.nan)
                warning_text = "; ".join(str(w.message) for w in caught)
                beta, se = float(result.params[1]), float(result.bse[1])
                p_value = float(result.pvalues[1])
                if "separation" in warning_text.lower():
                    record["status"] = "separation"
                elif not result.converged:
                    record["status"] = "nonconverged"
                elif not np.isfinite([beta, se, p_value]).all() or se <= 0:
                    record["status"] = "nonfinite_estimate"
                elif abs(beta) > MAX_ABS_BETA or se > MAX_BETA_SE:
                    record["status"] = "unstable_estimate"
                else:
                    record.update(log2_odds_ratio=beta / LOG2,
                                  ci_low=(beta - Z_975 * se) / LOG2,
                                  ci_high=(beta + Z_975 * se) / LOG2,
                                  p_value=p_value)
                if warning_text:
                    record["diagnostic"] = warning_text[:1000]
            except PerfectSeparationError as exc:
                record["status"] = "separation"
                record["diagnostic"] = str(exc)[:1000]
            except (ValueError, RuntimeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                record["status"] = "model_failed"
                record["diagnostic"] = f"{type(exc).__name__}: {exc}"[:1000]
        records.append(record)
    result_table = pd.DataFrame(records, columns=DIFFERENTIAL_COLUMNS)
    if not result_table.empty:
        result_table["q_value"] = bh_adjust(result_table.p_value.to_numpy())
    print(f"{contrast_id}: case={n_case}, control={n_control}, "
          f"loci={n_loci}; {result_table.status.value_counts().to_dict()}", flush=True)
    return result_table


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, sep="\t", index=False, na_rep="NA", float_format="%.12g")
    temporary.replace(path)


def run(root: Path, study: str) -> None:
    metadata, groups = read_inputs(root, study)
    output = root / study / "5tables"
    output.mkdir(parents=True, exist_ok=True)
    frequencies, differential, group_audit = [], [], []
    database_signature = None
    for cell in sorted(groups.cell.unique()):
        frame, presence, motif_ids, motif_labels = load_presence(root, cell, metadata)
        signature = tuple(zip(motif_ids, motif_labels))
        if database_signature is not None and signature != database_signature:
            raise ValueError("Cell lines must share the same motif database and column order.")
        database_signature = signature
        for group in groups.loc[groups.cell.eq(cell)].itertuples(index=False):
            selected = select_group(frame, group.peak_type, group.strand_group, group.g4_group)
            n_tss = int(selected.sum())
            expected_n = int(group.n_tss)
            if n_tss != expected_n:
                raise ValueError(f"{group.group_id}: groups.tsv n_tss={expected_n}, "
                                 f"but valid metadata selects {n_tss}.")
            n_hit = presence[selected].sum(axis=0)
            frequencies.append(pd.DataFrame(dict(
                group_id=group.group_id, cell=cell, peak_type=group.peak_type,
                strand_group=group.strand_group, g4_group=group.g4_group,
                motif_id=motif_ids, motif_label=motif_labels, n_tss=n_tss,
                n_hit=n_hit, percent_hit=(100.0 * n_hit / n_tss if n_tss else np.full(len(motif_ids), np.nan)),
            ), columns=FREQUENCY_COLUMNS))
            group_audit.append(dict(group_id=group.group_id, cell=cell, n_tss=n_tss,
                                    n_loci=frame.loc[selected, "locus_id"].nunique(),
                                    scope="descriptive_only" if group.strand_group == "all" else "strand_resolved"))
        for spec in contrasts(study, frame):
            differential.append(fit_contrast(cell, spec, frame, presence, motif_ids, motif_labels))
    frequencies_table = pd.concat(frequencies, ignore_index=True)
    differential_table = pd.concat(differential, ignore_index=True)
    differential_table["q_value_global"] = bh_adjust(differential_table.p_value.to_numpy())
    write_tsv(frequencies_table, output / "motif_frequencies.tsv")
    write_tsv(differential_table, output / "motif_differential.tsv")
    write_tsv(pd.DataFrame(group_audit), output / "motif_group_count_audit.tsv")
    status_summary = (differential_table.groupby(["contrast_id", "status"], sort=False)
                      .size().rename("n_motifs").reset_index())
    write_tsv(status_summary, output / "motif_differential_status.tsv")
    methods = dict(
        study=study, input="Shared, fixed-threshold, both-strand motif-presence matrix",
        unit="TSS window; not a biological replicate or an observed TF-binding event",
        pooled_strands="Descriptive frequencies only; no pooled-strand significance tests",
        comparison="Two-sided group coefficient in a binomial logistic GLM",
        covariates="Centered/scaled GC, squared standardized GC, centered/scaled CpG; "
                   "constant or exactly collinear nuisance columns are omitted and recorded",
        uncertainty="Cluster-robust sandwich covariance by connected-window locus_id, "
                    "small-sample covariance correction; normal-Wald 95% CI and P",
        effect="Adjusted log2 odds ratio; ci_low and ci_high are on the same log2 scale",
        positive_effect="Motif presence is more frequent in case than control, conditional on modeled covariates",
        min_tss_per_arm=MIN_ARM, min_total_hits_and_nonhits=MIN_OUTCOME,
        safeguards="Separation, failed convergence, nonfinite estimates, abs(log odds)>20 or "
                   "SE(log odds)>10 are reported without inferential values; no fallback test",
        q_value="Benjamini-Hochberg across estimable motifs within each contrast",
        q_value_global="Supplementary Benjamini-Hochberg across all estimable motifs and contrasts within this study",
        exclusions="valid=0 sequences excluded consistently; empty groups retain rows with NA percentages",
        limitations="Sequence-level observational associations; GC/CpG adjustment does not remove all "
                    "sequence-composition or chromatin confounding. Similar motif models do not uniquely identify TFs.",
        software=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__,
                      statsmodels=sm.__version__),
    )
    methods_path = output / "motif_statistical_methods.json"
    temporary = methods_path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(methods, ensure_ascii=False, indent=2) + "\n")
    temporary.replace(methods_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--study", choices=("1TSS", "2TSSG4"), required=True)
    args = parser.parse_args()
    run(args.root.resolve(), args.study)
