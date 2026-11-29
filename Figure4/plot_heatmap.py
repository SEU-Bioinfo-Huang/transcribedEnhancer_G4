#!/usr/bin/env python3
"""Plot TSS-oriented signals grouped by transcriptional direction and G4 strand."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

import config as cfg


plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "axes.linewidth": 0.45,
    "axes.labelsize": 7,
    "xtick.labelsize": 5.5,
    "ytick.labelsize": 6.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
})


def _assay_title(assay: str) -> str:
    key = assay.lower().replace("_", "").replace("-", "")
    return {"csrnaseq": "csRNA-seq", "csrna": "csRNA-seq", "groseq": "GRO-seq",
            "gro": "GRO-seq", "ssg4seq": "ssG4", "ssg4": "ssG4",
            "polii": "RNAPolII", "rnapolii": "RNAPolII"}.get(key, assay)


def _number(value: float) -> str:
    if value == 0:
        return "0"
    # Configured half-unit limits stay explicit (1.0, 1.5, 2.0), without
    # rounding the underlying limits used by imshow.
    if math.isclose(value * 2, round(value * 2), rel_tol=0, abs_tol=1e-9):
        return f"{value:.1f}"
    if 0.01 <= abs(value) < 1000:
        return f"{value:.2g}"
    return f"{value:.1e}"


def _waterfill_heights(counts: list[int], height_mm: float, minimum_mm: float) -> np.ndarray:
    """Proportional heights except small nonempty groups clamped to a minimum."""
    n = np.asarray(counts, dtype=float)
    if np.any(n <= 0):
        raise ValueError("Visual groups must contain at least one TSS")
    if minimum_mm * len(n) > height_mm:
        raise ValueError("HEATMAP_HEIGHT_MM is too small for MIN_GROUP_HEIGHT_MM")
    result = np.zeros_like(n)
    remaining = np.ones(len(n), dtype=bool)
    budget = float(height_mm)
    while remaining.any():
        proposals = budget * n[remaining] / n[remaining].sum()
        indices = np.flatnonzero(remaining)
        small = proposals < minimum_mm
        if not small.any():
            result[indices] = proposals
            break
        result[indices[small]] = minimum_mm
        remaining[indices[small]] = False
        budget -= minimum_mm * int(small.sum())
    if not np.isclose(result.sum(), height_mm):
        raise AssertionError("Group-height allocation did not conserve total height")
    return result


def _scales(data: np.ndarray, channels: list[dict], cell: str, output_dir: Path) -> dict[str, float]:
    """Use positive finite values to avoid a zero percentile for sparse assays."""
    assays = list(dict.fromkeys(ch["assay"] for ch in channels))
    rows, scales = [], {}
    for assay in assays:
        indices = [j for j, ch in enumerate(channels) if ch["assay"] == assay]
        values = data[:, indices, :]
        finite = values[np.isfinite(values)]
        if finite.size and (finite < 0).any():
            raise ValueError(f"{cell}/{assay}: negative matrix values; check track polarity before plotting")
        positive = finite[finite > 0]
        quantile = cfg.COLOR_QUANTILES.get(assay, cfg.COLOR_QUANTILE)
        if not 0 < quantile <= 1:
            raise ValueError(f"Invalid color quantile for {assay}: {quantile}")
        override = cfg.ZMAX_BY_CELL.get(cell, {}).get(assay, cfg.ZMAX.get(assay))
        if override is not None:
            vmax = float(override)
            rule = "configured_override"
        elif positive.size:
            vmax = float(np.quantile(positive, quantile))
            rule = "quantile_positive_finite_all_TSS_both_channels"
        else:
            vmax, rule = 1.0, "no_positive_signal_display_fallback_1"
        if not math.isfinite(vmax) or vmax <= 0:
            raise ValueError(f"Invalid positive color upper limit for {assay}: {vmax}")
        scales[assay] = vmax
        for j in indices:
            x = data[:, j, :]
            ok = np.isfinite(x)
            n_finite = int(ok.sum())
            rows.append({
                "cell": cell, "assay": assay, "channel_id": channels[j]["id"],
                "relative": channels[j]["relative"], "unit": channels[j]["unit"],
                "scale_min": 0, "scale_max": vmax, "scale_rule": rule,
                "quantile": quantile if override is None else np.nan,
                "n_reference_TSS": data.shape[0], "n_reference_positive_values": int(positive.size),
                "n_finite_channel_values": n_finite, "n_missing_channel_values": int((~ok).sum()),
                "n_saturated_channel_values": int((x[ok] > vmax).sum()),
                "saturated_fraction_of_finite": float((x[ok] > vmax).mean()) if n_finite else np.nan,
            })
    table_dir = output_dir / "4tables"
    table_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(table_dir / f"{cell}_enhancer_TSS_strandG4.color_scales.tsv", sep="\t", index=False)
    return scales


def _display_data(data: np.ndarray, channels: list[dict]) -> tuple[np.ndarray, list[dict]]:
    """Display normalized csRNA same-strand minus opposite-strand signal."""
    if cfg.CSRNA_DISPLAY not in ('signed', 'separate'):
        raise ValueError("CSRNA_DISPLAY must be 'signed' or 'separate'")
    indices = [j for j, ch in enumerate(channels) if _assay_title(ch['assay']) == 'csRNA-seq']
    relative = {channels[j]['relative']: j for j in indices}
    if len(indices) != 2 or set(relative) != {'same', 'opposite'}:
        raise ValueError('csRNA display requires exactly one same and one opposite channel')
    if channels[relative['same']]['unit'] != channels[relative['opposite']]['unit']:
        raise ValueError('csRNA strands must have identical units before combining')
    matrices, display_channels = [], []
    for j, channel in enumerate(channels):
        ch = dict(channel)
        if cfg.CSRNA_DISPLAY == 'signed' and j in indices:
            if j != min(indices):
                continue
            ch.update(id='csRNA-seq_signed', relative='signed',
                      formula='same - opposite',
                      source_channels=[channels[relative[k]]['id'] for k in ('same', 'opposite')])
            matrices.append(data[:, relative['same'], :] - data[:, relative['opposite'], :])
        else:
            matrices.append(data[:, j, :])
        display_channels.append(ch)
    return np.stack(matrices, axis=1), display_channels



def _row_scores(data: np.ndarray, channels: list[dict], offsets: np.ndarray) -> np.ndarray:
    candidates = [i for i, ch in enumerate(channels)
                  if "csrna" in ch["assay"].lower().replace("-", "") and ch["relative"] == "same"]
    if len(candidates) != 1:
        raise ValueError("Exactly one csRNA same-strand channel is required for reproducible row sorting")
    mask = np.abs(offsets) <= cfg.SORT_WINDOW_BP
    if not mask.any():
        raise ValueError("SORT_WINDOW_BP contains no matrix bins")
    x = data[:, candidates[0], :][:, mask]
    # A missing bin keeps the sorting score missing; do not average over an
    # accidentally shorter interval. Missing scores are placed last.
    return np.mean(x, axis=1)



def _plot_one(cell: str, figure_set: str, peak_types: list[str], data: np.ndarray,
              rows: pd.DataFrame, offsets: np.ndarray, channels: list[dict],
              scales: dict[str, float], output_dir: Path) -> list[dict]:
    subset = rows.loc[rows["peak.type"].isin(peak_types)].copy()
    stacked = figure_set == "stacked"
    if stacked and peak_types != ["bidirectional", "unidirectional"]:
        raise ValueError("stacked must contain bidirectional followed by unidirectional")
    # A merged view sorts all peak types together within each G4 category.
    # A stacked view instead retains each single-type view's full row order.
    section_types = [(peak_type, [peak_type]) for peak_type in peak_types] if stacked else [(figure_set, peak_types)]
    sections, count_rows, ordered = [], [], []
    for section_name, section_peak_types in section_types:
        section_rows = subset.loc[subset["peak.type"].isin(section_peak_types)]
        section_height = float(cfg.STACKED_SECTION_HEIGHT_MM[section_name] if stacked else cfg.HEATMAP_HEIGHT_MM)
        if not math.isfinite(section_height) or section_height <= 0:
            raise ValueError(f"{section_name}: section height must be finite and positive")
        group_rows, section_counts = [], []
        for status in cfg.GROUP_ORDER:
            block = section_rows.loc[section_rows["relative.status"] == status].copy()
            order_by = getattr(cfg, "SORT_BY", "csRNA")
            if order_by == "csRNA":
                sort_cols, ascending = ["csRNA_same_sort_score", "chr", "start", "strand", "row_id"], [False, True, True, True, True]
            elif order_by == "genomic":
                sort_cols, ascending = ["chr", "start", "strand", "row_id"], True
            else:
                raise ValueError("SORT_BY must be 'csRNA' or 'genomic'")
            block = block.sort_values(sort_cols, ascending=ascending, kind="mergesort", na_position="last")
            count = {"cell": cell, "figure_set": figure_set, "relative.status": status,
                     "n_TSS": len(block), "n_parent_peaks": block["peak.name"].nunique(),
                     "height_mm": 0.0, "minimum_height_applied": False}
            if stacked:
                count.update({"section": section_name, "peak.type": section_name})
            section_counts.append(count)
            if len(block):
                group_rows.append((status, block))
        heights = (_waterfill_heights([len(block) for _, block in group_rows],
                                     section_height, cfg.MIN_GROUP_HEIGHT_MM)
                   if group_rows else np.asarray([], dtype=float))
        for (status, block), height in zip(group_rows, heights):
            count = next(item for item in section_counts if item["relative.status"] == status)
            count["height_mm"] = float(height)
            count["minimum_height_applied"] = bool(
                np.isclose(height, cfg.MIN_GROUP_HEIGHT_MM)
                and len(block) / len(section_rows) * section_height < cfg.MIN_GROUP_HEIGHT_MM)
            ordered.append(block)
        count_rows.extend(section_counts)
        sections.append({"section": section_name, "peak_types": section_peak_types,
                         "height_mm": section_height, "n_TSS": len(section_rows),
                         "n_parent_peaks": int(section_rows["peak.name"].nunique()),
                         "groups": group_rows, "group_heights": heights, "counts": section_counts})
    table_dir = output_dir / "4tables"
    stem = f"{cell}_states_merged_enhancer_overlap_csRNAseq_PINTs_{figure_set}_peaks_TSS_strandG4_multiomic"
    counts = pd.DataFrame(count_rows)
    if not len(subset):
        counts.to_csv(table_dir / f"{stem}.group_counts.csv", index=False)
        warnings.warn(f"{cell}/{figure_set}: no TSSs; wrote zero counts and skipped figure")
        return []
    plot_rows = pd.concat(ordered, ignore_index=True)
    plot_rows.insert(0, "heatmap_row", np.arange(1, len(plot_rows) + 1))
    plot_rows.drop(columns=["_matrix_index"]).to_csv(table_dir / f"{stem}.row_order.csv", index=False)
    plot_rows[["chr", "start", "end", "peak.name", "score", "strand"]].to_csv(
        table_dir / f"{stem}.row_order.bed", sep="\t", header=False, index=False)
    counts.to_csv(table_dir / f"{stem}.group_counts.csv", index=False)

    # Equal-width assay lanes and common row boundaries form the quantitative grid.
    width_mm = float(cfg.FIGURE_WIDTH_MM)
    section_gap = float(cfg.STACKED_GAP_MM) if stacked else 0.0
    if not math.isfinite(section_gap) or section_gap < 0:
        raise ValueError("STACKED_GAP_MM must be finite and nonnegative")
    heatmap_height_mm = sum(section["height_mm"] for section in sections) + section_gap * (len(sections)-1)
    height_mm = heatmap_height_mm + 46.0
    left_mm = float(cfg.STACKED_LEFT_MARGIN_MM) if stacked else 28.5
    right_mm, bottom_mm, gutter_mm = 3.5, 29.0, 0.6
    n_channels = len(channels)
    lane_mm = (width_mm - left_mm - right_mm - gutter_mm * (n_channels-1)) / n_channels
    if lane_mm < 7:
        raise ValueError("Too many channels for FIGURE_WIDTH_MM; increase width or disable optional assays")
    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4), dpi=cfg.DPI)
    axes, row_groups = [], []
    column_groups, section_first_axes = [], []
    top_mm = bottom_mm + heatmap_height_mm
    section_top = top_mm
    cmaps = []
    for ch in channels:
        colors = cfg.SIGNED_CSRNA_COLORS if ch['relative'] == 'signed' else ["white", ch["color"]]
        cmap = LinearSegmentedColormap.from_list(str(ch["id"]), colors, N=257)
        cmap.set_bad("#D9D9D9")
        cmaps.append(cmap)
    step = float(np.median(np.diff(offsets))) if len(offsets) > 1 else 1
    xmin, xmax = float(offsets[0]-step/2), float(offsets[-1]+step/2)
    span_kb = cfg.FLANK_BP / 1000
    for s, section in enumerate(sections):
        block_top = section_top
        section_columns = [[] for _ in channels]
        for g, ((status, block), block_height) in enumerate(zip(section["groups"], section["group_heights"])):
            block_bottom = block_top - block_height
            row_group = []
            for j, ch in enumerate(channels):
                ax_id = f"s{s}_g{g}_c{j}" if stacked else f"g{g}_c{j}"
                x_mm = left_mm + j*(lane_mm + gutter_mm)
                ax = fig.add_axes([x_mm/width_mm, block_bottom/height_mm,
                                   lane_mm/width_mm, block_height/height_mm], label=ax_id)
                matrix = data[block["_matrix_index"].to_numpy(dtype=int), j, :]
                ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", origin="upper",
                          interpolation="nearest", resample=False, rasterized=True,
                          extent=(xmin, xmax, len(block), 0), cmap=cmaps[j],
                          vmin=-scales[ch['assay']] if ch['relative'] == 'signed' else 0,
                          vmax=scales[ch["assay"]])
                ax.set_yticks([])
                ax.tick_params(axis="x", length=1.5, width=0.4, pad=1.7)
                if s == len(sections)-1 and g == len(section["groups"])-1:
                    ax.set_xticks([-cfg.FLANK_BP, 0, cfg.FLANK_BP])
                    # One shared bottom coordinate axis per assay lane.
                    ax.set_xticklabels([f"−{span_kb:g}", "", f"+{span_kb:g}"], fontsize=5.5)
                    labels = ax.get_xticklabels()
                    labels[0].set_ha("left"); labels[-1].set_ha("right")
                    fig.text((x_mm+lane_mm/2)/width_mm, (bottom_mm-5.2)/height_mm,
                             "TSS", ha="center", va="center", fontsize=5.5)
                else:
                    ax.set_xticks([])
                for spine in ax.spines.values():
                    spine.set_linewidth(0.4)
                    spine.set_color("#404040")
                axes.append(ax); row_group.append(ax_id); section_columns[j].append(ax_id)
            row_groups.append(row_group)
            # Two text lines, including n, fit even the 6 mm minimum group height.
            group_label = {"same_only": "Same-strand only", "opposite_only": "Opposite-strand only",
                           "both": "Both strands", "none": "No G4"}.get(status, str(cfg.GROUP_LABELS[status]))
            fig.text((left_mm-2)/width_mm, (block_bottom+block_height/2)/height_mm,
                     f"{group_label}\nn = {len(block):,}", ha="right", va="center", fontsize=6.2,
                     linespacing=1.12, color="#222222")
            block_top = block_bottom
        # Compare gutters only within a section; the larger section gap is
        # intentional. All sections reuse the identical lane x coordinates.
        column_groups.extend(group for group in section_columns if group)
        section_first_axes.append([group[0] if group else None for group in section_columns])
        if stacked:
            section_label = {"bidirectional": "Bidirectional", "unidirectional": "Unidirectional"}[section["section"]]
            fig.text(4.0/width_mm, (section_top-section["height_mm"]/2)/height_mm,
                     section_label, ha="center", va="center", rotation=90,
                     rotation_mode="anchor", fontsize=7)
        section_top -= section["height_mm"] + section_gap
    # Two axes suffice to verify matching left/right boundaries across the
    # sections without treating the deliberate section gap as a uniform gutter.
    if stacked:
        column_groups.extend([upper, lower] for upper, lower in zip(*section_first_axes)
                             if upper is not None and lower is not None)

    fig.text((left_mm-2)/width_mm, (top_mm+2.3)/height_mm, "G4 overlap", ha="right", va="bottom", fontsize=6.5)

    # csRNA uses a zero-centered diverging scale; other lanes are sequential.
    assays = list(dict.fromkeys(ch["assay"] for ch in channels))
    for assay in assays:
        indices = [j for j, ch in enumerate(channels) if ch["assay"] == assay]
        if indices != list(range(min(indices), max(indices)+1)):
            raise ValueError(f"Channels for {assay} must be adjacent in the metadata")
        center_mm = left_mm + (min(indices)+max(indices))*(lane_mm+gutter_mm)/2 + lane_mm/2
        fig.text(center_mm/width_mm, (top_mm+7.4)/height_mm, _assay_title(assay),
                 ha="center", va="bottom", fontsize=7)
        units = {channels[j]["unit"] for j in indices}
        if len(units) != 1:
            raise ValueError(f"Mixed units within {assay}")
        fig.text(center_mm/width_mm, 10.8/height_mm, next(iter(units)), ha="center", va="center", fontsize=5.5)
        for j in indices:
            x_mm = left_mm + j*(lane_mm+gutter_mm)
            signed = channels[j]['relative'] == 'signed'
            if signed:
                fig.text((x_mm+lane_mm/2-0.4)/width_mm, (top_mm+2.3)/height_mm,
                         'minus', ha='right', va='bottom', fontsize=5.8, color=cfg.SIGNED_CSRNA_COLORS[0])
                fig.text((x_mm+lane_mm/2+0.4)/width_mm, (top_mm+2.3)/height_mm,
                         'plus', ha='left', va='bottom', fontsize=5.8, color=cfg.SIGNED_CSRNA_COLORS[2])
            else:
                label = cfg.STRAND_LABELS[channels[j]["relative"]]
                fig.text((x_mm+lane_mm/2)/width_mm, (top_mm+2.3)/height_mm,
                         label, ha="center", va="bottom", fontsize=6.5, color=channels[j]["color"])
            cax = fig.add_axes([(x_mm+0.7)/width_mm, 17.5/height_mm, (lane_mm-1.4)/width_mm, 1.7/height_mm])
            cax.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmaps[j],
                       interpolation="nearest", vmin=0, vmax=1)
            cax.set_axis_off()
            tick_inset_mm = 0.0 if signed else 0.7
            fig.text((x_mm+tick_inset_mm)/width_mm, 15.6/height_mm,
                     '−'+_number(scales[assay]) if signed else '0', ha="left", va="top", fontsize=5.5)
            if signed:
                fig.text((x_mm+lane_mm/2)/width_mm, 15.6/height_mm, '0', ha='center', va='top', fontsize=5.5)
            fig.text((x_mm+lane_mm-tick_inset_mm)/width_mm, 15.6/height_mm, _number(scales[assay]),
                     ha="right", va="top", fontsize=5.5)
    display_set = {"merged": "All eRNA peaks", "bidirectional": "Bidirectional eRNA peaks",
                   "unidirectional": "Unidirectional eRNA peaks",
                   "stacked": "Bidirectional and unidirectional eRNA peaks"}.get(figure_set, figure_set)
    fig.text(left_mm/width_mm, (height_mm-3.3)/height_mm,
             f"{cfg.CELL_LABELS[cell]}  |  {display_set}", ha="left", va="top", fontsize=9)
    csrna_note = 'csRNA = plus − minus' if cfg.CSRNA_DISPLAY == 'signed' else 'csRNA strands shown separately'
    fig.text(left_mm/width_mm, 6.7/height_mm,
             f"TSS-oriented strands: plus = same; minus = opposite. {csrna_note}; x axis in kb.", fontsize=5.8)
    height_note = (f"n = TSSs; fixed section heights; small groups ≥ {cfg.MIN_GROUP_HEIGHT_MM:g} mm; gray = missing signal."
                   if stacked else
                   f"n = TSSs; small groups use a {cfg.MIN_GROUP_HEIGHT_MM:g} mm minimum height; gray = missing signal.")
    fig.text(left_mm/width_mm, 3.2/height_mm, height_note, fontsize=5.8)
    plot_dir = output_dir / "3plots" / figure_set
    plot_dir.mkdir(parents=True, exist_ok=True)
    outprefix = plot_dir / stem
    # Fixed physical size: tight cropping would alter the intended width/height.
    fig.savefig(str(outprefix) + ".pdf", dpi=cfg.DPI)
    fig.savefig(str(outprefix) + ".svg", dpi=cfg.DPI)
    fig.savefig(str(outprefix) + ".png", dpi=cfg.DPI)
    plt.close(fig)
    return [{key: section[key] for key in ("section", "peak_types", "height_mm", "n_TSS", "n_parent_peaks")}
            | {"groups": section["counts"], "scale_max": dict(scales)} for section in sections]


def plot_cell(cell: str, output_dir: Path = cfg.OUTPUT_DIR, matrix_dir: Path | None = None) -> None:
    output_dir = Path(output_dir)
    prefix = (Path(matrix_dir) if matrix_dir is not None else output_dir / "2matrix") / f"{cell}_enhancer_TSS_strandG4"
    with np.load(str(prefix) + ".matrix.npz", allow_pickle=False) as archive:
        data = archive["data"]
        offsets = archive["offsets_bp"]
    rows = pd.read_csv(str(prefix) + ".rows.csv")
    metadata = json.loads(Path(str(prefix) + ".metadata.json").read_text())
    channels = [dict(channel) for channel in metadata["channels"]]
    for channel in channels:
        channel['color'] = cfg.CHANNEL_COLORS.get(channel['id'], channel['color'])
    saved_flank = metadata.get("matrix_config", {}).get("flank_bp")
    if saved_flank is None or int(saved_flank) != cfg.FLANK_BP:
        raise ValueError("Configured FLANK_BP differs from saved matrix flank (or metadata is absent); rerun matrix calculation")
    for key, value in [('bin_bp', cfg.BIN_BP), ('sparse_gaps', cfg.SPARSE_GAPS)]:
        if metadata.get('matrix_config', {}).get(key) != value:
            raise ValueError(f'{key} differs from saved matrix; rerun matrix calculation')
    if not 0 < cfg.COLOR_QUANTILE <= 1:
        raise ValueError('COLOR_QUANTILE must lie in (0, 1]')
    if metadata.get('cell') not in (None, cell):
        raise ValueError('Cell identity in metadata does not match requested cell')
    required = {"row_id", "peak.type", "relative.status", "strand", "chr", "start", "end", "score", "peak.name"}
    if not required.issubset(rows.columns):
        raise ValueError(f"Missing row metadata columns: {sorted(required-set(rows.columns))}")
    if data.ndim != 3 or data.shape != (len(rows), len(channels), len(offsets)):
        raise ValueError("Matrix dimensions do not match row metadata, channels and offsets")
    if len(offsets) == 0 or np.any(np.diff(offsets) <= 0):
        raise ValueError("Matrix offsets must be nonempty and strictly increasing")
    if rows["row_id"].duplicated().any():
        raise ValueError("Duplicate row_id in matrix metadata")
    unknown = set(rows["relative.status"])-set(cfg.GROUP_ORDER)
    if unknown:
        raise ValueError(f"Unknown G4 categories: {sorted(unknown)}")
    rows["_matrix_index"] = np.arange(len(rows))
    rows["csRNA_same_sort_score"] = _row_scores(data, channels, offsets)
    scales = _scales(data, channels, cell, output_dir)
    display_data, display_channels = _display_data(data, channels)
    section_records = {}
    for figure_set, peak_types in cfg.FIGURE_SETS.items():
        section_records[figure_set] = _plot_one(
            cell, figure_set, peak_types, display_data, rows, offsets, display_channels, scales, output_dir)
    print(f"[{cell}] Plotted {len(cfg.FIGURE_SETS)} figure sets; shared assay scales saved in 4tables")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", nargs="+", choices=cfg.CELLS, default=list(cfg.CELLS))
    parser.add_argument("--output-dir", type=Path, default=cfg.OUTPUT_DIR)
    parser.add_argument("--matrix-dir", type=Path, help="Directory containing existing matrix.npz, rows.csv and metadata.json files")
    args = parser.parse_args()
    for cell in args.cells:
        plot_cell(cell, args.output_dir, args.matrix_dir)


if __name__ == "__main__":
    main()
