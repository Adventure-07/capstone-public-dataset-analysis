#!/usr/bin/env python3
"""Differential expression analysis of NCBI GEO GSE10072 (lung adenocarcinoma vs. normal).

Applies two-sided Welch's t-tests on RMA log2 expression values across all 22,283
HG-U133A probes, controls multiple testing with Benjamini-Hochberg FDR and
Bonferroni, and runs sensitivity checks for matched patient pairing and smoking status.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import gzip
import math
from pathlib import Path
import sys


DEFAULT_SERIES_MATRIX = Path("data/GSE10072_series_matrix.txt.gz")
DEFAULT_PLATFORM_ANNOT = Path("data/GPL96.annot.gz")
DEFAULT_OUT_DIR = Path("results")

FDR_ALPHA = 0.05
LOG2FC_THRESHOLD = 1.0


@dataclass(frozen=True)
class SampleMeta:
    accession: str
    title: str
    subject_id: str
    group: str
    gender: str
    age: str
    smoking: str
    stage: str


def _betacf(a: float, b: float, x: float) -> float:
    """Evaluate continued fraction for incomplete beta I_x(a, b) via Lentz's method."""
    max_iter = 200
    eps = 3.0e-12
    fpmin = 1.0e-300

    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d

    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c

        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def regularized_beta(a: float, b: float, x: float) -> float:
    """Compute the regularized incomplete beta function I_x(a, b) for 0 <= x <= 1."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0

    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(log_bt) if log_bt > -700.0 else 0.0

    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def student_t_two_sided_p(t_stat: float, df: float) -> float:
    """Return the exact two-sided Student's t p-value for t_stat with df degrees of freedom."""
    if df <= 0.0 or math.isnan(t_stat):
        return 1.0
    if math.isinf(t_stat):
        return 0.0
    x = df / (df + t_stat * t_stat)
    p = regularized_beta(0.5 * df, 0.5, x)
    return max(0.0, min(1.0, p))


def welch_t_test(xs: list[float], ys: list[float]) -> tuple[float, float, float, float, float]:
    """Compute Welch's two-sample t-test on xs (case) vs ys (control).

    Returns (mean_x, mean_y, t_stat, df, p_value).
    """
    nx = len(xs)
    ny = len(ys)
    if nx < 2 or ny < 2:
        raise ValueError("Welch's t-test requires at least 2 samples per group.")

    mx = sum(xs) / nx
    my = sum(ys) / ny
    vx = sum((x - mx) ** 2 for x in xs) / (nx - 1)
    vy = sum((y - my) ** 2 for y in ys) / (ny - 1)

    sx_n = vx / nx
    sy_n = vy / ny
    se2 = sx_n + sy_n
    if se2 <= 0.0:
        return mx, my, 0.0, float(nx + ny - 2), 1.0

    t_stat = (mx - my) / math.sqrt(se2)
    denom = (sx_n * sx_n) / (nx - 1) + (sy_n * sy_n) / (ny - 1)
    df = (se2 * se2) / denom if denom > 0.0 else float(nx + ny - 2)
    p_val = student_t_two_sided_p(t_stat, df)
    return mx, my, t_stat, df, p_val


def paired_t_test(diffs: list[float]) -> tuple[float, float, float, float]:
    """Compute one-sample paired t-test on within-pair differences.

    Returns (mean_diff, t_stat, df, p_value).
    """
    n = len(diffs)
    if n < 2:
        raise ValueError("Paired t-test requires at least 2 pairs.")
    mean_d = sum(diffs) / n
    var_d = sum((d - mean_d) ** 2 for d in diffs) / (n - 1)
    if var_d <= 0.0:
        return mean_d, 0.0, float(n - 1), 1.0
    se = math.sqrt(var_d / n)
    t_stat = mean_d / se
    df = float(n - 1)
    return mean_d, t_stat, df, student_t_two_sided_p(t_stat, df)


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Compute Benjamini-Hochberg FDR-adjusted q-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(p_values), key=lambda pair: pair[1])
    q_sorted = [0.0] * m
    running_min = 1.0
    for rank_idx in range(m - 1, -1, -1):
        rank = rank_idx + 1
        p = indexed[rank_idx][1]
        raw_q = p * m / rank
        running_min = min(running_min, raw_q)
        q_sorted[rank_idx] = min(1.0, running_min)

    adjusted = [0.0] * m
    for sorted_idx, (orig_idx, _) in enumerate(indexed):
        adjusted[orig_idx] = q_sorted[sorted_idx]
    return adjusted


def load_gpl96_annotations(path: Path) -> dict[str, tuple[str, str]]:
    """Map GPL96 probe ID -> (gene_symbol, gene_title)."""
    mapping: dict[str, tuple[str, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        in_table = False
        id_idx = 0
        title_idx = 1
        sym_idx = 2
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line == "!platform_table_begin":
                header = next(handle).rstrip("\r\n").split("\t")
                id_idx = header.index("ID")
                title_idx = header.index("Gene title")
                sym_idx = header.index("Gene symbol")
                in_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_table or not line:
                continue
            cols = line.split("\t")
            probe_id = cols[id_idx].strip()
            title = cols[title_idx].strip() if len(cols) > title_idx else ""
            symbol = cols[sym_idx].strip() if len(cols) > sym_idx else ""
            mapping[probe_id] = (symbol, title)
    return mapping


def _strip_prefix(value: str, prefix: str) -> str:
    return value[len(prefix) :].strip() if value.startswith(prefix) else value.strip()


def load_gse10072(path: Path) -> tuple[list[SampleMeta], list[tuple[str, list[float]]]]:
    """Parse GSE10072 series matrix into sample metadata and (probe_id, values) rows."""
    titles: list[str] = []
    accs: list[str] = []
    sources: list[str] = []
    chars: list[list[str]] = []
    probes: list[tuple[str, list[float]]] = []

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("!Sample_title\t"):
                titles = [c.strip('"') for c in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                accs = [c.strip('"') for c in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1\t"):
                sources = [c.strip('"') for c in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                chars.append([c.strip('"') for c in line.split("\t")[1:]])
            elif line == "!series_matrix_table_begin":
                header = [c.strip('"') for c in next(handle).rstrip("\r\n").split("\t")]
                if header[1:] != accs:
                    raise ValueError("Sample accession header does not match metadata order.")
                for table_line in handle:
                    tline = table_line.rstrip("\r\n")
                    if tline == "!series_matrix_table_end":
                        break
                    if not tline:
                        continue
                    parts = tline.split("\t")
                    probe_id = parts[0].strip('"')
                    vals = [float(x) for x in parts[1:]]
                    probes.append((probe_id, vals))
                break

    if len(chars) < 4:
        raise ValueError("Expected 4 Sample_characteristics_ch1 rows in GSE10072.")

    samples: list[SampleMeta] = []
    for idx, acc in enumerate(accs):
        title = titles[idx]
        subject_id = title.split("_")[-1]
        group = "Tumor" if "Adenocarcinoma" in sources[idx] else "Normal"
        samples.append(
            SampleMeta(
                accession=acc,
                title=title,
                subject_id=subject_id,
                group=group,
                gender=_strip_prefix(chars[0][idx], "Gender:"),
                age=_strip_prefix(chars[1][idx], "Age at Diagnosis:"),
                smoking=_strip_prefix(chars[2][idx], "Cigarette Smoking Status:"),
                stage=_strip_prefix(chars[3][idx], "Stage:"),
            )
        )
    return samples, probes


def write_sample_metadata(samples: list[SampleMeta], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "accession",
                "title",
                "subject_id",
                "group",
                "gender",
                "age",
                "smoking",
                "stage",
            ],
        )
        writer.writeheader()
        for s in samples:
            writer.writerow(s.__dict__)


def run_analysis(
    series_path: Path,
    annot_path: Path,
    out_dir: Path,
    fdr_alpha: float = FDR_ALPHA,
    log2fc_threshold: float = LOG2FC_THRESHOLD,
) -> dict[str, object]:
    """Run full differential expression + sensitivity checks and write results."""
    samples, probes = load_gse10072(series_path)
    annot = load_gpl96_annotations(annot_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_sample_metadata(samples, out_dir / "sample_metadata.csv")

    tumor_idx = [i for i, s in enumerate(samples) if s.group == "Tumor"]
    normal_idx = [i for i, s in enumerate(samples) if s.group == "Normal"]

    # Identify matched subjects with both Tumor and Normal samples
    by_subject: dict[str, dict[str, int]] = {}
    for i, s in enumerate(samples):
        by_subject.setdefault(s.subject_id, {})[s.group] = i
    paired_indices = [
        (grp_map["Tumor"], grp_map["Normal"])
        for grp_map in sorted(by_subject.values(), key=lambda m: m.get("Tumor", 999))
        if "Tumor" in grp_map and "Normal" in grp_map
    ]

    never_tumor_idx = [
        i for i, s in enumerate(samples) if s.group == "Tumor" and s.smoking == "Never Smoked"
    ]
    never_normal_idx = [
        i for i, s in enumerate(samples) if s.group == "Normal" and s.smoking == "Never Smoked"
    ]
    normal_curr_idx = [
        i for i, s in enumerate(samples) if s.group == "Normal" and s.smoking == "Current Smoker"
    ]

    m_probes = len(probes)
    bonf_alpha = fdr_alpha / m_probes

    full_results = []
    full_pvals = []
    paired_pvals = []
    never_pvals = []
    smoke_normal_pvals = []

    for probe_id, vals in probes:
        t_vals = [vals[i] for i in tumor_idx]
        n_vals = [vals[i] for i in normal_idx]
        m_t, m_n, t_stat, df, p_val = welch_t_test(t_vals, n_vals)
        log2fc = m_t - m_n

        diffs = [vals[ti] - vals[ni] for ti, ni in paired_indices]
        p_mean, p_t, _, p_pval = paired_t_test(diffs)

        _, _, _, _, never_pval = welch_t_test(
            [vals[i] for i in never_tumor_idx],
            [vals[i] for i in never_normal_idx],
        )
        nv_t = sum(vals[i] for i in never_tumor_idx) / len(never_tumor_idx)
        nv_n = sum(vals[i] for i in never_normal_idx) / len(never_normal_idx)

        sm_curr, sm_never, _, _, sm_pval = welch_t_test(
            [vals[i] for i in normal_curr_idx],
            [vals[i] for i in never_normal_idx],
        )

        symbol, title = annot.get(probe_id, ("", ""))
        full_pvals.append(p_val)
        paired_pvals.append(p_pval)
        never_pvals.append(never_pval)
        smoke_normal_pvals.append(sm_pval)

        full_results.append(
            {
                "probe_id": probe_id,
                "gene_symbol": symbol,
                "gene_title": title,
                "mean_tumor_log2": round(m_t, 4),
                "mean_normal_log2": round(m_n, 4),
                "log2fc_tumor_vs_normal": round(log2fc, 4),
                "welch_t": round(t_stat, 4),
                "welch_df": round(df, 2),
                "p_value": p_val,
                "paired_log2fc": round(p_mean, 4),
                "paired_p_value": p_pval,
                "never_smoker_log2fc": round(nv_t - nv_n, 4),
                "never_smoker_p_value": never_pval,
                "normal_smoker_vs_never_log2fc": round(sm_curr - sm_never, 4),
                "normal_smoker_vs_never_p_value": sm_pval,
            }
        )

    full_q = benjamini_hochberg(full_pvals)
    paired_q = benjamini_hochberg(paired_pvals)
    never_q = benjamini_hochberg(never_pvals)
    smoke_q = benjamini_hochberg(smoke_normal_pvals)

    for idx, row in enumerate(full_results):
        row["fdr_q_value"] = full_q[idx]
        row["bonferroni_p"] = min(1.0, row["p_value"] * m_probes)
        row["paired_fdr_q"] = paired_q[idx]
        row["never_smoker_fdr_q"] = never_q[idx]
        row["normal_smoker_fdr_q"] = smoke_q[idx]

    full_results.sort(key=lambda r: (r["fdr_q_value"], r["p_value"], -abs(r["log2fc_tumor_vs_normal"])))

    all_csv = out_dir / "differential_expression_all_probes.csv"
    fieldnames = [
        "probe_id",
        "gene_symbol",
        "gene_title",
        "mean_tumor_log2",
        "mean_normal_log2",
        "log2fc_tumor_vs_normal",
        "welch_t",
        "welch_df",
        "p_value",
        "fdr_q_value",
        "bonferroni_p",
        "paired_log2fc",
        "paired_p_value",
        "paired_fdr_q",
        "never_smoker_log2fc",
        "never_smoker_p_value",
        "never_smoker_fdr_q",
    ]
    with all_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in full_results:
            writer.writerow({k: row[k] for k in fieldnames})

    sig_hits = [
        r
        for r in full_results
        if r["fdr_q_value"] < fdr_alpha and abs(r["log2fc_tumor_vs_normal"]) >= log2fc_threshold
    ]
    top_up = [r for r in sig_hits if r["log2fc_tumor_vs_normal"] > 0][:15]
    top_down = [r for r in sig_hits if r["log2fc_tumor_vs_normal"] < 0][:15]
    top_combined = sorted(top_up + top_down, key=lambda r: r["fdr_q_value"])

    top_csv = out_dir / "top_differentially_expressed_probes.csv"
    with top_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in top_combined:
            writer.writerow({k: row[k] for k in fieldnames})

    smoking_top = sorted(
        [r for r in full_results if r["normal_smoker_fdr_q"] < fdr_alpha],
        key=lambda r: (r["normal_smoker_fdr_q"], r["normal_smoker_vs_never_p_value"]),
    )[:20]
    smoking_fields = [
        "probe_id",
        "gene_symbol",
        "gene_title",
        "normal_smoker_vs_never_log2fc",
        "normal_smoker_vs_never_p_value",
        "normal_smoker_fdr_q",
    ]
    with (out_dir / "top_smoking_normal_probes.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=smoking_fields)
        writer.writeheader()
        for row in smoking_top:
            writer.writerow({k: row[k] for k in smoking_fields})

    raw_sig = sum(1 for r in full_results if r["p_value"] < fdr_alpha)
    fdr_sig = sum(1 for r in full_results if r["fdr_q_value"] < fdr_alpha)
    bonf_sig = sum(1 for r in full_results if r["p_value"] < bonf_alpha)
    fdr_fc_sig = len(sig_hits)
    paired_fdr_sig = sum(1 for r in full_results if r["paired_fdr_q"] < fdr_alpha)
    paired_fc_sig = sum(
        1
        for r in full_results
        if r["paired_fdr_q"] < fdr_alpha and abs(r["paired_log2fc"]) >= log2fc_threshold
    )
    never_fdr_sig = sum(1 for r in full_results if r["never_smoker_fdr_q"] < fdr_alpha)
    smoke_norm_raw = sum(1 for r in full_results if r["normal_smoker_vs_never_p_value"] < fdr_alpha)
    smoke_norm_fdr = sum(1 for r in full_results if r["normal_smoker_fdr_q"] < fdr_alpha)

    # Overlap between full-cohort FDR+|log2FC|>=1 hits and paired-patient FDR hits
    overlap_paired = sum(1 for r in sig_hits if r["paired_fdr_q"] < fdr_alpha)
    overlap_never = sum(1 for r in sig_hits if r["never_smoker_fdr_q"] < fdr_alpha)

    summary = {
        "n_samples": len(samples),
        "n_tumor": len(tumor_idx),
        "n_normal": len(normal_idx),
        "n_paired_subjects": len(paired_indices),
        "n_never_tumor": len(never_tumor_idx),
        "n_never_normal": len(never_normal_idx),
        "n_normal_current_smoker": len(normal_curr_idx),
        "n_probes": m_probes,
        "raw_p_lt_0_05": raw_sig,
        "bh_fdr_lt_0_05": fdr_sig,
        "bonferroni_lt_0_05": bonf_sig,
        "bh_fdr_and_abs_log2fc_ge_1": fdr_fc_sig,
        "paired_bh_fdr_lt_0_05": paired_fdr_sig,
        "paired_fdr_and_abs_log2fc_ge_1": paired_fc_sig,
        "never_smoker_bh_fdr_lt_0_05": never_fdr_sig,
        "normal_current_vs_never_raw_p_lt_0_05": smoke_norm_raw,
        "normal_current_vs_never_fdr_lt_0_05": smoke_norm_fdr,
        "top_hits_confirmed_paired_fdr": overlap_paired,
        "top_hits_confirmed_never_smoker_fdr": overlap_never,
    }

    report_lines = [
        "GSE10072 Differential Expression & Multiple-Testing Report",
        "=" * 68,
        f"Samples: {summary['n_samples']} total ({summary['n_tumor']} Tumor, {summary['n_normal']} Normal)",
        f"Matched subjects (both Tumor & Normal): {summary['n_paired_subjects']}",
        f"Never-smoked subgroup: {summary['n_never_tumor']} Tumor vs {summary['n_never_normal']} Normal",
        f"Probes tested: {m_probes:,d}",
        "",
        "Multiple-Testing Impact (Tumor vs Normal, Welch's t-test):",
        f"  Naive p < {fdr_alpha}                     : {raw_sig:,d} probes",
        f"  Benjamini-Hochberg FDR q < {fdr_alpha}    : {fdr_sig:,d} probes",
        f"  Bonferroni p < {bonf_alpha:.2e}          : {bonf_sig:,d} probes",
        f"  BH FDR q < {fdr_alpha} & |log2FC| >= {log2fc_threshold:.1f} : {fdr_fc_sig:,d} probes",
        "",
        "Sensitivity Checks:",
        f"  Paired t-test (n={len(paired_indices)} pairs), BH FDR < {fdr_alpha}: {paired_fdr_sig:,d} probes ({paired_fc_sig:,d} with |log2FC| >= {log2fc_threshold:.1f})",
        f"  Full-cohort FDR+|log2FC|>=1 hits confirmed in paired FDR: {overlap_paired}/{fdr_fc_sig}",
        f"  Never-smoked subgroup (16 vs 15), BH FDR < {fdr_alpha}: {never_fdr_sig:,d} probes",
        f"  Full-cohort FDR+|log2FC|>=1 hits confirmed in never-smoked FDR: {overlap_never}/{fdr_fc_sig}",
        f"  Smoking effect in Normal lung (Current n={len(normal_curr_idx)} vs Never n={len(never_normal_idx)}): {smoke_norm_raw:,d} raw p<0.05 -> {smoke_norm_fdr:,d} BH FDR<0.05",
        "",
        "Top Up-Regulated Probes (BH FDR < 0.05 & log2FC >= 1.0):",
    ]
    for r in top_up[:10]:
        report_lines.append(
            f"  {r['probe_id']:12s} | {r['gene_symbol'] or '-':12s} | log2FC={r['log2fc_tumor_vs_normal']:+6.2f} | "
            f"p={r['p_value']:.2e} | q={r['fdr_q_value']:.2e} | paired_q={r['paired_fdr_q']:.2e}"
        )

    report_lines.extend(["", "Top Down-Regulated Probes (BH FDR < 0.05 & log2FC <= -1.0):"])
    for r in top_down[:10]:
        report_lines.append(
            f"  {r['probe_id']:12s} | {r['gene_symbol'] or '-':12s} | log2FC={r['log2fc_tumor_vs_normal']:+6.2f} | "
            f"p={r['p_value']:.2e} | q={r['fdr_q_value']:.2e} | paired_q={r['paired_fdr_q']:.2e}"
        )

    report_lines.extend(["", "Top Smoking-Associated Probes in Normal Lung (Current vs Never, BH FDR < 0.05):"])
    for r in smoking_top[:5]:
        report_lines.append(
            f"  {r['probe_id']:12s} | {r['gene_symbol'] or '-':12s} | log2FC={r['normal_smoker_vs_never_log2fc']:+6.2f} | "
            f"p={r['normal_smoker_vs_never_p_value']:.2e} | q={r['normal_smoker_fdr_q']:.2e}"
        )

    (out_dir / "analysis_summary.txt").write_text("\n".join(report_lines) + "\n", encoding="utf-8")
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Analyze GSE10072 lung adenocarcinoma expression data with BH FDR and sensitivity checks."
    )
    parser.add_argument("--series", type=Path, default=DEFAULT_SERIES_MATRIX)
    parser.add_argument("--annot", type=Path, default=DEFAULT_PLATFORM_ANNOT)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args(argv)

    if not args.series.is_file() or not args.annot.is_file():
        print("Error: input GEO files not found under data/.", file=sys.stderr)
        return 1

    run_analysis(args.series, args.annot, args.out_dir)
    print((args.out_dir / "analysis_summary.txt").read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
