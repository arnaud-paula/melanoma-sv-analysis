#!/usr/bin/env python3
"""Minimal patient-level analyses used throughout the melanoma SV study.

The script operates on de-identified input tables supplied by an authorized
user. It does not require or distribute the protected study datasets.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu


def read_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=sep)


def write_table(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    frame.to_csv(path, sep=sep, index=False)


def require(frame: pd.DataFrame, columns: set[str]) -> None:
    missing = columns - set(frame.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")


def frequency_summaries(args: argparse.Namespace) -> None:
    patients = read_table(args.patients)
    events = read_table(args.sv_events)
    require(patients, {"patient_id", "cohort", "subtype"})
    require(events, {"patient_id", "gene"})

    patients = patients[["patient_id", "cohort", "subtype"]].dropna().drop_duplicates()
    if patients.patient_id.duplicated().any():
        raise ValueError("Each patient_id must map to one cohort and subtype.")
    event_patients = set(events.loc[events.patient_id.notna(), "patient_id"])
    events = events.loc[events.patient_id.notna() & events.gene.notna(), ["patient_id", "gene"]].drop_duplicates()
    unknown = event_patients - set(patients.patient_id)
    if unknown:
        raise ValueError(f"SV table contains {len(unknown)} patient_id values absent from patient table.")

    gene_counts = (
        events.merge(patients, on="patient_id", how="left")
        .groupby(["subtype", "gene"], as_index=False).patient_id.nunique()
        .rename(columns={"patient_id": "patients_with_gene_sv"})
    )
    recurrent_pairs = gene_counts.loc[gene_counts.patients_with_gene_sv.ge(args.recurrence_threshold)]
    recurrent_genes = set(map(tuple, recurrent_pairs[["subtype", "gene"]].to_numpy()))
    annotated = events.merge(patients, on="patient_id", how="left")
    recurrent_patients = set(
        annotated.loc[
            [tuple(x) in recurrent_genes for x in annotated[["subtype", "gene"]].to_numpy()],
            "patient_id",
        ]
    )

    rows = []
    for subtype, group in patients.groupby("subtype", sort=True):
        ids = set(group.patient_id)
        n = len(ids)
        sv_n = len(ids & event_patients)
        rec_n = len(ids & recurrent_patients)
        rows.append({
            "subtype": subtype,
            "patients": n,
            "patients_with_any_sv": sv_n,
            "percent_with_any_sv": 100 * sv_n / n if n else float("nan"),
            "patients_with_recurrent_sv": rec_n,
            "percent_with_recurrent_sv": 100 * rec_n / n if n else float("nan"),
        })
    write_table(pd.DataFrame(rows), args.output_prefix.with_name(args.output_prefix.name + "_subtype.csv"))

    denominators = pd.DataFrame([
        {"subtype": s, "recurrent_sv_positive_patients": len(set(g.patient_id) & recurrent_patients)}
        for s, g in patients.groupby("subtype", sort=True)
    ])
    gene_frequency = recurrent_pairs.merge(denominators, on="subtype", how="left")
    gene_frequency["percent_among_recurrent_sv_positive"] = (
        100 * gene_frequency.patients_with_gene_sv / gene_frequency.recurrent_sv_positive_patients
    )
    write_table(gene_frequency, args.output_prefix.with_name(args.output_prefix.name + "_genes.csv"))


def categorical_tests(args: argparse.Namespace) -> None:
    frame = read_table(args.input)
    require(frame, {"analysis_id", "group", "outcome", "count"})
    if frame[["analysis_id", "group", "outcome", "count"]].isna().any().any():
        raise ValueError("Categorical input contains missing values.")
    if (frame["count"] < 0).any() or (frame["count"] % 1 != 0).any():
        raise ValueError("Categorical counts must be non-negative integers.")
    rows = []
    for analysis_id, group in frame.groupby("analysis_id", sort=False):
        table = group.pivot_table(index="group", columns="outcome", values="count", aggfunc="sum", fill_value=0)
        if table.shape != (2, 2):
            raise ValueError(f"{analysis_id}: expected exactly two groups and two outcomes.")
        odds_ratio, p_value = fisher_exact(table.to_numpy(), alternative="two-sided")
        rows.append({
            "analysis_id": analysis_id,
            "group_1": str(table.index[0]),
            "group_2": str(table.index[1]),
            "outcome_1": str(table.columns[0]),
            "outcome_2": str(table.columns[1]),
            "odds_ratio": odds_ratio,
            "p_value": p_value,
        })
    write_table(pd.DataFrame(rows), args.output)


def continuous_tests(args: argparse.Namespace) -> None:
    frame = read_table(args.input)
    require(frame, {"analysis_id", "group", "value"})
    frame = frame.dropna(subset=["value"])
    frame["value"] = pd.to_numeric(frame["value"], errors="raise")
    rows = []
    for analysis_id, data in frame.groupby("analysis_id", sort=False):
        groups = list(data.groupby("group", sort=True))
        if len(groups) != 2:
            raise ValueError(f"{analysis_id}: expected exactly two groups.")
        (name_a, a), (name_b, b) = groups
        statistic, p_value = mannwhitneyu(a.value, b.value, alternative="two-sided")
        rows.append({
            "analysis_id": analysis_id,
            "group_1": name_a,
            "group_2": name_b,
            "n_1": len(a),
            "n_2": len(b),
            "median_1": a.value.median(),
            "median_2": b.value.median(),
            "mann_whitney_u": statistic,
            "p_value": p_value,
        })
    write_table(pd.DataFrame(rows), args.output)


def pathway_matrix(args: argparse.Namespace) -> None:
    patients = read_table(args.patients)
    events = read_table(args.sv_events)
    pathways = read_table(args.pathways)
    recurrent = read_table(args.recurrent_genes)
    require(patients, {"patient_id", "subtype"})
    require(events, {"patient_id", "gene"})
    require(pathways, {"pathway_group", "gene"})
    require(recurrent, {"gene"})

    patients = patients[["patient_id", "subtype"]].dropna().drop_duplicates()
    if patients.patient_id.duplicated().any():
        raise ValueError("Each patient_id must map to one subtype.")
    sv_positive = set(events.loc[events.patient_id.notna(), "patient_id"])
    events = events.loc[events.patient_id.notna() & events.gene.notna(), ["patient_id", "gene"]].drop_duplicates()
    unknown = sv_positive - set(patients.patient_id)
    if unknown:
        raise ValueError(f"SV table contains {len(unknown)} patient_id values absent from patient table.")
    recurrent_gene_set = set(recurrent.gene.dropna().astype(str))
    recurrent_events = events.loc[events.gene.astype(str).isin(recurrent_gene_set)]
    denominators = (
        patients.loc[patients.patient_id.isin(sv_positive)]
        .groupby("subtype").patient_id.nunique().to_dict()
    )
    observed = (
        recurrent_events.merge(patients, on="patient_id", how="left")
        .merge(pathways, on="gene", how="inner")
        .drop_duplicates(["patient_id", "subtype", "pathway_group", "gene"])
        .groupby(["pathway_group", "gene", "subtype"], as_index=False).patient_id.nunique()
        .rename(columns={"patient_id": "patients_with_gene_sv"})
    )
    displayed = pathways.loc[pathways.gene.astype(str).isin(recurrent_gene_set)].drop_duplicates()
    subtype_frame = pd.DataFrame({"subtype": sorted(denominators)})
    complete = displayed.merge(subtype_frame, how="cross")
    complete = complete.merge(observed, on=["pathway_group", "gene", "subtype"], how="left")
    complete["patients_with_gene_sv"] = complete["patients_with_gene_sv"].fillna(0).astype(int)
    complete["sv_positive_patients"] = complete.subtype.map(denominators)
    complete["percent_of_sv_positive_patients"] = (
        100 * complete.patients_with_gene_sv / complete.sv_positive_patients
    )
    write_table(complete, args.output)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("frequencies", help="Calculate patient-level SV and recurrent-SV frequencies.")
    p.add_argument("--patients", type=Path, required=True)
    p.add_argument("--sv-events", type=Path, required=True)
    p.add_argument("--recurrence-threshold", type=int, default=2)
    p.add_argument("--output-prefix", type=Path, required=True)
    p.set_defaults(func=frequency_summaries)

    p = sub.add_parser("categorical", help="Run two-sided Fisher exact tests from 2x2 counts.")
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.set_defaults(func=categorical_tests)

    p = sub.add_parser("continuous", help="Run two-sided Mann–Whitney U tests.")
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.set_defaults(func=continuous_tests)

    p = sub.add_parser("pathway-matrix", help="Calculate gene frequencies among SV-positive patients by subtype.")
    p.add_argument("--patients", type=Path, required=True)
    p.add_argument("--sv-events", type=Path, required=True)
    p.add_argument("--pathways", type=Path, default=Path("config/pathway_definitions.tsv"))
    p.add_argument("--recurrent-genes", type=Path, default=Path("config/recurrent_sv_genes.tsv"))
    p.add_argument("--output", type=Path, required=True)
    p.set_defaults(func=pathway_matrix)
    return parser


if __name__ == "__main__":
    parsed = build_parser().parse_args()
    parsed.func(parsed)
