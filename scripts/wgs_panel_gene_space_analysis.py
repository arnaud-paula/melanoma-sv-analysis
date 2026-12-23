#!/usr/bin/env python3
"""Estimate MSK-IMPACT gene-space representation of melanoma WGS SVs.

This is a gene-annotation benchmark, not an analytical sensitivity benchmark.
It does not use capture BED files and therefore cannot establish whether a
specific breakpoint would have been detected by MSK-IMPACT.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd


FILES: dict[str, Path] = {}
OUTPUT: Path


# HGNC symbol updates needed to compare annotations generated at different times.
ALIASES = {
    "FAM123B": "AMER1",
    "FAM175A": "ABRAXAS1",
    "FAM46C": "TENT5C",
    "H3F3A": "H3-3A",
    "H3F3B": "H3-3B",
    "H3F3C": "H3-5",
    "HIST1H1C": "H1-2",
    "HIST1H2BD": "H2BC5",
    "HIST1H3B": "H3C2",
    "MRE11A": "MRE11",
    "MYCL1": "MYCL",
    "PAK7": "PAK5",
    "PARK2": "PRKN",
    "RAD51L1": "RAD51B",
    "RAD51L3": "RAD51D",
    "RFWD2": "COP1",
}

NON_GENES = {
    "", "-", ".", "NA", "N/A", "NAN", "NONE", "NULL",
    "INTERGENIC", "INTERGENIC REGION", "NO GENE", "UNKNOWN",
}


def norm_symbol(symbol: str) -> str:
    s = str(symbol).strip().upper()
    return ALIASES.get(s, s)


def parse_genes(value) -> set[str]:
    if pd.isna(value):
        return set()
    text = str(value).strip()
    if text.upper() in NON_GENES:
        return set()
    # Source files use comma-separated annotations when several genes overlap.
    parts = re.split(r"[,;|]", text)
    out = set()
    for part in parts:
        gene = norm_symbol(part)
        if gene not in NON_GENES and gene:
            out.add(gene)
    return out


def set_text(values: set[str]) -> str:
    return ";".join(sorted(values))


def load_panels():
    p = pd.read_csv(FILES["panels"], sep="\t")
    version_cols = {
        "V3_341": "MSK-IMPACT V3",
        "V5_410": "MSK-IMPACT V5",
        "V6_468": "MSK-IMPACT V6",
        "V7_505": "MSK-IMPACT V7",
    }
    panels = {}
    membership_rows = []
    for label, col in version_cols.items():
        genes = {
            norm_symbol(g)
            for g in p.loc[p[col].astype(str).str.upper().eq("Y"), "Hugo_Symbol"]
        }
        panels[label] = genes
    for gene in sorted(set().union(*panels.values())):
        row = {"gene": gene}
        row.update({label: gene in genes for label, genes in panels.items()})
        membership_rows.append(row)
    return panels, pd.DataFrame(membership_rows)


def load_hayward():
    sv = pd.read_excel(FILES["hayward_sv"], sheet_name="Table_S3", header=1)
    clin = pd.read_excel(FILES["hayward_clinical"], sheet_name="Table_S1", header=1)
    clin["sample"] = clin["Donor ID"].astype(str).str.strip()
    clin["subtype"] = clin["subtype"].astype(str).str.strip().str.title()
    subtype_map = clin.set_index("sample")["subtype"].to_dict()
    cohort_ids = set(clin["sample"])
    sv["sample"] = sv["analyzed_sample_id"].astype(str).str.strip()
    sv = sv.loc[sv["sample"].isin(cohort_ids)].copy()
    # Source is already one row per reported rearrangement for the selected 98 cases.
    sv["event_id"] = "HAY_" + sv["sv_id"].astype(str)
    # Hayward provides nearest/linked gene names even for explicitly intergenic
    # breakpoints. Do not treat those names as breakpoint-associated genes.
    from_intergenic = sv["bkpt_from_context"].fillna("").astype(str).str.lower().str.contains("intergenic")
    to_intergenic = sv["bkpt_to_context"].fillna("").astype(str).str.lower().str.contains("intergenic")
    sv["genes_A_set"] = [set() if inter else parse_genes(g) for inter, g in zip(from_intergenic, sv["gene_name_from"])]
    sv["genes_B_set"] = [set() if inter else parse_genes(g) for inter, g in zip(to_intergenic, sv["gene_name_to"])]
    events = pd.DataFrame({
        "cohort": "Hayward",
        "sample": sv["sample"],
        "subtype": sv["sample"].map(subtype_map),
        "event_id": sv["event_id"],
        "sv_type": sv["category"].astype(str),
        "genes_A_set": sv["genes_A_set"],
        "genes_B_set": sv["genes_B_set"],
        "source_chr_A": sv["chr_from"],
        "source_pos_A": sv["chr_from_bkpt"],
        "source_chr_B": sv["chr_to"],
        "source_pos_B": sv["chr_to_bkpt"],
    })
    samples = clin[["sample", "subtype"]].copy()
    samples.insert(0, "cohort", "Hayward")
    return events.reset_index(drop=True), samples.reset_index(drop=True)


def load_pcawg():
    raw = pd.read_excel(FILES["pcawg_sv"], sheet_name="Sheet1")
    key = pd.read_excel(FILES["pcawg_key"], sheet_name="Sheet1", header=2)
    clinical = pd.read_csv(FILES["pcawg_clinical"], sep="\t", low_memory=False)
    assert set(clinical["Sample ID"]) == set(key["icgc_specimen_id"])
    subtype_clean = (
        key["Tumor type"].astype(str)
        .str.replace(" melanoma", "", regex=False)
        .str.strip().str.title()
    )
    subtype_map = dict(zip(key["icgc_specimen_id"], subtype_clean))
    raw["sample"] = raw["sample"].astype(str).str.strip()

    # Multiple rows can represent the same exact variant record when a breakpoint
    # overlaps more than one gene. These fields define the source variant record.
    event_cols = ["sample", "chr", "start", "end", "reference", "alt", "effect"]
    raw["genes_A_piece"] = raw["gene"].map(parse_genes)
    raw["genes_B_piece"] = raw["altGene"].map(parse_genes)

    rows = []
    for i, (event_key, group) in enumerate(raw.groupby(event_cols, dropna=False, sort=False), 1):
        sample, chrom, start, end, reference, alt, effect = event_key
        genes_a = set().union(*group["genes_A_piece"].tolist())
        genes_b = set().union(*group["genes_B_piece"].tolist())
        rows.append({
            "cohort": "PCAWG",
            "sample": sample,
            "subtype": subtype_map.get(sample),
            "event_id": f"PCAWG_{i:06d}",
            "sv_type": effect,
            "genes_A_set": genes_a,
            "genes_B_set": genes_b,
            "source_chr_A": chrom,
            "source_pos_A": start,
            "source_chr_B": np.nan,
            "source_pos_B": end,
            "source_reference": reference,
            "source_alt": alt,
            "annotation_rows_collapsed": len(group),
        })
    events = pd.DataFrame(rows)
    samples = pd.DataFrame({"sample": key["icgc_specimen_id"], "subtype": subtype_clean})
    samples.insert(0, "cohort", "PCAWG")
    return events, samples


def classify_events(events: pd.DataFrame, panels: dict[str, set[str]]) -> pd.DataFrame:
    out = events.copy()
    out["genes_A"] = out["genes_A_set"].map(set_text)
    out["genes_B"] = out["genes_B_set"].map(set_text)
    out["gene_annotation"] = np.select(
        [
            out["genes_A_set"].map(bool) & out["genes_B_set"].map(bool),
            out["genes_A_set"].map(bool) ^ out["genes_B_set"].map(bool),
        ],
        ["both_breakpoint_sides_gene_associated", "one_breakpoint_side_gene_associated"],
        default="neither_breakpoint_side_gene_associated",
    )
    all_genes = []
    for a, b in zip(out["genes_A_set"], out["genes_B_set"]):
        all_genes.append(a | b)
    out["all_genes_set"] = all_genes
    out["all_genes"] = out["all_genes_set"].map(set_text)

    for label, panel in panels.items():
        a = out["genes_A_set"].map(lambda x: bool(x & panel))
        b = out["genes_B_set"].map(lambda x: bool(x & panel))
        out[f"{label}_endpoint_count"] = a.astype(int) + b.astype(int)
        out[f"{label}_any_panel_gene"] = a | b
        out[f"{label}_panel_genes"] = out["all_genes_set"].map(lambda x: set_text(x & panel))
        out[f"{label}_classification"] = np.select(
            [a & b, a ^ b],
            ["panel_gene_on_both_breakpoint_sides", "panel_gene_on_one_breakpoint_side"],
            default=np.where(
                out["all_genes_set"].map(bool),
                "gene_associated_but_no_panel_gene",
                "no_gene_annotation",
            ),
        )
    return out


def event_summary(events: pd.DataFrame, panels: dict[str, set[str]]) -> pd.DataFrame:
    groups = [
        ("Combined", "All", events),
        *[(c, "All", g) for c, g in events.groupby("cohort")],
        *[("Combined", s, g) for s, g in events.groupby("subtype")],
        *[((c), s, g) for (c, s), g in events.groupby(["cohort", "subtype"])],
    ]
    rows = []
    for cohort, subtype, g in groups:
        for label in panels:
            counts = g[f"{label}_classification"].value_counts()
            n = len(g)
            any_n = int(g[f"{label}_any_panel_gene"].sum())
            no_gene_n = int(counts.get("no_gene_annotation", 0))
            gene_associated_n = n - no_gene_n
            rows.append({
                "cohort": cohort,
                "subtype": subtype,
                "panel_version": label,
                "events": n,
                "gene_associated_events": gene_associated_n,
                "events_with_any_panel_gene": any_n,
                "percent_with_any_panel_gene": 100 * any_n / n if n else np.nan,
                "percent_of_gene_associated_events_with_panel_gene": 100 * any_n / gene_associated_n if gene_associated_n else np.nan,
                "panel_gene_both_sides": int(counts.get("panel_gene_on_both_breakpoint_sides", 0)),
                "panel_gene_one_side": int(counts.get("panel_gene_on_one_breakpoint_side", 0)),
                "gene_associated_no_panel_gene": int(counts.get("gene_associated_but_no_panel_gene", 0)),
                "no_gene_annotation": no_gene_n,
            })
    return pd.DataFrame(rows)


def patient_summary(events: pd.DataFrame, samples: pd.DataFrame, panels: dict[str, set[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    base = samples.copy()
    event_counts = events.groupby(["cohort", "sample"]).size().rename("total_SVs")
    base = base.merge(event_counts, on=["cohort", "sample"], how="left")
    base["total_SVs"] = base["total_SVs"].fillna(0).astype(int)
    for label in panels:
        hit = events.loc[events[f"{label}_any_panel_gene"]].groupby(["cohort", "sample"]).size()
        base[f"{label}_SVs_with_any_panel_gene"] = [
            int(hit.get((c, s), 0))
            for c, s in zip(base["cohort"], base["sample"])
        ]
        base[f"{label}_patient_has_panel_gene_SV"] = base[f"{label}_SVs_with_any_panel_gene"].gt(0)

    groups = [
        ("Combined", "All", base),
        *[(c, "All", g) for c, g in base.groupby("cohort")],
        *[("Combined", s, g) for s, g in base.groupby("subtype")],
        *[(c, s, g) for (c, s), g in base.groupby(["cohort", "subtype"])],
    ]
    rows = []
    for cohort, subtype, g in groups:
        for label in panels:
            positive = int(g[f"{label}_patient_has_panel_gene_SV"].sum())
            rows.append({
                "cohort": cohort,
                "subtype": subtype,
                "panel_version": label,
                "patients": len(g),
                "patients_with_any_SV": int(g["total_SVs"].gt(0).sum()),
                "patients_with_panel_gene_SV": positive,
                "percent_patients_with_panel_gene_SV": 100 * positive / len(g) if len(g) else np.nan,
            })
    return base, pd.DataFrame(rows)


def write_workbook(events, samples, event_sum, patient_sum, membership):
    notes = pd.DataFrame({"Analysis notes": [
        "Purpose: estimate the fraction of WGS SV records associated with genes represented on successive MSK-IMPACT panels.",
        "This is a potential gene-space representation analysis, not a measure of MSK-IMPACT analytical sensitivity.",
        "No capture BED files or version-specific baited intronic regions were available; panel membership does not establish breakpoint capture.",
        "Hayward analysis includes 98 non-overlapping manuscript patients and 13,725 source SV records.",
        "PCAWG includes 107 manuscript patients; 106 have annotated SV records and the confirmed zero-SV case is retained in patient-level denominators.",
        "The PCAWG annotation table yields 19,655 unique exact variant records after collapsing repeated gene-annotation rows; the independent PCAWG sample summary reports 19,344 SV events across the same 106 SV-positive cases. Because the two sources use non-identical event representations, no records were removed merely to force agreement; the gene-space benchmark uses the auditable annotated variant records.",
        "PCAWG repeated rows with identical sample, coordinates, alleles and SV class were collapsed while retaining the union of overlapping gene annotations.",
        "Gene symbols were harmonized across historical and current HGNC nomenclature before panel matching.",
        "A breakpoint side was panel-associated when at least one annotated gene on that side belonged to the indicated panel version.",
        "Intergenic/no-gene annotation is evaluated independently from panel membership.",
    ]})
    drop_sets = [c for c in events.columns if c.endswith("_set")]
    event_export = events.drop(columns=drop_sets)

    with pd.ExcelWriter(OUTPUT, engine="xlsxwriter") as writer:
        notes.to_excel(writer, sheet_name="README", index=False)
        event_sum.to_excel(writer, sheet_name="Event_summary", index=False)
        patient_sum.to_excel(writer, sheet_name="Patient_summary", index=False)
        samples.to_excel(writer, sheet_name="Patient_level", index=False)
        membership.to_excel(writer, sheet_name="Panel_membership", index=False)
        event_export.loc[event_export.cohort.eq("Hayward")].to_excel(writer, sheet_name="Hayward_events", index=False)
        event_export.loc[event_export.cohort.eq("PCAWG")].to_excel(writer, sheet_name="PCAWG_events", index=False)

        wb = writer.book
        header_fmt = wb.add_format({"bold": True, "bg_color": "#D9EAF7", "border": 1})
        pct_fmt = wb.add_format({"num_format": "0.0"})
        wrap_fmt = wb.add_format({"text_wrap": True, "valign": "top"})
        for sheet_name, df in {
            "README": notes,
            "Event_summary": event_sum,
            "Patient_summary": patient_sum,
            "Patient_level": samples,
            "Panel_membership": membership,
            "Hayward_events": event_export.loc[event_export.cohort.eq("Hayward")],
            "PCAWG_events": event_export.loc[event_export.cohort.eq("PCAWG")],
        }.items():
            ws = writer.sheets[sheet_name]
            ws.freeze_panes(1, 0)
            ws.autofilter(0, 0, len(df), max(len(df.columns) - 1, 0))
            for j, col in enumerate(df.columns):
                ws.write(0, j, col, header_fmt)
                width = min(max(len(str(col)) + 2, 12), 34)
                ws.set_column(j, j, width)
            if sheet_name == "README":
                ws.set_column(0, 0, 120, wrap_fmt)
            for j, col in enumerate(df.columns):
                if "percent" in str(col):
                    ws.set_column(j, j, 20, pct_fmt)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hayward-sv", type=Path, required=True)
    parser.add_argument("--hayward-clinical", type=Path, required=True)
    parser.add_argument("--pcawg-sv", type=Path, required=True)
    parser.add_argument("--pcawg-key", type=Path, required=True)
    parser.add_argument("--pcawg-clinical", type=Path, required=True)
    parser.add_argument("--panels", type=Path, default=Path("config/msk_impact_panel_membership.tsv"))
    parser.add_argument("--output", type=Path, default=Path("results/wgs_panel_gene_space_benchmark.xlsx"))
    return parser.parse_args()


def main():
    global FILES, OUTPUT
    args = parse_args()
    FILES = {
        "hayward_sv": args.hayward_sv,
        "hayward_clinical": args.hayward_clinical,
        "pcawg_sv": args.pcawg_sv,
        "pcawg_key": args.pcawg_key,
        "pcawg_clinical": args.pcawg_clinical,
        "panels": args.panels,
    }
    OUTPUT = args.output
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    panels, membership = load_panels()
    hay_events, hay_samples = load_hayward()
    pc_events, pc_samples = load_pcawg()
    events = pd.concat([hay_events, pc_events], ignore_index=True, sort=False)
    samples = pd.concat([hay_samples, pc_samples], ignore_index=True)
    events = classify_events(events, panels)
    e_sum = event_summary(events, panels)
    p_level, p_sum = patient_summary(events, samples, panels)
    write_workbook(events, p_level, e_sum, p_sum, membership)
    print(f"Wrote {OUTPUT}")
    print("Event counts:", events.groupby("cohort").size().to_dict())
    print("Patient counts:", samples.groupby("cohort").size().to_dict())
    print(e_sum.loc[(e_sum.cohort == "Combined") & (e_sum.subtype == "All")].to_string(index=False))


if __name__ == "__main__":
    main()
