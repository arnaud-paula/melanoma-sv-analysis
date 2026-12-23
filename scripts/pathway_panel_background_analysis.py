#!/usr/bin/env python3
"""Exploratory panel-background sensitivity analysis for displayed pathways."""

import argparse
from pathlib import Path
import pandas as pd
from scipy.stats import hypergeom

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--recurrent-genes', type=Path, default=Path('config/recurrent_sv_genes.tsv'))
parser.add_argument('--panels', type=Path, default=Path('config/msk_impact_panel_membership.tsv'))
parser.add_argument('--pathways', type=Path, default=Path('config/pathway_definitions.tsv'))
parser.add_argument('--output', type=Path, default=Path('results/pathway_panel_background_analysis.xlsx'))
args = parser.parse_args()

recurrent_df = pd.read_csv(args.recurrent_genes, sep='\t')
panel_df = pd.read_csv(args.panels, sep='\t')
recurrent = set(recurrent_df['gene'].dropna().astype(str).str.strip())

pathway_df = pd.read_csv(args.pathways, sep='\t')
ras_mapk = set(pathway_df.loc[pathway_df.pathway_group.eq('RAS–MAPK'), 'gene'])
p53_ddr_cell_cycle = set(pathway_df.loc[
    pathway_df.pathway_group.eq('p53/DNA damage repair/cell cycle'), 'gene'
])
pathways = {
    'RAS–MAPK pathway displayed in Figure 4E': ras_mapk,
    'p53/DNA damage repair/cell-cycle pathways displayed in Figure 4F': p53_ddr_cell_cycle,
}
versions = {
    'V3 (341 genes)': 'MSK-IMPACT V3',
    'V5 (410 genes)': 'MSK-IMPACT V5',
    'V6 (468 genes)': 'MSK-IMPACT V6',
    'V7 (505 genes)': 'MSK-IMPACT V7',
}

rows = []
for version, col in versions.items():
    panel = set(panel_df.loc[panel_df[col].astype(str).str.upper().eq('Y'), 'Hugo_Symbol'])
    recurrent_on_panel = recurrent & panel
    temp = []
    for pathway, genes in pathways.items():
        universe = len(panel)
        pathway_on_panel = genes & panel
        observed_genes = recurrent_on_panel & genes
        expected = len(recurrent_on_panel) * len(pathway_on_panel) / universe
        p = hypergeom.sf(len(observed_genes) - 1, universe, len(pathway_on_panel), len(recurrent_on_panel))
        temp.append({
            'panel_version': version,
            'pathway_group': pathway,
            'panel_genes': universe,
            'recurrent_SV_genes_on_panel': len(recurrent_on_panel),
            'pathway_genes_on_panel': len(pathway_on_panel),
            'observed_recurrent_pathway_genes': len(observed_genes),
            'expected_recurrent_pathway_genes': expected,
            'recurrent_genes_in_pathway_percent': 100 * len(observed_genes) / len(recurrent_on_panel),
            'panel_genes_in_pathway_percent': 100 * len(pathway_on_panel) / universe,
            'hypergeometric_p_value': p,
            'observed_genes': '; '.join(sorted(observed_genes)),
        })
    # Benjamini-Hochberg adjustment across the two displayed pathway groups per panel.
    order = sorted(range(len(temp)), key=lambda i: temp[i]['hypergeometric_p_value'])
    qvals = [None] * len(temp)
    running = 1.0
    for rank_rev, idx in reversed(list(enumerate(order, start=1))):
        q = min(running, temp[idx]['hypergeometric_p_value'] * len(temp) / rank_rev)
        running = q
        qvals[idx] = q
    for item, q in zip(temp, qvals):
        item['BH_q_value_two_displayed_groups'] = q
        rows.append(item)

summary = pd.DataFrame(rows)

gene_rows = []
all_genes = sorted(recurrent | ras_mapk | p53_ddr_cell_cycle)
panel_sets = {
    version: set(panel_df.loc[panel_df[col].astype(str).str.upper().eq('Y'), 'Hugo_Symbol'])
    for version, col in versions.items()
}
for gene in all_genes:
    gene_rows.append({
        'gene': gene,
        'recurrently_SV_affected_in_Table_S1': gene in recurrent,
        'displayed_RAS_MAPK_group': gene in ras_mapk,
        'displayed_p53_DDR_cell_cycle_group': gene in p53_ddr_cell_cycle,
        **{version: gene in genes for version, genes in panel_sets.items()},
    })
membership = pd.DataFrame(gene_rows)

notes = pd.DataFrame({'Analysis notes': [
    'Purpose: assess whether the pathway patterns displayed in Figure 4E–F persist when the background universe is restricted to genes included in each MSK-IMPACT panel version.',
    'Input set: 47 unique genes recurrently affected by SVs in Table S1.',
    'Pathway groups: genes explicitly displayed in Figure 4E and 4F; composite labels such as KRAS/HRAS/NRAS were expanded.',
    'Test: one-sided upper-tail hypergeometric test using the indicated panel gene set as the universe.',
    'The two displayed pathway groups were adjusted within each panel version using Benjamini–Hochberg correction.',
    'This is an exploratory post hoc sensitivity analysis. The displayed pathways were selected for biological relevance after DAVID review and were not prespecified confirmatory hypotheses.',
    'The p53/DNA damage repair/cell-cycle display is a composite custom grouping rather than one canonical pathway definition.',
]})

args.output.parent.mkdir(parents=True, exist_ok=True)
with pd.ExcelWriter(args.output, engine='xlsxwriter') as writer:
    notes.to_excel(writer, sheet_name='README', index=False)
    summary.to_excel(writer, sheet_name='Panel_background_test', index=False)
    membership.to_excel(writer, sheet_name='Gene_membership', index=False)
    wb = writer.book
    hdr = wb.add_format({'bold': True, 'bg_color': '#D9EAF7', 'border': 1, 'text_wrap': True})
    num = wb.add_format({'num_format': '0.000E+00'})
    wrap = wb.add_format({'text_wrap': True, 'valign': 'top'})
    for sh, df in [('README', notes), ('Panel_background_test', summary), ('Gene_membership', membership)]:
        ws = writer.sheets[sh]
        ws.freeze_panes(1, 0)
        ws.autofilter(0, 0, len(df), len(df.columns)-1)
        for j, c in enumerate(df.columns):
            ws.write(0, j, c, hdr)
            ws.set_column(j, j, min(max(len(c)+2, 14), 34))
        if sh == 'README': ws.set_column(0, 0, 120, wrap)
        if sh == 'Panel_background_test':
            for c in ['hypergeometric_p_value', 'BH_q_value_two_displayed_groups']:
                j = df.columns.get_loc(c)
                ws.set_column(j, j, 20, num)

print(args.output)
