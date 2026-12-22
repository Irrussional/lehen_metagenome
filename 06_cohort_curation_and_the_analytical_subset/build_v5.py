#!/usr/bin/env python3
import csv
import os
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path((os.environ.get("LEHEN_ROOT", ".") + '/3_AZA_Final/01_ensemble_binning/_augmented_catalog'))
V2 = ROOT / 'multibin_v2'
V5 = ROOT / 'multibin_v5'

MERGE_ANI = 95.0
MERGE_AF = 51.0
DROP_COMP_MAX = 50.0
DROP_KEEPER_COMP_MIN = 75.0
DROP_ANI = 95.0
DROP_AF = 70.0

ALLVSALL = Path('/tmp/v5_check/v2_98_allvsall.tsv')

V5.mkdir(exist_ok=True)
(V5 / 'drep_out' / 'dereplicated_genomes').mkdir(parents=True, exist_ok=True)
(V5 / 'refs').mkdir(exist_ok=True)

winners_score = {}
with open(V2 / 'drep_out' / 'data_tables' / 'Wdb.csv') as f:
    rdr = csv.DictReader(f)
    for row in rdr:
        winners_score[row['genome'].replace('.fa','')] = float(row['score'])
winners = set(winners_score)
print(f'v2 winners: {len(winners)}')

clusters = {}
with open(V2 / 'drep_out' / 'data_tables' / 'Cdb.csv') as f:
    rdr = csv.DictReader(f)
    for row in rdr:
        clusters[row['genome'].replace('.fa','')] = (row['primary_cluster'], row['secondary_cluster'])

v2_meta = {}
with open(V2 / 'INTEGRATED_METADATA_v2.tsv') as f:
    rdr = csv.DictReader(f, delimiter='\t')
    for row in rdr:
        cls = row.get('gtdbtk_classification', '') or ''
        family = ''
        genus = ''
        species = ''
        for part in cls.split(';'):
            p = part.strip()
            if p.startswith('f__'): family = p[3:]
            if p.startswith('g__'): genus = p[3:]
            if p.startswith('s__'): species = p[3:]
        try: cga = float(row['closest_genome_ani']) if row.get('closest_genome_ani') else 0
        except (ValueError, TypeError): cga = 0
        v2_meta[row['bin']] = {
            'species': species,
            'genus': genus,
            'family': family,
            'comp': float(row['completeness']) if row['completeness'] else 0,
            'cont': float(row['contamination']) if row['contamination'] else 0,
            'gtdbtk': cls,
            'cga': cga,
        }

if not ALLVSALL.exists():
    print('Running fastANI all-vs-all on v2 winners...')
    ALLVSALL.parent.mkdir(parents=True, exist_ok=True)
    qlist = ALLVSALL.parent / 'v2_98.list'
    with open(qlist, 'w') as f:
        for w in sorted(winners):
            f.write(str(V2 / 'drep_out' / 'dereplicated_genomes' / (w + '.fa')) + '\n')
    subprocess.run(['fastANI', '--ql', str(qlist), '--rl', str(qlist),
                    '-o', str(ALLVSALL), '--threads', '16', '--fragLen', '3000'],
                   check=True)

forward = {}
with open(ALLVSALL) as f:
    for line in f:
        parts = line.strip().split('\t')
        q = Path(parts[0]).stem
        r = Path(parts[1]).stem
        if q == r: continue
        if q not in winners or r not in winners: continue
        ani = float(parts[2])
        af = int(parts[3]) / int(parts[4]) * 100
        forward[(q, r)] = (ani, af)

pair_max_ani = {}
pair_max_af = {}
for (q, r), (ani, af) in forward.items():
    key = tuple(sorted([q, r]))
    pair_max_ani[key] = max(pair_max_ani.get(key, 0), ani)
    pair_max_af[key] = max(pair_max_af.get(key, 0), af)

merge_edges = []
merge_basis = {}
for (a, b), ani in pair_max_ani.items():
    if ani < MERGE_ANI: continue
    if pair_max_af[(a, b)] < MERGE_AF: continue
    g_a = v2_meta[a]['genus']; g_b = v2_meta[b]['genus']
    if not (g_a and g_b and g_a == g_b):
        continue
    merge_edges.append((a, b))
    sp_a = v2_meta[a]['species']; sp_b = v2_meta[b]['species']
    cga_a = v2_meta[a]['cga']; cga_b = v2_meta[b]['cga']
    if sp_a and sp_b and sp_a == sp_b and cga_a >= 95.0 and cga_b >= 95.0:
        merge_basis[tuple(sorted([a, b]))] = 'species_confirmed'
    else:
        merge_basis[tuple(sorted([a, b]))] = 'genus_only'
print(f'RULE 1 merge edges (same genus, ANI >= {MERGE_ANI}%, AF >= {MERGE_AF}%): {len(merge_edges)}')
print(f'   - species_confirmed (cga >= 95% on both): {sum(1 for v in merge_basis.values() if v == "species_confirmed")}')
print(f'   - genus_only (no species call or cga < 95%): {sum(1 for v in merge_basis.values() if v == "genus_only")}')

parent = {w: w for w in winners}
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb: parent[ra] = rb

for a, b in merge_edges:
    union(a, b)

merge_comps = defaultdict(list)
for w in winners:
    merge_comps[find(w)].append(w)

post_merge_keepers = set()
absorbed_into = {}
for cid, members in merge_comps.items():
    species_confirmed = [m for m in members if v2_meta[m]['cga'] >= 95.0 and v2_meta[m]['species']]
    if species_confirmed:
        keeper = max(species_confirmed, key=lambda m: winners_score[m])
    else:
        keeper = max(members, key=lambda m: winners_score[m])
    post_merge_keepers.add(keeper)
    for m in members:
        if m != keeper:
            absorbed_into[m] = keeper
print(f'After RULE 1: {len(post_merge_keepers)} keepers, {len(absorbed_into)} absorbed into merge clusters')

dropped = set()
drop_record = []
for X in post_merge_keepers:
    if v2_meta[X]['comp'] >= DROP_COMP_MAX: continue
    best = None
    for Y in post_merge_keepers:
        if X == Y: continue
        if v2_meta[Y]['comp'] < DROP_KEEPER_COMP_MIN: continue
        if (X, Y) not in forward: continue
        ani, af_x_qry = forward[(X, Y)]
        if ani >= DROP_ANI and af_x_qry >= DROP_AF:
            if best is None or af_x_qry > best[2]:
                best = (Y, ani, af_x_qry)
    if best is not None:
        dropped.add(X)
        drop_record.append({
            'dropped_bin': X, 'comp_dropped': v2_meta[X]['comp'],
            'redundant_with': best[0], 'comp_keeper': v2_meta[best[0]]['comp'],
            'ani': best[1], 'small_as_qry_af': best[2],
            'reason': f'comp<50% AND mostly contained in larger keeper (small_as_qry_AF >= {DROP_AF}%)',
        })

print(f'RULE 2 drop count: {len(dropped)}')

final_keepers = post_merge_keepers - dropped
print(f'v5 final keepers: {len(final_keepers)} (collapsed from {len(winners)} v2 winners)')
print(f'  - merged into larger keeper (RULE 1): {len(absorbed_into)}')
print(f'  - dropped as redundant fragments (RULE 2): {len(dropped)}')
print(f'  - singleton: {len([k for k in final_keepers if k not in {ki for ki, mi in merge_comps.items() if len(mi) > 1}])}')

keeper_absorbs = defaultdict(list)
for absorbed, keeper in absorbed_into.items():
    keeper_absorbs[keeper].append(absorbed)

def _strongest_qualifying_edge(bin_x, component_members):
    best = None
    for m in component_members:
        if m == bin_x: continue
        k2 = tuple(sorted([bin_x, m]))
        if k2 not in merge_basis: continue
        ani_x = pair_max_ani.get(k2, 0)
        af_x = pair_max_af.get(k2, 0)
        if best is None or af_x > best[2]:
            best = (m, ani_x, af_x)
    return best

comp_by_keeper = defaultdict(list)
for absorbed, keeper in absorbed_into.items():
    comp_by_keeper[keeper].append(absorbed)
for keeper in list(comp_by_keeper.keys()):
    comp_by_keeper[keeper].append(keeper)

with open(V5 / 'MERGE_RECORD.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['absorbed_bin','absorbed_into','primary_cluster_absorbed','primary_cluster_keeper',
                'pairwise_ani_to_keeper','larger_af_to_keeper',
                'qualifying_edge_partner','qualifying_edge_ani','qualifying_edge_af',
                'genus','species_absorbed','species_keeper','merge_basis','comment'])
    for absorbed, keeper in sorted(absorbed_into.items()):
        if keeper not in final_keepers:
            continue
        key = tuple(sorted([absorbed, keeper]))
        ani_k = pair_max_ani.get(key, 0)
        af_k = pair_max_af.get(key, 0)
        sp_a = v2_meta[absorbed]['species'] or '(none)'
        sp_k = v2_meta[keeper]['species'] or '(none)'
        g = v2_meta[absorbed]['genus'] or '(none)'
        basis = merge_basis.get(key, 'chained_via_intermediate')
        comment = 'direct fastANI edge (RULE 1)' if (key in merge_basis) else 'absorbed via single-linkage chain in same-genus component'
        members = comp_by_keeper.get(keeper, [])
        qe = _strongest_qualifying_edge(absorbed, members)
        if qe is not None:
            qe_partner, qe_ani, qe_af = qe
        else:
            qe_partner, qe_ani, qe_af = '(none)', 0, 0
        w.writerow([absorbed, keeper, clusters[absorbed][0], clusters[keeper][0],
                    f'{ani_k:.4f}', f'{af_k:.4f}',
                    qe_partner, f'{qe_ani:.4f}', f'{qe_af:.4f}',
                    g, sp_a, sp_k, basis, comment])

with open(V5 / 'DROP_RECORD.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['dropped_bin','comp_dropped','redundant_with_keeper','comp_keeper',
                'pairwise_ani','small_as_query_af','reason'])
    for d in sorted(drop_record, key=lambda x: -x['small_as_qry_af']):
        w.writerow([d['dropped_bin'], f'{d["comp_dropped"]:.2f}',
                    d['redundant_with'], f'{d["comp_keeper"]:.2f}',
                    f'{d["ani"]:.4f}', f'{d["small_as_qry_af"]:.4f}', d['reason']])

with open(V5 / 'v5_winners.txt', 'w') as f:
    for k in sorted(final_keepers):
        f.write(k + '\n')

with open(V2 / 'INTEGRATED_METADATA_v2.tsv') as f:
    v2_rows = list(csv.reader(f, delimiter='\t'))
v2_header = v2_rows[0]
bin_idx = v2_header.index('bin')

v5_header = v2_header + ['absorbs_v2_bins', 'merged_n', 'max_member_completeness', 'cohort_role']
with open(V5 / 'INTEGRATED_METADATA_v5.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(v5_header)
    for row in v2_rows[1:]:
        b = row[bin_idx]
        if b not in final_keepers: continue
        absorbs = keeper_absorbs.get(b, [])
        merged_n = 1 + len(absorbs)
        members = [b] + absorbs
        max_comp = max(v2_meta[m]['comp'] for m in members)
        if max_comp >= 90: role = 'analytical_HQ_>=90'
        elif max_comp >= 75: role = 'analytical_near_complete_75-90'
        elif max_comp >= 50: role = 'analytical_medium_50-75'
        else: role = 'recruitment_only_<50'
        w.writerow(row + [';'.join(absorbs), str(merged_n), f'{max_comp:.2f}', role])

with open(V2 / 'per_bin_coverage_matrix.tsv') as f:
    mat_rows = list(csv.reader(f, delimiter='\t'))
mat_header = mat_rows[0]
mat_bin_idx = mat_header.index('bin')
sum_cols = [i for i, c in enumerate(mat_header) if c.startswith('mean_cov_') or c.startswith('rel_abund_')]
max_cols = [i for i, c in enumerate(mat_header) if c.startswith('covered_frac_')]
row_by_bin = {row[mat_bin_idx]: row for row in mat_rows[1:]}

with open(V5 / 'per_bin_coverage_matrix.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(mat_header)
    for keeper in sorted(final_keepers):
        if keeper not in row_by_bin: continue
        out_row = list(row_by_bin[keeper])
        for absorbed in keeper_absorbs.get(keeper, []):
            if absorbed not in row_by_bin: continue
            ar = row_by_bin[absorbed]
            for ci in sum_cols:
                out_row[ci] = f'{float(out_row[ci]) + float(ar[ci]):.6f}'
            for ci in max_cols:
                out_row[ci] = f'{max(float(out_row[ci]), float(ar[ci])):.6f}'
        w.writerow(out_row)

import csv as _csv3
v5_mapping = {}
with open(V5 / 'per_bin_coverage_matrix.tsv') as f:
    rdr = _csv3.DictReader(f, delimiter='\t')
    sums = defaultdict(float)
    for row in rdr:
        for tp in ['T1','T2','T3','T4']:
            sums[tp] += float(row[f'rel_abund_{tp}'])
    for tp in ['T1','T2','T3','T4']:
        v5_mapping[tp] = sums[tp]

with open(V5 / 'mapping_rates_summary.txt', 'w') as f:
    f.write('# Mapping rates: v5 final cohort (post merge + drop)\n')
    f.write('Sample | tp | mapped_to_v5_cohort_pct | unmapped_pct\n')
    sample_map = {'T1':'0039A','T2':'0012A','T3':'0026A','T4':'0031A'}
    for tp in ['T1','T2','T3','T4']:
        mp = v5_mapping[tp]
        f.write(f'{sample_map[tp]} | {tp} | {mp:.4f} | {100-mp:.4f}\n')

v2_fasta_dir = V2 / 'drep_out' / 'dereplicated_genomes'
v5_fasta_dir = V5 / 'drep_out' / 'dereplicated_genomes'
for p in v5_fasta_dir.glob('*.fa'):
    p.unlink()
for k in final_keepers:
    src = v2_fasta_dir / (k + '.fa')
    dst = v5_fasta_dir / (k + '.fa')
    os.symlink(src, dst)

v5_catalog = V5 / 'refs' / 'catalog_multibin_v5.fa'
n_contigs = 0; n_bp = 0
with open(V2 / 'refs' / 'catalog_multibin_v2.fa') as src, open(v5_catalog, 'w') as dst:
    keep = False
    for line in src:
        if line.startswith('>'):
            bin_part = line[1:].split('~', 1)[0]
            keep = bin_part in final_keepers
            if keep:
                n_contigs += 1
                dst.write(line)
        else:
            if keep:
                dst.write(line)
                n_bp += len(line.strip())
print(f'v5 catalog: {n_contigs} contigs, {n_bp} bp')

print('\nMerge components (size > 1):')
component_members = defaultdict(list)
for absorbed, keeper in absorbed_into.items():
    component_members[keeper].append(absorbed)
for keeper in sorted(component_members.keys()):
    members = [keeper] + component_members[keeper]
    print(f'  Keeper: {keeper} ({len(members)} members)')
    for m in sorted(members, key=lambda x: -v2_meta[x]['comp']):
        sp = v2_meta[m]['species'] or 'Unclassified'
        marker = ' [keeper]' if m == keeper else ''
        print(f'    - {m}  comp={v2_meta[m]["comp"]:5.1f}%  sp="{sp}"  cga={v2_meta[m]["cga"]:.1f}%{marker}')

print('\nDropped bins:')
for d in sorted(drop_record, key=lambda x: -x['small_as_qry_af']):
    print(f'  - {d["dropped_bin"]} (comp {d["comp_dropped"]:5.1f}%) → mostly inside {d["redundant_with"]} (comp {d["comp_keeper"]:5.1f}%)  ANI={d["ani"]:.2f}%  AF={d["small_as_qry_af"]:.2f}%')

print(f'\nDone. Outputs in {V5}')
