import os
import csv, collections
R = (os.environ.get("LEHEN_ROOT", ".") + '/3_AZA_Final')
RET = {'0039A__spades_concoct__23': 'Citrobacter freundii', '0039A__spades_metabat2__bin.33': 'Arachnia',
       '0012A__megahit_concoct__20': 'Oleispirillum sp900079695'}
ARC = {'K00399','K00401','K00402','K03421','K03422','K00577','K00578','K00579','K00580','K00581','K00582','K00583',
       'K00584','K00319','K00320','K13942','K00440','K00442','K00443','K03041','K03042','K03044','K03045','K03047',
       'K03053','K03055','K03056','K03058'}
l1 = collections.defaultdict(list)
for d in csv.DictReader(open(R + '/03_annotation/v5/kofam_full/v5_kofam_long.tsv', encoding='utf-8'), delimiter='\t'):
    if d['mag_id'] in RET and d['ko'] in ARC:
        l1[d['orf_id'].split('~')[-1].rsplit('_', 1)[0], d['mag_id']].append(d['ko'])
best = collections.defaultdict(dict)
for line in open('dmnd_best2.tsv'):
    cl, dom, q, s, pid, ln, ql, sl, ev, bs = line.rstrip('\n').split('\t')
    best[q][(cl, dom)] = float(bs)
genes = collections.defaultdict(lambda: [0, 0])
for q, h in best.items():
    b, orf = q.split('~'); c = orf.rsplit('_', 1)[0]
    a, ba = h.get(('lt90', 'Archaea'), 0), h.get(('lt90', 'Bacteria'), 0)
    genes[(c, b)][0] += 1
    if a > ba: genes[(c, b)][1] += 1
l3 = sum(1 for _ in open('ret_vs_arch.paf'))
out = []
for b, nm in RET.items():
    cs = [k for k in genes if k[1] == b]
    flag = [(c, genes[(c, b)]) for c, bb in cs if genes[(c, b)][1] > 0]
    maj = [(c, g) for c, g in flag if g[1] >= 2 and g[1] / g[0] > 0.5]
    out.append(f'{nm}: contigs with hits {len(cs)}; L1 archaeal marker KOs: {dict((k[0], v) for k, v in l1.items() if k[1] == b) or "none"}; '
               f'contigs with >=1 gene of archaeal best hit (L2, below 90 %): {len(flag)}; with a majority of >=2 such genes: {maj or "none"}')
out.append(f'L3 alignments of returner contigs to the archaeal MAGs (asm10): {l3}')
open('screen_result.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
