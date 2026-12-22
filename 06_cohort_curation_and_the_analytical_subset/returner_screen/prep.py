import csv, glob, os
R = (os.environ.get("LEHEN_ROOT", ".") + '/3_AZA_Final')
G = R + '/01_ensemble_binning/_augmented_catalog/_clean49_remap/genomes_clean49d'
P = R + '/03_annotation/v5/per_mag_proteins'
GC = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '10_metabolic_guild_assignment', 'guild_calls_49.tsv')
RET = ['0039A__spades_concoct__23', '0039A__spades_metabat2__bin.33', '0012A__megahit_concoct__20']
dom = {d['mag_id']: d['domain'] for d in csv.DictReader(open(GC), delimiter='\t')}
bins = sorted(os.path.basename(f)[:-3] for f in glob.glob(G + '/*.fa'))
assert len(bins) == 49 and all(b in dom for b in bins) and all(r in bins for r in RET)
def fa(path):
    n, s = None, []
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            if n: yield n, ''.join(s)
            n, s = line[1:].split()[0], []
        else: s.append(line.strip())
    if n: yield n, ''.join(s)
with open('bin_domain.tsv', 'w') as o:
    for b in bins: o.write(f'{b}\t{dom[b]}\n')
arc, ret, faa = open('arch.fa', 'w'), open('returners.fa', 'w'), open('all49.faa', 'w')
nprot = 0
for b in bins:
    contigs = {}
    for n, s in fa(f'{G}/{b}.fa'):
        n = n.split('~')[-1]; contigs[n] = s
        if dom[b] == 'Archaea': arc.write(f'>{b}~{n}\n{s}\n')
        if b in RET: ret.write(f'>{b}~{n}\n{s}\n')
    for n, s in fa(f'{P}/{b}.faa'):
        if n.rsplit('_', 1)[0] in contigs:
            faa.write(f'>{b}~{n}\n{s.rstrip("*")}\n'); nprot += 1
print('bins', len(bins), 'archaeal', sum(dom[b] == 'Archaea' for b in bins), 'proteins', nprot)
