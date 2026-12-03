# Checks that the faster code paths in find_alignments, parse_genes and motif give exactly what the slower code they
# replace gives, on the human IGH assembly and Digger output already in tests/. Run from anywhere:
#   python tests/check_speedups.py
# Exits non-zero at the first difference.
#   1. Motif.window_likelihoods == calc_prob(window) / consensus_prob for every window (exact float equality), for every
#      human IGH motif file, on the first 50 kb of IMGT000035 and of its reverse complement.
#   2. closest_ref == the reference receptor_utils gap_sequence would pick (first minimum of number_v.nt_diff).
#   3. best_ref_match == (index, score) of the first reference with the highest aligner_global.score, for IGHV, IGHD, IGHJ.
# The reference sets for 2 and 3 are the V, D and J sequences in tests/human/IGH/IMGT000035/IMGT000035.csv, plus copies
# with one to three substitutions so that each gene has several close 'alleles', as in a real reference set. Queries are
# the references, references with a changed base or an N, trimmed references, and windows of the assembly.
import csv
import glob
import os
import random

from receptor_utils import simple_bio_seq as simple
from receptor_utils.number_v import nt_diff
import digger
from digger.motif import Motif
from digger.parse_genes import closest_ref
import digger.find_alignments as fa

here = os.path.dirname(os.path.abspath(__file__))
assembly = simple.read_single_fasta(os.path.join(here, 'utr_motifs/IGH/test_seqs/IMGT000035.fasta'))
rows = list(csv.DictReader(open(os.path.join(here, 'human/IGH/IMGT000035/IMGT000035.csv'))))
random.seed(1)


def mutated(s, n):
    s = list(s)
    for p in random.sample(range(len(s)), n):
        s[p] = random.choice([b for b in 'ACGT' if b != s[p]])
    return ''.join(s)


def queries_for(refs, lo, hi):
    q = list(refs)
    for s in random.sample(refs, min(100, len(refs))):
        i = random.randrange(len(s))
        q += [s[:i] + random.choice('ACGTN') + s[i + 1:], s[random.randint(0, 3):len(s) - random.randint(0, 10)]]
    for _ in range(150):
        p = random.randrange(len(assembly) - hi)
        q.append(assembly[p:p + random.randint(lo, hi)])
    return [s for s in q if s]


# 1. motif window scan
strands = [assembly[:50000], simple.reverse_complement(assembly)[:50000]]
windows = 0
motif_files = sorted(glob.glob(os.path.join(os.path.dirname(digger.__file__), 'motifs/human/IGH/*_prob.csv')))
assert motif_files, 'no human IGH motif files found'
for f in motif_files:
    with open(f) as fi:
        m = Motif(os.path.basename(f), stream=fi)
    width = len(m.consensus)
    for s in strands:
        slow = [m.calc_prob(s[p:p + width]) / m.consensus_prob for p in range(len(s) - width + 1)]
        assert m.window_likelihoods(s).tolist() == slow, f'window likelihoods differ: {f}'
        windows += len(slow)
print(f'motif window scan: {windows} windows, all identical')

# reference sets: each sequence and two mutated copies, named so that determine_gene_type recognises the gene type
refs = {}
gapped_v = {}
for i, r in enumerate(rows):
    if len(r['seq']) < 10:
        continue
    for k, n in enumerate([0, 1, 3]):
        name = f"{r['gene_type']}-test{i}*{k + 1:02d}"
        refs[name] = mutated(r['seq'], n) if n else r['seq']
        if r['gene_type'] == 'IGHV' and r['seq_gapped'] and n == 0:
            gapped_v[name] = r['seq_gapped']

# 2. closest reference for gap_sequence
ungapped_v = {k: v.replace('.', '') for k, v in gapped_v.items()}
queries = queries_for(list(ungapped_v.values()), 250, 450)
for q in queries:
    expected = min([(k, nt_diff(q, v)) for k, v in ungapped_v.items()], key=lambda x: x[1])[0]
    assert closest_ref(q, ungapped_v) == expected, f'closest reference differs for {q}'
print(f'closest_ref: {len(queries)} queries against {len(ungapped_v)} references, all identical')

# 3. pruned allele scan
fa.locus = 'IGH'
ref = {'name': 'test', 'seqs': refs}
for gene_type, (lo, hi) in [('IGHV', (250, 450)), ('IGHD', (10, 60)), ('IGHJ', (40, 70))]:
    cands = [s for name, s in fa.get_pivot_set(ref, gene_type)[0]]
    queries = queries_for(cands, lo, hi)
    for q in queries:
        full = [fa.aligner_global.score(q, s) for s in cands]
        expected = (full.index(max(full)), max(full))
        assert fa.best_ref_match(q, ref, gene_type) == expected, f'{gene_type}: pruned scan differs for {q}'
    print(f'pruned allele scan {gene_type}: {len(queries)} queries against {len(cands)} references, all identical')
