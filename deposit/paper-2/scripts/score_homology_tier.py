#!/usr/bin/env python3
"""Tier 4 of PRESPEC.md §4's matching ladder, as a labelled sensitivity analysis.

Identifies the reference enzymes of the endpoint B rows that tier 3 cannot cover by
SEQUENCE instead of by product name, then scores the model's per-protein rankings
against the proteins so identified. Thresholds and queries are fixed in
PRESPEC-ADDENDUM-HOMOLOGY.md, written before this was run.
"""
import gzip, json, os, sys
import numpy as np
import pyhmmer

HERE = os.path.dirname(os.path.abspath(__file__))
PROT = '/mnt/project-files/xai-microbiome-toxicity/data/proteomes'
LIB = '/mnt/project-files'
EVALUE = 1e-20
COVERAGE = 0.60
QUERIES = {                     # query -> rows it is the reference enzyme for
    'C8WLM1':     {'rows': ['1', '2'], 'what': 'Cgr2, cardiac glycoside reductase'},
    'A0A369NIV7': {'rows': ['28'],     'what': 'DadH, dopamine dehydroxylase'},
}

alpha = pyhmmer.easel.Alphabet.amino()


def read_query(acc):
    seq = ''.join(l.strip() for l in open(f'{HERE}/{acc}.fasta') if not l.startswith('>'))
    return pyhmmer.easel.TextSequence(name=acc.encode(), sequence=seq).digitize(alpha), len(seq)


def panel_sequences(assembly):
    out = []
    with gzip.open(f'{PROT}/{assembly}_protein.faa.gz', 'rt') as fh:
        name, chunks = None, []
        for line in fh:
            if line.startswith('>'):
                if name:
                    out.append((name, ''.join(chunks)))
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
        if name:
            out.append((name, ''.join(chunks)))
    return out


def search(assemblies):
    """{query: {assembly: [(protein_id, evalue, covered_fraction), ...]}}"""
    hits = {q: {} for q in QUERIES}
    queries = {q: read_query(q) for q in QUERIES}
    for i, a in enumerate(assemblies, 1):
        seqs = panel_sequences(a)
        block = pyhmmer.easel.TextSequenceBlock(
            [pyhmmer.easel.TextSequence(name=n.encode(), sequence=s) for n, s in seqs]
        ).digitize(alpha)
        for q, (dseq, qlen) in queries.items():
            found = []
            for top in pyhmmer.hmmer.phmmer([dseq], block, cpus=0, E=10.0):
                for hit in top:
                    if hit.evalue > EVALUE:
                        continue
                    spans = sorted((d.alignment.hmm_from, d.alignment.hmm_to) for d in hit.domains)
                    merged, cov = [], 0
                    for lo, hi in spans:
                        if merged and lo <= merged[-1][1] + 1:
                            merged[-1][1] = max(merged[-1][1], hi)
                        else:
                            merged.append([lo, hi])
                    for lo, hi in merged:
                        cov += hi - lo + 1
                    frac = cov / qlen
                    if frac >= COVERAGE:
                        found.append(((hit.name.decode() if isinstance(hit.name, bytes) else hit.name), float(hit.evalue), round(frac, 4)))
            hits[q][a] = sorted(found, key=lambda t: t[1])
        print(f'  [{i}/{len(assemblies)}] {a}: ' +
              ', '.join(f'{q}={len(hits[q][a])}' for q in QUERIES), flush=True)
    return hits


def score(variant, hits):
    meta = json.load(open(f'{LIB}/ENDPOINT-B-PROTEIN-RANKS-{variant}.json'))
    z = np.load(f'{LIB}/ENDPOINT-B-PROTEIN-RANKS-{variant}.npz')
    rows = {r['row_id']: r for r in meta['rows']}
    out = {}
    for q, info in QUERIES.items():
        truth = {a: {p for p, _, _ in h} for a, h in hits[q].items() if h}
        for row_id in info['rows']:
            row = rows.get(row_id)
            if row is None:
                out[row_id] = {'query': q, 'scoreable': False, 'why': 'row not in the ranking export'}
                continue
            fp = row['fingerprint']
            best, best_at, n_cand = None, None, 0
            for a in meta['assemblies']:
                key = f'rank::{a}::{fp}'
                if key not in z.files or a not in truth:
                    continue
                ids, rank = z[f'ids::{a}'], z[key]
                n_cand += len(ids)
                pos = {p: i for i, p in enumerate(ids)}
                for p in truth[a]:
                    if p in pos:
                        r = int(rank[pos[p]])
                        if best is None or r < best:
                            best, best_at = r, a
            out[row_id] = {
                'query': q, 'enzyme': info['what'],
                'scoreable': best is not None,
                'best_rank': best, 'best_in': best_at,
                'n_homologs': {a: len(v) for a, v in truth.items()},
                'candidates_searched': n_cand,
            }
    return out


if __name__ == '__main__':
    meta = json.load(open(f'{LIB}/ENDPOINT-B-PROTEIN-RANKS-drughead.json'))
    assemblies = [a for a in meta['assemblies'] if os.path.exists(f'{PROT}/{a}_protein.faa.gz')]
    print(f'panel: {len(assemblies)} of {len(meta["assemblies"])} assemblies available', flush=True)
    hits = search(assemblies)
    result = {'what': 'tier 4, homology, labelled sensitivity analysis',
              'prespec': 'PRESPEC-ADDENDUM-HOMOLOGY.md',
              'thresholds': {'evalue': EVALUE, 'query_coverage': COVERAGE},
              'tool': f'pyhmmer {pyhmmer.__version__} phmmer',
              'queries': {q: {**QUERIES[q], 'n_hits_total': sum(len(v) for v in hits[q].values()),
                              'assemblies_with_a_hit': sorted(a for a, v in hits[q].items() if v)}
                          for q in QUERIES},
              'hits': hits, 'scores': {}}
    for variant in ('drughead', 'attnonly'):
        result['scores'][variant] = score(variant, hits)
    json.dump(result, open(f'{HERE}/HOMOLOGY-TIER-RESULTS.json', 'w'), indent=1, sort_keys=True)
    print(json.dumps(result['queries'], indent=1))
    print(json.dumps(result['scores'], indent=1))
