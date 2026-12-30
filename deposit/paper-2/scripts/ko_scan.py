import sys, os, glob, csv
import pyhmmer
from pyhmmer.easel import SequenceFile
from pyhmmer.plan7 import HMMFile

ko_thr = {}
with open('/tmp/kofam/ko_list') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        t = row['threshold'].strip()
        if t in ('-', ''):      # kofamscan skips KOs without a threshold
            continue
        ko_thr[row['knum']] = (float(t), row['score_type'].strip())

allow = {l.strip() for l in open('/tmp/parksrc/valid_metabolism_kos.txt') if l.strip()}
print('ko_list with threshold', len(ko_thr), 'allow-list', len(allow), flush=True)

with SequenceFile('/tmp/kcheck/query.faa', digital=True) as sf:
    seqs = sf.read_block()
print('queries', len(seqs), flush=True)

hits_by_seq = {}
files = sorted(glob.glob('/tmp/kofam/profiles/K*.hmm'))
print('profiles', len(files), flush=True)

def hmms():
    for p in files:
        ko = os.path.basename(p)[:-4]
        if ko not in ko_thr:
            continue
        with HMMFile(p) as hf:
            for h in hf:
                yield h

n = 0
for top in pyhmmer.hmmsearch(hmms(), seqs, cpus=4, bit_cutoffs=None):
    ko = top.query.name; ko = ko.decode() if isinstance(ko, bytes) else ko
    thr, stype = ko_thr[ko]
    for hit in top:
        score = hit.score if stype == 'full' else max((d.score for d in hit.domains), default=-1e9)
        if score >= thr:
            hits_by_seq.setdefault(hit.name.decode() if isinstance(hit.name, bytes) else hit.name, []).append((ko, round(score, 1), stype))
    n += 1
    if n % 2000 == 0:
        print('scanned', n, flush=True)

out = {}
for s in seqs:
    name = s.name.decode() if isinstance(s.name, bytes) else s.name
    ks = sorted(hits_by_seq.get(name, []), key=lambda x: -x[1])
    allowed = [k for k in ks if k[0] in allow]
    out[name] = dict(kos=ks, any_ko=bool(ks), allowed=allowed, in_allow=bool(allowed))
import json
json.dump(out, open('/tmp/kcheck/scan_result.json', 'w'), indent=1)
print('wrote scan_result.json', flush=True)
