#!/usr/bin/env python3
"""Development-only normalized allele/dosage comparison; not hap.py."""
import bisect
import gzip
import json
import pathlib
import sys

query, truth, fasta, bed, prefix = sys.argv[1:]
ref = ''.join(line.strip() for line in open(fasta) if not line.startswith('>')).upper()
intervals = [tuple(map(int, x.split()[1:3])) for x in open(bed) if x.startswith('chr20\t')]
starts = [x[0] for x in intervals]


def confident(p):
    k = bisect.bisect_right(starts, p) - 1
    return k >= 0 and p < intervals[k][1]


def norm(p, r, a):
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    if len(r) != len(a):
        while p > 0 and r[-1] == a[-1]:
            p -= 1
            r, a = ref[p] + r[:-1], ref[p] + a[:-1]
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        p, r, a = p + 1, r[1:], a[1:]
    return p, r, a


def load(path):
    result = {}
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)) as f:
        for line in f:
            if line.startswith('#'):
                continue
            x = line.rstrip().split('\t')
            if x[0] != 'chr20' or x[6] not in ('PASS', '.'):
                continue
            p = int(x[1]) - 1
            if not confident(p):
                continue
            alleles = [x[3].upper()] + x[4].upper().split(',')
            gt = x[9].split(':')[0].replace('|', '/').split('/')
            for j, a in enumerate(alleles[1:], 1):
                dosage = gt.count(str(j))
                if not dosage or a in ('.', '*'):
                    continue
                r = alleles[0]
                if len(r) == len(a):
                    for k, (rb, ab) in enumerate(zip(r, a)):
                        if rb != ab:
                            key = (p + k, rb, ab)
                            result[key] = (dosage, line.rstrip())
                else:
                    key = norm(p, r, a)
                    result[key] = (dosage, line.rstrip())
    return result


q, t = load(query), load(truth)
metrics = {}
with open(prefix + '.diff.tsv', 'w') as diff:
    for typ in ('SNV', 'INDEL'):
        keys = lambda d: {k for k in d if ('SNV' if len(k[1]) == len(k[2]) else 'INDEL') == typ}
        qk, tk = keys(q), keys(t)
        tp = {k for k in qk & tk if q[k][0] == t[k][0]}
        wrong = {k for k in qk & tk if q[k][0] != t[k][0]}
        fp, fn = qk - tp, tk - tp
        metrics[typ] = dict(tp=len(tp), fp=len(fp), fn=len(fn), gt_errors=len(wrong), precision=len(tp)/len(qk) if qk else 0, recall=len(tp)/len(tk) if tk else 0, f1=2*len(tp)/(len(qk)+len(tk)) if qk or tk else 0)
        for label, keys_ in [('FP', fp), ('FN', fn)]:
            for k in sorted(keys_):
                src = q if label == 'FP' else t
                diff.write('\t'.join([typ, label, str(k[0]+1), k[1], k[2], str(src[k][0]), src[k][1]]) + '\n')
metrics['mean_f1'] = (metrics['SNV']['f1'] + metrics['INDEL']['f1'])/2
print(json.dumps(metrics, indent=2))
pathlib.Path(prefix + '.json').write_text(json.dumps(metrics, indent=2)+'\n')
