#!/usr/bin/env python3
"""Inspect supplied development alignments at command-line positions."""
import gzip
import struct
import sys
from collections import defaultdict

bam = sys.argv[1]
positions = [int(x)-1 for x in sys.argv[2:]]
data = defaultdict(list)
with gzip.open(bam, 'rb') as f:
    assert f.read(4) == b'BAM\1'
    h = f.read(struct.unpack('<i', f.read(4))[0])
    n = struct.unpack('<i', f.read(4))[0]
    refs = []
    for _ in range(n):
        refs.append(f.read(struct.unpack('<i', f.read(4))[0]).rstrip(b'\0').decode())
        f.read(4)
    while size := f.read(4):
        raw = f.read(struct.unpack('<i', size)[0])
        rid, start, bn, fn, lseq = struct.unpack_from('<iiIIi', raw)
        flag, nc, ln, mq = fn >> 16, fn & 65535, bn & 255, (bn >> 8) & 255
        if rid < 0 or refs[rid] != 'chr20' or flag & (4|256|512|1024|2048):
            continue
        cig = struct.unpack_from('<'+'I'*nc, raw, 32+ln)
        end = start+sum(c>>4 for c in cig if (c&15) in (0,2,3,7,8))
        ps = [p for p in positions if start <= p < end]
        if not ps:
            continue
        off = 32+ln+4*nc
        sq = raw[off:off+(lseq+1)//2]
        seq = ''.join('=ACMGRSVTWYHKDBN'[(sq[i//2]>>(4 if i%2==0 else 0))&15] for i in range(lseq))
        quals = raw[off+(lseq+1)//2:off+(lseq+1)//2+lseq]
        rp, qp, obs, events = start, 0, {}, []
        for c in cig:
            op, length = c&15, c>>4
            if op in (0,7,8):
                for p in ps:
                    if rp <= p < rp+length:
                        q = qp+p-rp
                        obs[p] = f'{seq[q]} q={quals[q]} cycle={q}/{lseq}'
                rp, qp = rp+length, qp+length
            elif op == 1:
                events.append(f'I@{rp}:{seq[qp:qp+length]}')
                qp += length
            elif op in (2,3):
                events.append(f'D@{rp}:{length}')
                for p in ps:
                    if rp <= p < rp+length:
                        obs[p] = 'deletion'
                rp += length
            elif op == 4:
                qp += length
        cigar = ''.join(str(c>>4)+'MIDNSHP=X'[c&15] for c in cig)
        for p in ps:
            data[p].append(f'{obs.get(p, "?")} mq={mq} strand={"-" if flag&16 else "+"} start={start+1} cigar={cigar} events={",".join(events)}')
for p in positions:
    print(f'\nPOSITION {p+1}')
    print('\n'.join(data[p]))
