#!/usr/bin/env python3
"""Construct parser stress inputs from the supplied reference, not an accuracy set."""
import argparse
import gzip
import struct
import zlib

p = argparse.ArgumentParser()
p.add_argument('bam')
p.add_argument('reference')
p.add_argument('output')
p.add_argument('--platform', choices=['PACBIO', 'ONT'], required=True)
p.add_argument('--insertion-test', action='store_true')
a = p.parse_args()
ref = ''.join(x.strip() for x in open(a.reference) if not x.startswith('>')).upper()
with gzip.open(a.bam, 'rb') as src:
    assert src.read(4) == b'BAM\1'
    header = src.read(struct.unpack('<I', src.read(4))[0])
    header = header.replace(b'PL:ILLUMINA', b'PL:'+a.platform.encode())
    raw = src.read(4)
    prefix = bytearray(b'BAM\1'+struct.pack('<I', len(header))+header+raw)
    refs = []
    for _ in range(struct.unpack('<I', raw)[0]):
        raw = src.read(4)
        n = struct.unpack('<I', raw)[0]
        name = src.read(n)
        refs.append(name.rstrip(b'\0').decode())
        prefix.extend(raw+name+src.read(4))


def record(pos, seq, cigar, name, flag=0):
    rspan = sum(c>>4 for c in cigar if (c&15) in (0,2,3,7,8))
    aux = b''
    if len(cigar) > 65535:
        aux = b'CGBI'+struct.pack('<I', len(cigar))+struct.pack('<'+'I'*len(cigar), *cigar)
        cigar = [(len(seq)<<4)|4, (rspan<<4)|3]
    name = name.encode()+b'\0'
    core = struct.pack('<iiIIiiii', refs.index('chr20'), pos, (60<<8)|len(name), (flag<<16)|len(cigar), len(seq), -1, -1, 0)
    codes = {'A':1, 'C':2, 'G':4, 'T':8, 'N':15}
    packed = bytearray((len(seq)+1)//2)
    for i,b in enumerate(seq):
        packed[i//2] |= codes.get(b,15) << (4 if i%2==0 else 0)
    body = core+name+struct.pack('<'+'I'*len(cigar), *cigar)+packed+bytes([35])*len(seq)+aux
    return struct.pack('<I', len(body))+body


start = 10_000_000
if a.insertion_test:
    locus = start+10000
    inserted = ref[start+80000:start+80050]
    for i in range(35):
        s = start+3*i
        if i < 17:
            ins = list(inserted)
            for j in ((i*7)%50, (i*7+19)%50):
                ins[j] = 'ACGT'[('ACGT'.index(ins[j])+1)%4]
            seq = ref[s:locus]+''.join(ins)+ref[locus:s+20000]
            cigar = [(locus-s)<<4,(50<<4)|1,(s+20000-locus)<<4]
        else:
            seq = ref[s:s+20000]
            cigar = [20000<<4]
        prefix.extend(record(s,seq,cigar,f'{i:016x}'))
else:
    probe = start+123456
    alternate = 'ACGT'[('ACGT'.index(ref[probe])+1)%4]
    seq = list(ref[start-25000:start+475000])
    seq[probe-start+25000] = alternate
    cigar = [(70000<<4)|5, (25000<<4)|4]+[(6<<4)]*75000+[(25000<<4)|4, (90000<<4)|5]
    prefix.extend(record(start, ''.join(seq), cigar, '0123456789abcdef'))
    seq = list(ref[start+1:start+500001])
    seq[probe-start-1] = alternate
    prefix.extend(record(start+1, ''.join(seq), [500000<<4], 'abcdef0123456789'))
    prefix.extend(record(start+2, ref[start+2:start+10002], [10000<<4], '0123456789abcdef', 2048))
    seq = list(ref[probe-1000:probe+1000])
    seq[1000] = alternate
    prefix.extend(record(probe-1000,''.join(seq),[2000<<4],'fedcba9876543210'))
with open(a.output, 'wb') as dst:
    for i in range(0,len(prefix),60000):
        block = prefix[i:i+60000]
        comp = zlib.compressobj(6,zlib.DEFLATED,-15)
        data = comp.compress(block)+comp.flush()
        dst.write(b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00')
        dst.write(struct.pack('<H', 18+len(data)+8-1)+data+struct.pack('<II',zlib.crc32(block),len(block)))
    dst.write(bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000'))
if a.insertion_test:
    print('Wrote 35 reference-derived 20 kb reads; 17 carry the same 50-base insertion with two different errors each')
else:
    print('Wrote two 500 kb primary reads, a 2 kb probe read, a 75,004-operation CG CIGAR, soft/hard clips, and a supplementary record; all primary reads support one marker SNP')
