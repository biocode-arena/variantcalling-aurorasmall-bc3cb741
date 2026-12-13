#!/usr/bin/env python3
"""Make reproducible development subsets or platform-header smoke-test inputs."""
import argparse
import gzip
import hashlib
import struct
import zlib

p = argparse.ArgumentParser()
p.add_argument('input')
p.add_argument('output')
p.add_argument('--fraction', type=float, default=1)
p.add_argument('--seed', default='1')
p.add_argument('--platform', choices=['ILLUMINA', 'PACBIO', 'ONT', 'NONE'])
args = p.parse_args()


class BGZF:
    def __init__(self, path):
        self.f = open(path, 'wb')
        self.buf = bytearray()

    def block(self, data):
        comp = zlib.compressobj(6, zlib.DEFLATED, -15)
        payload = comp.compress(data) + comp.flush()
        size = 18 + len(payload) + 8
        self.f.write(b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00')
        self.f.write(struct.pack('<H', size-1))
        self.f.write(payload)
        self.f.write(struct.pack('<II', zlib.crc32(data), len(data)))

    def write(self, data):
        self.buf.extend(data)
        while len(self.buf) >= 60000:
            self.block(self.buf[:60000])
            del self.buf[:60000]

    def close(self):
        if self.buf:
            self.block(self.buf)
        self.block(b'')
        self.f.close()


kept = total = 0
dst = BGZF(args.output)
with gzip.open(args.input, 'rb') as src:
    magic = src.read(4)
    assert magic == b'BAM\1'
    header = src.read(struct.unpack('<I', src.read(4))[0])
    if args.platform == 'NONE':
        header = header.replace(b'PL:', b'XX:')
    elif args.platform:
        for old in [b'PL:ILLUMINA', b'PL:PACBIO', b'PL:ONT']:
            if old in header:
                header = header.replace(old, b'PL:'+args.platform.encode(), 1)
                break
    dst.write(magic + struct.pack('<I', len(header)) + header)
    raw = src.read(4)
    dst.write(raw)
    for _ in range(struct.unpack('<I', raw)[0]):
        raw = src.read(4)
        dst.write(raw)
        dst.write(src.read(struct.unpack('<I', raw)[0]+4))
    while raw := src.read(4):
        record = src.read(struct.unpack('<I', raw)[0])
        total += 1
        nname = record[8]
        name = record[32:32+nname-1]
        val = int.from_bytes(hashlib.blake2b(name+args.seed.encode(), digest_size=8).digest(), 'little')
        if val / 2**64 < args.fraction:
            dst.write(raw + record)
            kept += 1
dst.close()
print(f'Kept {kept} of {total} alignments')
