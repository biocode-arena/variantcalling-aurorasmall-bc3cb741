#!/usr/bin/env python3
"""Development integrity and reference-derived functional checks; never run by run.sh."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import re
import sys

p = argparse.ArgumentParser()
p.add_argument('score_module')
p.add_argument('reference')
p.add_argument('--vcf', nargs='*', default=[])
p.add_argument('--vcf-dir')
p.add_argument('--probe', nargs='*', default=[])
p.add_argument('--insertion', nargs='*', default=[])
p.add_argument('--package')
a = p.parse_args()
spec = importlib.util.spec_from_file_location('supplied_validator', a.score_module)
score = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = score
spec.loader.exec_module(score)
ref = score.read_contig(Path(a.reference), 'chr20').upper()
paths = {Path(x) for x in a.vcf+a.probe+a.insertion}
if a.vcf_dir:
    paths.update(Path(a.vcf_dir).glob('*.vcf'))
for path in sorted(paths):
    score.validate_vcf(path, ref)
    records = list(score._read_records(path))
    for r in records:
        assert len(re.split(r'[/|]', r.genotype)) == 2, (path, 'non-diploid GT')
        assert ref[r.position-1:r.position-1+len(r.ref)] == r.ref.upper(), (path, 'REF mismatch')
    print(f'{path}: valid, {len(records)} records, zero REF mismatches')


def norm(pos, r, alt):
    while len(r)>1 and len(alt)>1 and r[-1]==alt[-1]:
        r,alt=r[:-1],alt[:-1]
    if len(r)!=len(alt):
        while pos>0 and r[-1]==alt[-1]:
            pos-=1
            r,alt=ref[pos]+r[:-1],ref[pos]+alt[:-1]
    while len(r)>1 and len(alt)>1 and r[0]==alt[0]:
        pos,r,alt=pos+1,r[1:],alt[1:]
    return pos,r,alt


for path in a.probe:
    records=list(score._read_records(Path(path)))
    pos=10_000_000+123456
    alt='ACGT'[('ACGT'.index(ref[pos])+1)%4]
    assert len(records)==1
    r=records[0]
    assert (r.position,r.ref,r.alts,r.genotype)==(pos+1,ref[pos],(alt,),'1/1')
    print(path+': extended-CIGAR marker recovered as 1/1')
for path in a.insertion:
    records=list(score._read_records(Path(path)))
    pos=10_000_000+10000-1
    inserted=ref[10_000_000+80000:10_000_000+80050]
    expected=norm(pos,ref[pos],ref[pos]+inserted)
    assert len(records)==1
    r=records[0]
    assert len(r.alts)==1 and norm(r.position-1,r.ref,r.alts[0])==expected
    assert sorted(re.split(r'[/|]',r.genotype))==['0','1']
    print(path+': noisy 50-base insertion consensus recovered as 0/1')
if a.package:
    package=Path(a.package)
    files=[x for x in package.rglob('*') if x.is_file()]
    assert len(files)<=256 and sum(x.stat().st_size for x in files)<=2*1024*1024
    for x in package.rglob('*'):
        assert not x.is_symlink(), x
        if x.is_file():
            assert x.stat().st_size<=2*1024*1024
            assert x.read_bytes()[:4]!=b'\x7fELF', ('prebuilt binary',x)
    for name in ['run.sh','build.sh']:
        assert os.access(package/name,os.X_OK)
    metadata=json.loads((package/'tool.json').read_text())
    assert metadata['name']=='AuroraSmall' and metadata['version']=='0.1.0'
    profiles=metadata['execution_profiles']
    assert {tuple(x['read_technologies']) for x in profiles}=={('illumina',),('hifi',),('ont',)}
    assert all(x['device']=='cpu' and x['sequence_type']=='dna' for x in profiles)
    notes=(package/'NOTES.md').read_text(encoding='utf-8')
    assert len(notes.encode('utf-8'))<=65536
    for heading in ['Algorithm','Workflow','References','Development results','Limits']:
        assert len(re.findall(r'^## '+re.escape(heading)+r'\s*$',notes,re.M))==1, heading
    print(f'Package valid: {len(files)} source/report files, {sum(x.stat().st_size for x in files)} bytes, no prebuilt executable')
