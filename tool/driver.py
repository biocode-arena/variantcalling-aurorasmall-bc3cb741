#!/usr/bin/env python3
"""Stream BAM decompression using Python's standard library."""
import gzip
import os
import pathlib
import subprocess
import sys


def main():
    bam, ref, out, threads = sys.argv[1:]
    nthreads = int(threads)
    if nthreads < 1:
        raise ValueError('threads must be a positive integer')
    if hasattr(os, 'sched_getaffinity'):
        allowed = sorted(os.sched_getaffinity(0))
        os.sched_setaffinity(0, allowed[:nthreads])
    exe = pathlib.Path(__file__).resolve().with_name('aurora')
    proc = subprocess.Popen([str(exe), ref, out, threads], stdin=subprocess.PIPE)
    try:
        with gzip.open(bam, 'rb') as src:
            while data := src.read(1024 * 1024):
                proc.stdin.write(data)
        proc.stdin.close()
    except BaseException:
        proc.kill()
        proc.wait()
        raise
    raise SystemExit(proc.wait())


if __name__ == '__main__':
    main()
