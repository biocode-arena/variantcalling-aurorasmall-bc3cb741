#!/usr/bin/env bash
set -euo pipefail
tool_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
if [[ $# -ne 4 ]]; then
  echo 'Usage: run.sh reads.bam ref.fa out.vcf threads' >&2
  exit 2
fi
if [[ ! -x "$tool_dir/aurora" ]]; then
  "$tool_dir/build.sh"
fi
export OMP_NUM_THREADS="$4"
export OPENBLAS_NUM_THREADS=1
exec python3 "$tool_dir/driver.py" "$@"
