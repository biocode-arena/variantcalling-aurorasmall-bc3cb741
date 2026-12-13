#!/usr/bin/env bash
set -euo pipefail
tool_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
g++ -O3 -std=c++17 -fopenmp -pthread -Wall -Wextra "$tool_dir/caller.cpp" -o "$tool_dir/aurora"
