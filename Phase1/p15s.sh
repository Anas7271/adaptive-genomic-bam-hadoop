#!/bin/bash
# ============================================================
#  p15s.sh  —  Phase 1.5S : STATIC Samaddar BaseProfiler MR
#              (Uniform Coordinate Slicing + BucketPartitioner)
#  Logic    : Phase1/mr/{mr_common.sh, split_utils.py, p1_map.c,
#                       p1_red.py, BucketPartitioner.java}
#  Usage    : bash Phase1/p15s.sh [bench | 22 | 20 | 21 | MT]
# ============================================================
set -euo pipefail

PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$PHASE1_DIR/mr/mr_common.sh"

run_samaddar_mr static "${1:-bench}"
