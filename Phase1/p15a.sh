#!/bin/bash
# ============================================================
#  p15a.sh  —  Phase 1.5A : ADAPTIVE + HLPT BaseProfiler MR
#              (2% bedcov Contiguous Prefix-Sum + HLPT Speeds)
#  Logic    : Phase1/mr/{mr_common.sh, split_utils.py, p1_map.c,
#                       p1_red.py, BucketPartitioner.java}
#  Usage    : bash Phase1/p15a.sh [bench | 22 | 20 | 21 | MT]
# ============================================================
set -euo pipefail

PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$PHASE1_DIR/mr/mr_common.sh"

run_samaddar_mr adaptive "${1:-bench}"
