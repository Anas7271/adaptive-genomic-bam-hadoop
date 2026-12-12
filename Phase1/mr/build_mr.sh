#!/bin/bash
# Compile BucketPartitioner.java -> p1_part.jar and p1_map.c -> p1_map (incremental)
set -euo pipefail
MR_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HADOOP_BIN="${HADOOP_HOME:-$HOME/hadoop}/bin/hadoop"

if [ ! -s "$MR_DIR/p1_part.jar" ] || [ "$MR_DIR/BucketPartitioner.java" -nt "$MR_DIR/p1_part.jar" ]; then
  echo "  Compiling BucketPartitioner.java -> p1_part.jar..."
  rm -rf "$MR_DIR/jbuild"
  mkdir -p "$MR_DIR/jbuild"
  HADOOP_CP="$("$HADOOP_BIN" classpath)"
  if javac --help 2>&1 | grep -q -- "--release"; then
    javac --release 8 -cp "$HADOOP_CP" -d "$MR_DIR/jbuild" "$MR_DIR/BucketPartitioner.java"
  else
    javac -source 8 -target 8 -cp "$HADOOP_CP" -d "$MR_DIR/jbuild" "$MR_DIR/BucketPartitioner.java"
  fi
  jar cf "$MR_DIR/p1_part.jar" -C "$MR_DIR/jbuild" .
  rm -rf "$MR_DIR/jbuild"
fi

if [ ! -s "$MR_DIR/p1_map" ] || [ "$MR_DIR/p1_map.c" -nt "$MR_DIR/p1_map" ]; then
  if command -v gcc >/dev/null 2>&1; then
    if gcc -O3 -Wall -Wextra "$MR_DIR/p1_map.c" -o "$MR_DIR/p1_map" -lm; then
      chmod +x "$MR_DIR/p1_map"
      echo "  Compiled fast C Mapper+Combiner -> p1_map"
    else
      echo "  WARNING: gcc failed to compile p1_map.c — falling back to Python mapper" >&2
      : > "$MR_DIR/p1_map"
    fi
  else
    echo "  gcc unavailable — creating empty p1_map stub (Python fallback active)"
    : > "$MR_DIR/p1_map"
  fi
fi

chmod +x "$MR_DIR/p1_map_run.sh" "$MR_DIR/p1_map.py" "$MR_DIR/p1_red.py"
