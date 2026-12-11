#!/bin/bash
if [ -s ./p1_map ]; then
  chmod +x ./p1_map
  exec ./p1_map rmap.tsv
else
  exec python3 ./p1_map.py rmap.tsv
fi
