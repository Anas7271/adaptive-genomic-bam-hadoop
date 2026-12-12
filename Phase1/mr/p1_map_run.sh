#!/bin/bash
MAP_BIN=""
TMP_BIN=""
if [ -s ./p1_map ]; then
  if [ -x ./p1_map ]; then
    MAP_BIN="./p1_map"
  else
    chmod +x ./p1_map 2>/dev/null || true
    if [ -x ./p1_map ]; then
      MAP_BIN="./p1_map"
    else
      TMP_BIN="./p1_map_exec_$$"
      if cp ./p1_map "$TMP_BIN" 2>/dev/null && chmod +x "$TMP_BIN" 2>/dev/null; then
        MAP_BIN="$TMP_BIN"
      fi
    fi
  fi
fi

if [ -n "$MAP_BIN" ] && "$MAP_BIN" --help >/dev/null 2>&1; then
  exec "$MAP_BIN" rmap.tsv
else
  [ -n "$TMP_BIN" ] && rm -f "$TMP_BIN" 2>/dev/null || true
  exec python3 ./p1_map.py rmap.tsv
fi
