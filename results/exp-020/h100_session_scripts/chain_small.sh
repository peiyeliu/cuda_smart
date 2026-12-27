#!/bin/bash
# chain_small.sh TAG (env POD ARCH PODKEY GPUNAME LIMIT_BYTES): R3 size_n300, size_n600, size_union1155, each a TIMING cell of 5 arms, 1 + 5, one after the other.
# Stops the chain when a cell exits non-zero (idle thermal check, STOP_FLAGS, guard) and after any STOP_FLAGS.txt. Every cell must end by 00:25Z (checked before each start).
T=$1; D=/workspace/pods/$POD/tools; A=gpu_perpair,gpu_sharedpred,gpu_countfilter,gpu_trie,gpu_trieonly
for c in size_n300 size_n600 size_union1155; do
  now=$(date -u +%s); lim=$(date -u -d "${CHAIN_LATEST_START:-2026-12-22T00:07:00Z}" +%s)
  [ $now -gt $lim ] && { echo "SKIP $c: after latest start"; continue; }
  bash $D/cell.sh $T ${c#size_} "TIMING R3 $c" R3 $c $A 5; rc=$?
  echo "$c rc=$rc $(date -u +%T)"
  [ $rc -ne 0 ] && { echo "CHAIN_STOPPED_AT $c"; exit $rc; }
done
echo CHAIN_SMALL_DONE
