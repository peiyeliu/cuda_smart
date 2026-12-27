#!/bin/bash
# chain_n7605.sh TAG (env POD ARCH PODKEY GPUNAME LIMIT_BYTES): R3 size_n7605 as two interleaved three-arm cells in default mode (<coordinator>'s fallback 2026-12-21):
#   cell n7605_a = gpu_perpair, gpu_countfilter, gpu_trie     (3 arms resident, about 166 GiB = 71% of L)
#   cell n7605_b = gpu_sharedpred, gpu_trieonly, gpu_countfilter (countfilter is the reference in both)
# Each 1 + 5. Stops on a non-zero cell exit (idle thermal, guard kill, flags).
T=$1; D=/workspace/pods/$POD/tools
bash $D/cell.sh $T n7605_a 'TIMING R3 size_n7605 cell A (3 arms, default mode)' R3 size_n7605 gpu_perpair,gpu_countfilter,gpu_trie 5; rc=$?
echo "n7605_a rc=$rc $(date -u +%T)"; [ $rc -ne 0 ] && { echo CHAIN_STOPPED_AT n7605_a; exit $rc; }
bash $D/cell.sh $T n7605_b 'TIMING R3 size_n7605 cell B (3 arms, default mode, countfilter = reference)' R3 size_n7605 gpu_sharedpred,gpu_trieonly,gpu_countfilter 5; rc=$?
echo "n7605_b rc=$rc $(date -u +%T)"; echo CHAIN_N7605_DONE; exit $rc
