#!/bin/bash
# chain1.sh TAG : gates, then tuning of every arm of the H2 block and the R1 arms
T=$1; D=/workspace/pods/$POD/tools
bash $D/gates.sh $T
bash $D/tune_all.sh $T gpu_perpair gpu_perpair_pyfb gpu_perpair0 gpu_perpair0_pyfb gpu_perpair_base gpu_perpair_base_pyfb gpu_perpair0_base gpu_perpair0_base_pyfb gpu_countfilter gpu_countfilter_pyfb gpu_sharedpred gpu_trie gpu_trieonly
echo CHAIN1_DONE
