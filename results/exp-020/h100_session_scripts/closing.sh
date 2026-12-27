#!/bin/bash
# closing.sh TAG... (env: POD BUCKET): token scan of every file under out/, then the bucket sync (small artifacts only)
P=/workspace/pods/$POD
hits=$(grep -rIlE 'hf_[A-Za-z0-9]{20,}|sk-[A-Za-z0-9]{20,}|RUNPOD_API|api[_-]?key' $P/out 2>/dev/null); if [ -n "$hits" ]; then echo "TOKEN-LIKE STRINGS IN: $hits"; exit 2; fi; echo "scan clean"
find $P/out -type f -size +50M
hf buckets sync $P/out $BUCKET/research/results/exp-020/$POD/out_pod --exclude '*.pt' --exclude '*.pth' --exclude '*.ckpt' --exclude '*.bin' --exclude '*.pkl' --exclude '*.pickle' --exclude '*.safetensors' 2>&1 | tail -n 2
