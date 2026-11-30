#!/bin/bash
PY=${PY:-python}
$PY experiments/exp-003/t8_e2e.py 100k 16 && $PY experiments/exp-003/t8_e2e.py full 16
