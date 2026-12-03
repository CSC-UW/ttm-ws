#!/bin/bash
# t45s45_cx's and t45s45_cxg's saved fits admitted again with the scores taken on other residuals
# (../rescore_admission.py: carry, admitted, mf45, snr45), each variant scored by score.py and score_pulses.py.
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
H=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/template_hybrid
OUT=$H/rescored
for run in t45s45_cx t45s45_cxg; do
    ( cd $INV && PYTHONPATH=$INV:$HOME/projects/ttm-ws/packages/ttm/src $PY rescore_admission.py $H/$run $OUT --jobs 16 ) \
        >> $OUT/$run.log 2>&1 || { echo "$run rescore failed"; continue; }
    echo "$run rescored"
    for v in carry admitted mf45 snr45; do
        R=$OUT/${run}__$v
        ( cd $INV/template_hybrid && PYTHONPATH=$HOME/projects/ttm-ws/packages/ttm/src $PY score.py $R \
            && PYTHONPATH=$HOME/projects/ttm-ws/packages/ttm/src $PY score_pulses.py $R ) >> $R/score.log 2>&1 \
            || { echo "$R score failed"; continue; }
        echo "$R scored"
    done
done
echo "all done"
