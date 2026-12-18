#!/bin/bash
# As run on tononi-2 with the library at f92c627 (685f3d8 and later change only a docstring): the blocks up to and
# including the one headed "Added after cut/ was deleted" on 2026-12-16, the TTM-003-48H re-sort block on
# 2026-12-17, the TTM-003-48H-2 block on 2026-12-17 and 18. Paths are as they were then. On 2026-12-17 TTM-003-48H's
# main was renamed main_pre_2026-12-16 and its resort main, and on 2026-12-18 TTM-003-48H-2's main and resort were
# renamed the same way (subjects/ttm-003/README.md), so those two sessions' main and resort below are now
# main_pre_2026-12-16 and main; TTM-003-SD1's main ($SD1) keeps its name.
# OUT and SD1CUT are scratch directories (not kept): the rebuilt banks, and TTM-003-SD1's cut seed sort and bank.
# Two cut seed sorts were made before this study, at 2114195 (templates from 500 random spikes then):
# - TTM-003-48H's by `ttm-sort all --run cut`, stopped after the seed: $R/cut/seed_sort and its bank $R/cut/bank0.npz.
#   cut/ was deleted after this script ran; $R/resort/seed_sort (ttm-sort at f92c627) holds the same clusters
#   (results/seed_clusters.txt).
# - TTM-003-SD1's by `sd1_seed.py $SD1 $SD1CUT A1_CH22`: $SD1CUT/seed_sort and its bank $SD1CUT/bank0_cut.npz.
set -e
OUT=/tmp/claude-295375638/s/662177834774/scratchpad/checks/allspikes
SD1CUT=/tmp/claude-295375638/s/662177834774/scratchpad/checks/sd1
D=/nvme/neuropixels/tetrode_data
R=$D/2026-10-20_09-02-12/sortings_carry; H2=$D/2026-11-03_09-01-38/sortings_carry/main; SD1=$D/2026-11-07_09-29-59/sortings_carry/main
PY="nice -n 19 env PYTHONPATH=/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/packages/ttm/src /Users/gfindlay@ad.wisc.edu/projects/ttm-ws/.venv/bin/python"
cd "$(dirname "$0")"
{
  echo "## seconds of bad periods per tetrode in window 0"
  $PY window0_bad.py $D/2026-10-20_09-02-12 $D/2026-11-03_09-01-38 $D/2026-11-07_09-29-59
} > results/window0_bad.txt 2>&1
{
  echo "## MountainSort5 seed clusters, TTM-003-48H: main vs bad periods cut out (cut, at 2114195)"
  $PY seed_clusters.py $R/main/seed_sort $R/cut/seed_sort
  echo "## cut (at 2114195) vs resort (at f92c627)"
  $PY seed_clusters.py $R/cut/seed_sort $R/resort/seed_sort
} 2>&1 | grep -v "Warning\|warn" > results/seed_clusters.txt
{
  echo "## seed banks rebuilt from a seed sort (time and peak memory of cr.seed_bank alone; MountainSort5 not rerun)"
  $PY rebuild_seed.py $R/main $R/main/seed_sort 0 CH22 $OUT/h48_nocut_500.npz 500
  $PY rebuild_seed.py $R/main $R/main/seed_sort 0 CH22 $OUT/h48_nocut_all.npz
  $PY rebuild_seed.py $R/main $R/cut/seed_sort 1 CH22 $OUT/h48_cut_500.npz 500
  $PY rebuild_seed.py $R/main $R/cut/seed_sort 1 CH22 $OUT/h48_cut_all.npz
  $PY rebuild_seed.py $H2 $H2/seed_sort 1 A1_CH22 $OUT/h48_2_all.npz
  $PY rebuild_seed.py $SD1 $SD1CUT/seed_sort 1 A1_CH22 $OUT/sd1_cut_all.npz
} 2>&1 | grep -v "it/s\|Warning\|warn" > results/rebuild.txt
SAME='import sys, numpy as np; from ttm import carry as cr; a, b = cr.Bank.load(sys.argv[1]), cr.Bank.load(sys.argv[2]); print(sys.argv[3], all(np.array_equal(getattr(a, k), getattr(b, k)) for k in ("ids", "group", "T")))'
{
  $PY -c "$SAME" $R/main/bank0.npz $OUT/h48_nocut_500.npz "TTM-003-48H, 500-spike rebuild from main's seed sort equals main's bank0.npz:"
  $PY -c "$SAME" $R/cut/bank0.npz $OUT/h48_cut_500.npz "TTM-003-48H, 500-spike rebuild from the cut seed sort equals the cut run's bank0.npz:"
  echo "## 500 random spikes: bad periods cut out vs main"
  echo "TTM-003-48H"; $PY same_tetrodes.py $R/main/bank0.npz $OUT/h48_cut_500.npz
  echo "TTM-003-SD1"; $PY same_tetrodes.py $SD1/bank0.npz $SD1CUT/bank0_cut.npz
  echo "## every spike: bad periods cut out vs not"
  echo "TTM-003-48H"; $PY same_tetrodes.py $OUT/h48_nocut_all.npz $OUT/h48_cut_all.npz
  echo "## units matched by shift-cosine (0.9 or more, greedy), A vs B"
  $PY compare_banks.py "TTM-003-48H, every spike alone (main vs every spike, main's seed sort)" $R/main/bank0.npz $OUT/h48_nocut_all.npz
  $PY compare_banks.py "TTM-003-48H, 500 random spikes, cut (main vs the cut seed sort)" $R/main/bank0.npz $OUT/h48_cut_500.npz
  $PY compare_banks.py "TTM-003-48H, the new seed (main vs every spike, cut seed sort)" $R/main/bank0.npz $OUT/h48_cut_all.npz
  $PY compare_banks.py "TTM-003-48H-2 (main vs every spike, main's seed sort; no bad periods in window 0)" $H2/bank0.npz $OUT/h48_2_all.npz
  $PY compare_banks.py "TTM-003-SD1, 500 random spikes, cut (main vs the cut seed sort)" $SD1/bank0.npz $SD1CUT/bank0_cut.npz
  $PY compare_banks.py "TTM-003-SD1, the new seed (main vs every spike, cut seed sort)" $SD1/bank0.npz $OUT/sd1_cut_all.npz
} 2>&1 | grep -v "Warning\|warn" > results/banks.txt
$PY tt10_merge.py 2>&1 | grep -v "it/s\|Warning\|warn" > results/tt10_merge.txt
{
  echo "## re-seeds rebuilt from the main runs' re-seed sorts, bad periods as the runs read them"
  echo "TTM-003-48H"; $PY reseed_rebuild.py $R/main CH22 12,24,36,48,60,72,84
  echo "TTM-003-48H-2"; $PY reseed_rebuild.py $H2 A1_CH22 12,24,36,48,60,72,84
} 2>&1 | grep "^w\|^TTM\|^##\|Error\|Traceback" > results/reseeds.txt
{
  echo "## clusters of the re-seeds whose admission differs, as reseed_rebuild.py found (500 random / every spike)"
  echo "TTM-003-48H"; $PY reseed_diff.py $R/main CH22 36:15 48:13,15 72:1
  echo "TTM-003-48H-2"; $PY reseed_diff.py $H2 A1_CH22 72:2
  echo "## the units main admitted from those clusters (its log: TTM-003-48H w36 2023, w48 2024 and 2025, w72 2035;"
  echo "## TTM-003-48H-2 w72 2034), in main's analyzer"
  $PY unit_fate.py $R/main 2023 2024 2025 2035
  $PY unit_fate.py $H2 2034
} 2>&1 | grep "^w\|^  TT\|^TTM\|^##\|^20\|Error\|Traceback" > results/reseed_diff.txt
{
  echo "## TTM-003-48H's window 48 (bad periods on every tetrode, sorted with them in): spikes inside bad periods"
  $PY bad_share.py $R/main CH22 48 39 41 42
} 2>&1 | grep "^w\|^##\|Error\|Traceback" > results/bad_share.txt
# Added after cut/ was deleted: the re-sort's seed bank, TTM-003-SD1's seed clusters, and seed-bank timings
# paired by session (each rebuild once, one after another, while the re-sort and another lab pipeline ran).
{
  $PY -c "$SAME" $R/resort/bank0.npz $OUT/h48_cut_all.npz "TTM-003-48H, the re-sort's bank0.npz equals the every-spike rebuild from the cut seed sort:"
  echo "## MountainSort5 seed clusters, TTM-003-SD1: main vs bad periods cut out (at 2114195)"
  $PY seed_clusters.py $SD1/seed_sort $SD1CUT/seed_sort
} 2>&1 | grep -v "Warning\|warn" > results/added.txt
{
  echo "## seed banks rebuilt from a seed sort, 500 random spikes then every spike (time and peak memory of cr.seed_bank alone)"
  for args in "$R/main $R/main/seed_sort 0 CH22 $OUT/t_h48" "$H2 $H2/seed_sort 0 A1_CH22 $OUT/t_h48_2" "$SD1 $SD1CUT/seed_sort 1 A1_CH22 $OUT/t_sd1"; do
    set -- $args
    $PY rebuild_seed.py $1 $2 $3 $4 $5_500.npz 500
    $PY rebuild_seed.py $1 $2 $3 $4 $5_all.npz
  done
} 2>&1 | grep -v "it/s\|Warning\|warn" > results/timing.txt
# The re-sorts (sortings_carry/resort, ttm-sort at f92c627) against main, with ../periodic-signals/'s
# compare_cleaned.py over the whole session, beside the whole-session replicate dither_full of main.
P=../periodic-signals
$PY $P/compare_cleaned.py $R/main $R/resort results/resort_vs_main_48h
$PY $P/replicate_summary.py results/resort_48h_summary.csv resort=results/resort_vs_main_48h dither_full=$P/results/dither_full_48h
{ echo "## TTM-003-48H re-sort, TT7"; $PY pair_check.py $R/resort 24.5 24 25 2027
  echo "## TTM-003-48H main, TT7"; $PY pair_check.py $R/main 24.5 24 25; } 2>&1 | grep -v -i "warn" > results/resort_48h_tt7.txt
# TTM-003-48H-2's re-sort against main, under the names they had then (since 2026-12-18 resort is main and main is
# main_pre_2026-12-16).
S=$D/2026-11-03_09-01-38/sortings_carry
$PY $P/compare_cleaned.py $S/main $S/resort results/resort_vs_main_48h2
$PY $P/replicate_summary.py results/resort_48h2_summary.csv resort=results/resort_vs_main_48h2
{ echo "## seconds of bad periods per tetrode in the re-seed windows"
  $PY window_bad.py $D/2026-11-03_09-01-38 12,24,36,48,60,72,84
  echo "## MountainSort5 re-seed clusters, main vs resort (TT4 and every tetrode that differs)"
  for w in 12 24 36 48 60 72 84; do echo "w$w"; $PY seed_clusters.py $S/main/reseed_sorts/reseed_w$w $S/resort/reseed_sorts/reseed_w$w | grep "TT4:\|False"; done
  echo "## TT4 banks after re-seeds 60 and 84"
  $PY bank_compare.py $S/main $S/resort 60 3 2031
  $PY bank_compare.py $S/main $S/resort 84 3 2038
  echo "## TT4 unit 2003's carried template, main vs resort"
  $PY unit_track.py $S/main $S/resort 2003 12
  echo "## TT4 unit 2003's accepted spikes in single windows, resort against main's TT4 units"
  for w in 36 37 38 42; do $PY window_overlap.py $S/main $S/resort $w 2003 13,14,15,2003,2013; done
  echo "## TT4 units in 3 h blocks"
  $PY unit_windows.py $S/main $S/resort 13,14,15,2003,2013,2037 2003,2031,2038 6
} 2>&1 | grep -v -i "warn" > results/resort_48h2_tt4.txt
# TTM-002-48H's re-sort against main, under the names they had then (since 2026-12-18 resort is main and main is
# main_pre_2026-12-16). replicate_summary.py's row "all" and column new_np were added on 2026-12-18 and
# results/resort_48h_summary.csv and results/resort_48h2_summary.csv written again with them.
S=$D/2026-09-24_09-03-22/sortings_carry
$PY $P/compare_cleaned.py $S/main $S/resort results/resort_vs_main_ttm002_48h
$PY $P/replicate_summary.py results/resort_ttm002_48h_summary.csv resort=results/resort_vs_main_ttm002_48h
{ echo "## re-seeds as logged"
  for r in main resort; do echo "$r"; grep -E "seed: |reseed after window" $S/$r/ttm-sort.log | sed 's/^\[[0-9:]*\] //'; done
  echo "## seconds of bad periods per tetrode in the seed and re-seed windows"
  $PY window_bad.py $D/2026-09-24_09-03-22 0,12,24,36,48,60,72,84,96
  echo "## MountainSort5 seed clusters, main vs resort (tetrodes identical, of 16)"
  $PY seed_clusters.py $S/main/seed_sort $S/resort/seed_sort | grep -c "identical True"
  echo "## MountainSort5 re-seed clusters, main vs resort (every tetrode that differs)"
  for w in 12 24 36 48 60 72 84; do echo "w$w"; $PY seed_clusters.py $S/main/reseed_sorts/reseed_w$w $S/resort/reseed_sorts/reseed_w$w | grep "False" | cut -c1-120; done
  echo "## banks after re-seeds 48 (TT5, TT4) and 72 (TT15)"
  $PY bank_compare.py $S/resort $S/main 48 4 2005
  $PY bank_compare.py $S/main $S/resort 48 3 2004
  $PY bank_compare.py $S/main $S/resort 72 14 2020
} 2>&1 | grep -v -i "warn" > results/resort_ttm002_48h.txt
