#!/bin/bash
set -u
BIN=/home/kiqueluv/git/Modeling-project/anthill
OUT=/home/kiqueluv/git/Modeling-project/results/experiments.csv
printf 'seed,temp_id,food_id,init_workers,init_larvae,days,final_workers,peak_workers,final_larvae,peak_larvae,final_food,min_food,repro_reserve,extinct,end_tick\n' > "$OUT"
TEMPS=(TEMPLADO TROPICAL ARIDO INVERNAL)
FOODS=(ESTANDAR ABUNDANTE ESCASA)
WORKERS=(50 200 800)
SEEDS=$(seq 1 10)
count=0
for T in "${TEMPS[@]}"; do
  for F in "${FOODS[@]}"; do
    for W in "${WORKERS[@]}"; do
      L=$(( W / 10 ))
      for S in $SEEDS; do
        line=$("$BIN" --seed "$S" --temp "$T" --food "$F" --workers "$W" --larvae "$L" --days 365 --csv --quiet 2>/dev/null)
        if [ -n "$line" ]; then echo "$line" >> "$OUT"; fi
        count=$((count+1))
      done
    done
  done
done
echo "Total runs: $count"
wc -l "$OUT"
