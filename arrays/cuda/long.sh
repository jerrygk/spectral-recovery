#!/bin/bash
# long.sh L minM TAG [extra sqarray_gpu options] : resumable GPU run, meant to be started detached.
#   out/TAG.txt   lines as found (appended; deduplicate with sort -u)
#   out/TAG.err   progress and summary of every (re)start
#   out/TAG.ckpt  next t1 to do (written after each chunk); a restart resumes from it
#   out/TAG.gpu.csv  GPU temperature, clock, power, utilisation every 60 s
#   out/TAG.state running / paused-hot / done / failed
# Thermal guard: if the GPU reads >= 87 C three times in a row the search is paused (SIGSTOP)
# until it reads <= 75 C, then resumed (SIGCONT).
set -u
cd "$(dirname "$0")" && mkdir -p out
L=$1 M=$2 tag=$3
shift 3
SMI=${SMI:-nvidia-smi}   # under WSL2: SMI=/usr/lib/wsl/lib/nvidia-smi
start=0
[ -s "out/$tag.ckpt" ] && start=$(cat "out/$tag.ckpt")
echo "=== start $(date -Is) L=$L minM=$M from t1=$start options: $*" >> "out/$tag.err"
./bin/sqarray_gpu "$L" "$M" --start "$start" --ckpt "out/$tag.ckpt" "$@" >> "out/$tag.txt" 2>> "out/$tag.err" &
pid=$!
echo running > "out/$tag.state"
hot=0
while kill -0 "$pid" 2> /dev/null; do
  row=$($SMI --query-gpu=timestamp,temperature.gpu,clocks.sm,power.draw,utilization.gpu,clocks_event_reasons.active --format=csv,noheader 2> /dev/null)
  echo "$row" >> "out/$tag.gpu.csv"
  temp=$(echo "$row" | cut -d, -f2 | cut -d. -f1 | tr -dc 0-9)   # integer part of e.g. " 67.90"
  if [ -n "$temp" ] && [ "$temp" -ge 87 ]; then hot=$((hot + 1)); else hot=0; fi
  if [ "$hot" -ge 3 ]; then
    kill -STOP "$pid"; echo paused-hot > "out/$tag.state"
    echo "$(date -Is) paused at ${temp} C" >> "out/$tag.err"
    while :; do
      sleep 30
      temp=$($SMI --query-gpu=temperature.gpu --format=csv,noheader | cut -d. -f1 | tr -dc 0-9)
      [ -n "$temp" ] && [ "$temp" -le 75 ] && break
    done
    kill -CONT "$pid"; echo running > "out/$tag.state"; hot=0
    echo "$(date -Is) resumed at ${temp} C" >> "out/$tag.err"
  fi
  for _ in $(seq 60); do kill -0 "$pid" 2> /dev/null || break; sleep 1; done
done
wait "$pid"; rc=$?
echo "=== end $(date -Is) exit $rc" >> "out/$tag.err"
if [ "$rc" -eq 0 ]; then echo done > "out/$tag.state"; else echo failed > "out/$tag.state"; fi
