#!/usr/bin/env bash
# Run `python main.py <meshA> <meshB>` for many pairs from <DATA>/<dataset>/decimated/.
# Edit DEC / the pair lists below, then run:  ./run_pairs.sh
# Comment out a run_dataset line at the bottom to skip that dataset.

DATA=/Users/bartuakyurek/Documents/GitHub/data/ys
DEC=2000          # decimation level: 2000 or 3000
PY=python

# run_dataset <dataset> <prefix> <digits> <pairs...>
#   file = $DATA/<dataset>/decimated/<prefix><zero-padded id>_dec$DEC.off
#   pair = "a-b"; ids are zero-padded to <digits> (0 = no padding / use as-is)
run_dataset() {
  local ds=$1 prefix=$2 digits=$3; shift 3
  local pair a b fa fb
  for pair in "$@"; do
    a=${pair%-*}; b=${pair#*-}
    if [ "$digits" -gt 0 ]; then
      a=$(printf "%0${digits}d" "$((10#$a))"); b=$(printf "%0${digits}d" "$((10#$b))")
    fi
    fa="$DATA/$ds/decimated/${prefix}${a}_dec${DEC}.off"
    fb="$DATA/$ds/decimated/${prefix}${b}_dec${DEC}.off"
    echo "=== $ds $pair"
    if [ ! -f "$fa" ] || [ ! -f "$fb" ]; then echo "  !! missing file, skipping: $fa / $fb"; continue; fi
    $PY main.py "$fa" "$fb" || echo "  !! failed: $ds $pair"
  done
}

# ---- pair lists (edit freely) ----
SCAPE_PAIRS=(68-52 0-69 1-60 0-1 52-69)
TOPKIDS_PAIRS=($(for i in $(seq 1 25); do echo "0-$i"; done))   # 0-1 ... 0-25
SHREC07_PAIRS=(16-17 17-18 16-18)
HUMAN10_PAIRS=(a-b1)
SCAPET_PAIRS=(0-3 20-60 67-37 15-67 7-8 22-36)   # note: scapet has no mesh015

# ---- datasets: name, file prefix, zero-pad digits ----
run_dataset scape   mesh 3 "${SCAPE_PAIRS[@]}"
run_dataset topkids kid  2 "${TOPKIDS_PAIRS[@]}"
run_dataset shrec07 ""   0 "${SHREC07_PAIRS[@]}"
run_dataset human10 ""   0 "${HUMAN10_PAIRS[@]}"
run_dataset scapet  mesh 3 "${SCAPET_PAIRS[@]}"
