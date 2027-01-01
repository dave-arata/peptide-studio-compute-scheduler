#!/usr/bin/env bash
set -eu
umask 077
cd "$HOME/PeptideStudio/boltz-034"
export BOLTZ_CACHE="${BOLTZ_CACHE:-$HOME/.boltz}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 NUMBA_NUM_THREADS=2
export CUDA_VISIBLE_DEVICES='' PYTHONUNBUFFERED=1
test -f "$BOLTZ_CACHE/boltz2_conf.ckpt" && test -d "$BOLTZ_CACHE/mols" || { echo "Prepare the offline model cache first."; exit 1; }
sha256sum --check frozen_final.txt
export WANDB_MODE=offline
mkdir -p work
for code in 9EHA 8Z3J 9ZU4 8ZCI 9KH4;do
 for arm in plain potentials; do
  prefix=work/${code}_$arm
  test ! -f "$prefix.done" && test ! -f "$prefix.failed" || continue
  p=()
  if test "$arm" = potentials; then p=(--potentials);fi
  date -u
  echo "Starting $prefix"
  nice -n 5 runtime/bin/python -B studio_boltz_cli.py "$code.yaml" "$prefix" --offline "${p[@]}" > "$prefix.log" 2>&1 || { tail -20 "$prefix.log"; exit 1; }
  count=$(find "$prefix" -ipath '*/predictions/*/*_model_0.cif' |wc -l)
  test "$count" = 1 || { tail -20 "$prefix.log";exit 2; }
  find "$prefix" -ipath '*/predictions/*/*_model_0.cif' -exec sha256sum {} + > "$prefix.done"
  echo "Done $prefix"
 done
done
date -u
echo 'ALL COMPLETE'
