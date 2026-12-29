#!/usr/bin/env bash
# Only edu, cog, noncog x G858 (unsweetened tea), G741 (unsweetened coffee).
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${MIXER_OUT:-analysis/04_mixer}
threads=${MIXER_THREADS:-4}
# Locate user installs even when WSL starts a non-login shell.
export PATH="$PATH:$HOME/.local/bin:$HOME/apptainer/bin:/opt/apptainer/bin:/usr/local/apptainer/bin"
base=(python3 -u scripts/lib/mixer.py)
common=(--out "$out" --threads "$threads")
if [[ -n ${MIXER_GWAS:-} ]]; then common+=(--gwas "$MIXER_GWAS"); fi
if [[ -n ${MIXER_REF:-} ]]; then common+=(--ref "$MIXER_REF"); fi
if [[ -n ${MIXER_SIF:-} ]]; then common+=(--sif "$MIXER_SIF"); fi
four=(--edu edu cog noncog --flt G858 G741)
case "${1:-}" in
  check|prep|first|uni|bi|report) ;;
  *) echo "Usage: bash $0 {check|prep|first|uni|bi|report}" >&2; exit 2 ;;
esac
mkdir -p "$out"
exec 9>>"$out/four.lock"
flock -n 9 || { echo "A five-trait run is already active in $out" >&2; exit 1; }
run() {
    echo "$(date -Is) $*"
    "${base[@]}" "$@" "${common[@]}"
}
case "$1" in
  prep)
    # GWAS conversion uses Python and GNU tools only.
    run prep "${four[@]}"
    cat "$out/input_qc.tsv"
    ;;
  first)
    # Exercise the previously interrupted edu test1 in full/, reusable by uni.
    free -h
    run uni "${four[@]}" --rep 1
    echo "Replicate 1 finished for all five traits. Inspect $out/full/edu/edu.test.rep1.log"
    ;;
  uni|bi)
    run check "${four[@]}"
    run "$1" "${four[@]}"
    if [[ $1 == uni ]]; then
        cut -f1-4 "$out/univariate.tsv"
    else
        cut -f1-4 "$out/bivariate.tsv"
    fi
    ;;
  check|report) run "$1" "${four[@]}" ;;
esac
