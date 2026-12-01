#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."
source scripts/setup/env.sh

input_mode="${INPUT_MODE:-split}"
config_suffix=""
if [[ "$input_mode" == "split" ]]; then
  config_suffix="-test"
fi
config_a="${CONFIG_A:-config/mvp$config_suffix}"
config_b="${CONFIG_B:-config/aou$config_suffix}"
config_0="${CONFIG_0:-config/cp0$config_suffix}"
reference_engine="${REFERENCE_ENGINE:-r}"
log_dir="${LOG_DIR:-output/aou$config_suffix-logs}"

case "$input_mode" in
  split)
    if [[ "${config_a%/}" != *-test || "${config_b%/}" != *-test ]]; then
      echo "Split mode requires -test configs; use INPUT_MODE=sites for real MVP/AoU inputs." >&2
      exit 1
    fi
    echo "[0/10] Import workspace joint covariates and split AoU into A/B test inputs"
    python3 -m python.datasets.aou.prepare_aou --config "$config_b" --config-mvp "$config_a"
    ;;
  sites)
    echo "[0/10] Prepare AoU source inputs with workspace joint covariates"
    python3 -m python.datasets.aou.prepare_aou --config "$config_b"
    ;;
  *) echo "INPUT_MODE must be split or sites" >&2; exit 1 ;;
esac

echo "[1/10] Prepare A and its public variant lists"
go run -mod=vendor secure-rvas.go prepare --config "$config_a" --party 1 --mode both

echo "[2/10] Prepare B using A's public variant lists"
go run -mod=vendor secure-rvas.go prepare --config "$config_b" --party 2 --mode both

echo "[3/10] Generate shared PRG keys"
go run -mod=vendor secure-rvas.go keygen \
  --config-party0 "$config_0" --config-party1 "$config_a" --config-party2 "$config_b"

echo "[4/10] Run secure Burden/SKAT; logs: $log_dir"
mkdir -p "$log_dir"
go run -mod=vendor secure-rvas.go party --config "$config_0" --party 0 > "$log_dir/party0.log" 2>&1 &
pid_0=$!
go run -mod=vendor secure-rvas.go party --config "$config_a" --party 1 > "$log_dir/party1.log" 2>&1 &
pid_a=$!
go run -mod=vendor secure-rvas.go party --config "$config_b" --party 2 > "$log_dir/party2.log" 2>&1 &
pid_b=$!
wait "$pid_0"
wait "$pid_a"
wait "$pid_b"

echo "[5/10] Run ancestry-specific $reference_engine reference"
python3 python/analysis/run_reference.py --config "$config_a" --config-b "$config_b" --engine "$reference_engine"

echo "[6/10] Run independent local analysis for MVP/A"
python3 python/analysis/run_reference.py --config "$config_a" --mode local --engine "$reference_engine"

echo "[7/10] Run independent local analysis for AoU/B"
python3 python/analysis/run_reference.py --config "$config_b" --mode local --engine "$reference_engine"

echo "[8/10] Compare secure and reference results"
python3 python/analysis/compare_secure_to_reference.py --config "$config_a" --config-b "$config_b"

echo "[9/10] Generate scatter and Manhattan plots"
python3 python/analysis/plot_secure_vs_reference.py --config "$config_a" --config-b "$config_b"

echo "[10/10] Summarize metrics"
"${PYTHON_BIN:-python}" python/analysis/summarize_metrics.py --config "$config_a" --config-b "$config_b"

echo "Secure RVAS MVP/AoU workflow completed"
