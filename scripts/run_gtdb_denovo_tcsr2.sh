#!/bin/bash
# ==============================================================================
# Bacteria de novo (enr / imp) 木に対する GTDB ベース TCSr2 一括計算スクリプト
#
# 使い方:
#   bsub < scripts/run_gtdb_denovo_tcsr2.sh
# ==============================================================================
#BSUB -J gtdb_denovo_tcsr2
#BSUB -n 1
#BSUB -R "span[hosts=1]"
#BSUB -W 02:00
#BSUB -cwd /home/citrusml2004/Ampliphy2
#BSUB -o logs/evalue_bench/gtdb_denovo_tcsr2_%J.out
#BSUB -e logs/evalue_bench/gtdb_denovo_tcsr2_%J.err

set -euo pipefail

if [ -d "/home/citrusml2004/Ampliphy2" ]; then
    AMPLIPHY_ROOT="/home/citrusml2004/Ampliphy2"
else
    AMPLIPHY_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi

cd "$AMPLIPHY_ROOT"
mkdir -p "$AMPLIPHY_ROOT/logs/evalue_bench"

activate_env() {
    local env_name="$1"
    set +u
    [ -f "$HOME/.bashrc" ] && source "$HOME/.bashrc" 2>/dev/null || true
    [ -d "$HOME/.local/bin" ] && export PATH="$HOME/.local/bin:$PATH"
    [ -d "$HOME/micromamba/bin" ] && export PATH="$HOME/micromamba/bin:$PATH"
    if command -v micromamba &>/dev/null; then
        eval "$(micromamba shell hook --shell bash 2>/dev/null)" || true
        micromamba activate "$env_name" 2>/dev/null || true
    elif command -v conda &>/dev/null; then
        eval "$(conda shell.bash hook 2>/dev/null)" || true
        conda activate "$env_name" 2>/dev/null || true
    fi
    set -u
}

activate_env "biotools"
export PYTHONUNBUFFERED=1
export PYTHONPATH="$AMPLIPHY_ROOT:${PYTHONPATH:-}"

GTDB_TAXA="${GTDB_TAXA:-$AMPLIPHY_ROOT/taxonomy/gtdb_bac_taxa.tsv}"
if [ ! -s "$GTDB_TAXA" ]; then
    echo "[ERROR] GTDB 系統ファイルが見つかりません: $GTDB_TAXA" >&2
    exit 1
fi

RESULTS_DIR="${RESULTS_DIR:-$AMPLIPHY_ROOT/results_evalue_bench}"

echo "=== Bacteria de novo GTDB TCSr2 計算開始: $(date) ==="
python3 "$AMPLIPHY_ROOT/analysis/compute_gtdb_denovo_tcsr2.py" \
    --results-dir "$RESULTS_DIR" \
    --gtdb-taxa "$GTDB_TAXA" \
    --out-enr "$RESULTS_DIR/bacteria/report/gtdb_denovo_tcs_summary.tsv" \
    --out-imp "$RESULTS_DIR/bacteria/report/gtdb_denovo_imp_tcs_summary.tsv"
echo "=== 完了: $(date) ==="
