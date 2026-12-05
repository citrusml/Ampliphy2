#!/bin/bash
# ==============================================================================
# results_denovo に対する NCBI & GTDB ベース TCSr2 一括計算スクリプト (スパコン用)
#
# 使い方:
#   bsub < scripts/run_denovo_tcsr2.sh
#   または bash scripts/run_denovo_tcsr2.sh [eukaryota,amniota,bacteria,actinomycete]
# ==============================================================================
#BSUB -J denovo_tcsr2
#BSUB -n 1
#BSUB -R "span[hosts=1]"
#BSUB -W 02:00
#BSUB -cwd /home/citrusml2004/Ampliphy2
#BSUB -o logs/ampliphy/denovo_tcsr2_%J.out
#BSUB -e logs/ampliphy/denovo_tcsr2_%J.err

set -euo pipefail

if [ -d "/home/citrusml2004/Ampliphy2" ]; then
    AMPLIPHY_ROOT="/home/citrusml2004/Ampliphy2"
else
    AMPLIPHY_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi

cd "$AMPLIPHY_ROOT"
mkdir -p "$AMPLIPHY_ROOT/logs/ampliphy"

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

TAXA="${1:-eukaryota,amniota,bacteria,actinomycete}"
RESULTS_DIR="${RESULTS_DIR:-$AMPLIPHY_ROOT/results_denovo}"

echo "=== results_denovo TCSr2 計算開始: $(date) ==="
echo "  TARGET_TAXA: $TAXA"
echo "  RESULTS_DIR: $RESULTS_DIR"

python3 "$AMPLIPHY_ROOT/analysis/compute_denovo_tcsr2.py" \
    --results-dir "$RESULTS_DIR" \
    --input-dir "$AMPLIPHY_ROOT/input_fasta" \
    --dataset-dir "$AMPLIPHY_ROOT/ampliphy-analysis/dataset" \
    --gtdb-bac-taxa "$AMPLIPHY_ROOT/taxonomy/gtdb_bac_taxa.tsv" \
    --gtdb-act-taxa "$AMPLIPHY_ROOT/taxonomy/gtdb_act_taxa.tsv" \
    --taxa "$TAXA"

echo "=== 完了: $(date) ==="
