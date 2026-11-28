#!/bin/bash
# ==============================================================================
# E-value ベンチマーク用 ori 木 (全10手法) & imp 木 (keep_off バリアント) 一括計算
# ==============================================================================
#BSUB -J eval_ori_imp
#BSUB -n 2
#BSUB -R "span[hosts=1]"
#BSUB -W 48:00
#BSUB -cwd /home/citrusml2004/Ampliphy2
#BSUB -o logs/evalue_bench/ori_imp_%J.out
#BSUB -e logs/evalue_bench/ori_imp_%J.err

set -euo pipefail

if [ -d "/home/citrusml2004/Ampliphy2" ]; then
    AMPLIPHY_ROOT="/home/citrusml2004/Ampliphy2"
else
    AMPLIPHY_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi

cd "$AMPLIPHY_ROOT"

AMPLIPHY_DIR="$AMPLIPHY_ROOT/ampliphy"
RESULTS_BASE_DIR="${RESULTS_DIR:-$AMPLIPHY_ROOT/results_evalue_bench}"
CONFIG_FILE="$AMPLIPHY_ROOT/configs/cluster_dynamic_evalue.config"
PIPELINE_NF="$AMPLIPHY_ROOT/configs/evalue_benchmark/ori_imp.nf"

mkdir -p "$AMPLIPHY_ROOT/logs/evalue_bench"

REALTIME_LOG="$AMPLIPHY_ROOT/logs/evalue_bench/ori_imp_${LSB_JOBID:-master}.log"
exec > >(tee -a "$REALTIME_LOG") 2>&1
echo "リアルタイムログ開始: $(date) -> $REALTIME_LOG"

if [ "$#" -gt 0 ]; then
    TARGET_TAXA=("$@")
else
    TARGET_TAXA=("eukaryota" "bacteria")
fi

EVALUES="${EVALUES:-1e-100,1e-10,1e-3,1e-1,1e-0}"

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
export PATH="$AMPLIPHY_DIR/bin:$HOME/gs:$HOME/.local/bin:$PATH"

GS2_BIN=""
for cand in "/home/citrusml2004/gs/gs2" "$HOME/gs/gs2" "$(which gs2 2>/dev/null || true)"; do
    if [ -n "$cand" ] && [ -x "$cand" ]; then GS2_BIN="$cand"; break; fi
done
MAD_PY="${AMPLIPHY_DIR}/bin/mad.py"
TCS_PY="${AMPLIPHY_DIR}/bin/tcs.py"
MAXALIGN_PL="${AMPLIPHY_DIR}/bin/maxalign.pl"

run_taxon() {
    local taxon="$1"
    local input_dir="$AMPLIPHY_ROOT/input_fasta/$taxon"
    local output_dir="$RESULTS_BASE_DIR/$taxon"
    local work_dir="$output_dir/work_ori_imp"
    local launch_dir="$output_dir/launch_ori_imp"
    local lineage_tsv="$output_dir/lineage.tsv"
    local nxf_log="$AMPLIPHY_ROOT/logs/evalue_bench/nextflow_ori_imp_${taxon}.log"
    mkdir -p "$work_dir" "$launch_dir"

    echo "開始: $taxon -> $nxf_log"
    cd "$launch_dir"
    export NXF_OPTS="${NXF_OPTS:--Xms512m -Xmx4g}"

    nextflow run "$PIPELINE_NF" \
        -work-dir "$work_dir" \
        -c "$CONFIG_FILE" \
        --input_dir "$input_dir" \
        --output_dir "$output_dir" \
        --evalues "$EVALUES" \
        --lineage_file "$lineage_tsv" \
        --gs2_bin "$GS2_BIN" \
        --mad_script "$MAD_PY" \
        --tcs_script "$TCS_PY" \
        --maxalign_script "$MAXALIGN_PL" \
        -resume > "$nxf_log" 2>&1

    echo "完了: $taxon"
    echo "  -> ori レポート:       $output_dir/report/ori_tcs_summary.tsv"
    echo "  -> imp レポート:       $output_dir/report/imp_tcs_summary.tsv"
    echo "  -> extra PSA レポート: $output_dir/report/extra_psa_tcs_summary.tsv"
    echo "  -> de novo レポート:   $output_dir/report/denovo_tcs_summary.tsv"
}

if [ "${#TARGET_TAXA[@]}" -gt 1 ]; then
    pids=()
    for taxon in "${TARGET_TAXA[@]}"; do
        run_taxon "$taxon" &
        pids+=($!)
    done
    failed=0
    for pid in "${pids[@]}"; do
        if ! wait "$pid"; then failed=$((failed + 1)); fi
    done
    [ "$failed" -gt 0 ] && exit 1
else
    run_taxon "${TARGET_TAXA[0]}"
fi

echo "完了: $(date)"
