# E-value ベンチマーク実験条件まとめ (`results_evalue_bench`)

`scripts/run_evalue_benchmark.sh` および `scripts/run_evalue_ori_imp.sh` によって最終的に算出・評価される実験条件の全体像です。

---

## 1. 対象データセット
- **生物種（2種）**: `eukaryota`（50 taxa, 100 HOGs）、`bacteria`（50 taxa, 100 HOGs）
- **入力配列**: `input_fasta/<taxon>/*.fa`

---

## 2. ホモログ検索・サンプリング条件（MMseqs2）
- **検索データベース**: `UniRef50`（`--db-load-mode 0`, `--split-memory-limit 25G`, `--threads 8`）
- **E-value 閾値（5水準）**: `1e-100`, `1e-10`, `1e-3`, `1e-1`, `1e-0`
- **重複・元配列除外**: ターゲットID重複除去および元配列と完全一致する配列を除外
- **追加配列数上限**: `--max_depth 5`（元配列数 $N$ に対して最大 $5N$ 本）
- **サンプリング方式**: 固定シード（`AMPLIPHY_RANDOM_SEED=42`）を用いた一様ランダム抽出（非復元）

---

## 3. MSA 構築・フィルタリング条件（6バリアント）
元配列の初期整列にはすべて `mafft --anysymbol --quiet --auto` を使用し、以下の 6 条件で比較します。

| バリアントキー | MAFFT 増幅モード | `--keeplength` | `MaxAlign` (`+` 元配列必須保持) | `imp` 木の扱い |
| :--- | :--- | :---: | :---: | :--- |
| `maxa_on_keep_on` | `--addfragments` | **あり** | **あり** (`maxalign.pl -p`) | 仕様上 `imp == ori` |
| `maxa_on_keep_off` | `--addfragments` | **なし** | **あり** (`maxalign.pl -p`) | `msa_imp/` を抽出し再推定 |
| `maxa_off_keep_on` | `--addfragments` | **あり** | **なし** | 仕様上 `imp == ori` |
| `maxa_off_keep_off` | `--addfragments` | **なし** | **なし** | `msa_imp/` を抽出し再推定 |
| `denovo_maxa_on` | **`de novo`（一から再構築）** | N/A | **あり** (`maxalign.pl -p`) | `msa_imp/` を抽出し再推定 |
| `denovo_maxa_off` | **`de novo`（一から再構築）** | N/A | **なし** | `msa_imp/` を抽出し再推定 |

---

## 4. 系統樹推定手法

### A. MSA ベース（上記 6 バリアントすべて × 4 手法）
距離行列を使う手法は共通して **Pairwise deletion Poisson 距離**（`src/msa_distance.py`: $d_{ij} = -\ln(\max(\text{identity}_{ij}, 10^{-4}))$）を使用します。

1. **`msa_ml`**: IQ-TREE 2 (`-m JTT+I+G4 -B 1000 -keep-ident`, $N<4$ 時はブートストラップなし) → MAD 根付け (`mad.py -n`) → GoTree 枝刈り (`gotree prune`)
2. **`fastme_poisson`**: FastME (`fastme -m N -n -s`: NJ + NNI + SPR) → 負の枝長 `:0.0` 置換 → MAD 根付け → GoTree 枝刈り
3. **`msa_nj`**: RapidNJ (`rapidnj -i pd`) → 負の枝長 `:0.0` 置換 → MAD 根付け → GoTree 枝刈り
4. **`gs_poisson`**: Graph Splitting (`gs2 -d -s -l`: 第一分割を根として維持) → 負の枝長 `:0.0` 置換 → GoTree 枝刈り

### B. PSA（ペアワイズアライメント）ベース（各 E-value × RapidNJ / FastME `-m N -n -s`）
すべての PSA 手法で MAD 根付け → GoTree 枝刈りを適用します（仕様上 `imp == ori`）。

| バリアントキー | 手法キー (`RapidNJ` / `FastME`) | アライメント方式 | スコア行列・ギャップペナルティ | 距離計算式 |
| :--- | :--- | :--- | :--- | :--- |
| `psa_nw` *(旧)* | `psa_nj_nw`, `psa_fastme_nw` | Global (NW) | BLOSUM62, open `-11`, extend `-1` | 20状態補正 Poisson (`ver2`) |
| `psa_nw10` | `psa_nj_nw10`, `psa_fastme_nw10` | Global (NW) | BLOSUM62, open `-10`, extend `-1` | 20状態補正 Poisson (`ver2`) |
| `psa_nw20` | `psa_nj_nw20`, `psa_fastme_nw20` | Global (NW) | BLOSUM62, open `-20`, extend `-2` | 20状態補正 Poisson (`ver2`) |
| `psa_sw10` | `psa_nj_sw10`, `psa_fastme_sw10` | Local (SW) | BLOSUM62, open `-10`, extend `-1` | 20状態補正 Poisson (`ver2`) |
| `psa_sw20` | `psa_nj_sw20`, `psa_fastme_sw20` | Local (SW) | BLOSUM62, open `-20`, extend `-2` | 20状態補正 Poisson (`ver2`) |
| `psa_sss_linear` | `psa_nj_sss_linear`, `psa_fastme_sss_linear` | Local (MMseqs2 `-s 7.5 -e 10.0`) | bit score 対称類似度 $w_{ij}$ | $d_{ij} = 1.0 - w_{ij}$ |

---

## 5. 評価指標と作図仕様 (`analysis/plot_evalue_benchmark.py`)
- **評価スコア**: **TCS** (`tcs.py`) および **TCSr2** (`src/tcsr2.py`: 無根木トポロジー一致度 $1 - \text{TCSr\_raw}/\text{max\_penalty}$)
- **改善度（比）**:
  - $\Delta_{M+T} = \text{enr} / \text{ori}$ （全体の改善度）
  - $\Delta_M = \text{imp} / \text{ori}$ （MSA 変化による改善度）
  - $\widetilde{\Delta}_T = \text{enr} / \text{imp}$ （木探索・ホモログ追加による純粋な改善度）
- **グラフ仕様**:
  - 横軸: E-value (`1e-100`, `1e-10`, `1e-3`, `1e-1`, `1e-0`)
  - 縦軸: 各改善度（**Mean ± SEM**）、基準線 $y = 1.0$
  - 有意差マーカー: BH 補正済み両側 Wilcoxon 符号付順位検定（対 `1.0`）で $p_{\mathrm{BH}} < 0.01$ の点を黒縁三角（$\blacktriangle$）で表示（300 DPI PNG & PDF）

---

## 6. 実験結果サマリー (`de novo` を除く完了分)

> [!NOTE]
> `addfragments` 4バリアント、PSA 全手法、およびそれらの `ori` / `imp`（全100 HOG）の集計結果です（`de novo` はスパコン実行完了後に合流予定）。

### 6.1 `ori` 木の比較 (`msa_ml = 1.0` 基準)

- **Eukaryota (`TCS` / `TCSr2`)**:
  - `msa_ml` を `1.000` とした場合、距離法（`fastme_poisson`: `1.078 / 1.020`, `msa_nj`: `1.072 / 1.018`, `psa_nj_nw10`: `1.069 / 1.012`, `psa_fastme_sss_linear`: `1.076 / 1.012`）は平均的に `msa_ml` を上回る傾向を示しました。
  - 一方、`gs_poisson` は `0.893`（`p_BH = 5.89e-8`） / `0.976`（`p_BH = 5.04e-6`）と有意に `msa_ml` より低いスコアとなりました。
- **Bacteria (`TCS` / `TCSr2`)**:
  - `msa_ml` に対し `msa_nj` (`1.017 / 1.012`), `fastme_poisson` (`1.013 / 1.002`), `psa_fastme_sss_linear` (`1.043 / 1.015`) はほぼ同等〜やや高めでした。
  - 一方、`psa_nj_sw20` (`0.935 / 0.926`, TCSr2 `p_BH = 8.07e-3`) および `psa_fastme_sw20` (`0.940 / 0.928`, TCSr2 `p_BH = 8.07e-3`) は `ori` で有意に低い値を示しました。

#### 生成グラフ (`ori` 相対比較)
- [ori_relative_to_msa_ml_tcs.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ori_relative_to_msa_ml_tcs.png)
- [ori_relative_to_msa_ml_tcsr2.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ori_relative_to_msa_ml_tcsr2.png)

---

### 6.2 改善度 $\Delta_{M+T}$ / $\widetilde{\Delta}_T$（代表条件 `maxa_off_keep_on`）

| 手法 | Eukaryota TCSr2 $\Delta_{M+T}$ (`1e-100` → `1e-3` → `1e-0`) | Bacteria TCSr2 $\Delta_{M+T}$ (`1e-100` → `1e-3` → `1e-0`) |
| :--- | :---: | :---: |
| **`msa_ml`** | `1.0058` → **`1.0286`** → `1.0184` | `1.0045` → **`1.0421`** → `1.0244` |
| **`fastme_poisson`** | `0.9814` → `0.8763` → `0.8637` | `1.0613` → `0.9522` → `0.9856` |
| **`msa_nj`** | `0.9994` → `0.9560` → `0.9386` | `1.0483` → `0.9666` → `1.0151` |
| **`gs_poisson`** | `0.9946` → `0.9869` → `0.9897` | `0.9759` → `1.0225` → `0.9399` |
| **`psa_fastme_nw10`** | `0.9825` → `0.9478` → `0.9547` | `1.0759` → `1.0135` → `1.0393` |
| **`psa_nj_nw10`** | `0.9913` → `0.9696` → `0.9583` | `1.0734` → `1.0154` → `1.0385` |
| **`psa_fastme_sw10`** | `0.9958` → `0.9667` → `0.9731` | `1.0163` → `1.0295` → `1.0341` |
| **`psa_nj_sw10`** | `0.9950` → `0.9740` → `0.9792` | `1.0022` → `0.9940` → `1.0013` |
| **`psa_fastme_sss_linear`** | `0.9893` → `0.9886` → `0.9857` | `1.0250` → `0.9917` → `0.9931` |
| **`psa_nj_sss_linear`** | `0.9882` → `0.9690` → `0.9699` | `1.0330` → `1.0032` → `1.0148` |

#### 主な傾向
1. **`msa_ml` の安定した改善**: `eukaryota`・`bacteria` ともにホモログ追加によって安定して $\Delta_{M+T} > 1.0$ を達成し、特に `1e-10`〜`1e-1`（標準 `1e-3` 付近）でピーク（TCSr2: `1.029〜1.042`、TCS: `1.083〜1.097`）を示しました。
2. **`eukaryota` における距離法・NJ の低下**: `eukaryota` では `msa_ml` 以外の多くの手法で E-value を緩めるほど $\Delta_{M+T} < 1.0$ へ低下する傾向が見られ、特に `fastme_poisson`（NNI+SPR）は `0.86〜0.88` 程度まで低下しました。
3. **`bacteria` における PSA の改善**: `bacteria` では `psa_fastme_nw10`（`1e-10` で `1.091`）や `psa_nj_nw10`（`1e-100` で `1.073`）、`psa_fastme_sw10`（`1e-1` で `1.070`）など、厳しい〜中程度の E-value で $\Delta_{M+T} > 1.0$ の改善が見られました。

#### 生成グラフ一覧（手法別 $\Delta_{M+T}$ / $\widetilde{\Delta}_T$）
- **Eukaryota**:
  - [eukaryota_tcsr2_by_method_maxa_off_keep_on.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/eukaryota_tcsr2_by_method_maxa_off_keep_on.png)
  - [eukaryota_tcsr2_by_method_maxa_on_keep_on.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/eukaryota_tcsr2_by_method_maxa_on_keep_on.png)
  - [eukaryota_tcsr2_by_method_maxa_off_keep_off.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/eukaryota_tcsr2_by_method_maxa_off_keep_off.png)
  - [eukaryota_tcsr2_by_method_maxa_on_keep_off.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/eukaryota_tcsr2_by_method_maxa_on_keep_off.png)
  - （TCS 版も同様に `results_evalue_bench/plots/eukaryota_tcs_by_method_*.png` に出力済み）
- **Bacteria**:
  - [bacteria_tcsr2_by_method_maxa_off_keep_on.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/bacteria_tcsr2_by_method_maxa_off_keep_on.png)
  - [bacteria_tcsr2_by_method_maxa_on_keep_on.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/bacteria_tcsr2_by_method_maxa_on_keep_on.png)
  - [bacteria_tcsr2_by_method_maxa_off_keep_off.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/bacteria_tcsr2_by_method_maxa_off_keep_off.png)
  - [bacteria_tcsr2_by_method_maxa_on_keep_off.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/bacteria_tcsr2_by_method_maxa_on_keep_off.png)
  - （TCS 版も同様に `results_evalue_bench/plots/bacteria_tcs_by_method_*.png` に出力済み）

---

## 7. 論文スタイル統合図 (`results_evalue_bench/plots/paper_style/`)

ご提示いただいた論文図の体裁（ライトグレー格子、キャップなしエラーバー、$10^{-100}$〜$10^0$ 横軸、2×3 パネル `a`〜`f`）で作成した統合グラフです。

- **改善度 2×3 統合図（上段: Eukaryota HOGs / 下段: Bacteria HOGs、列: $\Delta_{M+T}, \Delta_M, \widetilde{\Delta}_T$）**:
  - 主要手法まとめ (`MSA` + `PSA`):
    - [paper_2x3_tcsr2_combined_rep.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_2x3_tcsr2_combined_rep.png)
    - [paper_2x3_tcs_combined_rep.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_2x3_tcs_combined_rep.png)
  - MSA バリアント別（`maxa_off_keep_on`, `maxa_on_keep_on`, `maxa_off_keep_off`, `maxa_on_keep_off`）:
    - [paper_2x3_tcsr2_maxa_off_keep_on.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_2x3_tcsr2_maxa_off_keep_on.png)
    - [paper_2x3_tcs_maxa_off_keep_on.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_2x3_tcs_maxa_off_keep_on.png)
  - PSA 全手法まとめ:
    - [paper_2x3_tcsr2_psa_all.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_2x3_tcsr2_psa_all.png)
    - [paper_2x3_tcs_psa_all.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_2x3_tcs_psa_all.png)
- **`ori` 木比較（`MSA+ML = 1.0` 基準、1×2 パネル `a`, `b`）**:
  - [paper_ori_comparison_tcsr2.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_ori_comparison_tcsr2.png)
  - [paper_ori_comparison_tcs.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/paper_style/paper_ori_comparison_tcs.png)

---

## 8. Within-HOG Mean Rank 図 (`results_evalue_bench/plots/ranks/`)

各 HOG 内での順位（`1.0 = Best`）の `Mean ± SD` と背後散布点（`(Best)` バッジ付き）を 1×2 パネル（`Eukaryota (50 taxa, N=100)`, `Bacteria (50 taxa, N=100)`）で作成した図です。

- **Original Tree (`ori`)**:
  - 7手法まとめ: [rank_ori_tcsr2_7methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_ori_tcsr2_7methods.png) / [rank_ori_tcs_7methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_ori_tcs_7methods.png)
  - 全14手法: [rank_ori_tcsr2_14methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_ori_tcsr2_14methods.png) / [rank_ori_tcs_14methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_ori_tcs_14methods.png)
- **Enriched Tree (`enr`, `E = 1e-3`, `maxa_off_keep_on`)**:
  - 7手法まとめ: [rank_enr_tcsr2_e1e-3_7methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_enr_tcsr2_e1e-3_7methods.png) / [rank_enr_tcs_e1e-3_7methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_enr_tcs_e1e-3_7methods.png)
  - 全14手法: [rank_enr_tcsr2_e1e-3_14methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_enr_tcsr2_e1e-3_14methods.png) / [rank_enr_tcs_e1e-3_14methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_enr_tcs_e1e-3_14methods.png)
- **Improvement ($\Delta_{M+T}$, `E = 1e-3`, `maxa_off_keep_on`)**:
  - 7手法まとめ: [rank_delta_mt_tcsr2_e1e-3_7methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_delta_mt_tcsr2_e1e-3_7methods.png) / [rank_delta_mt_tcs_e1e-3_7methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_delta_mt_tcs_e1e-3_7methods.png)
  - 全14手法: [rank_delta_mt_tcsr2_e1e-3_14methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_delta_mt_tcsr2_e1e-3_14methods.png) / [rank_delta_mt_tcs_e1e-3_14methods.png](file:///Users/aibarakazuki/Ampliphy2/results_evalue_bench/plots/ranks/rank_delta_mt_tcs_e1e-3_14methods.png)
