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
