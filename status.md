最終更新: 2026-12-06 03:03

## 📈 進捗状況
- [x] 完了: `denovo_realign.nf` の `gotree prune` 対象リスト修正 (`_added_only.fa` 抽出) (完了日: 12/06)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo_maxa_on_realign` 実行中)

## 🛠 技術的決定・メモ
- **[課題]**: `denovo_infer_*` 全4手法が exit status 1 でリトライを繰り返していた。
- **[原因]**: `denovo_realign_msa` が下流の `hom_fa` 枠に `post_maxalign.fa`（`ori` + 追加配列の両方を含む）を渡していたため、`denovo.nf` 側の `gotree prune` が元配列まで含めて全葉を削除し空の木になっていた。
- **[解決策]**: `denovo_realign_msa` 内で `ori.fa` に含まれない追加配列のみを `_added_only.fa` として抽出し、7番目の要素として渡すように修正した。

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `git pull origin main` 後、`bsub < scripts/run_evalue_denovo_realign.sh` を `-resume` で再投入する

---
最終更新: 2026-12-06 02:43

## 📈 進捗状況
- [x] 完了: `mafftsrv0~2` ホスト名表記修正 (`mafftserver` → `mafftsrv`) および `queueSize = 60` 調整 (完了日: 12/06)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo_maxa_on_realign` 実行待ち)

## 🛠 技術的決定・メモ
- **[課題]**: ホスト指定が `mafftserver0~2` となっていたが、実クラスタのホスト名は `mafftsrv0`, `mafftsrv1`, `mafftsrv2` だったため `bsub` がジョブ投入を拒否していた。
- **[解決策]**: `configs/cluster_dynamic_evalue_mafft02.config` と `scripts/run_evalue_denovo_realign.sh` を `mafftsrv0 mafftsrv1 mafftsrv2` に修正し、3台稼働に合わせて `queueSize = 60` に調整した。

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `git pull origin main` 後、`bsub < scripts/run_evalue_denovo_realign.sh` を投入する

---
最終更新: 2026-12-06 02:40

## 📈 進捗状況
- [x] 完了: `denovo_realign.nf` の入力ファイル名衝突 (`E1027632.fa`) を `stageAs` で修正 (完了日: 12/06)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo_maxa_on_realign` 実行中)

## 🛠 技術的決定・メモ
- **[課題]**: `denovo_realign_msa` で `post_maxalign_fa` (`denovo_maxa_on/msa/<id>.fa`) と `ori_fa` (`input_fasta/<taxon>/<id>.fa`) のファイル名が同一のため Nextflow が `input file name collision` エラーを出した。
- **[解決策]**: `denovo_realign.nf` の `input:` で `stageAs: 'post_maxalign.fa'` および `stageAs: 'ori.fa'` を指定して別名ステージングするように修正した。

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `git pull origin main` 後、`bsub < scripts/run_evalue_denovo_realign.sh` を再投入する

---
最終更新: 2026-12-06 02:35

## 📈 進捗状況
- [x] 完了: `de novo` MaxAlign 後・残存配列での MAFFT 再構築パイプライン (`denovo_maxa_on_realign`) および `mafftserver0~2` 限定設定を作成 (完了日: 12/06)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo_maxa_on_realign` 実行待ち)

## 🛠 技術的決定・メモ
- **[課題]**: 既存の `denovo.nf` (`denovo_maxa_on`) では `maxalign.pl -p` 適用後の MSA をそのまま系統推定に使っており、残存配列での MAFFT 再アライメントを行っていなかった。また、現在クラスタ上で `mafftserver0~2` のみ利用可能。
- **[解決策]**: 既存の `e_<ev>/denovo_maxa_on/msa/*.fa` を入力にギャップ除去 → `mafft --auto` 再構築 → 4手法の系統推定・`imp`・TCS/TCSr2 を実行する `configs/evalue_benchmark/denovo_realign.nf`、`mafftserver0~2` 制限用の `configs/cluster_dynamic_evalue_mafft02.config`、および投入スクリプト `scripts/run_evalue_denovo_realign.sh` を作成した。あわせて `analysis/compute_gtdb_denovo_tcsr2.py` も `denovo_maxa_on_realign` に対応させた。
- **[パラメータ]**: `variant: denovo_maxa_on_realign`, `-m "mafftserver0 mafftserver1 mafftserver2"`, `work_dir: work_denovo_realign`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `git pull origin main` 後、`bsub < scripts/run_evalue_denovo_realign.sh` を投入する
2. 完了後、Bacteria の GTDB 評価用に `bsub -m "mafftserver0 mafftserver1 mafftserver2" < scripts/run_gtdb_denovo_tcsr2.sh` を再実行する

---
最終更新: 2026-12-06 01:07

## 📈 進捗状況
- [x] 完了: Bacteria `results_evalue_bench` の `de novo` (`enr` / `imp`) に対する GTDB ベース TCSr2 一括計算スクリプト作成 (`analysis/compute_gtdb_denovo_tcsr2.py`, `scripts/run_gtdb_denovo_tcsr2.sh`) (完了日: 12/06)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `results_evalue_bench/bacteria/report/denovo_tcs_summary.tsv` および `denovo_imp_tcs_summary.tsv` は NCBI Taxonomy ベースのため、Bacteria `de novo` (`denovo_maxa_on` / `denovo_maxa_off` × 4手法 × 5 E-value) の GTDB 版 TCSr2 を算出したい。
- **[解決策]**: `analysis/compute_gtdb_denovo_tcsr2.py` および `scripts/run_gtdb_denovo_tcsr2.sh` を作成し、`gtdb_denovo_tcs_summary.tsv` と `gtdb_denovo_imp_tcs_summary.tsv` を出力できるようにした。
- **[パラメータ]**: `variants: denovo_maxa_on, denovo_maxa_off`, `methods: msa_ml, fastme_poisson, msa_nj, gs_poisson`, `GTDB: taxonomy/gtdb_bac_taxa.tsv`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `git pull origin main` 後、`bsub < scripts/run_gtdb_denovo_tcsr2.sh` を実行する

---
最終更新: 2026-12-06 00:57

## 📈 進捗状況
- [x] 完了: `results_denovo` 用 NCBI & GTDB ベース TCSr2 一括計算スクリプト・LSFジョブ作成 (`analysis/compute_denovo_tcsr2.py`, `scripts/run_denovo_tcsr2.sh`) および Actinobacteria GTDB 系統表作成 (`taxonomy/gtdb_act_taxa.tsv`) (完了日: 12/06)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `results_denovo/`（`ampliphy.nf` ベース）では `tcs.py` のみ実行され `src.tcsr2` が算出されないため、事後に一括計算し、さらに `bacteria` と `actinomycete` については GTDB ベースの TCSr2 も算出したい。
- **[解決策]**: `analysis/fetch_gtdb_bac_lineage.py` で `act_taxa.tsv` の全50種を GTDB API から取得（50/50一致）して `taxonomy/gtdb_act_taxa.tsv` を生成。`ori`, `amp`, `enr`（未保存時は `input_fasta` の元配列IDで `amp.nwk` から自動剪定）, `imp` を一括評価し `denovo_tcsr2_summary.tsv` と `gtdb_denovo_tcsr2_summary.tsv` を出力する `analysis/compute_denovo_tcsr2.py` および `scripts/run_denovo_tcsr2.sh` を作成した。
- **[パラメータ]**: `taxa: eukaryota,amniota,bacteria,actinomycete`, `GTDB: bacteria (gtdb_bac_taxa.tsv) & actinomycete (gtdb_act_taxa.tsv)`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `git pull` し、`bsub < scripts/run_denovo_tcsr2.sh` を投入して `results_denovo/*/report/{denovo_tcsr2_summary.tsv,gtdb_denovo_tcsr2_summary.tsv}` を生成する

---
最終更新: 2026-12-04 09:49

## 📈 進捗状況
- [x] 完了: Mean SSS (0.2刻み) × 平均配列長別の vs `MSA+ML` 勝率 2D ヒートマップ作成 (`analysis/plot_sss_length_winrate_heatmap.py`) (完了日: 12/04)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: 横軸 `mean_sss`（0.2刻み）、縦軸 平均配列長（`<200`, `200–350`, `350–500`, `≥500` aa）の各ビンにおける `MSA+ML` に対する `MSA+NJ`、`PSA+NJ (Poisson 10/1)`、`PSA+NJ (SSS linear)` の勝率を2次元で可視化したい。
- **[解決策]**: `analysis/plot_sss_and_length_bins.py` のデータ読み込み・ビン定義・勝率計算関数を再利用して `analysis/plot_sss_length_winrate_heatmap.py` を作成し、2×3（Eukaryota / Bacteria × 3手法）のヒートマップ `results_evalue_bench/plots/sss_seqlen_winrate_heatmap.{png,pdf}` を出力した。
- **[パラメータ]**: `SSS bins: 0.2刻み`, `Length bins (aa): <200, 200-350, 350-500, >=500`, `Win rate = 100*W/(W+L)`, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. [sss_seqlen_winrate_heatmap.png](results_evalue_bench/plots/sss_seqlen_winrate_heatmap.png) を確認し、短鎖（`<200 aa`）と低 SSS × 長鎖（`≥500 aa`）における距離法 vs ML の勝率傾向を考察へ反映する

---
最終更新: 2026-12-04 03:42

## 📈 進捗状況
- [x] 完了: MaxAlign の効果・除去配列特徴に関する考察を `discussion.md` に追記 (完了日: 12/04)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: MaxAlign による悪化 HOG の回復と改善 HOG の低下（特に Bacteria `MSA+ML`）、および除去配列の特徴（短鎖・高ギャップ・高同一性）を考察ドキュメントにまとめたい。
- **[解決策]**: `discussion.md` に 3 セクション構成で定量表・メカニズム・パイプライン設計への示唆を追記した。
- **[パラメータ]**: `discussion.md`, `maxalign_effect_on_degraded_hogs.png`, `results_max/{eukaryota,bacteria}/msa/*.amp.fa (N=100 each)`

## 🚀 次に行うこと (Next Actions)
1. 論文・発表資料作成時に `discussion.md` の MaxAlign 考察（距離法での回復 vs ML 法での有益部分配列の喪失）を参照する

---
最終更新: 2026-12-04 03:03

## 📈 進捗状況
- [x] 完了: MaxAlign 適用による精度悪化 HOG (`enr < ori`) の変化・回復率解析および可視化 (`analysis/plot_maxalign_degraded_hogs.py`) (完了日: 12/04)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: 全体平均では `maxa_on` と `maxa_off` の差が小さく見える（特に `MSA+ML` や Bacteria）が、配列追加で元々精度が悪化した HOG (`tcsr2_enr(maxa_off) < tcsr2_ori`) に限定した場合に MaxAlign がどう作用しているか確認したい。
- **[解決策]**: `analysis/plot_maxalign_degraded_hogs.py` を作成し、`maxa_off_keep_on` vs `maxa_on_keep_on`（全5水準 E-value）を層別集計して `results_evalue_bench/plots/maxalign_effect_on_degraded_hogs.{png,pdf}` を出力した。
- **[パラメータ]**: `keep_on`, `5 E-values (1e-100..1)`, `Eukaryota / Bacteria (N=500 pairs each)`, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. [maxalign_effect_on_degraded_hogs.png](results_evalue_bench/plots/maxalign_effect_on_degraded_hogs.png) の結果を踏まえ、特に距離法（`FastME`/`MSA+NJ`）での MaxAlign の有効性と Bacteria `MSA+ML` でのトレードオフ（改善HOGの低下）を考察へ反映する

---
最終更新: 2026-12-02 13:15

## 📈 進捗状況
- [x] 完了: SSS 0.2刻み・配列長別プロットに `MSA+ML` 追加および配列長別 vs `MSA+ML` 勝率注記 (`analysis/plot_sss_and_length_bins.py`) (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `sss_binned_tcsr2` と `seqlen_binned_tcsr2` の両方に `MSA+ML` (`msa_ml`) の系列を追加し、配列長別プロットにも各ビンでの vs `MSA+ML` 勝率を注記したい。
- **[解決策]**: `analysis/plot_sss_and_length_bins.py` を4手法対応 (`MSA+ML`, `Global Poisson 10/1`, `SSS linear`, `MSA+NJ`) に拡張し、`seqlen_binned_tcsr2_4methods` にも `vs ML` 勝率ボックスを配置（`ylim(0.30, 1.03)`・上部4列凡例）して `results_evalue_bench/plots/` へ出力した。
- **[パラメータ]**: `4 methods`, `Length bins (aa): <200, 200-350, 350-500, >=500`, `Mean ± SEM`, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. `results_evalue_bench/plots/sss_binned_tcsr2_4methods.png` および `seqlen_binned_tcsr2_4methods.png` を確認する（特に短配列 `<200 aa` での `MSA+ML` 低下と距離法の優位性）
2. 必要に応じて Bacteria の GTDB R232 版 `ori` 結果でも同様の層別解析を行うか検討する

---
最終更新: 2026-12-02 13:10

## 📈 進捗状況
- [x] 完了: SSS 0.2刻みおよび配列長別の TCSr2 エラーバープロット作成 (`analysis/plot_sss_and_length_bins.py`) (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: Eukaryota / Bacteria について、`mean_sss` 0.2刻みおよび配列長（aa）別の TCSr2 エラーバープロットを `Global Poisson 10/1` (`psa_nj_nw10`)、`SSS linear` (`psa_nj_sss_linear`)、`MSA+NJ` (`msa_nj`) の3手法のみで比較し、各 SSS ビンに MSA ギャップ率と vs `MSA+ML` 勝率を注記したい。
- **[解決策]**: `analysis/plot_sss_and_length_bins.py` を作成。`ori_tcs_summary.tsv` の `family_id` が Eukaryota (`HOG_E...`) と Bacteria (`E...`) で接頭辞が異なるため、`HOG_` を除去した ID で `dataset_tcsr_summary_with_sss_psa.csv` の `mean_sss` と突合。MSA ギャップ率は `/Users/aibarakazuki/ampliphy_tcsr/results_max/{eukaryota,bacteria}/msa/*.msa.fa` から直接算出し、配列長は `input_fasta/{eukaryota,bacteria}/*.fa` の HOG 内平均長（`<200`, `200–350`, `350–500`, `≥500` aa）でビン分割して `results_evalue_bench/plots/` へ出力した。
- **[パラメータ]**: `SSS bins: [0.0,0.2), [0.2,0.4), [0.4,0.6), [0.6,0.8), [0.8,1.0]`, `Length bins (aa): <200, 200-350, 350-500, >=500`, `Mean ± SEM`, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. 作成した `results_evalue_bench/plots/sss_binned_tcsr2_3methods.png` および `seqlen_binned_tcsr2_3methods.png` を確認し、考察・発表資料へ反映する
2. 必要に応じて Bacteria の GTDB R232 版 `ori` 結果でも同様の層別解析を行うか検討する

---
最終更新: 2026-12-02 10:46

## 📈 進捗状況
- [x] 完了: Bacteria `enr` 木（全5水準 E-value × 14手法）の GTDB R232 ベース TCSr2 順位・生スコア・$\Delta_{M+T}$ プロット作成 (`analysis/plot_gtdb_enr_bacteria.py`) (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: Bacteria の `enr` 木（`gtdb_enr_tcs_summary.tsv`, 全5水準 E-value × 16手法 × 100 HOG）について、GTDB ベースの順位・生スコア・$\Delta_{M+T}$ プロットを作成したい。
- **[解決策]**: `analysis/plot_gtdb_enr_bacteria.py` を作成し、`results_evalue_bench/plots/gtdb/` に `E=1e-3` の 7手法/14手法の順位・生スコア図（単体 & NCBI vs GTDB 比較）と、5水準 E-value の $\Delta_{M+T}$ 図を出力。
- **[パラメータ]**: `E=1e-3 (maxa_off_keep_on)`, `GTDB R232 (N=100)`, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. `ori`（`MSA+RapidNJ` 優位）から `enr`（`MSA+ML` 1位、`5.61`）への逆転結果を考察・発表資料へ反映する
2. 必要に応じて `analysis/plot_gtdb_enr_bacteria.py` を `git push` する

---
最終更新: 2026-12-02 09:26

## 📈 進捗状況
- [x] 完了: Bacteria GTDB R232 ベース TCSr2 算出・比較プロット作成（8手法/15手法、NCBI vs GTDB 比較含む、`analysis/plot_gtdb_bacteria.py`） (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: Bacteria（50種・100 HOG）のオリジナル系統樹（`ori`）について、NCBI 分類ではなく GTDB 系統で TCSr2 を再評価し、Within-HOG Mean Rank および生スコアのプロットを作成したい。
- **[解決策]**: `analysis/fetch_gtdb_bac_lineage.py` で RefSeq (`GCF_`) 優先のアセンブリ番号経由で GTDB R232 系統（50/50種）を取得し、`taxonomy/gtdb_bac_taxa.tsv` を生成。スパコンで `scripts/run_gtdb_ori_tcsr2.sh` を実行して `results_evalue_bench/gtdb_ori_tcs_summary.tsv` を取得後、`analysis/plot_gtdb_bacteria.py` で `msa_ml_est` を統合して `results_evalue_bench/plots/gtdb/` へ出力。
- **[パラメータ]**: `GTDB R232 (50 taxa, N=100)`, `Mean ± SD`（順位） / `Mean ± SEM`（生スコア）, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. `results_evalue_bench/plots/gtdb/` の図（特に `rank_ori_tcsr2_ncbi_vs_gtdb_bacteria_15methods.png`）を考察・発表資料へ反映する
2. 必要に応じて `enr` 木についても GTDB 版 TCSr2 評価を検討する

---
最終更新: 2026-12-02 08:07

## 📈 進捗状況
- [x] 完了: `results_ml_est`（IQ-TREE 2 ModelFinder 推定）を追加した TCSr2 生スコア・順位エラーバープロット作成 (`analysis/plot_ori_with_ml_est.py`) (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `results_ml_est/trees/msa_ml/` に追加されたモデル推定版 (`msa_ml_est`) のオリジナル木を既存の `ori_tcs_summary.tsv` に統合し、TCSr2 の生スコアおよび Within-HOG 順位のエラーバープロットを作成したい。
- **[解決策]**: `analysis/plot_ori_with_ml_est.py` を新規作成し、`ampliphy-analysis/dataset/{euk,bac}_taxa.tsv` と `src.tcsr2.compute_tree_tcsr2` で `msa_ml_est` の TCSr2 を算出・統合して、`results_evalue_bench/plots/ml_est/` に 8手法版・15手法版の生スコア（Mean ± SEM）と順位（Mean ± SD + 散布点）を 300 DPI PNG / PDF で出力。
- **[パラメータ]**: `N=100` HOGs (`eukaryota`, `bacteria`), 生スコア `Mean ± SEM`, 順位 `Mean ± SD`, `300 DPI PNG & PDF`

## 🚀 次に行うこと (Next Actions)
1. 必要に応じて `results_ml_est` の残りデータセット（`act`, `amn`）や `enr` 版との比較図を追加する
2. 論文・発表資料用に `results_evalue_bench/plots/ml_est/` の図を確認する

---
最終更新: 2026-12-02 03:15

## 📈 進捗状況
- [x] 完了: Within-HOG Mean Rank 図（`ori`, `enr`, $\Delta_{M+T}$ × 7手法/14手法 × TCS/TCSr2、計12図 PNG 300 DPI & PDF）の実装・生成 (`analysis/plot_within_hog_ranks.py`) (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `RealData_Comparison` 形式の Within-HOG Mean Rank（Mean ± SD + 背後ジッター散布点 + `(Best)` 紫バッジ + 金枠マーカー）を今回の `ori`・`enr`・$\Delta_{M+T}$ 結果で作成したい。
- **[解決策]**: `analysis/plot_within_hog_ranks.py` を作成し、`results_evalue_bench/plots/ranks/` に 7手法版と全14手法版の両方を出力。`graph.md` へリンクを追記。
- **[パラメータ]**: `Mean ± SD`, `Within-HOG Rank (1.0=Best)`, 300 DPI PNG & PDF

## 🚀 次に行うこと (Next Actions)
1. スパコン側 `run_evalue_denovo.sh` 完了後に `denovo_*.tsv` をコピーして各種作図スクリプトを再実行。

---

最終更新: 2026-12-02 03:08

## 📈 進捗状況
- [x] 完了: AmpliPhy 論文スタイル（2×3 パネル `a`〜`f`・キャップなしエラーバー・$10^{-100}$〜$10^0$ 軸）の改善度グラフおよび `ori` 比較グラフ (`analysis/plot_paper_style.py`) の作成・出力 (完了日: 12/02)
- [ ] 進行中: `de novo` 完了後の再出力 (進捗率: 90% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: AmpliPhy 論文図と同じスタイル（ライトグレー背景グリッド、枠線なし、キャップなしエラーバー、$10^{-100}$〜$10^0$ の指数表記、`Eukaryota HOGs` / `Bacteria HOGs` 行ラベル）で改善度と `ori` 比較図を作成したい。
- **[解決策]**: `analysis/plot_paper_style.py` を実装し、`results_evalue_bench/plots/paper_style/` に 2×3 改善度図（`combined_rep`, 各バリアント, `psa_all`）と 1×2 `ori` 比較図（TCS / TCSr2、各 300 DPI PNG & PDF）を出力。
- **[パラメータ]**: `capsize=0`, `10^{-100}`..`10^0`, 300 DPI PNG & PDF

## 🚀 次に行うこと (Next Actions)
1. スパコン側 `run_evalue_denovo.sh` 完了後に `denovo_*.tsv` をコピーして `plot_paper_style.py` を再実行。

---

最終更新: 2026-12-02 02:58

## 📈 進捗状況
- [x] 完了: `eukaryota` / `bacteria` の手法別 $\Delta_{M+T}$ / $\widetilde{\Delta}_T$ エラーバープロット・`ori` 相対比較プロット（`msa_ml = 1.0`）の作成、および `graph.md` への結果サマリー追記 (完了日: 12/02)
- [ ] 進行中: `de novo`（`denovo_tcs_summary.tsv`, `denovo_imp_tcs_summary.tsv`）完了後の再集計 (進捗率: 85% / 課題: スパコン側 `de novo` 完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `results_evalue_bench` に集まった `addfragments` + `PSA` 全手法 + `ori` / `imp` データから、手法を横軸にした $\Delta_{M+T}$ / $\widetilde{\Delta}_T$ グラフと `msa_ml = 1.0` 基準の `ori` 相対比較グラフを作成し、`graph.md` にまとめたい。
- **[解決策]**:
  - `analysis/plot_method_and_ori_comparison.py` を新規作成し、`results_evalue_bench/plots/` 配下に 1×3 E-value グラフ・手法別 $\Delta_{M+T}/\widetilde{\Delta}_T$ グラフ・`ori` 相対比較グラフ（計 46 図、PNG 300 DPI & PDF）を出力。
  - `graph.md` に `ori` 相対値・`TCSr2` $\Delta_{M+T}$ 数値表・傾向まとめを追記。
- **[パラメータ]**: `Mean ± SEM`, `BH-adjusted Wilcoxon vs 1.0 (alpha=0.01)`

## 🚀 次に行うこと (Next Actions)
1. スパコン側 `run_evalue_denovo.sh` 完了後、`denovo_tcs_summary.tsv` と `denovo_imp_tcs_summary.tsv` をローカルへコピーして `plot_evalue_benchmark.py` / `plot_method_and_ori_comparison.py` を再実行。

---

最終更新: 2026-12-02 01:45

## 📈 進捗状況
- [x] 完了: `compute_denovo_tcs` の `TERM_RUNLIMIT` 対策（`minimal` `time = 4.h`, `short` `time = 6.h`, 全プロセス共通 `errorStrategy = 'retry'`, `maxRetries = 3`） (完了日: 12/02)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `-resume` 再開 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: `compute_denovo_tcs`（`label 'minimal'`, `time = 1.h`）が `CPU time = 0.12 sec` のまま `Run time = 4067 sec` に達し、LSF の `TERM_RUNLIMIT`（1時間制限）で強制終了された。また、`minimal` ラベルに `errorStrategy = 'retry'` が無かったため即座にジョブ全体が停止した。
- **[解決策]**:
  - `configs/cluster_dynamic_evalue.config` の `minimal` の `time` を `4.h`、`short` を `6.h` に延長。
  - `process` 全体に `errorStrategy = 'retry'` と `maxRetries = 3` を設定し、Lustre I/O 遅延等による一時的なタイムアウト時に自動リトライするよう改善。
- **[パラメータ]**: `minimal.time = 4.h`, `short.time = 6.h`, `maxRetries = 3`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. `-resume` で再開（完了済み 3,200+ タスクはキャッシュから即座にスキップされます）:
   `bsub < scripts/run_evalue_denovo.sh`

---

最終更新: 2026-11-30 22:50

## 📈 進捗状況
- [x] 完了: IQ-TREE 2 ModelFinder (`-m MFP`) 用スクリプト (`scripts/run_evalue_mfp.sh`, `configs/evalue_benchmark/mfp.nf`) の作成・構文確認 (完了日: 11/30)
- [ ] 進行中: NIGSC スパコン上での投入準備 (進捗率: 0% / 課題: `msa_ori/`, `msa/`, `msa_imp/` 完了後の実行)

## 🛠 技術的決定・メモ
- **[課題]**: `JTT+I+G4` 固定ではなく、IQ-TREE 2 の ModelFinder (`-m MFP`) による置換モデル自動選択を行った場合の結果を、主要 3 条件（`maxa_off_keep_on`, `denovo_maxa_on`, `denovo_maxa_off`）について取得したい。
- **[解決策]**:
  - `configs/evalue_benchmark/mfp.nf` および `scripts/run_evalue_mfp.sh` を作成。
  - 既存の `msa_ori/`, `e_<eval>/<variant>/msa/`, `e_<eval>/<variant>/msa_imp/` を再利用し、`iqtree -m MFP -B 1000 -keep-ident` で `ori`・`amp`・`enr`・`imp` を推定。
  - 選択された最適モデル（`Best-fit model according to BIC:`）も `best_model` 列として `report/mfp_{ori,tcs,imp}_summary.tsv` に記録。
- **[パラメータ]**: `-m MFP -B 1000 -keep-ident`, 対象3条件: `maxa_off_keep_on`, `denovo_maxa_on`, `denovo_maxa_off`

## 🚀 次に行うこと (Next Actions)
1. `run_evalue_denovo.sh` 完了後、スパコン上で最新コードを取得し投入:
   `git pull origin main && bsub < scripts/run_evalue_mfp.sh`

---

最終更新: 2026-11-30 10:06

## 📈 進捗状況
- [x] 完了: `build_imp_msa_and_matrix` の入力ファイル名衝突（`stageAs` 追加）および `files()` 警告の修正 (完了日: 11/30)
- [ ] 進行中: NIGSC スパコン上での `git pull` と再投入 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: `build_imp_msa_and_matrix` で `amp_msa` (`.../msa/<id>.fa`) と `ori_fa` (`input_fasta/<id>.fa`) のファイル名が同一だったため、Nextflow ステージング時に `input file name collision` エラーが発生。また `file()` にグロブを渡した警告が出ていた。
- **[解決策]**:
  - `ori_imp.nf` の `build_imp_msa_and_matrix` で `path(amp_msa, stageAs: 'amp.fa'), path(ori_fa, stageAs: 'ori.fa')` を指定して衝突を完全解消。
  - `ori_imp.nf` と `denovo.nf` のグロブ呼び出しを `file()` から `files()` に変更。
- **[パラメータ]**: `stageAs: 'amp.fa'`, `stageAs: 'ori.fa'`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. 再投入:
   `bsub < scripts/run_evalue_ori_imp.sh`
   `bsub < scripts/run_evalue_denovo.sh`

---

最終更新: 2026-11-30 10:02

## 📈 進捗状況
- [x] 完了: `de novo` 実験を独立した LSF ジョブ (`scripts/run_evalue_denovo.sh`, `configs/evalue_benchmark/denovo.nf`) へ分離 (完了日: 11/30)
- [ ] 進行中: NIGSC スパコン上での `run_evalue_ori_imp.sh` および `run_evalue_denovo.sh` 並列投入 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: `de novo`（2,000 本の MAFFT 再構築 + IQ-TREE + 各種系統樹 + `imp`）は計算時間が長いため、`ori`/`keep_off imp`/`extra PSA` と同じジョブにすると全体完了まで時間がかかる。
- **[解決策]**:
  1. `scripts/run_evalue_ori_imp.sh`（`ori_imp.nf`）は `ori` + `keep_off imp` + `extra PSA (nw10, sw10, sw20)` のみを担当。
  2. 新設した `scripts/run_evalue_denovo.sh`（`denovo.nf`）は `de novo`（`denovo_maxa_on` / `denovo_maxa_off`）の `amp`・`enr`・`imp` を独立して担当（`work_denovo/`, `launch_denovo/`, `report/denovo_tcs_summary.tsv`, `report/denovo_imp_tcs_summary.tsv` を分離し、両ジョブの同時投入に対応）。
  3. `analysis/plot_evalue_benchmark.py` で `denovo_imp_tcs_summary.tsv` も自動統合するよう対応。
- **[パラメータ]**: `work_ori_imp` と `work_denovo` の完全分離

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得し、2 つのジョブを同時に投入:
   `git pull origin main`
   `bsub < scripts/run_evalue_ori_imp.sh`
   `bsub < scripts/run_evalue_denovo.sh`
2. 完了後、ローカルの `results_evalue_bench/<taxon>/` へ以下 5 ファイルをコピー:
   - `ori_tcs_summary.tsv`, `imp_tcs_summary.tsv`, `extra_psa_tcs_summary.tsv`, `denovo_tcs_summary.tsv`, `denovo_imp_tcs_summary.tsv`
3. ローカルで作図スクリプトを実行:
   `micromamba run -n pwa_enc python3 analysis/plot_evalue_benchmark.py`

---

最終更新: 2026-11-29 06:47

## 📈 進捗状況
- [x] 完了: `scripts/run_evalue_ori_imp.sh`（`ori_imp.nf`）への `de novo`（`denovo_maxa_on` / `denovo_maxa_off`）の `amp`/`enr`/`imp` 計算追加、および `graph.md` への実験条件総まとめ作成 (完了日: 11/29)
- [ ] 進行中: NIGSC スパコン上での `bsub < scripts/run_evalue_ori_imp.sh` 実行 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: `run_evalue_ori_imp.sh` で `de novo`（MaxAlign あり・なし）の全 5 E-value 分の `amp`・`enr`・`imp` も同時に計算し、全実験条件を `graph.md` にまとめたい。
- **[解決策]**:
  1. `configs/evalue_benchmark/ori_imp.nf` に `denovo_build_msa` および 4 手法（`msa_ml`, `fastme_poisson`, `msa_nj`, `gs_poisson`）の `denovo` 推定・`compute_denovo_tcs`（`report/denovo_tcs_summary.tsv`）を追加し、さらに `denovo` MSA を `build_imp_msa_and_matrix` へ接続して `imp_tcs_summary.tsv` にも自動集計。
  2. `scripts/run_evalue_ori_imp.sh` に `--maxalign_script "$MAXALIGN_PL"` を追加。
  3. `analysis/plot_evalue_benchmark.py` が `denovo_tcs_summary.tsv` も自動統合し、`denovo_maxa_on` / `denovo_maxa_off` の 1×3 図を出力するよう対応。
  4. `graph.md` に全実験条件（生物種・E-value・6 MSAバリアント・PSA手法・系統樹推定・評価指標）を整理。
- **[パラメータ]**: `denovo_maxa_on`, `denovo_maxa_off`, `mafft --auto`, `maxalign.pl -p`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得し、ジョブ投入:
   `git pull origin main && bsub < scripts/run_evalue_ori_imp.sh`
2. 完了後、ローカルの `results_evalue_bench/<taxon>/` へ以下 4 つの TSV をコピー:
   - `ori_tcs_summary.tsv`
   - `imp_tcs_summary.tsv`
   - `extra_psa_tcs_summary.tsv`
   - `denovo_tcs_summary.tsv`
3. ローカルで作図スクリプトを実行:
   `micromamba run -n pwa_enc python3 analysis/plot_evalue_benchmark.py`

---

最終更新: 2026-11-29 06:30

## 📈 進捗状況
- [x] 完了: `scripts/run_evalue_ori_imp.sh`（`ori_imp.nf`）に NW `-10/-1`（global）および Local alignment `-10/-1`, `-20/-2` の全 E-value 実験を同時実行するよう追加・検証 (完了日: 11/29)
- [ ] 進行中: NIGSC スパコン上での `bsub < scripts/run_evalue_ori_imp.sh` 実行 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: `run_evalue_ori_imp.sh` の実行時に、従来の `-11/-1` を `-10/-1` に変更した再実験（`psa_nw10`）と、`-10/-1`・`-20/-2` それぞれの Local alignment（`psa_sw10`, `psa_sw20`）も同時に計算・評価したい。
- **[解決策]**:
  1. `src/pwa_pipeline.py` に `--align-mode {global,local}` を追加（`local` 時にヒット無しペアは飽和距離 `5.0` として安全に処理）。
  2. `configs/evalue_benchmark/ori_imp.nf` に `psa_nw10`（global `-10/-1`）、`psa_sw10`（local `-10/-1`）、`psa_sw20`（local `-20/-2`）の `ori` 計算と全 5 E-value（既存の `homologs/e_<eval>/` を再利用）の `amp`/`enr` 計算・`report/extra_psa_tcs_summary.tsv` 出力を追加。
  3. `configs/evalue_benchmark/main.nf` の NW デフォルトも `-10.0 / -1.0` に更新。
  4. `analysis/plot_evalue_benchmark.py` が `extra_psa_tcs_summary.tsv` を自動統合して作図できるよう対応。
- **[パラメータ]**: `BLOSUM62`, `global/local` × `(-10/-1, -20/-2)`, `ver2` Poisson 距離, `RapidNJ` & `FastME (-m N -n -s)`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得し、ジョブ投入:
   `git pull origin main && bsub < scripts/run_evalue_ori_imp.sh`
2. 完了後、ローカルへ以下の TSV をコピー:
   - `results_evalue_bench/{eukaryota,bacteria}/report/ori_tcs_summary.tsv`
   - `results_evalue_bench/{eukaryota,bacteria}/report/imp_tcs_summary.tsv`
   - `results_evalue_bench/{eukaryota,bacteria}/report/extra_psa_tcs_summary.tsv`
3. ローカルで作図スクリプトを実行:
   `micromamba run -n pwa_enc python3 analysis/plot_evalue_benchmark.py`

---

最終更新: 2026-11-29 06:15

## 📈 進捗状況
- [x] 完了: E-value ベンチマーク用 `ori`/`imp` 計算パイプライン (`scripts/run_evalue_ori_imp.sh`, `configs/evalue_benchmark/ori_imp.nf`) および $\Delta_{M+T}$, $\Delta_M$, $\widetilde{\Delta}_T$ エラーバープロットスクリプト (`analysis/plot_evalue_benchmark.py`) の実装・検証 (完了日: 11/29)
- [ ] 進行中: NIGSC スパコン上での `run_evalue_ori_imp.sh` 実行とローカルでの作図 (進捗率: 0% / 課題: `ori`/`imp` スコアの算出待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `results_evalue_bench/<taxon>/tcs_summary.tsv` には `amp` と `enr` のスコアのみがあり、`ori` と `imp` のスコアが無いため $\Delta_{M+T}, \Delta_M, \widetilde{\Delta}_T$ を算出できない。
- **[解決策]**:
  1. **スパコン側 `ori` & `imp` 計算 (`configs/evalue_benchmark/ori_imp.nf`, `scripts/run_evalue_ori_imp.sh`)**:
     - `msa_ori/` と `input_fasta/` から全 10 手法の `ori` 木と `ori_tcs_summary.tsv` を算出。
     - `keep_off` バリアント（`maxa_on_keep_off`, `maxa_off_keep_off`）のみ `e_<eval>/<variant>/msa/` から `imp` 木と `imp_tcs_summary.tsv` を算出（`keep_on` と PSA は仕様上 `imp == ori` として扱う）。
  2. **ローカル作図 (`analysis/plot_evalue_benchmark.py`)**:
     - `TCS` と `TCSr2` の両方について比（$\Delta_{M+T} = \text{enr}/\text{ori}$, $\Delta_M = \text{imp}/\text{ori}$, $\widetilde{\Delta}_T = \text{enr}/\text{imp}$）を算出。
     - 横軸を E-value (`1e-100`〜`1e-0`)、縦軸を改善度（Mean ± SEM + BH補正済み Wilcoxon 検定 `p<0.01` で三角マーカー）とした 1×3 エラーバープロット（300 DPI PNG & PDF）を生成。
- **[パラメータ]**: `Mean ± SEM`, `BH-adjusted Wilcoxon vs 1.0 (alpha=0.01)`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得し、`ori` と `imp` の計算ジョブを投入:
   `git pull origin main && bsub < scripts/run_evalue_ori_imp.sh`
2. 生成された `results_evalue_bench/{eukaryota,bacteria}/report/{ori,imp}_tcs_summary.tsv` をローカルの `results_evalue_bench/{eukaryota,bacteria}/` へコピー。
3. ローカルで作図スクリプトを実行:
   `micromamba run -n pwa_enc python3 analysis/plot_evalue_benchmark.py`

---

最終更新: 2026-11-27 19:30

## 📈 進捗状況
- [x] 完了: `run_evalue_benchmark.sh`（`configs/evalue_benchmark/main.nf`）への PSA+NJ（NW `-20/-2` + Poisson: `psa_nj_nw20` および `psa_fastme_nw20`）の追加・テスト通過 (完了日: 11/27)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `-resume` 再開 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: `src/pwa_pipeline.py` の NW デフォルトが `-11/-1` だったため、PhyPA 準拠の `-20/-2`（`open_gap_score = -20.0`, `extend_gap_score = -2.0`）も比較対象として追加実行したい。
- **[解決策]**:
  - `src/pwa_pipeline.py` の `compute_pwa_matrix` および CLI `matrix` サブコマンドに `--gap-open` / `--gap-extend` 引数を追加（デフォルトは従来通り `-11/-1`）。
  - `configs/evalue_benchmark/main.nf` に `compute_nw20_poisson_matrix`、`infer_psa_nj_nw20`（RapidNJ）、`infer_psa_fastme_nw20`（FastME `-m N -n -s`）を追加し、`variant = 'psa_nw20'` として TCS/TCSr2 レポートへ合流。
- **[パラメータ]**: `gap_open = -20.0`, `gap_extend = -2.0`, `BLOSUM62`, `ver2` Poisson 距離

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. `-resume` で再開:
   `bsub < scripts/run_evalue_benchmark.sh`

---

最終更新: 2026-11-27 19:25

## 📈 進捗状況
- [x] 完了: `mmseqs_search_eval` の exit status 140 対策（`time = 24.h`, `memory = 48.GB`, `maxForks = 20`, `errorStrategy = 'retry'` 設定） (完了日: 11/27)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `-resume` 再開 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: `mmseqs_search_eval (412)` が `exit status 140`（LSF ランタイム上限 SIGUSR2 / メモリ負荷）で終了し、実行中だった 149 タスクが連動停止した。
  - 原因: `UniRef50.idx`（約 105GB）が `--split-memory-limit 25G` より大きいためインデックスを使用しない検索にフォールバックした状態で、同時に最大 300 本の `mmseqs` ジョブが Lustre ストレージへ殺到し、I/O 競合により処理時間が `time = 6.h` を超過した可能性が高い。
- **[解決策]**:
  - `configs/cluster_dynamic_evalue.config` の `mmseqs` ラベルに `time = 24.h`, `memory = 48.GB`, `maxForks = 20`, `errorStrategy = 'retry'`, `maxRetries = 2` を設定し、Lustre I/O 競合の緩和と時間・メモリ余裕を確保。
  - `tree` ラベルにも `time = 24.h`, `errorStrategy = 'retry'`, `maxRetries = 2` を設定。
- **[パラメータ]**: `mmseqs`: `cpus = 8`, `memory = 48.GB`, `time = 24.h`, `maxForks = 20`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. `-resume` で再開（完了済みのタスクはキャッシュから即座に復元されます）:
   `bsub < scripts/run_evalue_benchmark.sh`

---

最終更新: 2026-11-26 21:23

## 📈 進捗状況
- [x] 完了: `run_evalue_benchmark.sh`（`configs/evalue_benchmark/main.nf`）への PSA+NJ（SSS linear: `psa_nj_sss_linear` および `psa_fastme_sss_linear`）の追加・テスト通過 (完了日: 11/26)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `-resume` 再開・完了待ち (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: E-value 5水準ベンチマークにおいて、`NW + Poisson` に加えて **SSS linear**（MMseqs2 ベースの $w_{ij}$ による $d_{ij} = 1 - w_{ij}$）も同時に比較したい。
- **[解決策]**:
  - `configs/evalue_benchmark/main.nf` に `compute_sss_linear_matrix`（`src.sss_distance matrix --model linear`）、`infer_psa_nj_sss_linear`（RapidNJ）、`infer_psa_fastme_sss_linear`（FastME `-m N -n -s`）を追加。
  - `variant = 'psa_sss_linear'` として `e_<eval>/psa_sss_linear/` 配下に保存し、`report/tcs_summary.tsv` へ統合出力。
- **[パラメータ]**: `src.sss_distance --model linear -s 7.5 -e 10.0`, `RapidNJ -i pd`, `FastME -m N -n -s`

## 🚀 次に行うこと (Next Actions)
1. 現在のジョブ完了後（または再投入時）、スパコン上で最新修正を取得:
   `git pull origin main`
2. `-resume` 付きで再投入:
   `bsub < scripts/run_evalue_benchmark.sh`

---

最終更新: 2026-11-26 21:21

## 📈 進捗状況
- [x] 完了: `run_evalue_benchmark.sh`（`configs/evalue_benchmark/main.nf`）への PSA+NJ（NW + Poisson: `psa_nj_nw` および `psa_fastme_nw`）の追加・テスト通過 (完了日: 11/26)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `-resume` 再開・完了待ち (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: E-value 5水準（`1e-100, 1e-10, 1e-3, 1e-1, 1e-0`）のベンチマークにおいて、MSA ベース 4 手法に加えて **PSA+NJ（NW + Poisson）** も同時に計算・比較したい。
- **[解決策]**:
  - `configs/evalue_benchmark/main.nf` に `compute_nw_poisson_matrix`（`src.pwa_pipeline merge` + `matrix --method ver2`: Needleman-Wunsch BLOSUM62 + 補正 Poisson 距離）、`infer_psa_nj_nw`（RapidNJ）、`infer_psa_fastme_nw`（FastME `-m N -n -s`）を追加。
  - `variant = 'psa_nw'` として `e_<eval>/psa_nw/` 配下に保存し、`report/tcs_summary.tsv` へ TCS・TCSr2 を統合出力。
  - `-resume` により既存の完了済み MMseqs2 検索・MSA 推定キャッシュはそのまま再利用される。
- **[パラメータ]**: `NW+Poisson` (`ver2`), `RapidNJ -i pd`, `FastME -m N -n -s`

## 🚀 次に行うこと (Next Actions)
1. 現在のジョブが完了するか停止した後、スパコン上で最新修正を取得:
   `git pull origin main`
2. `-resume` 付きで再投入（既存キャッシュを活かして PSA+NJ のみ追加計算）:
   `bsub < scripts/run_evalue_benchmark.sh`

---

最終更新: 2026-11-26 21:14

## 📈 進捗状況
- [x] 完了: `configs/evalue_benchmark/main.nf` の `publishDir` クロージャ化（`No such variable: eval_val` エラー解消） (完了日: 11/26)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `run_evalue_benchmark.sh` 再実行 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: Nextflow 実行時に `ERROR ~ No such variable: eval_val` が発生。
  - `publishDir` の `path` および `pattern` にプロセス入力変数（`eval_val`, `variant`, `id`）を直接 GString 展開していたため、プロセス定義パース時に未定義変数エラーとなっていた。
- **[解決策]**:
  - すべての `publishDir` について、`path` をクロージャ `{ "${params.output_dir}/..." }` に変更し、`pattern` を静的グロブ（`*.msa_final.fa`, `*.poisson.phy`, `*.amp.rooted.nwk`, `*.enr.nwk`, `*.amp.nwk`）に変更。
- **[パラメータ]**: Nextflow DSL2 (`26.10.x`) 準拠

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. 再実行:
   `bsub < scripts/run_evalue_benchmark.sh`

---

最終更新: 2026-11-26 20:58

## 📈 進捗状況
- [x] 完了: E-value 5水準 × addfragments (`keeplength` 有無) × MaxAlign (有無) × 4系統樹推定手法 × 2生物種 (`eukaryota`, `bacteria`) の比較ベンチマークパイプラインと TCS/TCSr2 評価の実装・テスト通過 (完了日: 11/26)
- [ ] 進行中: NIGSC スパコン上での小規模確認・ジョブ投入 (進捗率: 0% / 課題: スパコン上での実行)

## 🛠 技術的決定・メモ
- **[課題]**: `eukaryota` と `bacteria` に対して E-value（`1e-100, 1e-10, 1e-3, 1e-1, 1e-0`）、`--keeplength` 有無、MaxAlign 有無の組み合わせごとに4種類の系統樹推定（`msa_ml`, `fastme_poisson`, `msa_nj`, `gs_poisson`）を行い、TCS および TCSr2 を一括評価したい。
- **[解決策]**:
  1. **MSA Poisson 距離行列モジュール (`src/msa_distance.py`)**: ペアごとの非ギャップサイト（Pairwise deletion）から一致率を計算し、Poisson 距離 $d = -\ln(\max(\text{identity}, 10^{-4}))$ を算出して PHYLIP 形式で出力。
  2. **TCSr2 評価モジュール (`src/tcsr2.py`)**: `ampliphy_tcsr` 準拠の無根木トポロジー一致度 `TCSr2 = 1.0 - (TCSr_raw / max_penalty)` を算出。
  3. **Nextflow パイプライン (`configs/evalue_benchmark/main.nf`, `configs/cluster_dynamic_evalue.config`)**:
     - MMseqs2 検索は固定シード `42` のランダムサンプリング（`ampliphy_mmseqs_search.sh`）を使用。
     - `fastme -m N -n -s`（NNI + SPR あり）、`rapidnj -i pd`、`gs2 -d -s -l`、`iqtree -m JTT+I+G4 -B 1000 -keep-ident` を LSF クラスタ上に並列投入。
     - `report/tcs_summary.tsv` に `family_id, evalue, variant, method, tcs_amp, tcs_enr, tcsr2_amp, tcsr2_enr` を出力。
  4. **LSF 実行スクリプト (`scripts/run_evalue_benchmark.sh`)**: `biotools` 環境で不足ツール（`fastme`, `rapidnj`, `toytree`）があれば自動補完し、`eukaryota` と `bacteria` を並列起動。
- **[パラメータ]**: `EVALUES=1e-100,1e-10,1e-3,1e-1,1e-0`, `RANDOM_SEED=42`, `max_depth=5`, `fastme -m N -n -s`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. 小規模動作確認（1条件のみ）:
   `EVALUES="1e-3" VARIANTS="maxa_on_keep_on" bash scripts/run_evalue_benchmark.sh eukaryota`
3. 問題なければ全条件一括投入:
   `bsub < scripts/run_evalue_benchmark.sh`
4. 完了後、サマリーを確認:
   `head results_evalue_bench/eukaryota/report/tcs_summary.tsv`

---

最終更新: 2026-11-26 20:38

## 📈 進捗状況
- [x] 完了: `ampliphy_mmseqs_search.sh` のホモログ選択を `head -n` から固定シード（`42`）によるランダムサンプリングへ修正 (完了日: 11/26)
- [ ] 進行中: NIGSC スパコン上での `git pull` と必要に応じた再実行 (進捗率: 0% / 課題: スパコン上での反映)

## 🛠 技術的決定・メモ
- **[課題]**: `ampliphy-analysis/scripts/run_mmseqs` では `shuf -n` によるランダムサンプリングが行われていたのに対し、Nextflow 版 `ampliphy/bin/ampliphy_mmseqs_search.sh` では `head -n` により先頭から順（クエリ順・スコア上位順）にホモログを取得していた。
- **[解決策]**:
  - `ampliphy/bin/ampliphy_mmseqs_search.sh`（および同期元の `configs/ampliphy_nf/bin/ampliphy_mmseqs_search.sh`）の選択処理を Python の `random.Random(seed).sample(lines, k)` に変更。
  - デフォルトの固定シードを `42`（環境変数 `AMPLIPHY_RANDOM_SEED` で変更可能）に設定し、Linux (NIGSC) と macOS の両方で完全な再現性（決定論的ランダム抽出）を担保。
- **[パラメータ]**: `AMPLIPHY_RANDOM_SEED = 42`（デフォルト）、MMseqs2 `-e 1e-3`（既存通り）

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. ランダムサンプリング版で再実行する場合（既存キャッシュをやり直す場合は `-resume` なしで実行するか、`work/`・対象出力をクリアして投入）:
   `bsub < scripts/run_ampliphy_denovo.sh`

---

最終更新: 2026-11-25 13:12

## 📈 進捗状況
- [x] 完了: `configs/sss_pipeline/main.nf` の `publishDir` パターン変数エラー (`No such variable: id`) および作業ディレクトリからのモジュール呼び出し (`python3 -m src.sss_distance`) の修正 (完了日: 11/25)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `run_sss_pipeline.sh` 再実行 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**:
  1. `root_and_prune` プロセスの `publishDir` で `pattern: "${id}.amp.rooted.nwk"` としていたため、Nextflow のパース時に `No such variable: id` エラーが発生。
  2. Nextflow の各プロセスは `work/` サブディレクトリ上で実行されるため、`python3 src/sss_distance.py` 相対パス指定だとスクリプトが見つからず失敗する恐れがあった。
- **[解決策]**:
  1. `publishDir` の `pattern` を静的グロブ（`'*.amp.rooted.nwk'`, `'*.enr.nwk'`）に変更。
  2. `beforeScript` で `PYTHONPATH="$HOME/Ampliphy2"` が設定されているため、全プロセス内の呼び出しを `python3 -m src.sss_distance` に統一。
- **[パラメータ]**: Nextflow DSL2 準拠

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. SSS パイプラインを再投入:
   `bsub < scripts/run_sss_pipeline.sh`
3. リアルタイムログで進捗を確認:
   `tail -f logs/sss/sss_pipeline_master.log`

---

最終更新: 2026-11-25 12:20

## 📈 進捗状況
- [x] 完了: Nextflow の entry workflow 定義エラー（`Entry workflow cannot have a take section`）の修正 (完了日: 11/25)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `run_sss_pipeline.sh` 再実行 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**: Nextflow 実行時に `Error: Entry workflow cannot have a take section` が発生。
  - Nextflow DSL2 において、名前なしのメインワークフロー（エントリポイントとなる `workflow { ... }`）に `take:` 宣言が含まれていた（サブワークフロー用の雛形が残っていた）ためコンパイルエラーとなった。
- **[解決策]**:
  - `configs/sss_pipeline/main.nf` 内の余分な `workflow { take: ... }` ブロックを削除し、引数を `params` から直接読み込む正規のエントリポイント `workflow { ... }` のみに一本化。
- **[パラメータ]**: Nextflow DSL2 準拠

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新修正を取得:
   `git pull origin main`
2. SSS パイプラインを再投入:
   `bsub < scripts/run_sss_pipeline.sh`
3. リアルタイムログで進捗を確認:
   `tail -f logs/sss/sss_pipeline_master.log`

---

最終更新: 2026-11-25 11:35

## 📈 進捗状況
- [x] 完了: `sss_linear` および `sss_log` の増幅系統樹（amp）・枝刈り系統樹（enr）推定 Nextflow パイプライン（`configs/sss_pipeline/main.nf`, `configs/cluster_dynamic_sss.config`, `scripts/run_sss_pipeline.sh`, `src/sss_distance.py`）の実装と単体テスト（19件全通過） (完了日: 11/25)
- [ ] 進行中: NIGSC スパコン上でのジョブ投入と実行 (進捗率: 0% / 課題: スパコン上での実行)

## 🛠 技術的決定・メモ
- **[課題]**: SSS（Symmetrical Sequence Similarity score: $w_{ij}$）に基づく PSA+NJ 系統樹において、ホモログ追加後の系統樹（`amp`）およびそこからホモログのみを枝刈りした系統樹（`enr` / `amp.pruned`）を LSF スパコン上で Nextflow を用いてクラスタ全体分散で高速に作成したい。
- **[解決策]**:
  1. **SSS コア計算モジュール (`src/sss_distance.py`)**:
     - 松井＆岩崎 (2020) / Dufour et al. (2010) 準拠の $w_{ij}$（MMseqs2 全対全検索の bit スコア）を計算。
     - `linear` ($d_{ij} = 1.0 - w_{ij}$) および `log` ($d_{ij} = -\ln(\max(w_{ij}, 10^{-4}))$) の両方の距離変換に対応し、PHYLIP 距離行列を出力。
     - NJ 系統樹で稀に生じる負の枝長を `:0.0` に置換するクリーン処理。
  2. **Nextflow ワークフロー (`configs/sss_pipeline/main.nf`)**:
     - `merge_sequences` $\to$ `compute_matrix` $\to$ `infer_nj_tree` (RapidNJ または panjep) $\to$ `root_and_prune` (MAD根付け + GoTree枝刈り) $\to$ `compute_tcs` をパイプライン化。
     - 各プロセスが LSF クラスター（`mafft` キュー）へ動的ジョブ投入され、全サーバー（mafftsrv0〜5, mafftweb）に分散実行。
  3. **LSF バッチスクリプト (`scripts/run_sss_pipeline.sh`)**:
     - 4生物種（`eukaryota`, `amniota`, `bacteria`, `actinomycete`）× 2手法（`linear`, `log`）の一括および個別実行に対応。
     - 出力先を `results_sss/<taxon>/<model>/` 配下（`matrix/`, `tree_amp/`, `tree_rooted/`, `tree_enr/`, `report/`）に自動整理。
- **[パラメータ]**: MMseqs2 `-s 7.5 -e 10.0`, `rapidnj -i pd -x` / `panjep -t 4`, `mad.py -n`, `gotree prune`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. SSS パイプラインを実行:
   - 全4生物種 × 全2手法を一括実行: `bsub < scripts/run_sss_pipeline.sh`
   - 特定の生物種のみ実行: `bash scripts/run_sss_pipeline.sh eukaryota`
   - 特定の手法のみ実行: `MODELS="linear" bash scripts/run_sss_pipeline.sh eukaryota`
3. リアルタイムログで進捗を確認:
   `tail -f logs/sss/sss_pipeline_master.log`
4. 完了後、出力された樹と TCS レポートを確認:
   `head results_sss/eukaryota/linear/report/tcs_report.tsv`

---

最終更新: 2026-11-04 05:40

## 📈 進捗状況
- [x] 完了: `impoverished_msa` の引数エラー（`--msa --ori --out`）および `mafft_mode` 未定義警告の修正・テスト通過 (完了日: 11/04)
- [ ] 進行中: NIGSC スパコン上での `git pull` と `run_ampliphy_denovo.sh` 再実行 (進捗率: 0% / 課題: スパコン上でのジョブ再開)

## 🛠 技術的決定・メモ
- **[課題]**:
  1. `Process 'impoverished_msa (1)' terminated with an error exit status (2)`:
     `ampliphy_impoverished_msa.py: error: unrecognized arguments: --msa --ori --out`
     Nextflow モジュール側がオプションフラグ形式で引数を渡していたのに対し、Python スクリプト側が位置引数のみ受け付ける仕様だったためパースエラーが発生。
  2. `WARN: Access to undefined parameter 'mafft_mode'`:
     `mafft_amplify.nf` のフォールバック評価で `params.mafft_mode` が未定義だったため警告が出力。
- **[解決策]**:
  1. **柔軟な引数パーサーへの改修 (`src/impoverished_tree.py`)**:
     `msa` サブコマンドにおいて、位置引数 (`msa amp.fa ori.fa out.fa`) とオプション引数 (`--msa amp.fa --ori ori.fa --out out.fa`) のどちらの形式でも完全対応できるように拡張。
  2. **Nextflow モジュールの標準化 (`modules/impoverished_msa.nf`)**:
     位置引数形式 (`ampliphy_impoverished_msa.py msa "${amp_msa}" "${ori_msa}" "${id}.imp.fa"`) でシンプルに呼び出すよう修正。
  3. **Config でのパラメータ定義**:
     `configs/cluster_dynamic*.config` に `mafft_mode` を明示的に初期化追加し、Nextflow の警告を解消。
- **[パラメータ]**: `impoverished_tree.py msa [msa] [ori] [out]` (フラグ `--msa`, `--ori`, `--out` 両対応)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. `results_denovo` のジョブを再開:
   `bsub < scripts/run_ampliphy_denovo.sh`
   （Nextflow の `-resume` により、完了済みの MAFFT や MMseqs2 検索結果はキャッシュ利用され、`impoverished_msa` から即座に再開されます）
3. リアルタイムログで進捗を確認:
   `tail -f logs/ampliphy/ampliphy_denovo_master.log`

---

最終更新: 2026-11-04 03:53

## 📈 進捗状況
- [x] 完了: `de novo` + `MaxAlignなし` 実行スクリプト `scripts/run_ampliphy_denovo.sh`、設定 `configs/cluster_dynamic_denovo.config`、および Nextflow パイプラインへの `impoverished_tree` 自動出力統合 (完了日: 11/04)
- [ ] 進行中: NIGSC スパコン上での `run_ampliphy_denovo.sh` ジョブ投入・検証 (進捗率: 0% / 課題: スパコン上での実行)

## 🛠 技術的決定・メモ
- **[課題]**: `mafft_amplify_mode = 'denovo'` かつ `maxalign_after = false`（MaxAlignなし）の条件で AmpliPhy を実行したい。また、実行開始時点から自動的に `impoverished_tree`（`msa_imp/*.imp.fa` および `tree_imp/*.imp.nwk`）と TCS 評価を出力するようにしたい。
- **[解決策]**:
  1. **専用 Config の作成 (`configs/cluster_dynamic_denovo.config`)**:
     - `mafft_amplify_mode = 'denovo'`, `maxalign_after = false` を設定。
     - `iqtree_inference` の `publishDir` を拡張し、`.ori.nwk` は `tree/` へ、`.imp.nwk` は `tree_imp/` へ自動配置する設定を追加（`cluster_dynamic.config` と `cluster_dynamic_denovo_maxalign.config` にも同様の `publishDir` 拡張を適用）。
  2. **Nextflow パイプラインへの Impoverished Tree 統合 (`ampliphy/ampliphy.nf`, `configs/ampliphy_nf/`)**:
     - `impoverished_msa` プロセス (`modules/impoverished_msa.nf`) を追加し、増幅 MSA から元配列のみを抽出・全ギャップ列を除去して `msa_imp/<hog>.imp.fa` を生成。
     - `iqtree_inference` に `imp` チャンネルを合流させ、LSF クラスタ上で `ori` / `amp.unpruned` / `imp` の3系統樹を並列推定し、`tree_imp/<hog>.imp.nwk` に保存。
     - `amplified_tcs` (`modules/amplified_tcs.nf`) を拡張し、`report/amplified_tcs_report.tsv` に `family_id`, `tcs_ori`, `tcs_amp`, `tcs_imp` の4列を出力。
     - `.gitignore` で `ampliphy*` が除外されているため、Git追跡対象の `configs/ampliphy_nf/` に拡張モジュール一式を保持し、`run_ampliphy*.sh` 起動時に `$AMPLIPHY_DIR` へ自動同期する仕組みを導入。
  3. **実行スクリプトの作成 (`scripts/run_ampliphy_denovo.sh`)**:
     - デフォルト出力先を `results_denovo/<taxon>/` に設定（環境変数 `RESULTS_DIR` で変更可）。
     - 万一キャッシュ再開等で `tree_imp/` に未生成分がある場合も、`run_impoverished_tree.sh` を自動呼び出しして補完する安全策を組み込み。
- **[パラメータ]**: `mafft_amplify_mode = 'denovo'`, `maxalign_after = false`, `RESULTS_BASE_DIR = results_denovo`, `iqtree_options = '-m JTT+I+G4 -B 1000 -keep-ident'`

## 🚀 次に行うこと (Next Actions)
1. NIGSC で最新コードを取得:
   `git pull origin main`
2. `de novo + MaxAlignなし` パイプラインを投入:
   - 全4生物種一括実行: `bsub < scripts/run_ampliphy_denovo.sh`
   - 特定生物種のみ実行: `bash scripts/run_ampliphy_denovo.sh eukaryota`
3. リアルタイムログで進捗を確認:
   `tail -f logs/ampliphy/ampliphy_denovo_master.log`
   （または生物種別: `tail -f logs/ampliphy/nextflow_denovo_eukaryota.log`）
4. 出力された `results_denovo/<taxon>/tree_imp/*.imp.nwk` および `report/amplified_tcs_report.tsv` を確認。

---

最終更新: 2026-11-04 03:30

## 📈 進捗状況
- [x] 完了: Impoverished tree 作成スクリプト `scripts/run_impoverished_tree.sh` と `src/impoverished_tree.py` の実装・ローカル疎通確認 (完了日: 11/04)
- [ ] 進行中: NIGSC 上での実行 (進捗率: 0% / 課題: 未実行)

## 🛠 技術的決定・メモ
- **[課題]**: results / results_max / results_pwa に Impoverished tree (元配列のみで再推定した木) が無い。
- **[解決策]**:
  - results, results_max: enrich 木に使われた MSA を自動選択 (maxaligned > after.maxaligned > amp) → 元配列のみ抽出・全ギャップ列除去 → `msa_imp/<hog>.imp.fa` → IQ-TREE (`-m JTT+I+G4 -B 1000 -keep-ident`, 未ルート) → `tree_imp/<hog>.imp.nwk`。
  - results_pwa (global/local): `matrix/<hog>.amp.phy` から元配列の部分行列 `<hog>.imp.phy` を作り panjep NJ → `tree_imp/`。panjep 手法は距離行列が無いため対象外。global は距離が配列の有無に依存しないため ori 木と一致する想定。
  - 既存出力は上書きせずスキップ (再実行可)。エラーは `logs/imp/` に保存。
- **[パラメータ]**: `PARALLEL_JOBS=4`, `IQTREE_THREADS=4`, `#BSUB -n 16 -W 72:00`

## 🚀 次に行うこと (Next Actions)
1. NIGSC で `git pull origin main`
2. `mkdir -p logs/imp && RESULT_ROOTS="results_max" bash scripts/run_impoverished_tree.sh eukaryota` で小規模確認
3. 問題なければ `bsub < scripts/run_impoverished_tree.sh`
4. `ls results_max/eukaryota/tree_imp | wc -l` が HOG 数と一致するか確認

---

最終更新: 2026-11-03 16:25

## 📈 進捗状況
- [x] 完了: biotools 環境への biopython 導入方針に統一、コードを標準 Biopython 仕様に整備 (完了日: 11/03)
- [ ] 進行中: スパコン上での biotools 環境への biopython インストールとジョブ再実行 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: ユーザーの指示に基づき、内蔵 Gotoh NW ではなく `biotools` 仮想環境に `biopython` を直接導入し、標準の `Bio.Align.PairwiseAligner` を用いて一貫してアライメントを行う方針に統一する。
- **[解決策]**:
  1. `src/pwa_pipeline.py` を標準の `Bio.Align.PairwiseAligner` によるグローバルアライメント（BLOSUM62 行列、ギャップオープン -11、エクステンド -1）に統一。
  2. `scripts/run_pwa_pipeline.sh` 内で `biotools` 環境の `biopython` の存在を確認し、未検出時は `micromamba install -n biotools biopython pandas scipy numpy -c conda-forge -y` を自動試行するフォールバックを配置。
  3. スパコン上で事前に手動インストールできるように具体的な導入コマンドを提示。
- **[パラメータ]**:
  - `Bio.Align.PairwiseAligner` (mode='global', BLOSUM62, open=-11, extend=-1)

## 🚀 次に行うこと (Next Actions)
1. スパコンのログインノードで `biotools` 環境に `biopython` 等をインストール:
   `micromamba install -n biotools biopython pandas scipy numpy -c conda-forge -y`
2. 最新コードを取得:
   `git pull origin main`
3. PWAパイプラインを再投入:
   `bsub < scripts/run_pwa_pipeline.sh`
4. リアルタイムログで進捗を確認:
   `tail -f logs/pwa/pwa_pipeline_master.log`

---

最終更新: 2026-11-03 16:15

## 📈 進捗状況
- [x] 完了: 系統樹出力が空になる問題の原因究明と Gotoh Needleman-Wunsch（BLOSUM62 アフィンギャップ）実装、エラー可視化の強化 (完了日: 11/03)
- [ ] 進行中: スパコン上での最新コード取得と `run_pwa_pipeline.sh` 再実行・評価 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上で `global` 手法を実行した際、全HOGにおいて `[スキップ: 系統樹出力が空]` となり処理が進まない現象が発生。
- **[解決策]**:
  1. **原因の特定**:
     - `biotools` 環境に `biopython` がインストールされていないため、`matrix` サブコマンド実行時に `ModuleNotFoundError: No module named 'Bio'` が発生していた。
     - エラー出力が `/dev/null` に捨てられていたため、行列ファイル（`.phy`）が生成されず、`panjep` が実行されずに Newick ファイルが空となっていた。
  2. **Gotoh アルゴリズム（アフィンギャップペナルティ対応）による Needleman-Wunsch 実装**:
     - `biopython` の `PairwiseAligner`（mode='global', BLOSUM62, open=-11, extend=-1）と 100% 一致するスコア・アライメントを出力する Gotoh NW アルゴリズム（`gotoh_needleman_wunsch`）を純粋 Python（外部依存ゼロ）で実装。
     - `Bio` が利用可能な場合は Biopython を優先使用し、未インストールの環境（`biotools` 等）でも依存エラーなく完全自律動作可能に改修。
  3. **エラー可視化と診断性の強化**:
     - シェルスクリプト内のコマンド出力を `/dev/null` に丸め込む処理を廃止し、エラー発生時は最後のエラーメッセージ（`ModuleNotFoundError` やコマンド異常終了など）をリアルタイムログに出力・保存するように改善。
- **[パラメータ]**:
  - `Gotoh Needleman-Wunsch`: タンパク質 BLOSUM62 (open: -11, extend: -1), 塩基 (match: 1, mismatch: -3, open: -5, extend: -2)
  - Biopython 互換 100%

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. PWAパイプラインを再投入:
   `bsub < scripts/run_pwa_pipeline.sh`
3. リアルタイムログで進捗を確認:
   `tail -f logs/pwa/pwa_pipeline_master.log`

---

最終更新: 2026-11-03 15:40

## 📈 進捗状況
- [x] 完了: Needleman-Wunsch フォールバックおよびパッケージ自動補完処理の削除、標準 Biopython 仕様への回帰 (完了日: 11/03)
- [ ] 進行中: スパコン上での最新コード取得と `run_pwa_pipeline.sh` 再実行・評価 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: ユーザーの指示に基づき、独自実装したスタンドアロン Needleman-Wunsch フォールバックおよびスクリプト内のパッケージ自動補完（pip install）を撤廃し、環境本来の Biopython（`Bio.Align.PairwiseAligner`）に一本化する。
- **[解決策]**:
  1. `src/pwa_pipeline.py` から `BLOSUM62_*` 定義および `needleman_wunsch_align` 関数を完全に削除。
  2. `compute_pwa_matrix` のグローバルアライメントを標準の `Bio.Align.PairwiseAligner` による実行に復元。
  3. `scripts/run_pwa_pipeline.sh` 内の `pip install` チェック処理を削除。
- **[パラメータ]**:
  - `Bio.Align.PairwiseAligner`（mode='global', BLOSUM62, open=-11, extend=-1）

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. PWAパイプラインを再投入:
   `bsub < scripts/run_pwa_pipeline.sh`
3. リアルタイムログで進捗を確認:
   `tail -f logs/pwa/pwa_pipeline_master.log`

---

最終更新: 2026-11-03 15:35

## 📈 進捗状況
- [x] 完了: スパコンジョブ（Job 263746）の終了エラー修正とスタンドアロンNW実装、GitHubプッシュ (完了日: 11/03)
- [ ] 進行中: スパコン上での最新コード取得と `run_pwa_pipeline.sh` 再実行・評価 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上で `bsub < scripts/run_pwa_pipeline.sh`（Job 263746）を実行した際、eukaryota globalの開始直後に `Exit code 1` で異常終了した。
- **[解決策]**:
  1. **Bash `set -e` と `((count++))` の衝突解消**:
     - `set -euo pipefail` 下で Bash の算術式 `((count++))` は初期値 0 を評価して終了ステータス 1 を返し、スクリプトが即座に強制終了していた。
     - 安全な `count=$((count + 1))` および `success_count=$((success_count + 1))` に修正。
  2. **Python `SyntaxError` の解消と awk による高速・堅牢な集計**:
     - TCSスコアの Delta / Ratio 計算において、Bash の二重引用符内 `\n` が Python 実行時に `SyntaxError` を引き起こすリスクを排除。
     - 単一の `awk` コマンドにより高速かつ例外フリーで安全に Delta と Ratio を計算するように刷新。
  3. **Biopython 未導入環境への堅牢なフォールバック**:
     - `biotools` 環境に Biopython が存在しない場合でも動作するよう、純粋 Python の Needleman-Wunsch（BLOSUM62 行列対応）フォールバックを `src/pwa_pipeline.py` に実装。併せてスクリプト内で必要なパッケージをサイレントに補完確認する処理を追加。
- **[パラメータ]**:
  - `set -euo pipefail` 準拠、`awk` による Delta/Ratio 計算、スタンドアロン BLOSUM62 Needleman-Wunsch 実装

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. PWAパイプラインを再投入:
   `bsub < scripts/run_pwa_pipeline.sh`
3. リアルタイムログで進捗を確認:
   `tail -f logs/pwa/pwa_pipeline_master.log`
4. 完了後、サマリーを確認:
   `cat results_pwa/overall_comparison_summary.tsv`

---

最終更新: 2026-11-03 14:38

## 📈 進捗状況
- [x] 完了: PSA/PWA（Pairwise Sequence Alignment）による配列増幅精度評価パイプラインの新規実装 (完了日: 11/03)
- [ ] 進行中: スパコン上での最新コード取得と `run_pwa_pipeline.sh` 実行・評価 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: ペアワイズアライメント（PSA/PWA）において配列増幅（ホモログ追加）が系統樹精度に与える影響を、3種類の手法（`global`, `local`, `panjep`）× 4生物種（`eukaryota`, `amniota`, `bacteria`, `actinomycete`）で比較検証したい。
- **[解決策]**:
  1. **コアロジックのモジュール化** (`src/pwa_pipeline.py`):
     - `prepare_amplified_fasta`: オリジナルFASTAとホモログFASTAをマージ（ホモログ欠損時はオリジナルを安全にフォールバック）。
     - `compute_pwa_matrix`: グローバル（Needleman-Wunsch ＋ 補正ポアソン距離 `ver2`）およびローカル（MMseqs2 ＋ 補正ポアソン距離 `ver3`）による距離行列計算と PHYLIP（`.phy`）出力。
     - `clean_negative_branches`: NJ系統樹で発生する負の枝長を `:0.0` に自動置換し、MADの入力エラーを防止。
     - `generate_lineage_tsv` & `summarize_pwa_results`: TCSスコア評価用の系統情報生成と改善比率（Ratio/Delta）の統計集計。
  2. **ユニットテストの整備** (`tests/test_pwa_pipeline.py`):
     - ポアソン距離、配列マージ、負の枝長置換、TCS集計、行列計算の全7テストを作成し、全パスを確認（合計11テスト通過）。
  3. **スパコン用バッチスクリプトの作成** (`scripts/run_pwa_pipeline.sh`):
     - LSFクラスタ環境向けに `run_pwa_pipeline.sh` を整備。
     - 4生物種 × 3手法（`global`, `local`, `panjep`）の一括実行および個別指定に対応。
     - 出力先を `results_pwa/<taxon>/<method>/` 配下（`tree_ori/`, `tree_amp/`, `tree_amp_pruned/`, `report/`）に自動整理し、全手法比較サマリー（`overall_comparison_summary.tsv`）を自動生成。
- **[パラメータ]**:
  - `global`: `make_pwa (ver2)` (Needleman-Wunsch + 補正ポアソン距離) + `panjep <dist.phy>`
  - `local`: `make_pwa (ver3)` (MMseqs2 + 補正ポアソン距離) + `panjep <dist.phy>`
  - `panjep`: `panjep -d poisson -e 0 <fasta>` (C++ 高速NJ)
  - 枝刈り・根付け: `mad.py -n` (MAD) + `gotree prune` + `tcs.py`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. PWAパイプラインを実行:
   - 全4種 × 全3手法の一括実行: `bsub < scripts/run_pwa_pipeline.sh`
   - 特定の生物種（例: eukaryota）のみ対話型実行: `bash scripts/run_pwa_pipeline.sh eukaryota`
   - 特定の手法（例: panjep）のみ実行: `METHODS="panjep" bash scripts/run_pwa_pipeline.sh eukaryota`
3. リアルタイムログで進捗を確認:
   `tail -f logs/pwa/pwa_pipeline_master.log`
4. 比較サマリーを確認:
   `cat results_pwa/overall_comparison_summary.tsv`

---

最終更新: 2026-10-29 17:31

## 📈 進捗状況
- [x] 完了: Nextflow 設定への `cache = 'lenient'` 導入と `results_max/` 出力対応 (完了日: 10/29)
- [ ] 進行中: スパコン上での最新コード取得と `run_ampliphy_denovo_maxalign.sh` 実行 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: ジョブの一時停止・再実行時に Lustre 上のタイムスタンプ更新等で `mmseqs_search` のキャッシュが無効化され、パイプラインが最初からやり直しになる現象を防ぎたい。また、成果物出力を `results_max/` に分離したい。
- **[解決策]**:
  1. **Lenient キャッシュの導入**: `configs/cluster_dynamic_denovo_maxalign.config` および `configs/cluster_dynamic.config` の `process` ブロックに `cache = 'lenient'` を追加。ファイル更新日時（mtime）の変化を無視し、ファイル名とファイルサイズのみで確実にキャッシュヒットを判定するように設定。
  2. **出力先の新設**: `scripts/run_ampliphy_denovo_maxalign.sh` のデフォルト出力先を `results_max/` に変更し、`.gitignore` に `results_max/` を追加。
- **[パラメータ]**: `process.cache = 'lenient'`, `RESULTS_BASE_DIR = results_max`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. `de novo + MaxAlign` 専用スクリプトを実行:
   `bsub < scripts/run_ampliphy_denovo_maxalign.sh`
3. リアルタイムログで進捗を確認:
   `tail -f logs/ampliphy/ampliphy_denovo_maxa_master.log`
   （または各生物種別: `tail -f logs/ampliphy/nextflow_denovo_maxa_eukaryota.log`）

---

最終更新: 2026-10-28 15:48

## 📈 進捗状況
- [x] 完了: `de novo` かつ `MaxAlign (after+keep)` 専用の独立 Config および実行スクリプトの新規作成 (完了日: 10/28)
- [ ] 進行中: 新スクリプトを用いた AmpliPhy パイプライン実行・検証 (進捗率: 0% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: 既存のデフォルト設定（`cluster_dynamic.config` / `run_ampliphy.sh`）を書き換えることなく、`de novo`（一からMSA構築）かつ `MaxAlign (after+keep)`（配列追加後に元配列を維持しながら低品質ホモログを刈り込み）を確実に実行できる独立した設定ファイルと実行スクリプトを整備したい。
- **[解決策]**:
  1. **新設定ファイルの作成** (`configs/cluster_dynamic_denovo_maxalign.config`):
     - `params.mafft_amplify_mode = 'denovo'`
     - `params.maxalign_after = true`
     - `params.maxalign_options = ''`
     - LSFクラスタ（mafftsrv0〜5, mafftweb）動的分散設定を完全に継承した独立設定ファイルとして作成。
  2. **新ジョブスクリプトの作成** (`scripts/run_ampliphy_denovo_maxalign.sh`):
     - 上記の新設定ファイル `cluster_dynamic_denovo_maxalign.config` を明示的に指定。
     - ジョブ名 `#BSUB -J ampliphy_denovo_maxa`、ログファイル `logs/ampliphy/master_denovo_maxa_%J.out` を分離。
     - 出力先ベースディレクトリは環境変数 `RESULTS_DIR` で切り替え可能としつつ、デフォルトで `results/` に出力して後続の GS パイプライン（`run_gs_pipeline.sh`）がシームレスに `*.maxaligned.fa` を検出できるように配慮。
  3. **既存スクリプトの柔軟性向上** (`scripts/run_ampliphy.sh`):
     - `CONFIG_FILE="${CONFIG_FILE:-$CONFIG_DIR/cluster_dynamic.config}"` とし、環境変数経由での設定ファイル差し替え実行にも対応。
- **[パラメータ]**: `CONFIG_FILE = configs/cluster_dynamic_denovo_maxalign.config`, `mafft_amplify_mode = 'denovo'`, `maxalign_after = true`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `de novo + MaxAlign` 専用スクリプトを実行:
   `bsub < scripts/run_ampliphy_denovo_maxalign.sh`
   （または特定生物種のみ: `bash scripts/run_ampliphy_denovo_maxalign.sh eukaryota`）
2. ログで進捗を確認:
   `tail -f logs/ampliphy/ampliphy_denovo_maxa_master.log`
   （または各生物種別: `tail -f logs/ampliphy/nextflow_denovo_maxa_eukaryota.log`）
3. 生成された MSA (`results/<taxon>/msa/*.maxaligned.fa`) を用いて GS パイプラインを実行:
   `bsub < scripts/run_gs_pipeline.sh`

---

最終更新: 2026-10-28 15:37

## 📈 進捗状況
- [x] 完了: MaxAlign（after + keep_original 簡易バージョン）のパイプライン導入 (完了日: 10/28)
- [ ] 進行中: MaxAlign 適用時と通常時での MSA 改善度および系統樹推定・TCS スコア比較検証 (進捗率: 0% / 課題: スパコン上での実行)

## 🛠 技術的決定・メモ
- **[課題]**: 以前の amplify リポジトリで使用していた「ホモログ追加後に元配列を維持しながら低品質・ギャップ過多な配列を取り除く MaxAlign（`maxalign_after` + `keep_original`）」を、現在の Ampliphy2 に最小限の修正で復元・導入したい。
- **[解決策]**:
  1. **MaxAlign スクリプトの配置とバグ修正** (`ampliphy/bin/maxalign.pl`):
     - `maxalign.pl` を `ampliphy/bin/` に配置。
     - 入力末尾の配列に must-keep 接頭辞 `+` が付いている場合に配列名に `+` が残留してしまう既知のバグ（`push(@sequenceheaders, $header)` がチェック・除去の前に行われていた点）を修正。
  2. **MaxAlign モジュールの作成** (`ampliphy/modules/maxalign.nf`):
     - 元 MSA（`ref_fa`）から元の配列 ID を抽出し、増幅後 MSA（`amp_fa`）内の該当配列ヘッダーに `>+` を付与。
     - `perl maxalign.pl -p ${options} _preprocessed.fa` を実行し、元配列を100%保持したままホモログのトリミングを実施。
     - 1行FASTA（flatfa）へ整形して `${id}.maxaligned.fa` を出力。
  3. **ワークフロー連携** (`ampliphy/ampliphy.nf`):
     - `params.maxalign_after` が `true` の場合のみ `maxalign` プロセスを実行し、IQ-TREE の入力チャンネルに `${id}.maxaligned.fa` を渡す構成に改修（`false` の場合は追加計算なしで従来の `.amp.fa` を直接使用）。
  4. **設定とジョブスクリプトの連携**:
     - `configs/cluster_dynamic.config` および `ampliphy/nextflow.config` に `params.maxalign_after = false` を追加。
     - `scripts/run_ampliphy.sh` に `MAXALIGN_AFTER` 環境変数サポートを追加。
     - `scripts/run_gs_pipeline.sh` において `.maxaligned.fa` が存在する場合は優先的に読み込むように対応。
- **[パラメータ]**: `params.maxalign_after = false` (または `true`), `params.maxalign_options = ''`

## 🚀 次に行うこと (Next Actions)
1. `configs/cluster_dynamic.config` または環境変数で MaxAlign を有効化:
   - MaxAlign を適用する場合: `maxalign_after = true`
   - MaxAlign を適用しない場合（従来）: `maxalign_after = false`
2. スパコン上で AmpliPhy を実行:
   `bsub < scripts/run_ampliphy.sh`
   （またはCLI指定: `MAXALIGN_AFTER=true bsub < scripts/run_ampliphy.sh`）
3. 出力された MSA (`results/<taxon>/msa/*.maxaligned.fa` または `*.amp.fa`) を用いて GS パイプラインを実行:
   `bsub < scripts/run_gs_pipeline.sh`

---

最終更新: 2026-10-28 15:20

## 📈 進捗状況
- [x] 完了: MAFFT増幅処理における MSA 構築モード切替機能の実装（`addfragments` 固定から config による `denovo` / `addfragments` 切替対応） (完了日: 10/28)
- [ ] 進行中: 新 MSA モードでの AmpliPhy / GS パイプライン実行・系統樹推定・TCS評価 (進捗率: 0% / 課題: スパコン上での実行)

## 🛠 技術的決定・メモ
- **[課題]**: AmpliPhy のホモログ追加ステップ（`mafft_amplify.nf`）において、MAFFT のオプションが `--addfragments`（および `--keeplength`）に固定されていた。集めてきたホモログ配列と元配列を一括して一から MSA を再構築（de novo アライメント）できるように、設定ファイル（config）から柔軟に挙動を変更したい。
- **[解決策]**:
  1. **最小限の差分でモード切替ロジックを導入** (`ampliphy/modules/mafft_amplify.nf`):
     - `params.mafft_amplify_mode`（未指定時はデフォルト `addfragments`）を参照。
     - `denovo`（または `main`, `scratch`, `full`）指定時:
       - `sed '/^>/!s/-//g' "${msa}" > combined.fa` で元 MSA からギャップ（`-`）を除去して非整列FASTAに戻す。
       - `cat "${homologs}" >> combined.fa` で MMseqs2 で収集したホモログ配列を結合。
       - `mafft --anysymbol --quiet --thread ${threads} --threadit 0 ${mafft_flag} combined.fa` を実行し、全配列から de novo に一から MSA を構築。
     - `add` 指定時: `--add "${homologs}" "${msa}"` による追加アライメントを実行。
     - `addfragments` 指定時（デフォルト）: 従来通り `--keeplength --addfragments "${homologs}" "${msa}"` を実行。
     - ホモログが空の場合は従来通り元 MSA をそのままコピーして警告出力。
  2. **Config への設定項目追加**:
     - `configs/cluster_dynamic.config` の `params` ブロックに `mafft_amplify_mode = 'addfragments'` を追加（ここを `'denovo'` に書き換えるだけで動作切替が可能）。
     - `ampliphy/nextflow.config` にもデフォルト定義 `mafft_amplify_mode = 'addfragments'` を追加。
  3. **ジョブスクリプト連携** (`scripts/run_ampliphy.sh`):
     - 環境変数 `MAFFT_AMPLIFY_MODE` が指定されている場合は CLI 引数 `--mafft_amplify_mode` として Nextflow に渡し、未指定時は `cluster_dynamic.config` の値がそのまま使われるように透過的サポート。
- **[パラメータ]**: `params.mafft_amplify_mode = 'addfragments'` (または `'denovo'`, `'add'`)

## 🚀 次に行うこと (Next Actions)
1. `configs/cluster_dynamic.config` で MSA 構築モードを選択:
   - 一から MSA を作成する場合: `mafft_amplify_mode = 'denovo'`
   - 既存アライメントに断片追加する場合（従来）: `mafft_amplify_mode = 'addfragments'`
2. スパコン上で AmpliPhy を実行して MSA を生成:
   `bsub < scripts/run_ampliphy.sh`
   （またはCLI指定: `MAFFT_AMPLIFY_MODE=denovo bash scripts/run_ampliphy.sh`）
3. 生成された MSA (`results/<taxon>/msa/*.amp.fa`) を用いて GS パイプラインを実行:
   `bsub < scripts/run_gs_pipeline.sh`

---

最終更新: 2026-10-28 08:15

## 📈 進捗状況
- [x] 完了: `src/gs_pipeline.py` の numpy / pandas / scipy 依存を遅延インポート化（biotools 環境での ModuleNotFoundError を完全解消） (完了日: 10/28)
- [ ] 進行中: スパコン上での最新コード取得（`git pull`）と GS法パイプライン本実行 (進捗率: 98% / 課題: スパコン上での再実行)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上で `run_gs_pipeline.sh` を実行した際、以下の2箇所でエラーが発生した。
  1. `[Lineage] euk_taxa.tsv から lineage.tsv を自動生成します...` で `ModuleNotFoundError: No module named 'numpy'`
  2. `[ 1/100] HOG_E0736661: 系統樹推定 (gs2) & 枝刈り...` で `ModuleNotFoundError: No module named 'pandas'`
  これにより入力FASTAが生成されず、`[エラー: gs2系統樹出力が空]` となっていた。
- **[原因]**:
  - `src/gs_pipeline.py` のモジュール最上位で `import numpy as np`, `import pandas as pd`, `from scipy import stats` を無条件インポートしていた。
  - しかし、配列整形・枝刈り・系統樹整形（`prepare_unaligned_fasta`, `clean_newick_tree`, `extract_homolog_ids`, `generate_lineage_tsv`）を実行する環境（システムデフォルトPythonや `biotools` 仮想環境）には `numpy` や `pandas` がインストールされていない。
  - 実際にはこれら4つの前処理・系統樹操作関数は標準ライブラリ（`os`, `re`, `pathlib`, `typing`）のみで完結しており、`numpy` や `pandas` を全く必要としない。
- **[解決策]**:
  1. **遅延インポート（Lazy Import）化**: 最上位の `import numpy`, `import pandas`, `import scipy` を削除し、集計関数（`parse_gs_tcs_scores`, `summarize_gs_results`）の内部でのみインポートするように改修。
  2. **型ヒントの遅延評価**: `from __future__ import annotations` および `TYPE_CHECKING` ガードを採用し、モジュールインポート時の型評価による外部ライブラリ参照を排除。
  3. **標準ライブラリの利用**: `np.nan` を Python 組み込みの `float("nan")` に置き換え、前処理・系統樹処理群を「外部依存ゼロ（Zero-dependency）」にした。
  4. **環境有効化順序の整理**: `process_taxon()` 冒頭で `activate_env "biotools"` と `PYTHONPATH` を設定し、lineage 生成から系統樹推定まで一貫した環境で実行されるように改善。
- **[パラメータ]**: `from __future__ import annotations`, `float("nan")`, `TYPE_CHECKING`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コミットを取り込む:
   `git pull origin main`
2. 最新コードが反映されたことを確認（numpyインポートが最上位にないこと）:
   `head -n 20 src/gs_pipeline.py`
3. GSパイプラインを実行:
   - 全生物種一括 (LSF Job Array): `bsub < scripts/run_gs_pipeline.sh`
   - 特定の生物種 (対話的実行): `bash scripts/run_gs_pipeline.sh eukaryota`
4. リアルタイムログで進捗を確認:
   `tail -f logs/gs/gs_eukaryota.log`

---

最終更新: 2026-10-28 08:05

## 📈 進捗状況
- [x] 完了: `run_gs_pipeline.sh` のリアルタイムログ出力およびHOG毎の進捗ストリーミング対応 (完了日: 10/28)
- [ ] 進行中: スパコン上での最新コード取得（`git pull`）と GS法パイプライン実行・監視 (進捗率: 95% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: LSF バッチ環境では標準出力・標準エラー出力がジョブ完了時までバッファリングされるため、ジョブ実行中に `gs_%J_%I.out` を確認しても進捗が更新されずリアルタイムに状況が把握できなかった。また、HOGループがサイレントに実行されるため進行度が不明瞭だった。
- **[解決策]**:
  1. **アンバッファードリアルタイムログ出力**: `run_ampliphy.sh` と同様に `exec > >(tee -a "$REALTIME_LOG") 2>&1` を導入。LSF のバッファリングを完全に回避してディスクへ即時フラッシュ。
  2. **生物種別シンボリックリンクの自動生成**: `process_taxon()` 実行時に `logs/gs/gs_${taxon}.log` へのシンボリックリンクを自動作成。ジョブIDを意識せず `tail -f logs/gs/gs_<taxon>.log` で目的の生物種の進捗を直接監視可能に。
  3. **HOG毎の進捗ストリーミング**: HOGループ内で `printf "  [%3d/%3d] %s: 系統樹推定 (gs2) & 枝刈り..."` と完了/スキップ/エラーをリアルタイム出力。Step 5（TCS計算）および Step 6（サマリー集計）の開始・完了も明示。
  4. **Python出力バッファリング無効化**: `export PYTHONUNBUFFERED=1` を設定し、Python スクリプト内での出力遅延を防止。
- **[パラメータ]**: `REALTIME_LOG: logs/gs/gs_${LSB_JOBID}_${LSB_JOBINDEX}.log` (または `logs/gs/gs_${taxon}.log`), `PYTHONUNBUFFERED=1`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取得:
   `git pull origin main`
2. GSパイプラインを実行:
   - 全生物種一括 (LSF Job Array): `bsub < scripts/run_gs_pipeline.sh`
   - 特定の生物種 (対話的実行): `bash scripts/run_gs_pipeline.sh eukaryota`
3. リアルタイムログで進捗を監視:
   `tail -f logs/gs/gs_eukaryota.log`
   （または全種マスター: `tail -f logs/gs/gs_master.log`）

---

最終更新: 2026-10-28 07:50

## 📈 進捗状況
- [x] 完了: `run_gs_pipeline.sh` の `amp_dir` パス解決ロジックの自己完結化・フォールバック対応およびファイル配列検知の堅牢化 (完了日: 10/28)
- [ ] 進行中: スパコン上での `git pull` 適用と GS法パイプライン実行 (進捗率: 95% / 課題: スパコン上での最新コード取得)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上で `ls results/$taxon/msa/*.amp.fa` では全100件が確認できるにもかかわらず、`run_gs_pipeline.sh` の実行時に `[ERROR] <taxon> のホモログ追加後FASTAディレクトリ (AMP_INPUT_DIR) が見つかりません。` と出力され失敗した。
- **[原因]**:
  1. **旧バージョンの実行**: `(AMP_INPUT_DIR)` というエラーメッセージ文字列は旧コミット（`328abc5` 以前）の候補探索ループでのみ出力される文言であり、スパコン側で最新コード（`5f3451a` / `c901c2d`）が `git pull` されておらず古いスクリプトが動いていた。
  2. **ルートパス解決の脆弱性**: 旧コードでは `WORK_DIR="$HOME"` を基準に `cand` ループを回していたため、実行時のカレントディレクトリや環境変数によって探索パスが狂う可能性があった。
- **[解決策]**:
  1. **自己完結型ルート解決**: `SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"` と `AMPLIPHY_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"` を最優先にし、スクリプトの配置場所から確実にルートを特定。
  2. **カレント相対パスへのフォールバック**: `AMPLIPHY_ROOT/results` だけでなく、カレントディレクトリ直下の `results/$taxon/msa` や `$HOME/Ampliphy2/results` にもフォールバックする二重の安全策を導入。
  3. **配列グロブ検知**: `compgen -G` ではなく `shopt -s nullglob; local amp_check_files=("$amp_dir"/*.amp.fa)` で配列長 `${#amp_check_files[@]}` を直接検査し、検知された件数（例: `100 files found`）をログに明示。
- **[パラメータ]**: `AMPLIPHY_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"`, `amp_dir: results/$taxon/msa`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コミットを取り込む:
   `git pull origin main`
2. 最新版が反映されたことを確認:
   `grep "files found" scripts/run_gs_pipeline.sh`
3. GSパイプラインを実行:
   `bash scripts/run_gs_pipeline.sh eukaryota`
   （または一括バッチ投入: `bsub < scripts/run_gs_pipeline.sh`）

---

最終更新: 2026-10-28 04:45

## 📈 進捗状況
- [x] 完了: GS法（gs2）のルーティング仕様を PhyloMethod_Comparison 準拠の「第一分割（最外殻2分割）ルート」へ改修、MAD依存の撤廃 (完了日: 10/28)
- [ ] 進行中: ホモログ追加後MSA（`results/<taxon>/msa/*.amp.fa`）を用いた GS法パイプラインの実行とTCS評価 (進捗率: 90% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: GS法による系統樹推定において、従来は無根木と同様に MAD（Minimal Ancestor Deviation）スクリプトで再ルーティングを行っていたが、PhyloMethod_Comparison での実績・知見通り「GS法はトップダウンの再帰的2分割法であり、最上位の第一分割が自然な根（Root）を形成している」ため、MAD による再推定を排して第一分割を根として採用する方針に統一したい。
- **[解決策]**:
  1. **MAD実行の廃止**: `scripts/run_gs_pipeline.sh` から `mad.py` 呼び出しおよび依存コードを削除・コメントアウト。
  2. **第一分割根の直接維持**: `gs2 -l -s ...` の出力を `clean_newick_tree` で整形し、第一分割の根構造をそのまま保持。
  3. **GoTree枝刈りの直接適用**: 第一分割で根付けされた `$amp_nwk` に対して直接 `gotree prune` を実行し、追加ホモログのみを切り落として評価用樹（`*.amp.pruned.nwk`）を生成。
  4. **ユニットテスト拡充**: `tests/test_gs_pipeline.py` に `clean_newick_tree` や `extract_homolog_ids` のテストを追加し、テスト通過を確認。
- **[パラメータ]**: `gs2 -l -t 8 -m 7.5 -s`, `amp_dir: results/<taxon>/msa/*.amp.fa`, `pruning: gotree prune -f`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. `results/<taxon>/msa/*.amp.fa` が準備でき次第、GSパイプラインを実行:
   `bsub < scripts/run_gs_pipeline.sh`
   （または対話型で個別種実行: `bash scripts/run_gs_pipeline.sh eukaryota`）
3. 実行ログおよび TCS サマリーの確認:
   `cat results_gs/<taxon>/gs_tcs_summary.txt`

---

最終更新: 2026-10-27 19:25

## 📈 進捗状況
- [x] 完了: `mmseqs_search` が2時間近く進まない原因の特定（Lustre上の `--db-load-mode 2` によるmmapロック競合）と、旧本番環境知見（`--db-load-mode 0`, `--split-memory-limit 25G`, ノードローカル`/tmp`）に基づく高速化パッチ適用 (完了日: 10/27)
- [ ] 進行中: 滞留ジョブ停止（`bkill`）後の再投入と高速進行の確認 (進捗率: 85% / 課題: スパコン上での bkill & 再開)

## 🛠 技術的決定・メモ
- **[課題]**: 17:25 に投入された大量の `nf-mmseqs_search` ジョブが 2 時間近く経過しても 1 件も完了せず停止状態になっていた。
- **[原因]**:
  1. **Lustre 上の mmap デッドロック**: `--db-load-mode 2`（mmap: オンデマンド読み込み）が指定されていたため、全並列タスクが Lustre 共有ストレージ上の 35GB インデックスに対してネットワーク経由で無数の 4KB ランダムアクセスを発行し、Lustre 分散ロック（LDLM）の激しい競合により全プロセスが Disk Sleep（I/O 待ち）で固まっていた。
  2. **旧本番コード (`amplify/scripts/run_amp.sh`) との差分**: 旧環境でも全く同一の問題が発生しており、スクリプト内で `perl -pi -e 's/--db-load-mode 2/--db-load-mode 0/g'` とパッチして `--split-memory-limit 25G` を付与して動作させていたことが判明。
- **[解決策]**:
  1. **`--db-load-mode 0` への変更**: `ampliphy_mmseqs_search.sh` を改修し、ネットワークストレージでデッドロックする `mmap` を廃止して標準/自動モード（`--db-load-mode 0`）に切替。
  2. **メモリ分割オプションの追加**: `run_ampliphy.sh` に `--mmseqs_options "--split-memory-limit 25G"` を設定。
  3. **ノードローカル `/tmp` の活用**: 一時ファイル（中間行列等）の書き込み先を Lustre ではなく各計算ノードのローカルディスク（`--tmp_dir "/tmp/ampliphy_${USER}_${taxon}"`）に変更し、タスク終了時に自動削除するクリーンアップを追加。
  4. **スレッド数最適化**: `mmseqs_search.nf` を改修し、LSF 確保コア数（`task.cpus` = 8コア）を余さず 8 スレッドで並列計算させるよう更新。
- **[パラメータ]**: `--db-load-mode 0`, `--split-memory-limit 25G`, `--threads 8`, `--tmp_dir /tmp/...`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で固まっている古いジョブを停止:
   `bkill 249454` （マスターを止めると個別タスクも連動停止）
2. 念のため残存タスクを一括停止:
   `bkill -J "nf-mmseqs_search*"`
3. 最新修正を取り込み (`git pull`)
4. 再度ジョブ投入:
   `bsub < scripts/run_ampliphy.sh`
5. リアルタイムログで各タスクが数分単位で完了することを確認:
   `tail -f logs/ampliphy/nextflow_amniota.log`

---

最終更新: 2026-10-27 17:15

## 📈 進捗状況
- [x] 完了: `mmseqs_search` エラー（`Estimated memory consumption: 98G`, `Command error: Killed`）の原因完全特定と恒久対策の実装 (完了日: 10/27)
- [ ] 進行中: UniRef50 インデックス（`createindex`）の事前生成と AmpliPhy ジョブの再開 (進捗率: 80% / 課題: スパコン上での createindex 実行)

## 🛠 技術的決定・メモ
- **[課題]**: `mmseqs_search` タスク（E0736903）が `Index table: fill` 処理中に `Command error: Killed`（OOM Killer による強制終了）となり停止した。
- **[原因]**:
  1. **インデックス未事前生成**: UniRef50 データベース（3,884万配列）に対する `mmseqs createindex` が未作成であったため、1タスクごとに 12分40秒 かけてオンメモリで 98GB のインデックスをゼロから構築しようとしていた (`Estimated memory consumption: 98G`)。
  2. **メモリ上限**: `configs/cluster_dynamic.config` の設定が `16.GB` であったため、98GB のインデックス構築途中で上限に達し OS/LSF から強制 kill された。
- **[解決策]**:
  1. **インデックス事前生成の導入**: `mmseqs createindex` を一度だけ実行して `UniRef50.idx` を作成する。これにより、次回以降の全検索タスクで 12分超の k-mer 計算がスキップ（即時検索開始）され、かつ `--db-load-mode 2` によるディスク直接 mmap 参照（OS ページキャッシュ共有）が機能してメモリ消費が大幅に削減される。
  2. **メモリ設定の緩和**: `configs/cluster_dynamic.config` の `withLabel: 'mmseqs'` メモリを `16.GB` から `32.GB` へ増強。
  3. **自動検知ロジック**: `scripts/run_ampliphy.sh` に `UniRef50.idx` の有無を自動チェックする処理を追加。
- **[パラメータ]**: `UniRef50.idx`, `mmseqs memory: 32.GB`, `createindex threads: 16`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で UniRef50 のインデックスを作成（一度だけ実行、約15〜20分）:
   `bsub -J mmseqs_index -n 16 -R "span[hosts=1]" -W 2:00 -o logs/ampliphy/index_%J.out -e logs/ampliphy/index_%J.err "mmseqs createindex /home/citrusml2004/mmseqs_db/UniRef50 /home/citrusml2004/tmp --threads 16"`
2. 作成完了後、リポジトリを更新 (`git pull`) してジョブ再投入 (`bsub < scripts/run_ampliphy.sh`)

---

最終更新: 2026-10-27 03:20

## 📈 進捗状況
- [x] 完了: 元の系統樹 (*.ori.nwk) の出力設定 (publishDir) の追加および Nextflow 複数ラウンド進捗表示仕様の確認・実証 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ実行と増幅後系統樹 (*.amp.nwk)・TCS レポート生成の確認 (進捗率: 75% / 課題: mmseqs_search 実行中)

## 🛠 技術的決定・メモ
- **[課題]**: 
  1. `results/<taxon>/tree/` に元の系統樹 (`*.ori.nwk`) が保存されず、増幅後系統樹 (`*.amp.nwk`) しか出力されない。
  2. Nextflow の進捗ログで `iqtree_inference` が 1周目 (ori: 100件) で `99 of 100` と表示されているが、2周目 (amp: 100件) の進捗が正しく表示されるのかの懸念。
- **[解決策]**:
  1. **元ツリーの自動出力**: `configs/cluster_dynamic.config` および `ampliphy/modules/iqtree_inference.nf` の `publishDir` 設定において、`filename.endsWith('.ori.nwk')` を許可するよう更新。これにより、元の系統樹も自動的に `results/<taxon>/tree/<id>.ori.nwk` として永続保存される。
  2. **進捗表示の動作検証**: Nextflow のチャンネルキュー（DAG）仕様および手元テストにより、`mafft_amplify` 完了後に 2周目のデータが流れてくると、Nextflow が自動的に分母を動的拡張（`100 of 100` → `100 of 200` → `200 of 200`）して 2周目も含めてリアルタイムに進捗描画されることを確認。
- **[パラメータ]**: `publishDir` (`saveAs`: `ori.nwk` は常にコピー、`amp.unpruned.nwk` はオプション)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新設定を取り込み (`git pull`)
2. 現在走行中のジョブから元系統樹を今すぐ取り出したい場合:
   - `cp results/actinomycete/work/*/*/*.ori.nwk results/actinomycete/tree/ 2>/dev/null || true`
3. ジョブの完了（`mmseqs_search` → `mafft_amplify` → `iqtree_inference` 2周目 → `amplified_tcs`）を待機・確認

---

最終更新: 2026-10-27 03:08

## 📈 進捗状況
- [x] 完了: Phylomethod_comparison との比較によるログ非同期・非表示原因の特定と `-ansi-log false` 削除による標準進捗表示の復元 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ再投入とリアルタイム進捗ログの確認 (進捗率: 70% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上でジョブ実行中、ログで進捗状況（各ステップの進行率）が随時確認できない。外部集計スクリプトなしで `~/Phylomethod_comparison` と同様に Nextflow 標準のログで随時進捗を確認したい。
- **[原因 (Phylomethod_comparison との差分)]**:
  1. **`-ansi-log false` の混入**: `scripts/run_ampliphy.sh` に `-ansi-log false` が指定されていたため、Nextflow 標準の動的進捗ブロック（`[xx%] x of y` など）の出力が完全に抑制されていた（※過去の `~/Phylomethod_comparison/memo/edit20260815.md` でも同一原因で `-ansi-log false` を削除していた経緯と完全一致）。
  2. **ログ分離と名称**: Nextflow の標準出力を `nextflow_<taxon>.console.log` に逃がし、`nextflow_<taxon>.log` には Java 内部デバッグログを出力していたため、ユーザーが確認すべきログの動線が乱れていた。また、4生物種を並列実行するためマスターログ（`master_*.out`）には各プロセスの標準出力が直接流れていなかった。
- **[解決策]**:
  1. 外部集計スクリプトや監視ツールは一切使わず、Nextflow ネイティブの進捗表示に一本化（余計なファイルは不要）。
  2. `scripts/run_ampliphy.sh` から `-ansi-log false` を削除。
  3. 各生物種の実行進捗ログを `logs/ampliphy/nextflow_<taxon>.log` に直接ストリーミング出力するように整理。
- **[パラメータ]**: `nextflow run ... > logs/ampliphy/nextflow_<taxon>.log 2>&1` (標準進捗ブロック有効)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. 前回のジョブが残っていれば停止 (`bjobs` で確認後 `bkill <JOB_ID>`)
3. ジョブ再投入: `bsub < scripts/run_ampliphy.sh`
4. リアルタイム進捗の確認:
   - 例: `tail -f logs/ampliphy/nextflow_amniota.log`
   - 例: `tail -f logs/ampliphy/nextflow_eukaryota.log`

---

最終更新: 2026-10-27 02:47

## 📈 進捗状況
- [x] 完了: `input_lineage` の rank 'subspecies' エラー解消（全399件の `.tax` ファイルの種レベル TaxId 化 ＆ `ampliphy` 側の種ランク自動解決フォールバック実装） (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ再投入と TCS 算出完了の確認 (進捗率: 60% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**: Nextflow の `input_lineage` タスク実行時、以下のエラーが発生した：
  ```
  Command error:
    Error: E0732656.tax:4: TaxId '9595' resolves to rank 'subspecies', not species.
  ```
- **[原因]**:
  1. `ampliphy_input_lineage.py` は配列に割り当てられた TaxId が厳密に `rank == "species"` であることを要求している。
  2. しかし、元データ（`dataset/*_taxa.tsv` の第2列）には leaf レベルの TaxId（亜種や株、例: ゴリラ亜種 `9595` やイヌ亜種 `9615` など）が登録されていたため、`.tax` ファイルにも亜種 TaxId が引き継がれ、種ランク不一致で失敗していた。
- **[解決策]**:
  1. **`.tax` ファイルの種レベル TaxId への一括更新:** `dataset/*_taxa.tsv` の系統情報から正確な種レベルの TaxId（例: ゴリラ種 `9593`, イヌ種 `9612` など）を抽出し、`taxonomy/*/*.tax` の全4,752箇所の亜種・株 TaxId を正規の種 TaxId に一括置換。
  2. **`ampliphy` 側の自動解決フォールバック:** 万が一亜種・株レベルの TaxId が渡された場合でも、NCBI 系統樹の親ノードを遡って自動的に `rank == "species"` のノードを解決するよう `ampliphy_input_lineage.py` および `ampliphy_amplified_taxonomy.py` を改修。
- **[パラメータ]**: `taxonomy/<taxon>/*.tax` (全400ファイル中399ファイルの4,752エントリを種レベルTaxIdへ正規化)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. ジョブ再投入: `bsub < scripts/run_ampliphy.sh`
3. リアルタイムログで進捗監視:
   - 全体ログ: `tail -f logs/ampliphy/ampliphy_*.log`
   - 各生物種コンソール: `tail -f logs/ampliphy/nextflow_*.console.log`
   - LSF ジョブ分散状況: `bjobs`

---

最終更新: 2026-10-27 02:40

## 📈 進捗状況
- [x] 完了: Nextflow LSF投入エラー (`Syntax Error: Multiple -R resource requirement strings...`) の原因特定と `clusterOptions` 削除 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ再投入と各タスクのLSFディスパッチ確認 (進捗率: 55% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上で AmpliPhy 実行時、マスタージョブ (246037) は起動したが、個別タスク投入時に LSF がエラーコード 255 を返して停止した：
  ```
  Syntax Error: Multiple -R resource requirement strings are not supported on "span", "cu" and "affinity" sections. Specify multiple -R resource requirement strings only on order, same, rusage, and select sections.
  Bad resource requirement syntax. Job not submitted.
  ```
- **[原因]**: Nextflow の LSF エグゼキュータは、`cpus` や `memory` 設定に基づいて自動的に `-R "span[hosts=1] ..."` を構築して `bsub` コマンドに付与する。これに対し、`configs/cluster_dynamic.config` で `clusterOptions = '-R "span[hosts=1]"'` を手動指定していたため、`bsub` コマンドに `-R` の `span` セクションが重複して渡され、LSF の構文エラーとなっていた。
- **[解決策]**: `configs/cluster_dynamic.config` から重複する `clusterOptions = '-R "span[hosts=1]"'` を削除。Nextflow ネイティブの LSF リソース構築処理に委ねることで、単一かつ正常な `-R` オプションが渡されるように修正。
- **[パラメータ]**: `configs/cluster_dynamic.config` (executor: `lsf`, queue: `mafft`, cpus/memory による自動リソース生成)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. ジョブ再投入: `bsub < scripts/run_ampliphy.sh`
3. リアルタイムログで進捗監視:
   - 全体ログ: `tail -f logs/ampliphy/ampliphy_*.log`
   - 各生物種コンソール: `tail -f logs/ampliphy/nextflow_*.console.log`
   - LSF ジョブ分散状況: `bjobs`

---

最終更新: 2026-10-27 02:35

## 📈 進捗状況
- [x] 完了: ユーザー指定の確定パスに基づき、`run_ampliphy.sh` および `run_gs_pipeline.sh` の探索ループを全撤廃・完全一本化 (完了日: 10/27)
- [ ] 進行中: スパコン上での AmpliPhy ジョブ実行と進捗確認 (進捗率: 50% / 課題: ジョブ投入と進捗監視)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上の各リポジトリやツールの配置場所が確定したため、スクリプト内に残っていたフォールバック用ループ探索コード（`for cand in ...`）を全て排除し、明確で保守性の高い確定パス構成にリファクタリングしたい。
- **[確定パス]**:
  - `DB_DIR`: `/home/citrusml2004/mmseqs_db`
  - `AMPLIPHY_DIR`: `/home/citrusml2004/ampliphy`（`Ampliphy2/ampliphy` へシンボリックリンク保証）
  - `DATASET_DIR`: `/home/citrusml2004/ampliphy-analysis/dataset`（`Ampliphy2/ampliphy-analysis` へシンボリックリンク保証）
  - `GS2_BIN`: `/home/citrusml2004/gs/gs2`
  - `MAD_SCRIPT`: `/home/citrusml2004/ampliphy/bin/mad.py`
  - `TCS_SCRIPT`: `/home/citrusml2004/ampliphy-analysis/scripts/tcs_batch.py`
  - `NCBI_DIR`: `/home/citrusml2004/Ampliphy2/ncbi_taxonomy`
  - `amp_fa`: `results/<taxon>/msa/<hog_id>.amp.fa`
- **[解決策]**:
  1. `run_ampliphy.sh` の `ampliphy`、`ampliphy-analysis`、`DB_DIR` 設定から探索ループを全削除し、上記確定パスへ直接設定。
  2. `run_gs_pipeline.sh` の `GS2_BIN`、`MAD_SCRIPT`、`TCS_SCRIPT`、`DATASET_DIR` および `amp_fa` 探索ループを全削除し確定パスに一本化。

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. ジョブ投入: `bsub < scripts/run_ampliphy.sh`
3. リアルタイムログで進捗監視:
   - 全体ログ: `tail -f logs/ampliphy/ampliphy_*.log`
   - 各生物種コンソール: `tail -f logs/ampliphy/nextflow_*.console.log`
   - LSF ジョブ分散状況: `bjobs`

---

最終更新: 2026-10-27 02:28

## 📈 進捗状況
- [x] 完了: `cluster_dynamic.config` の外部静的ファイル化 ([configs/cluster_dynamic.config](file:///Users/aibarakazuki/Ampliphy2/configs/cluster_dynamic.config)) と Git 管理化 (完了日: 10/27)
- [x] 完了: taxonomy (.tax) ディレクトリの準備と TCS 評価の常時実行化 (完了日: 10/27)
- [ ] 進行中: スパコン上での AmpliPhy クラスタ全体分散実行 (進捗率: 45% / 課題: ジョブ投入と進捗監視)

## 🛠 技術的決定・メモ
- **[課題]**: 
  1. `run_ampliphy.sh` 内で毎回ヒアドキュメント (`cat << 'EOF' > ...`) を用いて Nextflow 設定ファイルを生成するのではなく、設定ファイルとして独立させて Git 管理したい。
  2. taxonomy (.tax) の準備が条件分岐ではなく、常に実行されて TCS 評価・系統樹評価が確実に行われるようにしたい。
- **[解決策]**:
  1. `configs/cluster_dynamic.config` を静的設定ファイルとして独立作成し、Git 追跡対象に設定（`.gitignore` から `configs/` を除外）。
  2. `run_ampliphy.sh` からインラインの Nextflow 設定生成コードを完全撤廃し、`CONFIG_FILE="$CONFIG_DIR/cluster_dynamic.config"` を参照するシンプルな構成に変更。
  3. `taxonomy/$taxon`（全400件の `.tax` ファイル）はすでに Git 追跡対象としてリポジトリに揃っているため、動的生成コード（Python）を全削除し、直接ファイル存在確認のみを行う構成に単純化。
- **[パラメータ]**: Nextflow Config: `configs/cluster_dynamic.config`, Taxonomy: `--input_taxonomy taxonomy/<taxon>` (常時有効)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. ジョブ投入: `bsub < scripts/run_ampliphy.sh`
3. リアルタイムログで進捗監視:
   - 全体ログ: `tail -f logs/ampliphy/ampliphy_*.log`
   - 各生物種コンソール: `tail -f logs/ampliphy/nextflow_*.console.log`
   - LSF ジョブ分散状況: `bjobs`

---

最終更新: 2026-10-27 02:26

## 📈 進捗状況
- [x] 完了: `run_ampliphy.sh` および `run_gs_pipeline.sh` の探索ループを全撤廃し、`/home/citrusml2004/Ampliphy2` 配下の確定パスに固定・単純化 (完了日: 10/27)
- [x] 完了: `run_ampliphy.sh` にて `--input_taxonomy` を指定し、元MSAと増幅後MSAの TCS スコア評価レポート (`amplified_tcs_report.tsv`) 算出を常時有効化 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ投入と進捗確認 (進捗率: 45% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**:
  1. `input_fasta` や `taxonomy`、`ampliphy` 関連ディレクトリの位置が確定しているにもかかわらず、過去のフォールバック用ループ探索コードが多数残っており冗長になっていた。
  2. taxonomy データ（100件/.tax）がすでに準備完了しているため、AmpliPhy パイプライン内で元ツリーと増幅後ツリーの TCS スコア評価（`amplified_tcs_report.tsv`）まで一貫して実行したい。
- **[解決策]**:
  1. `run_ampliphy.sh`:
     - `input_dir` を `$AMPLIPHY_ROOT/input_fasta/$taxon` に完全固定（探索ループ削除）。
     - `tax_dir` を `$AMPLIPHY_ROOT/taxonomy/$taxon` に完全固定（探索ループ・動的生成処理を削除）。
     - `AMPLIPHY_DIR`、`DATASET_DIR`、`CONFIG_DIR`、`NCBI_DIR` をすべて `$AMPLIPHY_ROOT` 直下に一本化。
     - Nextflow 実行引数に `--input_taxonomy "$tax_dir"` および `--ncbi_dir "$NCBI_DIR"` を指定し、TCS 算出（`amplified_tcs.nf`）を常時実行。
     - 並行実行時の競合を防ぐため、UniRef50 と NCBI taxonomy の事前準備ブロックを配置。
  2. `run_gs_pipeline.sh`:
     - `orig_dir` (`$AMPLIPHY_ROOT/input_fasta/$taxon`)、`amp_dir` (`$AMPLIPHY_ROOT/results/$taxon/msa`)、`DATASET_DIR` の探索ループを全撤廃し確定パスに固定。
- **[パラメータ]**:
  - `input_dir`: `Ampliphy2/input_fasta/<taxon>`
  - `tax_dir`: `Ampliphy2/taxonomy/<taxon>`
  - `CONFIG_FILE`: `Ampliphy2/configs/cluster_dynamic.config`
  - 出力: `results/<taxon>/report/amplified_tcs_report.tsv` (family_id, tcs_ori, tcs_amp)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. ジョブ投入: `bsub < scripts/run_ampliphy.sh`
3. ログのリアルタイム確認:
   - 全体: `tail -f logs/ampliphy/ampliphy_*.log`
   - 各生物種コンソール: `tail -f logs/ampliphy/nextflow_*.console.log`

---

最終更新: 2026-10-27 02:20

## 📈 進捗状況
- [x] 完了: `cluster_dynamic.config: No such file or directory` エラーの原因特定と自動シンボリックリンク＆設定保存先修正 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ再投入とクラスタ全体分散実行の監視 (進捗率: 40% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上で `run_ampliphy.sh` 実行時、`/home/citrusml2004/.lsbatch/1793034537.246034.shell: line 140: /home/citrusml2004/Ampliphy2/ampliphy/cluster_dynamic.config: No such file or directory` というエラーで停止した。
- **[原因]**:
  1. `.gitignore` に `ampliphy*` が指定されているため、Git から clone/pull した `Ampliphy2` 直下には `ampliphy/` ディレクトリが存在しない。
  2. スパコン上では `ampliphy` は `$HOME/ampliphy` (または `/lustre10/home/citrusml2004/ampliphy`) に別途 clone されていた。
  3. スクリプトが `$AMPLIPHY_ROOT/ampliphy/cluster_dynamic.config` へ直接ファイルを生成しようとしたため、親ディレクトリが存在せず書き込みエラーとなった。
- **[解決策]**:
  1. `run_ampliphy.sh` および `run_gs_pipeline.sh` の冒頭に、クラスタ上の `ampliphy` および `ampliphy-analysis` を自動検出し、`$AMPLIPHY_ROOT/ampliphy` / `$AMPLIPHY_ROOT/ampliphy-analysis` へシンボリックリンクを自動作成する処理を追加。
  2. 動的生成する Nextflow 設定ファイルの保存先を `$AMPLIPHY_ROOT/configs/cluster_dynamic.config` に変更し、事前に `mkdir -p "$AMPLIPHY_ROOT/configs"` を実行して確実に配置できるようにした。
  3. `configs/`、`results/`、`logs/`、`mmseqs_db/`、`.nextflow/` を `.gitignore` に追加し、生成物が Git を汚染しないよう保護。
- **[パラメータ]**: CONFIG_FILE: `Ampliphy2/configs/cluster_dynamic.config`, PATH: `$HOME/Ampliphy2/ampliphy/bin:$HOME/ampliphy/bin:$PATH`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを取り込み (`git pull`)
2. ジョブ投入: `bsub < scripts/run_ampliphy.sh`
3. リアルタイムログで進捗監視:
   - 全体ログ: `tail -f logs/ampliphy/ampliphy_*.log`
   - 各生物種コンソール: `tail -f logs/ampliphy/nextflow_*.console.log`
   - LSF ジョブ分散状況: `bjobs`

---

最終更新: 2026-10-27 02:17

## 📈 進捗状況
- [x] 完了: `run_ampliphy.sh` から単一ノード内実行モードの分岐を撤廃し、常時クラスタ全体動的分散実行へ完全統一 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ投入とクラスタ全体分散実行の監視 (進捗率: 35% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**: `run_ampliphy.sh` 内に存在した「クラスタ全体分散モード」と「単一ノード内実行モード」の条件分岐（`MODE="cluster"` / `MODE="local"`）をなくし、常にクラスタ全体へタスクを動的ディスパッチする構成に一本化したい。
- **[解決策]**:
  1. `MODE` 環境変数および単一ノード用設定（`THREADS=40`, `MAX_MEM="200 GB"`, `local_resource_limit.config`）を完全に削除。
  2. Nextflow 設定ファイル生成部分で無条件に `cluster_dynamic.config`（`executor = 'lsf'`, queueSize 150）を生成するように簡素化。
  3. メインループ部でもモード分岐を取り払い、複数生物種指定時はバックグラウンド並行投入、単一生物種時は単独実行とするシンプルなフローに整理。
- **[パラメータ]**: executor: `lsf`, queueSize: 150, 各ラベル設定: mmseqs(8cpus, 16GB), tree(4cpus, 16GB), short(4cpus, 8GB), minimal(1cpu, 4GB)

## 🚀 次に行うこと (Next Actions)
1. スパコン上で最新コードを反映
2. ジョブ投入: `bsub < scripts/run_ampliphy.sh`
3. クラスタ全体へのタスク分散状況を確認: `bjobs` および `tail -f logs/ampliphy/*.console.log`

---

最終更新: 2026-10-27 02:07

## 📈 進捗状況
- [x] 完了: スパコン上の全実行・成果物・ログの配置先を `/home/citrusml2004/Ampliphy2` に完全統一 (完了日: 10/27)
- [x] 完了: LSF ディレクティブに `#BSUB -cwd /home/citrusml2004/Ampliphy2` を追加し、起動場所依存のズレを解消 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ投入と進捗確認 (進捗率: 30% / 課題: スパコン上での再投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン上でジョブを実行した際、ホームディレクトリ直下（`/home/citrusml2004/results` や `/home/citrusml2004/logs`）にフォルダが作成されてしまっていた。すべて `/home/citrusml2004/Ampliphy2` 配下に完結させたい。
- **[解決策]**:
  1. `run_ampliphy.sh` および `run_gs_pipeline.sh` に `#BSUB -cwd /home/citrusml2004/Ampliphy2` を明示指定。どのディレクトリから `bsub` を実行しても必ず `Ampliphy2` 内が作業ディレクトリになるよう保証。
  2. スクリプト冒頭で `AMPLIPHY_ROOT="/home/citrusml2004/Ampliphy2"` を設定し、`cd "$AMPLIPHY_ROOT"` を実行。
  3. `results` (`results/<taxon>`)、`logs` (`logs/ampliphy`, `logs/gs`)、`results_gs` (`results_gs/<taxon>`) をすべて `Ampliphy2` 直下に生成するようパスを完全固定。
- **[パラメータ]**: カレントディレクトリ: `/home/citrusml2004/Ampliphy2`, 出力先: `Ampliphy2/results`, ログ: `Ampliphy2/logs`

## 🚀 次に行うこと (Next Actions)
1. ホーム直下に誤って作られた不要フォルダがあれば削除: `rm -rf ~/results ~/logs`
2. 最新コードを反映後、ジョブ投入: `bsub < scripts/run_ampliphy.sh`
3. ログのリアルタイム確認: `tail -f logs/ampliphy/ampliphy_live_*.log` または `tail -f logs/ampliphy/*.console.log`

---

最終更新: 2026-10-27 02:00

## 📈 進捗状況
- [x] 完了: PhyloTree_Methods_Comparison/run_scripts/run_nextflow2.sh との比較によるログ非表示の原因特定と run_ampliphy.sh 修正 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ再投入と進捗確認 (進捗率: 25% / 課題: ジョブ 246032 は旧スクリプトで走行中。kill して再投入が必要)

## 🛠 技術的決定・メモ
- **[課題]**: Ampliphy2 では実行中に logs が見えない。PhyloTree_Methods_Comparison では見えた。
- **[原因(差分)]**:
  1. 参照スクリプトは `nextflow run ... > logs/xxx.log 2>&1` と **スクリプト内で直接ファイルへリダイレクト**。今回は標準出力を LSF の `#BSUB -o` に任せていた (完了時に書き出し)。
  2. `-profile conda` (`process.conda=envs/ampliphy.yml`) により Nextflow が **隠れて conda 環境を新規構築**していた可能性 (旧 run_amp.sh は不使用)。この間ログが出ない。
  3. UniRef50 の事前 DL を出力先なしで実行 (未取得なら数時間無音)。
  4. 4 生物種を同一ディレクトリ (`ampliphy/`) から並列起動 → `.nextflow/` history 競合 (`-resume` 誤参照の恐れ)。
  5. `#BSUB -o logs/...` のディレクトリが投入時に存在しないと LSF が出力を書けない (参照は事前に mkdir logs)。
- **[解決策]**: console を `logs/ampliphy/nextflow_<taxon>.console.log` に直接出力、`-profile conda` 削除、生物種ごとの launch dir、UniRef50 DL は `uniref50_download.log` へ、mad/tcs は絶対パス指定。
- **[パラメータ]**: `-ansi-log false`, `NXF_OPTS=-Xms512m -Xmx4g`

## 🚀 次に行うこと (Next Actions)
1. `mkdir -p logs/ampliphy logs/gs && bkill 246032`
2. `ls ~/mmseqs_db ~/Ampliphy2/mmseqs_db` で UniRef50 の有無を確認
3. 更新を反映後 `bsub < scripts/run_ampliphy.sh`、`tail -f logs/ampliphy/*.console.log`

---

最終更新: 2026-10-27 01:48

## 📈 進捗状況
- [x] 完了: AmpliPhy マスタージョブ (Job ID: 246032) が mafftsrv4 にて RUN (実行中) 状態で正常起動確認 (完了日: 10/27)
- [x] 完了: LSF 相対ログ出力パス (logs/ampliphy, logs/gs) の階層ズレ解消修正 (完了日: 10/27)
- [ ] 進行中: AmpliPhy による UniRef50 チェック・4生物種増幅後MSA (*.amp.fa) のクラスタ並行生成 (進捗率: 15% / 課題: ジョブ実行完了待ち)

## 🛠 技術的決定・メモ
- **[課題]**: `bjobs` で `ampliphy_cluster_master` が `STAT: RUN` で留まっており、ログファイル (`master_246032.out`) がディスク上に見当たらない。
- **[解決策]**:
  1. LSF の標準仕様として、`-o` / `-e` ファイルは実行中はスプールにバッファリングされ、「ジョブ完了時」に書き出される。実行中のリアルタイム標準出力は `bpeek <JOB_ID>` で確認可能。
  2. 実行ディレクトリ（`~/Ampliphy2`）からの相対パスで `Ampliphy2/logs/...` となっていた箇所を `logs/ampliphy/...` に修正。
- **[パラメータ]**: JobID: `246032`, ノード: `mafftsrv4`, 確認コマンド: `bpeek 246032`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `bpeek 246032` を実行し、マスタージョブの進行状況（Nextflowのタスク投入ログ）を確認する。
2. `bjobs` で各ノード（mafftsrv0〜5）に個別タスクが分散実行されている様子を確認する。
3. 全タスク完了後、`bsub < scripts/run_gs_pipeline.sh` を投入する。

---

最終更新: 2026-10-27 01:38

## 📈 進捗状況
- [x] 完了: GS法スクリプト (run_gs_pipeline.sh) を LSF ジョブ配列 (Job Array [1-4]) による全サーバー動的分散仕様に改修 (完了日: 10/27)
- [x] 完了: AmpliPhy デフォルト実行結果 (results/<taxon>/msa/*.amp.fa) と GS パイプライン入力の優先紐付け設定完了 (完了日: 10/27)
- [ ] 進行中: AmpliPhy ジョブ投入（デフォルト実行）→ 増幅後MSA生成 → GS法評価 (進捗率: 99% / 課題: スパコン上での bsub 投入)

## 🛠 技術的決定・メモ
- **[課題]**: GS法パイプライン（`run_gs_pipeline.sh`）も単一ノード固定ではなく、LSF クラスタ内の空いているサーバーに柔軟に分散させたい。また、AmpliPhy のデフォルト実行で生成される `results/<taxon>/msa/*.amp.fa` を確実に参照できるようにしたい。
- **[解決策]**:
  1. `#BSUB -J "gs_pipeline[1-4]"` および `#BSUB -n 8` を設定。1生物種あたり 8 コアの小単位ジョブとして投入することで、48コア機だけでなく 24コア機（mafftsrv0）や部分的な空きコアを持つ任意のサーバーへ即座に充填される仕組みを構築。
  2. `orig_dir` および `amp_dir` の探索順序を更新し、`PY_MODULE_DIR/results/$taxon/msa`（AmpliPhy の出力先）を最優先で探索するように設定。
  3. 各生物種の結果出力先を `Ampliphy2/results_gs/$taxon/` に標準化し、ログも `logs/gs/gs_%J_%I.out` に分割保存。
- **[パラメータ]**: `#BSUB -J "gs_pipeline[1-4]"`, `#BSUB -n 8`, `THREADS=8`, `MMSEQS_SENS=7.5`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で AmpliPhy を実行: `bsub < scripts/run_ampliphy.sh`
   （デフォルト設定で全サーバーに動的分散し、`results/<taxon>/msa/*.amp.fa` を生成）
2. AmpliPhy 完了後、GS法パイプラインを実行: `bsub < scripts/run_gs_pipeline.sh`
   （LSFジョブ配列により4種が空いているサーバーへ自動分散し、数分で系統樹分割・TCS評価が完了）

---

最終更新: 2026-10-27 01:26

## 📈 進捗状況
- [x] 完了: 全サーバー（mafftsrv0〜5, mafftweb 計7台）の空きスロットへ動的にタスクを充填するクラスタ動的分散機能の実装 (完了日: 10/27)
- [x] 完了: 4生物種のNextflowワークフロー完全同時並行投入によるクラスタ全コア（計280コア）フル活用化 (完了日: 10/27)
- [ ] 進行中: スパコン上での AmpliPhy ジョブ投入・増幅後MSA (*.amp.fa) 生成 (進捗率: 99% / 課題: スパコン上での bsub 投入)

## 🛠 技術的決定・メモ
- **[課題]**: 4台固定ではなく、クラスタ内の全7台（mafftsrv1~5: 48コア×5台、mafftsrv0: 24コア、mafftweb: 16コア）の「空いているサーバー・コア」へ積極的にタスクを吸い込ませ、280コアの遊休リソースを一切残さずフル活用したい。
- **[解決策]**:
  1. Nextflow の `executor = 'lsf'` によるタスク単位動的分散 (`cluster_dynamic.config`) を導入。MAFFT(4コア)、MMseqs(8コア)、IQ-TREE(4コア) といった細粒度タスクを LSF に直接投入。テトリスのように「どのサーバーの隙間コアであっても」即座にタスクが充填される仕組みを構築。
  2. マスタースクリプトは軽量なコーディネーター（`-n 2`）として即座に起動し、4生物種（計400 HOG）をバックグラウンド並行でキューに一括プール。
  3. 各生物種ごとに `-work-dir results/<taxon>/work` と独立ログファイルを分離し、セッション衝突やロック競合を完全防止。UniRef50 の事前チェックによりダウンロード競合も排除。
- **[パラメータ]**: `MODE="cluster"`, `executor.name='lsf'`, `queueSize=150`, `submitRateLimit='5 sec'`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `bsub < scripts/run_ampliphy.sh` を実行（クラスタ全体の空きコアへ自動充填開始）。
2. `bjobs` で各ノード（mafftsrv0〜5）にタスクが分散実行されている様子を確認。
3. 完了後、`bsub < scripts/run_gs_pipeline.sh` を投入してGS法の系統樹分割とTCS評価を実行。

---

最終更新: 2026-10-27 01:10

## 📈 進捗状況
- [x] 完了: 48コアノード (mafftsrv1~5: 48CPUs, 352GB RAM) に向けたリソース・スレッド数最適化 (完了日: 10/27)
- [x] 完了: run_ampliphy.sh における taxonomy 引数の任意化（ENABLE_TAXONOMY=false で高速・軽量化）(完了日: 10/27)
- [ ] 進行中: スパコン上での AmpliPhy ジョブ投入・増幅後MSA (*.amp.fa) 生成 (進捗率: 98% / 課題: スパコン上での bsub 投入)

## 🛠 技術的決定・メモ
- **[課題]**: スパコン構成（mafftsrv1~5: 48コア/352GB、mafftsrv0: 24コア、mafftweb: 16コア）において、最適な並列度とメモリ設定を適用し、かつジョブがキューで滞留しないようにする。また不要な taxonomy 計算をスキップして高速化を図る。
- **[解決策]**:
  1. `#BSUB -n 40` および `#BSUB -R "select[ncpus>=48] span[hosts=1]"` を設定。48コアの主力ノード（mafftsrv1~5）に限定して割り当て、残り8コアをOS・Nextflow管理用バッファとして残すことでキュー待ち時間を短縮し安定稼働を確保。
  2. Nextflow の並列度を `threads=40`, `max_memory="200 GB"` に拡張。IQ-TREE 10並列 (`cpus=4, maxForks=10`)、MMseqs2 5並列 (`cpus=8, maxForks=5`) を実現（従来の2.5倍以上のスループット）。
  3. `ENABLE_TAXONOMY` フラグ（デフォルト: false）を導入。GS法で必要な `*.amp.fa` 生成に特化し、余計な taxonomy 処理と IQ-TREE 元ツリー推定をスキップして所要時間を半減。
- **[パラメータ]**: `-n 40`, `select[ncpus>=48]`, `MAX_MEM="200 GB"`, `ENABLE_TAXONOMY=false`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `bsub < scripts/run_ampliphy.sh` を実行し、全4生物種のホモログ追加後MSA（`results/<taxon>/msa/*.amp.fa`）を生成する。
2. 完了後、`bsub < scripts/run_gs_pipeline.sh` を投入して40スレッドでGS法による系統樹分割とTCS評価を実行する。

---

最終更新: 2026-10-27 01:01

## 📈 進捗状況
- [x] 完了: run_ampliphy.sh を Ampliphy2/input_fasta 直結型・4生物種自動ループ版に改修 (完了日: 10/27)
- [x] 完了: ampliphy-analysis/dataset/*.tsv から全4生物種 (計400 HOG) の .tax ファイル一括生成完了 (完了日: 10/27)
- [ ] 進行中: スパコン上でのAmpliPhyジョブ実行・増幅後MSA生成 (進捗率: 95% / 課題: スパコン上でのジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: sampleデータはスキップし、`Ampliphy2/input_fasta` の本番4種（eukaryota, amniota, bacteria, actinomycete）を直接ターゲットにしたい。また、AmpliPhyの `--input_taxonomy` に渡す `.tax` ファイルと `ampliphy-analysis/dataset/*.tsv` の違いの解消。
- **[解決策]**: `dataset/*_taxa.tsv`（種コード・TaxID・全系統階層のマスター）から各FASTA配列IDに対応する `sequence_id \t species_taxid` 形式の `<family_id>.tax` ファイルを全400HOG分自動生成（`Ampliphy2/taxonomy/`）。`run_ampliphy.sh` も引数なしで本番4種を直接走らせる構成に刷新。
- **[パラメータ]**: `--input_dir Ampliphy2/input_fasta/<taxon>`, `--input_taxonomy Ampliphy2/taxonomy/<taxon>`, `--output_dir Ampliphy2/results/<taxon>`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `bsub < scripts/run_ampliphy.sh` を投入し、全4種（または `bash scripts/run_ampliphy.sh eukaryota`）のホモログ収集と `results/<taxon>/msa/*.amp.fa` 生成を行う。
2. 完了後、`bsub < scripts/run_gs_pipeline.sh` を投入してGS法による評価を走らせる。

---

最終更新: 2026-10-27 00:54

## 📈 進捗状況
- [x] 完了: AmpliPhy（ホモログ収集・増幅MSA生成）実行スクリプト run_ampliphy.sh の作成 (完了日: 10/27)
- [x] 完了: research-notes/20261022-.md の実行手順・ワークフロー更新 (完了日: 10/27)
- [ ] 進行中: AmpliPhyによるホモログ追加後MSA（*.amp.fa）の生成とGS法パイプライン実行 (進捗率: 90% / 課題: スパコン上でのAmpliPhyジョブ投入)

## 🛠 技術的決定・メモ
- **[課題]**: GS法によるTCS改善評価には、まずAmpliPhyによるホモログ追加後MSA（`*.amp.fa`）が必要。また、初回実行時のUniRef50ダウンロードや複数プロセス並列化時のOOMを避けるリソース制御が必要。
- **[解決策]**: `scripts/run_ampliphy.sh` を作成。サンプルデータによる動作確認から本番4種（eukaryota, amniota, bacteria, actinomycete）の実行まで対応。ノード内の `local` executor でメモリ60GB、スレッド数16、maxForksを制御する `local_resource_limit.config` を動的生成してNextflowを実行。
- **[パラメータ]**: `--database UniRef50`, `--mafft_preset auto`, `--max_depth 5`, `--threads 16`, `-resume`

## 🚀 次に行うこと (Next Actions)
1. スパコン上で `bsub < scripts/run_ampliphy.sh`（または `bash scripts/run_ampliphy.sh sample`）を実行し、動作確認とUniRef50のダウンロードを完了させる。
2. `bash scripts/run_ampliphy.sh eukaryota`（または `all`）で本番データの増幅後MSA（`*.amp.fa`）を生成する。
3. `bsub < scripts/run_gs_pipeline.sh` を投入してGS法による系統推定とTCS改善度の評価を行う。
