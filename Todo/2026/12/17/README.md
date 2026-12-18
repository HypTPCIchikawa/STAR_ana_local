# 2026-12-17 Method 6 全統計解析と図17

- [x] 期間別再読（nativeProduction20261213、3条件×23期間）から、全期間と1期間除外の manifest を作成（`rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/manifests`、72本）。
- [x] `analyze_method6.py` を3条件×（全期間＋23除外）＝72回実行（starsub02、4並列、1回約1–2分）。72件とも METHOD6_ANALYSIS_PASS。`run_fullstats_method6.sh`、ログ `rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/logs`。
- [x] tight 0–60% の全統計 Method 6 は図12（全統計の生CF）と一致: 0–0.02 GeV/c 1.031±0.312（図12 1.033±0.312）、0.02–0.04 0.860±0.109（0.861±0.109）、0–0.3積分 0.9947（0.9945）。
- [x] `compare_method6_cuts.py`: METHOD6_COMPARISON_PASS profiles=3 periods=23 groups=4。[積分CF](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/comparison/integrated_cf.tsv) · [bin別](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/comparison/cf_cut_comparison.tsv)
- [x] 図17全統計版 `star_local/scripts/lambda_he4_method6/draw_fig17_fullstats.py`（合成PDFと同じgnuplot様式）。[図17](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/figures/fig17_cf_060_low_fullstats.pdf) · [差と誤差比](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/figures/fig17_cf_060_low_checks_fullstats.pdf) · [全k*](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/figures/fig17_cf_060_full_fullstats.pdf) · [centrality別](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/figures/fig17_cf_centralities_fullstats.pdf)
- [x] 完了メール送信（08:04）。
- [x] 要検討→調査済み（下記）: Imp5 は低k*で tight より高い（0.02–0.04: +0.210±0.078 jk、0.04–0.06: +0.214±0.045、0.08–0.10: +0.092±0.028）。0–0.3積分 +0.0108±0.0051（2.1σ）。Imp5 の純度は約60–64%（tight 約95%）で、最低k*のSE純度0.603はME純度0.625より低い。Method 6 はME純度を使うので、純度差が補正後CFに拡大されうる。moderate は全bin で1.6σ以内。
- [ ] 合成PDFの図17差し替え（必要なら）。

## Imp5 低k*上振れの原因調査（08:30–10:15）

- [x] Method 6 は SE・ME の両方に同じ ME 純度を掛けるので、純度は50 MeV/c 単位の純度bin内で打ち消し合い、CF は信号質量窓の生CFとほぼ同じ（tight で生CFとの差は数×10⁻³以内）。背景（偽Λ）ペアは差し引かれない。背景ペアの割合は Imp5 で約40%、tight で約5%。
- [x] Method 5（SE・ME の純度を別々に使用）で再計算すると、積分の差は +0.0108±0.0051 → +0.0004±0.0061 に消えるが、0.04–0.06 GeV/c は +0.177±0.044 が残る。[method_compare.py](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/imp5_shift_study/method_compare.py)
- [x] Λ質量サイドバンドの CF（純粋な背景ペア）は低k*で強く上がる。Imp5 の低質量側（1.080–1.100）は 0.04–0.06 で 1.95±0.16、高質量側（1.132–1.150）は 1.16±0.05（期間jk）。moderate・tight のサイドバンドも、統計は少ないが同じ傾向。
- [x] サイドバンドから線形内挿した背景を、k* binごとに SE・ME 別に差し引くと、Imp5−tight は全binで約2σ以内（0.04–0.06: +0.214±0.045 → +0.124±0.058、0–0.3積分 −0.000±0.006、期間jk）。tight 自身も 0.04–0.06 で 0.827 → 0.793 と約0.03下がり、背景ペアの寄与と整合。[jk表](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/imp5_shift_study/sideband_jackknife.txt) · [図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/imp5_shift_study/imp5_shift_sideband.pdf)
- [ ] 仮説（未検証）: 偽Λの陽子が ⁴He と相関している（p–⁴He の終状態相互作用、⁵Li）。閾値に近い低質量側の偽Λは運動量の大半を陽子が担うので、相関がより強く出る。検証には、偽Λ候補の陽子と ⁴He の k* 分布が要る。
- [ ] 方針の検討: 図17の比較に背景ペアの差し引き（サイドバンド法、または背景CFの明示的な補正）を入れるか。tight でも最低k*で約0.03の偏りがある。

## SE・MEのΛ純度 vs k*（22:10）

- [x] 3条件×4 centralityで、SEとMEの純度を Method 5（0.05 GeV/c bin、前後2 binのスライド窓でスムージング）で求めた。比較用にスムージングなしの Method 3（0.02 bin）も出力。`share/figure/20261217_lambda_purity_se_me/extract_purity.py`
- [x] スムージングの確認: 全24組×20 binで、窓が「中心bin±2」（端で切る）であること、隣の行と窓が違うこと、窓の計数が元binの和に一致すること、純度を独立に再計算して一致することを確認（SMOOTHING_CHECK_PASS）。広いbinをそのまま返している行はない。
- [x] 0–60%: Imp5 のSE純度は 0–0.05 GeV/c で 60.33±0.53%、ME は 62.50±0.04%（−2.18±0.53ポイント）。0.4–0.5 GeV/c では SE が ME より約+1ポイント高い。tight・moderate の低k*は ±0.1 ポイント以内、高k*は +0.2–0.5 ポイント。
- [x] Method 5/Method 6 の CF 比 R（0–0.05 GeV/c）: tight 0.9965、moderate 0.9966、Imp5 0.9514。
- [x] 注意: 質量fitの χ²/ndf が大きい（ME は数百〜数千）。tight・moderate の SE−ME は 0.40 GeV/c で約0.2ポイントの段差があり、SE fit の covariance status が 3→2 に変わる。0.1–0.5ポイントの差は fit モデル依存と区別できない。
- [x] レポート: [PDF 6ページ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261217_lambda_purity_se_me/lambda_purity_se_me_20261217_ja.pdf) · [数値](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261217_lambda_purity_se_me/purity_se_me.json)
- [ ] 検討: SE・ME の event 重み（centrality・多重度）の違い、信号モデル（Gauss 1つ）の改善、背景ペアの扱い（サイドバンド法など）。

## 純度fitの改善とスムージング幅（12/18 未明）

- [x] SE・ME の centrality 構成: 信号窓のペアの centrality bin 比率は SE と ME で 0.005 以内に一致（低k*、規格化領域とも）。event の重みの違いは centrality では説明できない。Imp5 の低k*では、どの centrality bin でもサイドバンド/窓の比が SE で高い（最中心 bin 0.640 対 0.577）。→ ペアの相関による。[centcomp](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/centcomp_imp5.txt)
- [x] 研究用の fitter コピー（`/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/macros`、元のツールは変更なし）に、信号モデル（環境変数 MH_SIGNAL_MODEL）と窓幅（slidingHalfWidth）の選択を追加。既定設定は本番出力を完全に再現（背景の差 0.0）。
- [x] ME 質量（0–60%、全k*）の残差: 単一 Gauss の χ² はピーク領域が支配的（tight 1.64M/1.73M）。2重 Gauss でピーク寄与が約1/20。残りは閾値付近（1.08–1.09）の背景の立ち上がり。
- [x] 2重 Gauss の幅を自由にすると、SE の低統計 fit で広い成分が背景と縮退する（Imp5 の SE 純度 74.9%、無効 fit あり）。→ 形（σ1≈1.04、σ2≈2.04 MeV/c²、比 0.26–0.38）を各条件の ME から固定。[shape_params](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/shape_params.txt)
- [x] 形固定の2重 Gauss: χ²/ndf は SE 13→4、ME 2400→650。純度は SE・ME とも約+1ポイント。Imp5−tight の CF 差はほぼ変わらない（0.04–0.06: +0.177→+0.179）。→ 信号モデルは残差の主因ではない。
- [x] 窓幅: ±1 で Imp5−tight（0.04–0.06）+0.177→+0.140（0.02–0.04 は +0.161→+0.092）。CF 誤差はほぼ同じ（0.041→0.042）。スムージングなし（±0）は誤差が1.2–1.5倍に増え、単一 Gauss では fit が不安定（SE 純度 69±2%）。
- [x] 形固定・±1 の期間ジャックナイフ（69 fit すべて PASS）。Method 5 の Imp5−tight は 0.04–0.06 GeV/c だけ +0.139±0.044（3.2σ）が残り、他の bin は 1.5σ 以内。積分は +0.001±0.005。moderate は全 bin で 1.5σ 以内。Method 6 は純度が打ち消すので変わらない（0.04–0.06 で +0.214±0.045）。[jk表](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/jackknife_fx_h1.txt)
- [ ] 方針: 形固定・±1 を Method 5 の標準にするか、図17とレポートを差し替えるか（ユーザーの判断待ち）。
