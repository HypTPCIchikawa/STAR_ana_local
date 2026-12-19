# 2026-12-19 y_lab 閾値の決定と解析全体の説明資料

- [x] y<−0.5 と y<−0.375 の2本だけを比べる図を作った（tight・moderate、0–60%、全k* と低k* 拡大）。[図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/ythr/ythr_cf_two.pdf) · [作図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/ythr/draw2.gp)。−0.35 はビン境界がないため −0.375 で代用。
- [x] ⁴He y_lab 閾値は −0.5 のままとする（ユーザーが決定）。y_lab の検討はここで一区切り。
- [x] 解析を知らない人向けの説明資料を作った（日本語 9 ページ）。データ → 事象選択 → ⁴He 同定 → Λ 再構成・カット → 対と混合 → 純度 → CF の定義と誤差 → y_lab の選択 → 最終CF → 課題。[PDF](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261219_lambda_he4_cf_analysis_overview/lambda_he4_cf_analysis_overview_20261219_ja.pdf) · [組版](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261219_lambda_he4_cf_analysis_overview/compose.py) · [作図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261219_lambda_he4_cf_analysis_overview/draw.gp)
- [ ] 12/18 以降の Todo・analysisnote・study ファイルを STAR_ana_local に push（policy extraPaths に MakeHighYMethod6Input.C、highy/*、ythr/*、collect_y.py、draw_y.gp、新レポートを追加）。
- [ ] 残っている課題（12/18 から引き継ぎ）
  - ⁵ΛHe の MC
  - Method 5 の本番 fit 設定（Poisson 尤度、中心化 pol2、閾値付近の背景関数）
  - 図17 の差し替え
  - 高k* 基線の系統誤差（規格化窓、または直線基線）
  - y_lab スライスごとに基線が連続的に変わることの扱い
- [x] ⁵ΛHe を KFParticle の 3 体 fit で直接再構成し、tight・moderate の最低 k* への寄与を調べる計画書を書いた：[plan](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/star_local/analysisnote/20261219/plan_he5_kfparticle_20261219.md)。作るディレクトリとファイルの一覧、quota の見込みを含む。
- [ ] ユーザーの判断待ち: ⁵ΛHe 計画の承認（実装と pilot、全統計の投入はその後に再確認）。
- [x] 前回の production のジョブログを削除した。
  - log/ と err/ の stdout・stderr 28324 本（約 65 GB）。
  - job/run の SUMS 生成物（package 162 個 41 GB、zip 7.8 GB、ジョブ ID 付きファイル 29883 本）。runmeta/ は残した。
- [x] quota の確認方法を codex に聞いて確認した（\`mmlsquota -u yichikawa -Y rcf.bnl.gov:gpfs:star-pwg\`）。12/19 時点で soft まで約 242 GB（削除の反映前の可能性あり）。
