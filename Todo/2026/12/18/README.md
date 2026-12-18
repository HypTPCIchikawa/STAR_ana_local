# 2026-12-18 Λ純度fitのモデルとスムージング幅の検証レポート

- [x] 12/17 夜〜12/18 未明の検証（centrality構成、信号モデル、スムージング幅、期間ジャックナイフ）を図付きの日本語レポートにまとめた。[PDF](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/lambda_purity_model_study_20261218_ja.pdf) · [数値](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/numbers.json) · [作図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/draw.gp) · [組版](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/compose.py)
- [x] 形固定・±1 の期間ジャックナイフを全15 binで保存し直した（`purity_model_study/jackknife_fx_h1.json`）。
- [x] 低k*（k* < 0.10 GeV/c）の Method 5 質量fitを全条件・SE/ME で図にし、レポートに5章として追加した（図8–12、表5–7）。[PDF](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/lambda_purity_model_study_20261218_ja.pdf) · [抽出](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/lowk.py) · [作図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261218_lambda_purity_model_study/draw_lowk.py)
- [x] 0 count bin の確認: 現行の χ² fit（"SQNR0"）は 0 の bin を落とす。0–60% の tight/moderate SE（閾値付近）で発生。Poisson 尤度＋中心化 pol2 で fit し直し、23期間ジャックナイフもやり直した（[結果](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study/jackknife_Cfx_h1_allbins.txt)）。CF の変化は ≤0.017 で、条件差の結論は不変。
- [ ] ユーザーの判断待ち: Method 5 の fit を Poisson 尤度＋中心化 pol2 にするか（本番の \`ExtractMassHalfCF.C\` は未変更）。
- [x] 閾値付近の背景関数を T(x)·pol2 に変更（T = 1−exp(−((x−m_th)/c)^a)、c・a は ME で固定）。閾値の χ² が大幅に改善、jackknife の失敗 3→1、CF 変化 ≤0.011。レポート6章。
- [x] 低k* の信号Λ数の表（k* 0–0.05/0–0.10/0–0.20、全centrality）。Imp5 は tight の約2倍。レポート7章・表9。
- [x] Imp5 の CF ≈ 1 の原因調査: Imp5 にだけ入る Λ は低k* で CF > 1（Imp5\moderate 0.04–0.06 で 1.18±0.07）。Λ ピーク下半分に ⁵ΛHe → ⁴He p π⁻ と整合する超過。信号窓の上半分だけでは Imp5 = tight（0–0.05 で 0.80±0.06）。レポート8章。
- [x] ⁵ΛHe の直接確認: Imp5 reduced tree 全23期間で M(⁴He p π⁻) を組んだ。T=Q−(m_pπ−m_Λ) 0–3 MeV で Q=−3.12 MeV のピーク: Imp5 +63±19（3.3σ）、tight +10±5、moderate +15±7（各2σ）。超過は −7〜−1 MeV に広がり、確定ではない。レポート8章・図16・表12。
- [x] moderate の ⁵ΛHe 混入: tight と同程度（moderate\tight +4±5、信号Λあたり 1.0% 対 0.9%）。図16・表12に追加。
- [x] ⁵ΛHe を抑えて統計を増やすカットの探索: ⁵ΛHe は DCA_p<1.0・L/dL<10 に集中し、これはΛを増やす領域と同じ。f5 を tight 程度に保つと FOM +5% 以下、moderate がほぼ最適（FOM 38.3 対 tight 34.2、imp5 42.3）。analysisnote 参照。
- [ ] ⁵ΛHe の MC: Q 分解能と ⁴He 運動量の較正（中心 −4.2 MeV 対 −3.12 MeV）、効率。
- [ ] tight の 0.05–0.10 で下半分 CF < 上半分 CF（−0.147±0.055）の原因。
- [ ] ユーザーの判断待ち: 図17を「信号窓の上半分」または「⁵ΛHe 除去」で作り直すか。
- [ ] ユーザーの判断待ち: Method 5 の標準を「形固定2重Gauss・前後1 bin」にするか。図17の差し替え。
- [ ] 未確認の系統: fit範囲・背景関数（閾値付近）、形を全k*で固定したことの影響。
