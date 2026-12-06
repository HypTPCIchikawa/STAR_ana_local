# Xialei JiangのΛ–軽核解析との再照合

2026-12-01（米東部時間）。対象は2021 P24iyの保存コード、Xialei Jiangの2021データの講演録、STARの公表d–Λ解析、および自分たちのΛ–⁴He EP8の保存結果。今回は次の比較の前提確認。

## 参照した解析

保存版の提出XMLはP24iy入力、runXi 5 0、最大30ファイル/jobを設定している。5はt、0は既定選択。コードにはd、t、³Heの質量があり、確認した版で⁴Heのペア計算経路は見つからなかった。2021年データを用いたXialei Jiangの講演録はd、t、³Heを対象とする。別のSTAR d–Λ論文は約2.5億event、異なるターゲット位置を記載する。講演録の図と保存版の対応は未確定。 [提出XML](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/submit.xml:28) · [軽核の質量分岐](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:885) · [Xialei Jiangの講演録](https://arxiv.org/html/2512.05885#S2) · [STAR d–Λ論文](https://arxiv.org/html/2511.15493)

## 初めに切り分ける運動学

Xialei側は単粒子ごとに、実験室系のyを y' = −(yLab + 1.045) に変換し、Λと核の両方を全体として −1 ≤ y' ≤ 0 に制限する。ΛのpTは0.5–2.0 GeV/c。d・tのpTは0.6–3 GeV/cで、³Heは保存した剛性の横成分を0.3–1.5に選んでからペア用のpTを2倍する。4区分の派生CFでは、Λと核を同じ0.25幅のy'区間に要求する。SEとMEの両方で同じ区分を使う。kT = |pT(Λ)+pT(核)|/2 と両粒子のpTも別に保存している。 [上流のΛ・³HeのyLab](/gpfs01/star/pwg/xjiang2/jxl/tree_p24iy/StRoot/StKFParticleAnalysisMaker/StKFParticleAnalysisMaker.cxx:1322) · [Λ条件](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:425) · [核の条件](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:512) · [SEの4区分](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:791) · [MEの4区分](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:1133)

こちらの既存比較は⁴He単体のyLab、または和の四元運動量から求めたペアyLab。両者のyLabの同時分布はこの比較に残していない。次の検証では yLab(Λ) × yLab(⁴He) をSEとME両方で保存し、同一区間と異なる区間をそれぞれ見たうえで全組合せを足す。片方のyを固定して相手側を変える比較と、kTでの比較も行える。全Yへ足し戻せる形なら、まず領域を切り捨てずに差の場所を調べられる。 [こちらの2種類のy投影](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/StMaker/common/FemtoLambdaLegacy.cxx:883)

## CentralityとME

- **EP角と区分。** こちらのEP8はFloat_t化した補正済みEPD Ψ1を2で割って区分し、参照したXialeiの8分割と一致している。 [Xialeiの分割](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:1617) · [現行の分割](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/include/FemtoEpdEventPlane.h:19)
- **Centralityの中身。** Xialeiのpoolは未補正のprimary track数による分類。こちらのEP較正は同じ種類のprimary track数を使い、物理解析とpoolのcent9は補正済みFXT multiplicityを使う。既存候補treeを3期間ずつ読み、各期間の先頭と中点から25,000件ずつ、計30万件の枝を調べた。現行0–60%かつEP有効のうち、物理cent9とepdCalibrationCentが違うのは従来76,622/121,821（62.9%）、初期73,912/119,103（62.1%）。primary track数側の分類で0–60%の外に出るものはそれぞれ3.9%、4.1%。これは6ファイルの点検。SEの採用範囲を固定して、pool keyだけを保存済みepdCalibrationCentに替える比較が可能。Xialei保存版の境界183は条件式の確認が必要なので、比較ではこちらで定義済みの較正区分を使う。 [Xialeiのprimary数](/gpfs01/star/pwg/xjiang2/jxl/tree_p24iy/StRoot/StKFParticleAnalysisMaker/StKFParticleAnalysisMaker.cxx:434) · [Xialeiの下流分類](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:1598) · [現行の物理centrality](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/StMaker/StFemtoMaker/StFemtoMaker.cxx:399) · [較正用centrality](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/StMaker/common/FemtoEpdEventPlane.cxx:167)
- **Vz。** Xialeiは[198,202) cmを8分割、こちらの本番は198–202 cmを10分割。こちらはEPの有効性確認が先にあり、最終EP8の保存ROOT全23本（従来20、初期3）の mixingVzClampedEvents を直接確認して全て0。端にイベントが集まったことより、8/10区分の違いを比較する余地がある。 [XialeiのVz bin](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:1564) · [現行EPのVz選択](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/StMaker/common/FemtoEpdEventPlane.cxx:162) · [実行時のmix設定](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/epd_early81_20261124_001/cohort_cf_001/old8.FemtoLambdaReducedReplayMixing.txt)
- **保持と方向。** Xialeiは最大50、満杯時に1枠をランダム入替し、現在の核 × 過去のΛのみ。Λ候補が空のイベントも登録できる。こちらは期間内の直近最大100、FIFO、両方向で、legacy候補が全て空なら登録しない。こちらで mixBothDirections=false にしたとき残るのは現在のΛ × 過去の核。Xialeiと同じ方向は現行コード上の reverse。方向、深さ、入替とpoolの入場条件を順に独立に比較し、混合相手とのrun差とevent間隔も記録する。 [Xialeiの呼び出し](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:538) · [Xialeiのランダム置換](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:1239) · [現行の両方向の分岐](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/StMaker/StFemtoMaker/StFemtoMaker.cxx:3316) · [登録とFIFO](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/StMaker/StFemtoMaker/StFemtoMaker.cxx:3426)

## 保存計数で先に評価できたもの

従来388 run・EP8・0–60%。信号窓内の生CF。0.5–1.0 GeV/c積分は以下のとおり。cent9別・期間別の比較では、各区分で規格化したMEを足し、SE総数をその和で割った。

| 条件 | H=0.4–0.5 | H=0.3–0.5 | cent9別規格化（元のH） | 期間別規格化（元のH） |
|---|---:|---:|---:|---:|
| 全YLab | 0.938353 | 0.935684 | 0.937989 | 0.938342 |
| 低YLab | 0.981438 | 0.986144 | 0.981245 | 0.981438 |
| 高YLab | 0.919616 | 0.912339 | 0.919193 | 0.919594 |

0.3–0.5 GeV/cは公表d–Λの規格化窓。全Yは20期間すべてで高k*積分の中心値が1より低かった。規格化係数を打ち消す後半/前半の高k*積分比 C[0.8,1.0)/C[0.6,0.8) は全Yで0.9589、低Yで0.9877、高Yで0.9485。今の計数では規格化窓と合算順だけで傾きは説明できない。poolを作り直したときの効果は別に測る。 [厳密Y別の生計数](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/lambda_ep_centrality_report_20261122_001/strict_y_half_001/strict_he4_y_metrics.json) · [期間別の生計数](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/epd_early81_20261124_001/cohort_cf_001/old8.bins.tsv) · [STAR d–Λの規格化](https://arxiv.org/html/2511.15493)

## Λ質量・純度と低k*

Xialeiの保存P24iyコードの既定質量窓は1.11302–1.11867 GeV/c²。2021年の講演録でt–Λ、³He–Λに示したCFは、ハイパー核崩壊の寄与を抑えるため高質量半分の1.11589–1.11906を使用する。こちらのMethod6は幅広い信号窓に対してME fitの純度をSEとMEへ共有しており、Xialei保存版にはPΛ(pT) × P核(p) を混合ペアで積算する純度ヒストもある。公表d–Λでは粒子純度に加えて、同一親の三体崩壊とΛへのfeed-downを別評価している。Λ–⁴Heでも低k*のpπ⁻⁴He全体の質量とΛ質量の左右を点検できる。寄与率はΛ–⁴Heで独立に評価する。 [参照質量窓](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:55) · [純度ヒスト](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:1120) · [2021年の講演録](https://arxiv.org/html/2512.05885#S2.SS2) · [STAR d–Λのfeed-down](https://arxiv.org/html/2511.15493)

初期81 run・EP8・0–60%・YLab(⁴He)<−0.5。保存済みの1 MeV/c²質量binを中心値で選び、現行の実効1.107–1.125と、参照窓に近い実効1.113–1.119の背景差引き前CFを比較した。規格化は0.4–0.5 GeV/c。差は狭い窓−現行。誤差の一つは両窓の共通計数を含む伝播、もう一つは同じ期間を1つずつ外すジャックナイフ（期間数3）。

| cut | k*範囲 (GeV/c) | 現行 | 狭い窓 | 差 | 計数誤差 | 期間誤差 |
|---|---|---:|---:|---:|---:|---:|
| tight | 0–0.1 | 0.9131 | 0.8794 | −0.0337 | 0.0254 | 0.0306 |
| moderate | 0–0.1 | 0.9435 | 0.8999 | −0.0436 | 0.0268 | 0.0144 |
| Imp5 | 0–0.1 | 1.0596 | 0.9610 | −0.0986 | 0.0321 | 0.0376 |
| Imp5 | 0–0.3 | 1.0045 | 1.0024 | −0.0021 | 0.0072 | 0.0069 |
| Imp5 | 0.5–1.0 | 0.9785 | 0.9744 | −0.0041 | 0.0047 | 0.0024 |

Imp5の0–0.1の差は3通りの期間除外すべてで負（−0.133、−0.104、−0.068）。0–0.3積分では見えにくい質量窓依存。背景差引き前の差なので、Method6を適用した結果やfeed-downの発生を判定するには追加確認が必要。 [Imp5の質量投影入力](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/method6_cut_study_20261127/rootfile/method6_cut_20261127_001/matched_early81/imp5/all/purity_fit_review.json)

Λ四元運動量も異なる。Xialeiのk*は再構成質量を使い、こちらは固定1.115683 GeV/c²と質量選択用の再構成質量を分ける。計算式は同じ四元運動量なら等価。track mergingもXialei保存版は1.1 mで近似したΔφ*とΔη、標準の矩形は0.05 rad × 0.03。こちらは1.4 mの飛跡外挿で0.05 × 0.05を調べ、全Yの高k*積分への影響は約0.07%だった。優先度は両粒子の運動学とpoolの分類・方向の後。 [Xialeiの質量の使用](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:576) · [Xialeiの幾何cut](/gpfs01/star/pwg/xjiang2/jxl/correlation/dlambda/CorrAna.cxx:723) · [現行の質量固定と半径](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/config/maker/maker_auau3p85_anaFemtoLambda_4He_tree_he4YLab8_mix100.yaml:4)

[同日のTodo](../../Todo/2026/12/01/README.md) · [前回のME比較](../20261112/external_me_comparison_oura_xjiang2.md)
