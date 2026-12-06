# 2026-12-01 Todo

## Method6の図付き日本語PDFと作業記録の補完

- [x] 不変質量・純度・Centrality別CFの日本語PDF8ページを作成・検証した。
- [x] 11月25日から12月1日の日付別Todoとanalysisnoteを補完した。
- [x] 今後も両方を更新する手順をリポジトリに記載した。
- [ ] 20–60%のImp5で見えた低k*のcut依存性と、背景モデル依存性のCFへの影響は未評価。

[同日のanalysisnote](../../../../analysisnote/20261201/summary20261201.md) · [初期81 runの継続Todo](../../11/24/epd_early81_20261124.md)

## Method6の最初のCF binの照合

- [x] 0–0.02 GeV/cの保存値、信号質量窓のSE・ME計数、PDFの描画条件を照合した。0–60%でtight・moderateはSE計数0のため図から省略。Imp5の点はPDF 4ページ上段に表示されている。

## 11月22日以降の3.85 GeV解析まとめ

- [x] EP1/8/16/32、⁴He YLab、統計保持率、track merging、追加81 run、Λ cut緩和を同じ資料に整理し、[図付き日本語PDF・20ページ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261201_lambda_he4_cf_synthesis/lambda_he4_cf_synthesis_20261122_20261201_ja.pdf)を作成・検証した。
- [ ] 同じSE・規格化窓を基準に、厳密な低YLab選択を緩めたときのSE/ME形状、混合条件と高k*の収束を比較し、低k*でのペア数とCF精度を検証する。

## Xialei JiangのΛ–軽核解析との再照合

- [x] Xialei Jiangの2021 P24iy保存版と公表資料を照合し、SE/ME・centrality・粒子運動学・背景処理に関する差を記録した。[比較と既存データでの検算](../../../../analysisnote/20261201/xjiang2_lambda_he4_pre_replay_audit.md)
- [x] 同じラピディティ区間、異なる区間、全ペアを比較。対角4区分の合算は0–60%の高k*でCF≈1を回復せず、低k*のSEは83.7%保持した。
- [x] tight標本の低k*でΛ候補の再構成質量を使ったM(Λ候補,⁴He)を点検し、質量分布を保存した。共通親粒子の寄与率は未評価。

## Λ・⁴Heのラピディティ同時区分と低k*の検証

- [x] EP8の全23期間でΛ・⁴HeのyLabを同時区分。足し戻した全Y・厳密な⁴He上下でSEとMEの全binが従来ROOTと一致した。
- [x] 初期81 runのtight・moderate・Imp5で低k*のΛ質量窓とMethod 6を比較。SE・ME、補正CF、誤差、期間除外による差を保存した。
- [x] ユーザー指定によりMEのcentrality分類・混合方向の比較を省略。EP8、Vz10、現行cent9、期間内最大100、両方向をラピディティ検証で使用。

[比較図PDF・2ページ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_rapidity_mass_audit_20261201/lambda_he4_joint_rapidity_mass_CF.pdf) · [ラピディティ比較](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_rapidity_mass_audit_20261201/joint_metrics.tsv) · [質量窓・Method 6比較](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_rapidity_mass_audit_20261201/mass_metrics.tsv)

## 合成PDFの図12・図17のtight照合

- [x] 元データと実描画を照合した。図12は従来388＋初期81 runの生CF、図17のtightは初期81 runだけのMethod 6。差の主因は収録run。最初のbinのSE 11ペアは全て従来run。詳細は[同日の解析ノート](../../../../analysisnote/20261201/summary20261201.md)。

## 合成PDFの全20図を全統計で更新する

対象は[2026-11-22〜12-01の3.85 GeV合成PDF](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/share/figure/20261201_lambda_he4_cf_synthesis/lambda_he4_cf_synthesis_20261122_20261201_ja.pdf)。全統計は、検証済みの従来388 run（20取得期間）と初期81 run（3取得期間）。解析に使用した入力PicoDstと除外・未回収分は既存の検証済みmanifestで確定する。現行の全図差替えには未生成の出力があるため、今回の再解析・tmux起動・PDF差替えは未実施。

- [ ] **図1–3・10（EP分割、centrality、原点cut）**。従来388 runのEP1/8/16/32比較を再利用し、初期81 runの不足条件（EP16/32、原点cutありの比較など）を保存済み候補treeから同じ設定で再計算する。初期81 runのEP1/8・原点cutなしは検証済みの出力を使用する。対応する条件同士で23期間の生SE・MEを足してから、0.4–0.5 GeV/cで規格化する。[従来EP・原点cut](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/analysisnote/20261121/ep_cut_matrix_completion.md) · [新旧EP1/8](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/epd_early81_20261124_001/cohort_cf_001/ep8_cohort_windows.tsv)
- [ ] **図4–5（EP各区分、⁴Heラピディティ4/8区分）**。両run群のEP8 ROOTから区分別のSE・MEを取り出し、軸・選択・binごとの足し戻しを照合する。4区分は隣接する8区分を生計数で合算する。必要なヒストが欠けている条件は該当期間を候補treeから再読する。
- [ ] **図6–8・20（全Y・厳密な上下区分、保持率、規格化済みSE/ME）**。保存済み `old8.bins.tsv` と `early8.bins.tsv`、または全23期間で全bin一致を確認した現行の計数を使い、従来runだけの図を差し替える。本文のペア数と保持率も全統計で再計算する。[直近の全期間照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/analysisnote/20261201/summary20261201.md)
- [ ] **図9（track merging角度分布）**。全23期間で同じ飛跡の定義を使い、娘陽子・娘π⁻と⁴Heのraw SE `Δφ*–Δη`、原点矩形とリングの密度比を得る。旧診断と修正後の比較を掲載する場合は同じ入力で作れる範囲を確認し、実際の標本をパネルに明記する。全統計の修正後分布を主図とする。
- [ ] **図11–13（新旧run比較と最終EP8）**。図11は従来388 runと初期81 runをそれぞれ全期間表示し、課題の目的に合わせて両者合算の基準も併記する。図12–13はすでに23期間のtight相当の生CFなので、同じ全統計の入力を再利用する。図12のキャプションにも背景差引き前と明示する。[最終EP8元表](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/epd_early81_20261124_001/final_ep8_cf_001/ep8_final_CF_bins.tsv)
- [ ] **図14–19（Λ不変質量、純度、Method 6、cut依存とcentrality）**。保存済みの `matched_early81` は初期81 runの3期間のみ。従来388 runのtight用低Y質量ヒストは既存treeの再読で取得し、moderateとImp5はtight候補treeからは回復できない候補をPicoDstから再構成する。三条件でPicoDst・取得期間をそろえ、EP8・深度100・厳密な⁴He YLab<−0.5の既存方式を用いる。小試験で容量と動作を測ってから本番化し、初期3期間と従来20期間の重複がないことを照合。SE・MEの質量ヒスト合算後に純度をfitし、規格化、各CF、窓積分、期間対応の誤差まで再計算する。[既存の三条件処理](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/method6_cut_study_20261127/rootfile/method6_cut_20261127_001/early81_campaign.py) · [初期81 runの完了記録](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/method6_cut_study_20261127/rootfile/method6_cut_20261127_001/matched_early81/comparison_state.json)
- [ ] **最終組版・検証**。既存のTeXと作図ソース（現在の作業コピー `/tmp/lambda_he4_synthesis_ja.jFUzdf5s`）を確認。全20図と、本文の表・数値・サンプル名・注記を同時に更新する。全統計・比較区分・信号窓・Method 6の有無を各キャプションで明示し、描画点と元表を照合する。同じrunを意図したtightの生CFと補正後CFの差も再確認する。処理が長い場合は、ログ・状態・再開手順を保存し、tmuxで最後のPDF検証まで継続できるようにする。

### 再開後の実行記録（2026-12-01）

- [x] 従来の成功初段4,024モジュールのSUMSアーカイブと期間割当からPicoDst 72,442本を復元。初期群の7,925本との重複なし。従来群は388較正runのうち成功入力がある387 runを収録。
- [x] 保存済み全23期間から図4–9・12–13・20の9枚を再作図。最終EP8の低Yの全50 binを既存表と照合した。 [差替え用の確認済み図](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/ready)
- [ ] 不足EP・原点cut18件と従来tight質量20件のreplayをCondor 988889に投入。試験完了後に本番へ移行し、[回収・組版監視](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json) が継続中。
- [ ] 従来moderate・Imp5を各20期間、期間内の元の入力順で再構成。ファームのXRootD→初段→tree再読→低Y質量投影を試験で検証した。最初の4期間（両条件の00、01）を988896–988899に投入。完了した期間から同条件の残りを実行する。共有領域で一時treeを4期間までとし、後段ROOTと質量投影の検証後に今回の一時treeのみを解放。 [実行記録](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/controller.log) · [入力manifest](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/manifest.json)
- [x] 旧表を使った23期間向けMethod 6計算の照合と、日本語レポート20図の組版試験を実施。本番の全出力がそろえば、専用tmuxソケット `lambda_fullstats_20261201` の `report` セッションで最終PDFの再計算・検証・差替えまで進める。既存版は別途保存済み。

- [x] 全統計版の完了メール監視を設定。全20図の検証とPDF差し替えを確認後、従来の本人宛てに一度だけ送信する。 [通知状態](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/completion_mail/status.json)

- [ ] 17:49米東部時間に回収監視を復旧。EP・tightの38出力を回収済み、全統計の生CF等14/20図を作成済み。moderate/Imp5の従来40期間条件は最初のmoderate 00を検証済み、残りを処理中。 [PDF進捗](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json)

- [ ] 19:50米東部時間時点で14/20図、moderate・Imp5は1/40期間条件の検証完了。転送段階で長時間止まった3件を同じCondor IDで再キュー。 [PDF進捗](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json)
