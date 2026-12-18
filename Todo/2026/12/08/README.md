# 2026-12-08 Todo

## moderate初段の標準SUMS本番（Claude Codeが引き継ぎ）

[引き継ぎ資料](../07/moderate_native_submission_handoff.md) · [同日解析ノート](../../../../analysisnote/20261208/summary20261208.md)

- [x] 投入前の照合。Condorキュー0件、soft quota余裕455 GB（猶予なし）、`lib/` はFemtoLambdaLegacyの変更（12/06 08:53）後の08:55にビルド済み。
- [x] moderate 14〜19の入力6リスト（計20,880 PicoDst、各リスト内で重複なし、plan.jsonの本数と一致）を確認。新方式の出力先・runmetaに既存の投入なし。旧運転のmass controller.logで14〜19に投入記録はなく、moderate_15は `WAITING_FOR_HEADROOM` のみで cluster ファイルなし・出力空。12/07 14:53の `condor_submit` タイムアウトはimp5_09。
- [x] 12/07 00:40生成のXMLは当時のgit revision（e4ce1477、dirty 25）を埋め込むため使わず、12/08のラベル `NativeModerate20261208P<期間>` で再生成する。出力先は `rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/nativeProduction20261208/moderate/stage1/period_<期間>/`。
- [x] 01:36、starsub03で期間19の投入を開始した。joblist生成中の来歴 `git status` がGPFS待ちで30分以上進まず、02:08に中止した。XMLとrunmetaは作られておらず、Condorキューは0件のまま。**未投入。**
- [x] 07:27〜07:42 EST、starsub05で期間19（3,330本）を投入した。SUMS ID `E6E1BADFB87C0DBABE1931040CE4EC50`、Condor cluster 1167679/1167682/1167685（schedd starsub05）、256件。runmeta `job/run/runmeta/runmeta_auau3p85_anaFemtoLambda_4He_tree_method6_NativeModerate20261208P19_E6E1BADFB87C0DBABE1931040CE4EC50.json`。出力先 `rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/nativeProduction20261208/moderate/stage1/period_19/`。 [投入ログ](../../../../../log/lambda_method6_production_20261208/submit_P19.log)
  - SUMSの `*_N.list` を番号順につなぐと、元のリストと順序まで完全に一致した（3,330本、欠落・重複なし）。
  - **シャードは18本×185件ではなく、13本×254件・14本×2件の計256件。** SUMSは `maxFilesPerProcess=18` のとき `minSize=13, maxSize=18` で、なるべく多くのプロセスに分ける（ログ: `Splitting dataset entries by size (minSize=13 ,maxSize=18 )`）。14〜19には旧運転の出力がないので、境界の違いによる照合上の問題はない。出力ROOTの数は18本ずつの場合より約4割多くなる。
  - 投入スクリプトのガード1（`condor_q -af Cmd Args Iwd`）はラベルを検出できていなかった。ラベルは `Arguments` と `JobSubmitFile` に入る。`-af Arguments JobSubmitFile` に直し、P19の256件を検出できることを確認した。ガード2（runmeta）は元から有効。
- [x] 期間18（3,492本）: SUMS `59D71BA0561F3B27690AD52CC2E2356C`、cluster 1168747/1168775/1168799、268件（13本×260・14本×8）、入力順一致。08:04受付。
- [x] 期間17（3,420本）: SUMS `56CE43077D37D966C28C351588404B8E`、cluster 1169857/1169872/1169886、263件（13本×262・14本×1）、入力順一致。08:25受付。
  - **_33が失敗**: `st_physics_22174050_raw_2500008.picoDst.root` がxrdcp後にZombie（読めない）で、MakerがERRORで停止しROOTなし。**Condorの終了コードは0**なので、回収時は出力ROOTの有無で照合する。このシャードは原因確認（ファイル自体の破損か一時的なコピー不良か）後に再投入する。
  - ドライバの不具合を2件直した: runmetaの `gitdiff_*.patch` をjobidとして拾った（`runmeta_*.json` に限定）。早く終わったジョブでキュー件数とlist件数が合わず止まった（キュー件数 ≦ list件数に緩和）。どちらも止まる側の誤りで、二重投入はない。
- [x] 期間16（SUMS `DF7A096F…`、274件）・期間15（`ADE3E832…`、278件）受付、入力順一致。
- [ ] 08:26 EST、期間16→15→14を投入中。 [ドライバのログ](../../../../../log/lambda_method6_production_20261208/submit_sequence_P16-14.log)
- [ ] 部分回収期間の未回収分（旧運転の `blocked` 一覧: moderate 07/09/10 など）を元のマニフェストから列挙して投入する。moderate_06_101と06_112は複製照合まで保留。
- [ ] 全初段の回収・検証後、期間別の再読（EP8・混合深度100）に進む。

### quotaの整理（ユーザー依頼: job/やlog/の古いログを削除）

- [x] 調査結果:
  - `job/run/` 直下に、SUMSの副産物が `.list` 48,801件、`.csh` 48,771件、`.condor` 1,105件ある。GPFSの最小割当は256 KBなので、最大で約25 GB。
  - `log/`・`err/` の11月の旧ディレクトリはファイルがほぼなく、肥大化したディレクトリ本体だけが残る。
  - 使用量1,870 GBの大部分は `rootfile/`。
- [ ] 別ノードで実行する。対象をtar.gzに保存し、件数を照合してから削除する。`rootfile/` の大きな項目は一覧にしてユーザーに判断を仰ぐ。starsub03では削除が1件3〜5秒かかるため実施しない。 [手順](starsub05_handoff.md)

### 環境の問題

- GPFSのメタデータ応答がこのノードで遅い（未キャッシュのstatが1件3〜5秒。他ユーザーにもD状態のプロセスあり）。joblist生成の来歴用 `git status`（追跡1,245ファイル）が長時間かかるのが投入の律速。
- Codexの12/07の残りプロセス（PID 1723216 不足分計画、1726317 SUMS分割の模擬投入）とVSCodeのGit拡張の `git status -uall` が4時間近く継続中。どれもGPFS待ち。

- [ ] 07:10（米東部時間）にstarsub03のGPFSを再確認。既存ソース読取、テストの書込・fsync・読み戻しは通過。テスト資材の片付けは22秒以内に完了せず、通常のSUMS資材コピーの完走は未確認。soft quota余裕455.14 GB、猶予なし。moderateの本番実行はこの照会で確認されなかった。 [入力計画](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261207_SWNq1A/plan.json) · [SUMS分割試験](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261207_SWNq1A/group_probe.log)

### 07:30 EST

- [x] starsub03を再確認した。`git status`（追跡のみ）は300秒で終わらず、D状態のプロセスが9ユーザーにわたり10件。作業はstarsub05へ移す。[引き継ぎ](starsub05_handoff.md)に、最初の依頼文、07:15の状態、SUMS分割の照合コマンド、quota整理のdry-run・tar照合・削除コマンドを追記した。

### 07:45 EST（starsub05）

- [x] starsub05の健全性: stat 20〜150 ms、`git status`（追跡のみ）9〜11秒、load average 33〜51（8コア、主に他ユーザーのGPFS待ち）。作業ノードとして使える。
- [x] ユーザー依頼で `.gitignore` に `/job/run/` を追加した（追跡中の `submit.sh` などは引き続き追跡）。未追跡を含む通常の `git status` は44秒。VSCodeの `"git.autorefresh": false` を `~/.vscode-server/data/Machine/settings.json`（全ノード共通）と `git_STAR_3/.vscode/settings.json` に設定した。

### 08:30 EST（starsub05）quota整理

- [x] 開始前のquota: 使用1,964,515,072 KB、ファイル548,164（`log/_archive_20261208/quota_before.txt`）。
- [x] job/run: ユーザー判断で**tarに保存せず削除**（08:39完了、残り0）。12/06より前のSUMS副産物98,763件（`log/_archive_20261208/job_run_targets.txt`）。Condorキューのジョブが参照していないことを確認済み。07:51開始。
- [ ] log/err: 旧36ディレクトリ（約7 GB）をディレクトリごとにtar.gz化し、件数一致後に削除中（`log/_archive_20261208/archive_log_err.log`）。
- [ ] `rootfile/` の大きな項目をユーザーに報告済み（`log/_archive_20261208/rootfile_du.txt`）。`auau3p85_anaFemtoLambda_4He_tree/production20261117`（440 GB）と `run_periods20261118_001`（433 GB）の重複有無、`archive/lambda_he4_legacy_20261207`（503 GB）の扱いはユーザー判断待ち。

## 全23期間を新方式で（ユーザー決定 08:50 EST）

目的: 合成PDF図17（初期81 runのみのtight・moderate・Imp5のMethod 6 CF）を全統計で示す。旧方式（別ディレクトリ）の出力は流用せず、star-analyzerの標準SUMSでmoderateとImp5の23期間すべてを初段から作る。tightの従来388 runは既存の `run_periods20261118_001` を使う。

- [x] 入力リスト23本を `log/lambda_method6_production_20261208/inputs/` に作成。`period_00〜19.list` は旧マニフェストのシャードを順につないだもの（計72,442本。14〜19は既存の `moderate_14〜19.list` と完全一致）。`early_00〜02.list` は初期81 runの `period_trees/provenance.json` → `validated_producer.json` の入力（3,125・3,099・1,701本、計7,925本）。全体で重複・相互の重なりなし。
- [x] `rootfile/auau3p85_anaFemtoLambda_4He_tree/production20261117`（4,024本、471.5 GB）が `run_periods20261118_001` と重複することを確認（merge_status: 20群完了、入力4,024本を1回ずつ、イベント数一致、QA不一致bin 0、現サイズ一致）。ユーザー承認で削除。
- [x] ユーザー承認で、旧方式archive `rootfile/archive/lambda_he4_legacy_20261207` のROOT 3,591本（523.6 GB）を削除。ROOT以外（manifest・ログ・コード、約3.6 GB）は残す。削除前の一覧は `log/_archive_20261208/`。
- [ ] 投入: `run_full_stage1_chain.sh` が、moderate 16→14の終了後に moderate 00〜13・E00〜E02 → Imp5 全23期間を順に投入する（`submit_stage1_sequence.sh`、各期間で受付・入力順を照合し、異常で停止）。ラベル `NativeModerate20261208P<tag>`・`NativeImp520261208P<tag>`、出力 `rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/nativeProduction20261208/<cond>/stage1/period_<tag>/`。 [チェーンのログ](../../../../../log/lambda_method6_production_20261208/full_stage1_chain.log)
- [ ] 全期間の回収: 出力ROOTの有無でシャードを照合（Condorの終了コードは失敗でも0）。失敗シャード（例: moderate P17 _33）を再投入。
- [ ] 期間別の再読（EP8・混合深度100）、tight既存treeと合わせて図17の全統計版を作る。

### メール通知（ユーザー依頼）

- [x] `log/lambda_method6_production_20261208/notify_milestones.py` をstarsub05で常駐起動（PID 3797881、`setsid`、期限14日）。5分ごとに確認し、送信済みの節目は `notify_state.json` に記録する。通知する節目: 投入停止、条件ごとの23期間投入完了、条件ごとの初段ジョブ完了（期間別のROOT数と欠損シャード）、held発生（6時間に1回まで）、12時間ごとの進捗、両条件完了。テストメール送信済み（sendmail rc=0）。
- [ ] 期間別の再読・最終解析の段階を投入するときに、同じ通知を追加する。
