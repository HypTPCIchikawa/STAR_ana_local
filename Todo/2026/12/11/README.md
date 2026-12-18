# 2026-12-11 Todo

[前日までの経緯](../08/README.md) · [同日解析ノート](../../../../analysisnote/20261211/summary20261211.md)

目的: 合成PDF図17（初期81 runのみのtight・moderate・Imp5のMethod 6 CF）を全統計で示す。moderateとImp5の23期間をstar-analyzerの標準SUMSで初段から作る。

## 投入

- [x] 06:18 EST 確認: 12/08 10:10、投入チェーンがmoderate P08のjoblist生成中にSTOPなしで消えていた。P08以降はjoblist・runmeta・Condorジョブとも未作成（二重投入なし）。通知はSTOPを前提にしていたため、メールが出ていなかった。
- [x] 投入済みのmoderate 14期間（00〜07、14〜19）: 3,953件中3,557件でROOTあり、**396件欠損**（一覧 `log/lambda_method6_production_20261208/moderate_missing_shards_20261211.tsv`）。
  - 367件 `ERROR: unreadable PicoDst`。xrdcpのコピーが途中で切れていた（例 709 MB中75 MB）が、xrdcpは成功を返す。ジョブ開始時刻別の失敗率は 12/08 07時台1%、08時台12%、09時台9%、10時台4%。約3,200件が同時に動いた時間帯に集中し、ファイル自体の問題ではない。
  - 29件はP07のheldジョブ（12/08〜12/10にheld、その後キューから消えた）。stdoutなし。Condor履歴は残っておらず、held理由は不明。
- [x] `submit_stage1_sequence.sh` に待ち合わせを追加。自分のキュー（idle＋running）が500件未満になるまで次の期間を投入しない。
- [x] 06:26 EST、`run_full_stage1_chain2.sh` で再開: moderate 08〜13・E00〜E02 → Imp5 全23期間。ログは `full_stage1_chain.log` に追記。
- [x] 通知にチェーン消失の検知を追加し、通知プロセスを再起動（PID 2501509、送信済みの記録は引き継ぎ）。
- [ ] 欠損シャードの再投入（moderateの既存396件と、今後の失敗分）。シャードの入力をまとめて期間別の再試行ラベルで投入し、全PicoDstがちょうど1回ずつROOTに入ることを照合する。
- [ ] 期間別の再読（EP8・混合深度100）、tight既存treeと合わせて図17の全統計版。

## 06:45 EST starsub05が退役のため投入不可

- [x] 再開したmoderate P08で、SUMSの3クラスタのdispatchがすべて `FAILED!!`。`condor_submit` を直接試すと `ERROR: Failed to commit job submission into the queue. ERROR: Draining this node for retirement.`。**starsub05のscheddは新規投入を受け付けない。** SUMSは "Scheduling successful"、submit.shはexit 0を返した。P08はCondorに0件で、チェーンは `condor_jobs=0` で正しく止まり、STOPメールも送信済み。
- [x] P08のrunmeta一式（jobid `72B8A704…`、ジョブなし）を `job/run/runmeta/dispatch_failed_20261211/` に移した（ガード2で再投入が止まらないように）。
- [x] `submit_stage1_sequence.sh` に、submitログに `FAILED!!` があれば止まる確認を追加した（一部のクラスタだけ失敗した場合も検出）。
- [x] starsub05の通知プロセス（PID 2501509）を停止した。condor_qは自ノードのscheddしか見ないため、投入ノードで動かす必要がある。
- [x] **新しい投入ノードで再開する**（08:03 EST、starsub02。下記）（06:40時点の負荷: starsub02 実行2,901・待ち740、starsub01 5,788・6,042、starsub04 9,961・61,594、starsub03 はGPFSが遅かったノード）。手順:
  1. `bash /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261208/gpfs_health.sh` で健全性を確認（git status が数十秒以内）。
  2. `cd /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer; W=log/lambda_method6_production_20261208; setsid -f nohup bash $W/run_full_stage1_chain2.sh >> $W/full_stage1_chain.log 2>&1 < /dev/null`（moderate 08から。各期間のガードが既投入を止める）。
  3. `cd $W; setsid -f nohup python3 notify_milestones.py yudai.ichikawa.d3@tohoku.ac.jp > notify_milestones.out 2>&1 < /dev/null`。
  4. 最初の期間（moderate P08）の受付をcondor_qで確認する。
- [ ] 欠損シャードの再投入（moderateの既存396件ほか）。

## 08:10 EST starsub02で再開

- [x] ノード間ssh: 内部ノードは他の内部ノードからの公開鍵を拒否し、ホームの `authorized_keys` も使わない（鍵はSDCCのLDAP）。ユーザーがMacでEd25519鍵（"yichikawa MacAir"）を作りポータルに登録。VSCodeが転送するエージェント経由で、ゲートウェイを通せば各ノードに入れる。SDCCの `~/.ssh/config` に `sdccgw` と `starsub0*`（ProxyJump sdccgw）を追加し、starsub01〜04への `ssh` を確認。
- [x] starsub02の健全性: stat 17〜29 ms、git status 1秒、load 4.6（16コア）、D状態0。
- [x] 08:03、starsub02でチェーン（`run_full_stage1_chain2.sh`）と通知（PID 872648）を起動。moderate P08 受付（SUMS `116F7CF9…`、270件、入力順一致、schedd starsub02）。

## 08:15 EST 欠損シャードの再投入（retry1、ユーザー依頼）

- [x] 成功扱いのシャードのstderrも点検: P06 `D10CA5DB…_39` は入力 `st_physics_22164012_raw_3000006` がxrdcp後に248バイト欠け、ROOTがTTreeを復元して完走していた（イベント数の照合では検出できない）。ROOTを `nativeProduction20261208/moderate/stage1/suspect_truncated_input/` に移し、再投入に含めた。ほかの成功シャードに "truncated / trying to recover" はなし。
- [x] 再投入リスト `log/lambda_method6_production_20261208/inputs/retry1/moderate_<tag>.list`（14期間、397シャード、5,168本。各リストは元の期間リストの部分集合で重複なし）。シャード一覧 `moderate_retry1_shards.tsv`。
- [x] `submit_stage1_retry.sh`（ラベル `NativeModerate20261208P<tag>R1`、出力は同じ `period_<tag>/`、新しいjobidなので名前は衝突しない。ガード・FAILED!!・入力順・キュー上限500は本番と同じ）をstarsub02で起動。ログ `retry1_moderate.log`。
- [x] 通知の完全性判定を「期間の全PicoDstが成功シャード（本番＋再投入）にちょうど1回入っているか」に変更し、再起動（starsub02、PID 901846）。08:12時点 moderate 46,286/58,456本（P08・P09は実行待ち）。

## 08:35 EST 作業ノードをstarsub02へ移す

- [ ] VSCodeをstarsub02でつなぎ直し、この会話を再開する（starsub05は退役予定）。starsub05のセッションで仕掛けた待ち処理は消えるので、再開後に作り直す。
- [ ] retry1（moderate 14期間）が `retry1_moderate.log` で ALL DONE になり、`NativeModerate20261208P..R1` のジョブがstarsub02のキューから抜けたら、`notify_milestones.py` の `summary('moderate', {})` で期間別のPicoDst照合（欠損・重複）をユーザーに報告する。
- 動いているもの（すべてstarsub02）: 本番チェーン `run_full_stage1_chain2.sh`（moderate 10投入済み→11〜13・E00〜E02→Imp5 23期間）、再投入 `submit_stage1_retry.sh`（P19R1 投入済み）、通知 PID 901846。
