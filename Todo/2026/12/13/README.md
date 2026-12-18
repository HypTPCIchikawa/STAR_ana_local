# 2026-12-13 Todo

[前日](../12/README.md) · [同日解析ノート](../../../../analysisnote/20261213/summary20261213.md)

目的: 合成PDF図17（初期81 runのみのtight・moderate・Imp5のMethod 6 CF）を全統計で示す。

## 初段 retry4 と最終照合（starsub02）

- [x] retry4（`run_retry4_chain.sh`、リスト `inputs/retry4/`）を12/12 22:10–22:12 に投入。
  - moderate P12 13本: label `NativeModerate20261208P12R4`、jobid 3AF00FC8289B5BE94D4CE763D83788C7、cluster 1809566。05:03 に終了。
  - Imp5 P07 13本: label `NativeImp520261208P07R4`、jobid 9A2BAEA9309E5785CF4199EB6989AF36、cluster 1809567。04:28 に終了。
  - 2件とも13/13本をコピーし、マクロは0を返した。
- [x] 所要約6時間の原因は、計算ノードからxrootdへのコピー待ち（P12は13本のコピーが23:31〜04:30に分散）。stdoutは終了時にまとめて書かれるため、実行中は "We are waiting for" で止まって見えるのが正常。前回の1757263.3も同じコピー待ちだった可能性が高い。
- [x] 最終照合（05:15、notify_retry4.pyがメール送信）: moderate・Imp5とも **80,366/80,367本、重複0**。欠損は両条件とも `st_physics_22174050_raw_2500008.picoDst.root`（P17）の1本のみで、欠損として記録する（3回とも読めず）。
- [x] quota: 使用1,987 GB / soft 2,295 GB（余裕308 GB）。
- [ ] 期間別の再読（EP8・混合深度100）をmoderate・Imp5で行い、tight既存tree（run_periods20261118_001）と合わせて図17の全統計版を作る。各段階のメール通知も付ける。
- [ ] （任意）P17の壊れた複製をSTARのデータ管理に報告するか判断する。

## 再解析の準備（10:30–11:20、中断）

- [x] tight既存tree `run_periods20261118_001/group_00` を `method6_tight_replay` で2万イベント再読し、質量投影まで成功（LOW_Y_METHOD6_INPUT_PASS）。
- [x] **問題発見**: method6のwrite/replay mainconfは従来388 run用のEP補正（`lambda_he4_xialei_epd8.yaml`、run一覧388本）を参照し、初期81 runは1本も含まない（invalidPolicy: reject）。moderate E00 シャードは331,899イベント中834イベントしか残らない（P00は97%）。**moderate・Imp5のE00〜E02の初段はやり直しが必要。**
- [x] tightの初期81 run tree `epd_early81_20261124_001/period_trees/early_period_0{0,1,2}.root` は初期81 run用補正で作られており、従来のreplay設定ではselection不一致で停止。差はEP補正ファイルのみ（他は書式差）。
- [x] 初期81 run用mainconfを追加（EP行だけ `event_plane/epd_early81_20261124/validated_001/epd8.yaml` に変更）: `method6_{moderate,imp5}_early81_write.yaml`、`method6_{tight,moderate,imp5}_early81_replay.yaml`。tight初期81の2万イベント再読と質量投影が成功。
- [x] moderate・Imp5の初期81用write設定をPicoDst 1本（1万イベント）で試験: 新設定は9,579イベント保存、従来設定は7イベント。
- [ ] 21:29 EST、E00〜E02を初期81用設定で初段やり直し投入中（`run_early81_redo_chain.sh`、run_date 20261213、MAXQ 400）。`submit_stage1_period.sh` はEタグで `*_early81_write.yaml` を選ぶよう修正。moderate E00 jobid D46A48F7…（240ジョブ）、E01 D7CD1195…（238ジョブ）受理、順序一致。旧E0xの投入ログは `invalid_early_ep_20261208/` へ退避、旧ROOT（約2 GB）は使わない。
- [x] 再読入力リスト `make_replay_lists.py`（moderate・Imp5は初段シャードを期間リスト内の最初のPicoDst位置順に並べ、全PicoDstがちょうど1回入ることを確認。P17の読めない1本だけ許容）。従来20期間すべて通過。
- [x] **SUMSはローカルパスの入力リストを名前順（version sort）に並べ替える**（moderate P00の試験投入で判明、ジョブ1972784を取消、runmetaは `job/run/runmeta/replay_order_mismatch_20261213/` へ退避）。対策として `nativeProduction20261213/<cond>/replay_inputs/period_<tag>/seq_NNNN.root` の取得順シンボリックリンクを入力にする（対応表 seq_order.tsv）。リンク経由で3シャード396,135イベントを手元で再読し status=0。
- [ ] 21:33〜 期間別再読を投入中（1期間1ジョブ、`submit_replay_sequence.sh`、同時24件まで）。tight P00（jobid C541D587…）を先行投入し受理。`run_replay_chain.sh` で tight P01〜19・E00〜E02、moderate・Imp5 P00〜19 を順次投入。出力 `nativeProduction20261213/<cond>/replay/period_<tag>`。
- [ ] moderate・Imp5 E00〜E02の再読（6ジョブ）: `notify_phase2.py` がEやり直しの照合（欠損0・重複0）を確認後に自動で入力リスト作成・投入する。
- [ ] 通知 `notify_phase2.py`（starsub02、PID 2453842）: チェーン停止・消失、投入完了、Eやり直し照合、再読69件完了、held、12時間ごとの進捗をメール。
- [ ] 再読完了後: `analyze_method6.py` で質量投影・純度fit・CF、`compare_method6_cuts.py` で3条件比較（期間ジャックナイフ）、図17の全統計版。
