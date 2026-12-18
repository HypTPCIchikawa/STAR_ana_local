# 2026-12-14 Method 6 全統計（続き）

## E00〜E02 初段やり直しの照合（04:51 EST）

- [x] moderate E00/E01/E02: PicoDst 3,125/3,099/1,701 すべて処理、欠損0・重複0（ジョブ240/238/130、ROOT同数）。
- [x] imp5 E01/E02: 欠損0・重複0。
- [x] imp5 E00: 3,112/3,125（欠損13、シャード57）。原因は5本目のPicoDst（st_physics_22121049_raw_2500014）のxrootdコピーが約4.5時間停滞し、4本読んだところでマクロが (Int_t)1 で終了。13本とも `xrdfs stat` で IsReadable。
- [x] `submit_stage1_retry.sh` をEタグで `*_early81_write.yaml` を使うよう修正。
- [x] 05:00 retry5 投入（`inputs/retry5/imp5_E00.list` 13本、label NativeImp520261213PE00R5、jobid A9512EE748B38534B45E4D526CCB9C10、順序一致）。 → 05:37 完了、imp5 E00 3,125/3,125、欠損0・重複0。E00〜E02 全6条件で欠損0・重複0。
- [x] `notify_retry5.py`（starsub02）: retry5終了後に照合をメールし、欠損0なら `run_replay_early_chain.sh` を起動（moderate・imp5 E00〜E02 の再読6件）。 → 05:39 `run_replay_early_chain.sh` 起動（入力リスト6本作成済み、同時24件の枠待ちで順次投入）。
- [ ] 期間別再読: tight 23期間、moderate P00〜P19 受理済み（04:54時点）、imp5 P00〜 順次投入中。
- 注: notify_phase2.py は `__main__` ガードがなく import すると監視ループが走る。関数だけ使うときは `st = n.load()` より前を exec する。
- 注: クォータ残り約157 GB（2,135/2,295 GB、05:00）。
