# 2026-12-04 Todo

## 全統計の日本語PDF

- [ ] 02:03米東部時間。14/20図作成済み。前回からmoderate 05・08とImp5 02の検証が終わり、緩和カットは11/40期間条件を検証済み。Imp5 04・05、moderate 07・10の初段を処理中。全20図の検証、公開PDFの差し替え、完了メールは待機。 [進捗](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json) · [継続Todo](../03/README.md)
- [ ] moderate 06の4件を保留中。うち132のイベント差があったPicoDstに対して、XRootDの2配信元がサイズ・更新日時の異なるファイルを返すと確認した。11/17のROOTから元のファイルごとの入力数を復元。対象PicoDstは元が30,507イベント、再試行時は30,506。2複製の入力数照合をtmuxで開始し、元イベントを再現できる配信元を確認する。 [配信元メタデータ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261204_NMKote/metadata.log) · [複製照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261204_NMKote/local_replica_check.log) · [解析ノート](../../../../analysisnote/20261204/summary20261204.md)

- [ ] 同じパスの2複製を実測し、Treeの入力数は30,506と30,507で、SHA256も異なった。11/17と同じ30,507を持つ配信元を固定し、保留の132を検証専用job 1020188で再構成中。終了後、保存イベントIDが従来と一致するかを確認する。 [複製照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261204_NMKote/local_replica_check.log) · [検証job](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261204_NMKote/repair_132/state.json)

- [ ] 21:07米東部時間。全統計版は14/20図、緩和カット11/40条件。GPFS容量照会のタイムアウトで全体の監視・組版が停止したため、照会の復旧（soft quotaまで577.87 GB、猶予なし）を確認後、tmuxで再開。照会障害時に新規投入を待機・再試行するよう修正。確保する余裕は500 GBから400 GBに変更し、既投入分を含む4期間をキューに登録。 [進捗](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json) · [容量と投入](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/controller.log)
- [x] moderate 06の132を復旧。job 1020188は536,395入力、530,057保存で正常終了。全530,057のrunId・eventIdと順序が11/17のROOTと同じであることを確認し、保留期間の入力に反映した。 [ID照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261204_NMKote/repair_132/identity.log)
- [ ] 保留の内訳はmoderate 06が3件、moderate 07が22件、moderate 10が37件、Imp5 04が56件、Imp5 05が4件。転送エラーと入力数不一致が混在。入力数不一致には配信元と従来イベントIDを照合し、転送エラーはエラーログに基づき再取得する。 [期間別状態](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/state.json) · [解析ノート](../../../../analysisnote/20261204/summary20261204.md)
