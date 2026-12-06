# 2026-12-06 Todo

## 全統計の日本語PDF

- [ ] 04:15米東部時間。14/20図、Λの緩和カット11/40期間条件を検証済み。稼働4期間の初段は回収中で、5期間の122件は保留。完了11条件の初段・後段・質量投影の終了記録および入力数、保存数、ファイルの存在を再確認。 [PDF進捗](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json)
- [ ] 完了時期は、保留分の並行復旧と実測中央値21.47時間/条件、4並列が続く前提で12/11–12（米東部時間）が計算上の目安。現在の4条件は初段投入から約31時間が経過し、転送再試行が続く場合はさらに遅れる。全統計版の確定日は未定。
- [ ] moderate 06の10本の複製照合が終了し、8本で従来の入力数・照合対象のイベントIDが一致。104の3本を指定してjob 1044655を投入。全444,841の保存IDと順序が一致した場合のみ出力を取り込む監視を開始。101・112に1本ずつ未解決の入力がある。 [複製照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261205_xx0DEX/results.jsonl) · [検証job](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261205_xx0DEX/repair_104/state.json) · [解析ノート](../../../../analysisnote/20261206/summary20261206.md)

- [ ] 07:47米東部時間。11/17本番（4,058件を一括、最終4,024回収、約27時間）と比較。今回の緩和2条件は、従来分72,442本×2のPicoDstを再構成し、4,024×2初段＋40期間再読を最大4期間並行で進める。旧workerもXRootD事前コピー。新workerはxrdcp失敗で区切り全体を再試行し、入力・保存数の完全一致を要求。旧workerとの再試行回数・fallback差を確認。転送再試行や容量待ちで並列度が落ち、12/11–12の前提は崩れたため確定日は未定。 [11/17記録](../../11/17/README.md) · [解析ノート](../../../../analysisnote/20261206/summary20261206.md)
- [ ] moderate 12の再読は異なるPicoDst入力を持つ044と056のセグメントUUID重複で停止していた。画一的な全体停止を解消し、当該期間を保留して他期間とPDF監視を再開。056だけjob 1044956で再構成し、ID順序とUUIDを比較してから採用。 [UUID照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/segments.log) · [検証job](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/repair_056/state.json)
- [x] moderate 06の104は検証用job 1044655で全444,841イベントのIDと順序が従来と一致し、回収済み。残る2件は元のイベント数と合う複製を引き続き探索。 [ID照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261205_xx0DEX/repair_104/identity.log)
