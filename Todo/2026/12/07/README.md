# 2026-12-07 Todo

## 全統計PDFと標準SUMSへの切り替え

- [x] 標準ファームのmoderate初段試験（SUMS A34A23B4C37596A739A041EBAEC6BA2D、Condor 1045095）が正常完了。実入力30,506件を全件読んで30,081イベントを保存し、回収ROOTの再読も同じ30,081件でstatus=0。試験で配信されたPicoDstは従来の30,507件の複製と異なるため、本番入力の照合は継続。 [再読ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_native_20261206_KnJQnj/farm_validation/replay.log)
- [ ] 00:39（米東部時間）。PDFは14/20図、緩和カット12/40条件が検証済み。旧運転ではmoderate 11が完了、moderate 13の初段は194/197件を回収、残り3件が実行中。moderate初段4,024件相当のうち2,739件分は回収または再読検証済み。標準本番に切り替えるため、未投入期間の入力リストを作成中。既存出力との重複を防ぐ照合を続ける。 [PDF状態](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json)
- [x] moderate 12の再構成056を元のROOTと照合し、全547,316イベントのID・順序が一致。修復候補を含む191本の識別子はすべて一意。再読の入力差し替えは継続。 [照合ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/repair_056/identity.log) · [識別子](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/repair_056/segments_after.log) · [同日解析ノート](../../../../analysisnote/20261207/summary20261207.md)

- [ ] 未投入のmoderate 14〜19の6期間（20,880 PicoDst、旧1,160初段相当）を、先行処理とのファイル名の重複がないことを確認して標準SUMSへの切り替え候補にした。標準ジョブリストを生成中。投入前に旧制御が同じ期間を開始していないことを再確認する。 [対象一覧](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_native_20261206_KnJQnj/cutover_20261207/plan.json)
