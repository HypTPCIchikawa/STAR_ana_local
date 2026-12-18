# 2026-12-07 Todo

## 全統計PDFと標準SUMSへの切り替え

- [x] 標準ファームのmoderate初段試験（SUMS A34A23B4C37596A739A041EBAEC6BA2D、Condor 1045095）が正常完了。実入力30,506件を全件読んで30,081イベントを保存し、回収ROOTの再読も同じ30,081件でstatus=0。試験で配信されたPicoDstは従来の30,507件の複製と異なるため、本番入力の照合は継続。 [再読ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_native_20261206_KnJQnj/farm_validation/replay.log)
- [ ] 00:39（米東部時間）。PDFは14/20図、緩和カット12/40条件が検証済み。旧運転ではmoderate 11が完了、moderate 13の初段は194/197件を回収、残り3件が実行中。moderate初段4,024件相当のうち2,739件分は回収または再読検証済み。標準本番に切り替えるため、未投入期間の入力リストを作成中。既存出力との重複を防ぐ照合を続ける。 [PDF状態](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/report/state.json)
- [x] moderate 12の再構成056を元のROOTと照合し、全547,316イベントのID・順序が一致。修復候補を含む191本の識別子はすべて一意。再読の入力差し替えは継続。 [照合ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/repair_056/identity.log) · [識別子](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/repair_056/segments_after.log) · [同日解析ノート](../../../../analysisnote/20261207/summary20261207.md)

- [ ] 未投入のmoderate 14〜19の6期間（20,880 PicoDst、旧1,160初段相当）を、先行処理とのファイル名の重複がないことを確認して標準SUMSへの切り替え候補にした。標準ジョブリストを生成中。投入前に旧制御が同じ期間を開始していないことを再確認する。 [対象一覧](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_native_20261206_KnJQnj/cutover_20261207/plan.json)

### star-analyzer内への統合

- [x] 整理前のコード、YAML、マニフェスト、検証記録と個人サブモジュールの更新をバックアップブランチにpushし、SHA 53fba3a3をリモートと照合。 [バックアップ](https://github.com/HypTPCIchikawa/STAR_ana_local/commit/53fba3a3cce69db8e8d82fff0a29018d8e0409a4)
- [x] 旧ジョブのキューが空であることを確認。旧管理とメール監視を停止し、並列にあった2ディレクトリを `star-analyzer/rootfile/archive/` に移動。全統計版の検証済み13期間のROOTと質量投影を照合し、再利用候補一覧を保存。 [保全先](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/relocation.json) · [回収済み期間](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/consolidation_check_20261207/verified_archived_periods.tsv)
- [x] tight・moderate・Imp5の初段/再読を同じMakerで実行し、同じ段階内のmainconf差分をKF YAML参照のみに統一。個人サブモジュールに比較ツールと標準SUMS手順を置いた。既存の初期81 run比較はCF表と積分値まで一致し、ファーム試験ROOTで質量投影とCF計算を確認。 [実行手順](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/star_local/scripts/lambda_he4_method6/README.md) · [再計算したCF表](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/consolidation_check_20261207/matched_early81_comparison/cf_cut_comparison.tsv)
- [ ] 全統計版の次回本番は条件ごとに標準SUMSで投入する。既存結果と同じ標本に揃えるため、PicoDst複製差の既知分とROOTのイベント・期間対応を照合する。旧版のPDFは14/20図、緩和カット13/40条件が検証済みの時点で保全。 [解析ノート](../../../../analysisnote/20261207/summary20261207.md)

### 不要ディレクトリの整理と標準SUMSへの本番投入

- [ ] Claude Codeと、削除候補の判定、バックアップの確認、投入時の重複防止を確認する。
- [ ] 失敗した試験・再生成可能な中間資材を確認し、削除対象の現物に対応するGitバックアップを保存・照合してから整理する。検証済みROOTと再利用入力を保持する。
- [ ] Λ cutをYAMLで選ぶ標準SUMSの投入状況、入力の重複・既存出力・quotaを確認する。検証を満たしたmoderateの初段だけを本番投入し、受付と投入ログを照合する。
- [ ] 削除先と保全コミット、実投入の条件とIDを同日のanalysisnoteに記録する。

- [x] 不要な旧試験4ディレクトリを削除。空の出力先2件と試験ログ2件（計12ファイル）を私用Gitへ保全し、リモートSHA、元ファイルのSHA-256、保存blobを照合してから実行。 [削除前バックアップ](https://github.com/HypTPCIchikawa/STAR_ana_local/commit/d59a49d836c2840bca4d2c6f9a896bb0a3ef0589)
- [x] Claude Codeのレビューを行い、元の入力順・期間・出力を照合すること、アーカイブ済みROOTと同じ入力の重複投入を防ぐこと、quotaを投入前に再確認することを作業に反映。
- [ ] 標準SUMSのmoderate初段の投入前検証中。GPFSで入力リストと通常のruntimeコピーが長時間待ちになり、本番未投入。条件が整った時点で入力・quota・キューを再照合する。 [投入準備ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261207_SWNq1A)
- [x] Claude Codeへ渡すmoderate本番投入の引き継ぎ資料を作成。 [引き継ぎ資料](moderate_native_submission_handoff.md)
