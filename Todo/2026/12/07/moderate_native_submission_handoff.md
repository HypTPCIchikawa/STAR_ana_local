# Claude Codeへの引き継ぎ｜3.85 GeV Λ–⁴He moderateの本番投入

## Claude Codeへ渡す依頼

既存の `star-analyzer/` で、moderateのΛ cutを選んだ**第一段階の本番**を標準SUMSで投入してください。回収・検証済みの出力を再利用し、元の取得期間と入力の組を保った未回収分を対象にします。入力、実行資材、quota、既存ジョブを照合できたら投入し、SUMS受付とCondorの実投入を確認してください。結果と保留の内訳を同日のTodo・analysisnoteに記録してください。時間のかかる作業はtmuxで継続します。

今回はmoderateの初段です。全対象の初段回収・検証後に、期間別のMixed Event解析をまとめて行います。Imp5はmoderateと容量確認の後に扱います。現行のtightと初期81 runの結果は比較に再利用できます。 [標準手順](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/star_local/scripts/lambda_he4_method6/README.md)

## 直前の状態

- **新方式の全規模本番は未投入。** 12月7日22:07（米東部時間）までに確認したのは、標準SUMSによるPicoDst 1本の試験と本番用のリスト準備。旧管理・旧メール監視は停止済み。全統計版の検証済み出力は13/40期間条件、作図は14/20図の時点で保全されています。 [旧状態](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/lambda_he4_fullstats_synthesis_20261201/report/state.json) · [回収済み後段ROOT一覧](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/consolidation_check_20261207/verified_archived_periods.tsv)
- 標準SUMS試験は SUMS `A34A23B4C37596A739A041EBAEC6BA2D`、Condor `1045095`。入力30,506件を完読し、保存30,081件。回収ROOTからの再読も30,081件で正常終了。同名PicoDstの従来配信は30,507件だったので、本番では使用した複製と従来標本との対応を照合します。 [ファーム試験ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/auau3p85_anaFemtoLambda_4He_tree_method6/stdout.A34A23B4C37596A739A041EBAEC6BA2D_0.out) · [再読ログ](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_native_20261206_KnJQnj/farm_validation/replay.log)
- 直近の投入前試験は36入力を認識し、GPFS上の実行資材 `./analysis/*` のコピーでタイムアウト。追加の軽量分割試験はCodex側の自動承認レビューのタイムアウトで起動されませんでした。soft quotaの空きは直前の照会で約455 GB。Claude側でファイルアクセス、標準の資材パッキング、キュー、quotaを再確認します。 [停止箇所の記録](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/analysisnote/20261207/summary20261207.md)
- 旧worktree・検証済みROOT・作業データは `star-analyzer/rootfile/archive/` に保全済み。整理前のコード、YAMLと記録は私用Gitの `53fba3a3`、削除した旧試験4ディレクトリは `d59a49d8` で保全済み。 [整理前バックアップ](https://github.com/HypTPCIchikawa/STAR_ana_local/commit/53fba3a3cce69db8e8d82fff0a29018d8e0409a4) · [削除前バックアップ](https://github.com/HypTPCIchikawa/STAR_ana_local/commit/d59a49d836c2840bca4d2c6f9a896bb0a3ef0589) · [移動対応表](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/relocation.json)

## 対象入力の確定

1. 作業ルートは `/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer`。初段は `config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_moderate_write.yaml`。既存の `anaFemtoLambda_4He_tree` を使い、他のΛ条件との差はKF cut用YAMLの参照だけです。 [moderate初段設定](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_moderate_write.yaml)
2. 参照する従来標本は **72,442 PicoDst、初段4,024シャード、20期間**。元の期間・入力の順序は `mass/manifest.json` を使います。JSON内の旧絶対パスは `relocation.json` に沿ってアーカイブ側へ読み替えます。PicoDstのXRootD URIは元の入力リストから取得します。 [入力マニフェスト](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/lambda_he4_fullstats_synthesis_20261201/mass/manifest.json) · [移動対応表](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/relocation.json)
3. `mass/periods/moderate_XX/verified.json` の再読ROOTと質量投影が揃う期間は再利用します。残る期間は `mass/temporary/moderate_XX/outputs/` の正常終了を確認済みの初段ROOTを照合します。元の入力・保存イベント数、出力の存在、完了記録を確認し、再投入と重複させないでください。 `.partial.root` は未回収として調べます。 [後段ROOT一覧](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/consolidation_check_20261207/verified_archived_periods.tsv)
4. 既知の複製差が残る **moderate_06_101 と moderate_06_112** は元のイベントを照合できる複製が見つかるまで保留です。104と132は、元の保存イベントIDと順序の一致を検証して回収済み。期間12は修復候補056で全547,316イベントのIDと順序が一致し、191セグメントの一意性を確認済み。期間12の再読では、修復候補を含むリスト内のパスを移動対応表で解決します。 [複製照合](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/lambda_he4_fullstats_synthesis_20261201/mass/replica_audit_20261205_xx0DEX/results.jsonl) · [期間12の修復リスト](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/archive/lambda_he4_legacy_20261207/lambda_he4_fullstats_synthesis_20261201/mass/segment_audit_20261206_4XgBuH/repair_056/repaired_inputs.list)
5. すぐ照合できる候補は、準備時点で未投入だった **moderate 14〜19の6期間、20,880 PicoDst、1,160シャード相当**。現在のキュー、runmeta、期間別ROOTと再照合してから使います。部分回収期間も同じ方法で未回収だけを列挙してください。全不足分の計画が未完成なら、元のマニフェストと保存ROOTから再生成します。 [既存の6期間リスト](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_native_20261206_KnJQnj/cutover_20261207/plan.json) · [全不足分の準備先](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261207_SWNq1A)

## 標準SUMSでの投入

元の取得期間を跨がない順序で、同じファイル本数のシャードごとに入力リストを作ります。1行に1 URIを置きます。SUMSの分割が元のシャードを保つか、生成された `*_N.list` で各組と順序を照合します。既存の6期間は18本/シャードです。実行環境の復旧を確認後、soft quotaの余裕、実測ROOTサイズからの追加量、実キューを照合し、未投入分を処理します。

以下は、棚卸しの結果、期間19が未投入と確定した場合の例です。

```bash
cd /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer
mainconf=config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_moderate_write.yaml
inputs=log/lambda_method6_native_20261206_KnJQnj/cutover_20261207/moderate_19.list
run_date=$(TZ=America/New_York date +%Y%m%d)
label="NativeModerate${run_date}P19"
output="rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/nativeProduction${run_date}/moderate/stage1/period_19"

python3 script/generate_joblist_from_list.py \
  --mainconf "$mainconf" --input "$inputs" --files-per-subjob 18 \
  --label "$label" --output-dir "$output"

(cd job/run && ./submit.sh "../joblist/joblist_auau3p85_anaFemtoLambda_4He_tree_method6_${label}.xml")
```

soft quotaの照会は `/usr/lpp/mmfs/bin/mmlsquota -u yichikawa -Y rcf.bnl.gov:gpfs:star-pwg`。ユーザー行の `(blockQuota - blockUsage - blockInDoubt) × 1024` がsoft quotaまでの余裕バイト数です。標準の入力・実行資材テストまで通過した段階で本番投入に移ります。タイムアウトしたsubmitの再試行前には、実キューとSUMSの生成済み受付を確認してください。 [標準投入の説明](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/job/run/README.md)

## 受付後の確認

- 実投入後に `job/run/runmeta/` のSUMS ID、実入力 `*.list`、Condor cluster・件数・出力先を記録します。入力と対応が取れた投入分、回収済みの再利用分、残した保留をTodoに残してください。
- 初段完了時は、予定した入力ファイル、正常終了のマーカー、出力ROOTの保存イベント数を照合します。入力数やイベントIDに差が出たものは分けて記録します。検証を終えた初段を取得時期の順に並べ、期間単位で再読し、EP8・混合深度100を維持します。 [moderate再読設定](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_moderate_replay.yaml)
- 投入時刻と結果は `analysisnote/YYYYMMDD/summaryYYYYMMDD.md`、未完項目は `Todo/YYYY/MM/DD/`。ROOTとログは `star-analyzer/` 内の所定の出力先に置きます。 [直前のTodo](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/Todo/2026/12/07/README.md)

## 12月8日朝の更新（米東部時間）

03:33に全不足分の計画が生成された。moderateで後段済み9期間（1,894シャード相当）と回収済み初段848件を再利用し、既知の保留2件を除いた新規候補は**1,280シャード・23,040 PicoDst**。追加ROOTの見積もりは約161 GB。07:10の確認ではsoft quota余裕が455.14 GB。GPFSで小さな書き込み・fsync・読み戻しが通った一方、片付けがタイムアウトし、SUMSの資材コピーの完走とジョブリスト生成の完了は未確認。 [入力計画](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261207_SWNq1A/plan.json) · [12月8日の記録](/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/analysisnote/20261208/summary20261208.md)
