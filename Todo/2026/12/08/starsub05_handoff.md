# 引き継ぎ｜別ノード（starsub05など）でのmoderate本番投入とquota整理

作成: 2026-12-08 02:15 EST、更新: 07:30 EST、Claude Code（starsub03）。

## 新しいセッションへの最初の依頼文（コピーして使う）

> `star-analyzer/Todo/2026/12/08/starsub05_handoff.md` を読み、まず `gpfs_health.sh` でこのノードの健全性を確認してください。問題なければ、タスク1（moderate初段、期間19から）を投入し、受付と分割を確認してから14〜18へ進んでください。次にタスク2（quota整理）を手順どおりdry-runから実施してください。`rootfile/` は消さないでください。結果は当日のTodoとanalysisnoteに記録してください。

## 07:15 ESTの再確認（starsub03）

- starsub03はまだ遅い。stat 0.5〜5秒、`git status`（追跡のみ）は300秒で終わらず、D状態のプロセスが9ユーザーにわたり10件。**starsub03からは投入しない。**
- Condorキュー0件、`NativeModerate20261208` のrunmetaは0件。quotaは使用1,871 GB、soft上限までの余裕424 GB。
- Codexの12/07の残りプロセス（1723216、1726317）と、starsub03での期間19の試行は終了済み。
- VSCode Git拡張の `git status -z -uall` は起動を繰り返している。作業ノードのVSCodeでは `"git.autorefresh": false` を推奨。

健全性チェック（どのノードでも可）:
```bash
bash /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/log/lambda_method6_production_20261208/gpfs_health.sh
```
`git status ... rc=124` が出るノードでは作業しない。前段の資料: [12/07の引き継ぎ](../07/moderate_native_submission_handoff.md) · [当日Todo](README.md) · [当日解析ノート](../../../../analysisnote/20261208/summary20261208.md)

## なぜ別ノードか

starsub03ではGPFSのメタデータ応答が遅い。未キャッシュのstatが1件3〜5秒かかり、load averageは約90。`generate_joblist_from_list.py` は来歴用に `git status --porcelain` を実行するが、これが30分以上終わらない。Codexの同じ処理は4時間以上止まったままになっている。**削除もメタデータ操作なので、starsub03では約10万ファイルの削除に数日かかる見込み。**

### 最初に作業ノードの健全性を確認する

```bash
cd /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer
time git --no-optional-locks status --porcelain -uno --ignore-submodules=all | wc -l   # 目安: 数十秒以内
time stat config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_method6_moderate_write.yaml
```

数分かかるノードでは作業しない。別のノードを試し、ユーザーに報告する。

## 現状（02:15 EST時点で確定）

- **moderateの新方式本番は1件も投入されていない。** starsub03では期間19の投入をjoblist生成の段階で中止した。XMLは未作成、runmetaもない。Condorキューは0件。
- moderate 14〜19（20,880 PicoDst）は旧運転でも投入されていない。旧controller.logでmoderate_15は `WAITING_FOR_HEADROOM` だけで、clusterファイルはなく出力も空。12/07 14:53の `condor_submit` タイムアウトはimp5_09のもの。
- 入力リスト: `log/lambda_method6_native_20261206_KnJQnj/cutover_20261207/moderate_{14..19}.list`。本数は3,456/3,618/3,564/3,420/3,492/3,330で、各リスト内の重複はない。
- 12/07 00:40生成のXML（`...NativeModerate20261207P*.xml`）は**使わない**。当時のgit revision（e4ce1477、dirty 25）を埋め込んでいるため。
- soft quotaの余裕は約455 GB。moderate 1期間の初段は旧controllerの見積りで約41 GB、6期間で約250 GB。

## タスク1：moderate初段の投入（14〜19）

投入スクリプトは `log/lambda_method6_production_20261208/submit_moderate_period.sh <期間> <日付>`。中で4つのガードを確認する。

1. 同じラベルのCondorジョブがない
2. 同じラベルのrunmetaがない
3. 出力先にROOTがない
4. soft quotaの余裕が100 GB以上ある

ガードを通ると、標準の `generate_joblist_from_list.py`（18本/シャード）と `job/run/submit.sh` を実行する。**自動再試行はしない。**

```bash
cd /gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer
RUN_DATE=20261208      # 全期間で同じ値に固定する（ラベル NativeModerate${RUN_DATE}P<期間>）
W=log/lambda_method6_production_20261208
nohup bash $W/submit_moderate_period.sh 19 $RUN_DATE > $W/submit_P19.log 2>&1 &
```

1. **期間19だけを先に投入する。** 受付後に次を確認する。
   - `job/run/runmeta/runmeta_*NativeModerate${RUN_DATE}P19_*.json` がある
   - `condor_q` でクラスタと約185件が見える（`condor_q` は**投入したノードのschedd**で見る。別ノードからは `-name <node>`）
   - SUMSが生成した `job/run/*<JOBID>_N.list` が元のリストの順序と18本ずつの境界を保っている
   分割の照合例（`<JOBID>` はsubmitの出力またはrunmetaにある32桁のID）:
   ```bash
   stem=auau3p85_anaFemtoLambda_4He_tree_method6_NativeModerate${RUN_DATE}P19<JOBID>
   ls job/run/${stem}_*.list | sed -E 's/.*_([0-9]+)\.list$/\1 &/' | sort -n | cut -d' ' -f2 \
     | xargs awk 'NF{print $1}' > /tmp/p19_sums_order.txt
   wc -l /tmp/p19_sums_order.txt        # 3330
   # 同じ順序なら差分なし。差分がある場合は、同じファイル集合か（sort後の一致）と、各_N.listが元のどの18本区間に当たるかを記録する
   diff <(awk 'NF{print $1}' log/lambda_method6_native_20261206_KnJQnj/cutover_20261207/moderate_19.list) /tmp/p19_sums_order.txt | head
   ```
   SUMSが元のファイル名をローカルにステージしたパスへ書き換える場合は、ファイル名（`basename`）で比べる。
2. 問題がなければ、14〜18を1期間ずつ順に投入する。各期間の受付を確認してから次へ進む。
3. submitがタイムアウトや異常で止まった場合は、**再実行の前に** `condor_q`、`job/run/runmeta/`、`job/run/*.report` を確認し、受付済みかを判定する。二重投入をしないこと。
4. 投入ごとに、SUMS ID、Condor cluster、件数、出力先を当日のTodoとanalysisnoteに追記する。

### 次の段階（14〜19の投入後）

- 部分回収期間の未回収分（旧stateの `blocked` 一覧: moderate_07 22件、moderate_09 61件、moderate_10 37件ほか）は、元のマニフェスト（`rootfile/archive/lambda_he4_legacy_20261207/.../mass/manifest.json`、パスは `relocation.json` で読み替える）から列挙する。moderate_06_101と06_112は保留。12/07の [引き継ぎ資料](../07/moderate_native_submission_handoff.md) の「対象入力の確定」3〜5に従う。
- Imp5は、moderateの投入と容量の確認が済んでから扱う。

## タスク2：quotaの整理（ユーザー依頼: job/やlog/の古いログを削除）

調査結果（starsub03、02:00 EST）:

- `job/run/` の直下に、SUMSの副産物が `.list` 48,801件、`.csh` 48,771件、`.condor` 1,105件、そのほか `.dataset`/`.report` がある。GPFSの最小割当は256 KBなので、最大で約25 GBを占める。**主な削除対象。**
- `log/`・`err/` の11月の旧解析ディレクトリは、ファイルがほぼ削除済み。肥大化したディレクトリ本体（最大98 MB）だけが残る。
- quota使用量1,870 GBの大部分は `rootfile/` のROOT。**ログ類を全部消しても得られるのは数十GB程度。**

手順（ユーザーは古いログの削除を依頼済み）:

1. **残すもの:**
   - `job/run/runmeta/`、`watchmerge/`、`*.sh`、`*.py`、README
   - 2026-12-06以降のファイル（12/06のファーム試験 A34A23B4C37596A739A041EBAEC6BA2D と今回の投入分）
   - `log/` と `err/` の `*method6*` と `lambda_method6_*`
   - `rootfile/` 全体（今回は削除しない）
2. **対象:**
   - `job/run/` 直下の `*.csh *.list *.condor *.dataset *.report *.session.xml` のうち、mtimeが2026-12-06より前のもの
   - `log/`・`err/` の上記以外のサブディレクトリ
3. 削除の前に、対象をtar.gzにまとめて `log/_archive_20261208/` に保存する。tarの中の件数が対象の件数と一致することを確認してから元ファイルを消す。小さいファイルは1つのtarにまとまるので、情報を残したまま割当を解放できる。

   job/runのコマンド（**`rm` は照合が通ってから実行する**）:
   ```bash
   R=/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer; A=$R/log/_archive_20261208; mkdir -p $A
   cd $R/job/run
   find . -maxdepth 1 -type f \( -name '*.csh' -o -name '*.list' -o -name '*.condor' -o -name '*.dataset' \
        -o -name '*.report' -o -name '*.session.xml' \) ! -newermt 2026-12-06 -printf '%P\n' \
     | grep -v A34A23B4C37596A739A041EBAEC6BA2D | grep -v NativeModerate | sort > $A/job_run_targets.txt
   wc -l $A/job_run_targets.txt          # 目安: 約98,000件
   tar -czf $A/job_run_sums_byproducts_pre20261206.tar.gz -T $A/job_run_targets.txt
   tar -tzf $A/job_run_sums_byproducts_pre20261206.tar.gz | sort | diff - $A/job_run_targets.txt && echo TAR_OK
   # TAR_OK が出たときだけ:
   xargs -d '\n' rm -f -- < $A/job_run_targets.txt
   ```
   `log/`・`err/` では、`ls -la` で対象のサブディレクトリ名を確定させて `$A/log_err_targets.txt` に書く。`*method6*`、`lambda_method6_*`、`_archive_*` は除く。ディレクトリごとに `tar -czf $A/<log|err>_<name>.tar.gz <name>` を作り、`tar -tzf` の件数と `find <name> | wc -l` が一致したら `rm -rf <name>` する。中身が空でもディレクトリ本体が数十〜百MBあるので、空ディレクトリも削除対象にする。
4. 前後の `mmlsquota -u yichikawa -Y rcf.bnl.gov:gpfs:star-pwg` の使用量と、削除件数を当日のanalysisnoteに記録する。
5. `rootfile/` の大きな項目（例: `rootfile/archive/`、旧tree、`temporary/`）を `du` で一覧にし、**ユーザーに報告して判断を仰ぐ。自分では消さない。**

## 注意

- Codexの12/07の不足分計画（PID 1723216）と模擬投入（1726317）は、07:15の時点で終了済み。`log/lambda_method6_production_20261207_*` に `ModStage120261207P*` のjoblistが残っていても、**それらのXMLは投入しない**（12/07のrevisionを埋め込み、出力先も12/07）。
- AGENTS.mdの規則（設定は引数で渡す、YAML以外に解析パラメータを置かない、`Todo/` と `analysisnote` を毎回更新）に従う。
