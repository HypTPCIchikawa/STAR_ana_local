# 2026-12-12 Todo

[前日](../11/README.md) · [同日解析ノート](../../../../analysisnote/20261212/summary20261212.md)

目的: 合成PDF図17（初期81 runのみのtight・moderate・Imp5のMethod 6 CF）を全統計で示す。

## 初段の状況（02:00 EST、starsub02）

- [x] moderate 23期間・Imp5 23期間の投入完了（12/11 11:15・19:25）、全ジョブ終了（Imp5 19:56）。retry1（moderate 14期間、397シャード）も13:50に投入完了・終了。Condorキュー0件。通知は「初段すべて完了」を送って終了。
- [x] 照合（期間の全PicoDstが成功シャードにちょうど1回入っているか）:
  - moderate: 78,393/80,367本。retry1の14期間は P17 の13本を除き欠損0。starsub02で新たに投入した P08 78、P09 448、P10 754、P11 525、P12 52、P13 65、E00 39 本が欠損。重複0。
  - Imp5: 80,067/80,367本。P00 13、P01 52、P05 13、P06 13、P07 26、P09 92、P10 78、P17 13 本が欠損。重複0。
- [x] 失敗の内訳（延べ、retry1でカバー済みの396件を含む）: unreadable PicoDst 380、エラー表示なし140（最初のxrdcp直後に終了。12/11 08時台、本番と再投入が重なりキューが770件を超えた時間帯の moderate P09〜11に集中）、stdoutなし49、ACLiCコンパイル失敗2（Imp5）。
- [x] `st_physics_22174050_raw_2500008.picoDst.root`（P17）は3回とも読めない（"probably not closed"、復元キー0）。xrdfs statではサイズ373,176,317・IsReadable。配信元の複製が壊れている可能性。次の再投入では単独のジョブに分ける。
- [x] 成功シャードの部分復元（"trying to recover"）の点検: 該当0件（P06 `D10CA5DB…_39` は移動済み・retry1でカバー済み）。
- [x] 02:26 EST、ユーザー承認でstarsub02から再投入を開始（`run_retry23_chain.sh`、1本の連続投入、キュー上限400）。
  - retry2: moderate P08 78・P09 448・P10 754・P11 525・P12 52・P13 65・P17 12・E00 39（1,973本）、Imp5 P00 13・P01 52・P05 13・P06 13・P07 26・P09 92・P10 78・P17 12（299本）。リスト `inputs/retry2/`。
  - retry3: 読めない `st_physics_22174050_raw_2500008` を単独ジョブ（moderate・Imp5のP17）。リスト `inputs/retry3/`。
  - 通知 `notify_retry.py`（停止・消失・投入完了・ジョブ完了時の期間別照合をメール）。starsub02のscheddはほかのユーザーの待ちが約11万件。
- [x] retry2/3 完了後の照合（22:04 EST）: 17/18件終了。moderate・Imp5とも80,353/80,367本、重複0。残りは moderate P12 13本（ジョブ1757263.3が約19時間実行中）、Imp5 P07 13本（xrootdコピーが数時間止まり、raw_2000022でマクロが1を返してROOTなし）、両条件のP17 1本（retry3でも読めず）。
- [x] 22:09 EST、ユーザー承認で1757263.3をcondor_rmし、retry4を投入 → [12/13](../13/README.md)。
- [ ] 期間別の再読 → [12/13](../13/README.md) に引き継ぎ。
