# 2026-12-15 Method 6 全統計: 期間別再読の照合

## 再読69件の結果（2026-12-15 00:37 EST に全件終了）

- [x] 68/69 正常（status=0、requested=completed=available、ROOTあり）。出力1件あたり約0.55 GB、クォータ 2,174/2,295 GB。
- [x] 3条件のイベント数照合（23期間）: 期間ごとの差は数〜10イベント程度。P17 は moderate・imp5 が tight より 25,143 少なく、読めない PicoDst 1本（st_physics_22174050_raw_2500008）分と整合。合計 tight 2,053,603,885 / moderate 2,053,578,736。数イベントの差の原因は未調査。
- [x] **NG: imp5 P01**（jobid 6BC133735A0F774B79ACFAA786D60C83）。Init で `duplicate producer segment across reduced-tree inputs`（stderr）。
  - 原因: 初段シャード 92B2012B…_10 と _151 のセグメントID（`include/FemtoLambdaReducedTree.h` Writer::Init の TUUID、時刻+ノード由来）が同一 `e838ce86f58711f197174695c782beef`。2本は同じノードで 12/11 12:25:05–06 に開始。中身は別（入力PicoDst・サイズとも別、ともに (Int_t)0）。他の期間はリーダーの重複検査を通過しているので衝突はこの1組のみ。
  - 調査マクロ `log/lambda_method6_production_20261208/segcheck/segdump.C`（メタデータの segmentHigh/Low を列挙）。
- [x] 05:05 シャード151（13本）を retry6 として再実行（label NativeImp520261208P01R6、jobid EEA8846BB3523A62256B73FFC8554FA2、通常のwrite設定、順序一致）。 → 05:26 完了（(Int_t)0、109 MB）。P01 入力 3,852/3,852 PicoDst・296シャード、セグメントID 296件で重複0。
- [x] `run_fix_imp5_p01.sh`（starsub02、ログ fix_imp5_p01.log）: retry6 終了後、旧シャード151を `invalid_segment_collision_20261215/` へ、失敗した再読の runmeta を `job/run/runmeta/replay_segment_collision_20261215/` へ退避 → imp5 P01 入力リスト再作成 → セグメントID重複0を確認 → 再読を再投入 → 結果をメール。 → 05:29 imp5 P01 再読を再投入（jobid E0B01412A576E098557870F0278AF83A、順序一致）。 → 12:42 完了 OK（requested=completed=available=87,421,760、status=0）。
- [ ] 今後の課題: 同一ノードで同時刻に開始したジョブは TUUID が一致しうる。セグメントIDに jobid などを混ぜる修正を検討（今回の出力の再作成は不要）。
- [ ] 69件そろったら `analyze_method6.py`（質量投影・純度fit・CF）、`compare_method6_cuts.py`（3条件比較、期間ジャックナイフ）で図17の全統計版。

## 再読69件の最終照合（12:46 EST）

- [x] 69/69 正常（status=0、requested=completed=available、ROOTあり）。クォータ 2,176/2,295 GB。
- [x] 合計イベント数: tight 2,053,603,885 / moderate 2,053,578,736 / imp5 2,053,578,755。期間ごとの3条件差は P17 を除き最大14イベント。P17 の差 25,143 は読めない PicoDst 1本分。P01 は3条件とも 87,421,760 で一致。
