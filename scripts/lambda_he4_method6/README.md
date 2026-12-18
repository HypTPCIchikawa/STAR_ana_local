# 3.85 GeV Λ–⁴He のMethod6カット比較

`star-analyzer/` を作業ディレクトリにする。初段と再読は既存の
`anaFemtoLambda_4He_tree` を共用し、`config/mainconf/` にある
`main_auau3p85_anaFemtoLambda_4He_tree_method6_<条件>_<段階>.yaml`
を指定する。条件は `tight`、`moderate`、`imp5`、段階は `write` と
`replay`。同じ段階では `kf` が参照するYAMLでΛ再構成のcutを選ぶ。

1. `script/generate_joblist_from_list.py` と `job/run/submit.sh` で、
   一条件分のPicoDstを `write` のmainconfで投入する。ラベルと保存先に
   cut名と期間を含める。入力の並びはrun取得時期順にする。
2. 初段の完了ログとROOTのイベント数、元の入力との対応を確認する。
   各期間のtree一覧を取得順に並べ、期間ごとに一つの `replay` ジョブを
   同じ標準手順で投入する。 `--files-per-subjob` にその期間のROOT本数を指定する。
   検証を終えた期間の後段ROOTを結果に取り込む。
3. 条件ごとの再読ROOTを一覧にし、次のコマンドで低ラピディティの
   質量投影、純度fit、CFを計算する。比較には同じ期間と入力標本を揃える。

```bash
tool=star_local/scripts/lambda_he4_method6
python3 -B "$tool/analyze_method6.py" "$mainconf" "$replay_list" "$fit_output" \
  --settings "$tool/method6_settings.yaml"
python3 -B "$tool/compare_method6_cuts.py" "$profile_results" "$comparison_output" \
  --settings "$tool/method6_settings.yaml"
```

`profile_results` の下に、各条件の `all/method6.json` と同じ期間を一つずつ
除いた `omit_period_*/method6.json` を置く。比較表はbinごとの値・誤差、
積分CF、同じ期間を除いて得た差のジャックナイフ誤差を保存する。積分範囲とfit設定は
`method6_settings.yaml` を参照する。各段階のROOT・ログは `rootfile/`・`log/` に置く。
