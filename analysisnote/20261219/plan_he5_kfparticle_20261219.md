# 実施計画書：⁵ΛHe → ⁴He p π⁻ の直接再構成と、Λ–⁴He CF の最低 k* への寄与の評価

2026-12-19 作成、同日改訂（既存フレームワークに載せる形に変更）。承認待ち。

## 1. 目的

tight と moderate の Λ–⁴He CF では、最低 k* の点（0–0.02 GeV/c）が持ち上がっている。この原因が ⁵ΛHe 崩壊の混入かどうかを確かめる。

- ⁵ΛHe を積極的に選ぶカットで、M(⁴He p π⁻) にきれいなピークを立てる。
- ピークの事象の ⁴He と (pπ⁻) が、CF の解析で m(pπ⁻) と k* にどんな値を持つかを、実データと、それをもとにしたシミュレーションで調べる。
- tight・moderate の CF に、⁵ΛHe 由来の対が k* ごとに何対入っているかを見積もる。必要ならその補正法（除去または差し引き）を決める。
- 解析は、既存のフレームワーク（analysis/ の 2 本組マクロ、StMaker の Maker と部品、StRoot/KFParticle、YAML の mainconf）の上に作り、ほかの人も同じ手順で再現・拡張できる形にする。

## 2. 背景と見積もり

- **Imp5 での兆候：** Imp5 では、M(⁴He p π⁻) で Q = −3.1 MeV 付近に約 3.3σ の超過があった（+63±19）。tight では +10±5、moderate では +15±7。ただし fit の中心は −4.2 MeV で、確定はしていない。
- **運動学：** 3 体崩壊の Q 値は m(⁵ΛHe) − m(⁴He) − m_p − m_π ≈ 34.7 MeV しかない。このため次の 3 点が言える。
  - **m(pπ⁻) の上限：** 1.0778 + 0.0347 ≈ 1.1125 GeV/c²。Λ 信号窓（1.107–1.125）のうち、下側 1.107–1.1125 にしか入らない。
  - **k* の上限：** そのときの ⁴He–(pπ⁻) の運動エネルギーは T ≤ 5.5 MeV、k* = √(2μT) ≲ 0.10 GeV/c（μ ≈ 0.855 GeV）。
  - したがって混入は、CF の最低 k* 領域と信号窓の下半分に集中する。これは 12/18 の観察（信号窓の下半分だけで CF が高い）と整合する。
- **崩壊の位置関係：** Q が小さいので 3 本の娘はほぼ親の向きに飛ぶ。
  - pπ⁻ 対は衝突点（PV）をほぼ向く。このため現在の Λ カット（DCA_Λ-PV < 0.5 cm、cos > 0.998）を通ってしまう。
  - ⁴He の PV からの DCA は、崩壊長（cτ ≈ 8 cm、要確認）× 開き角（≲ 0.03 rad）で 0.1–0.3 cm 程度にとどまる。⁴He の DCA カットだけでは効率よく選べない。
  - 選別の主力は、3 本の共通崩壊点（3 体 fit の χ²）、崩壊長の有意度 L/ΔL、親が PV を向くこと、の 3 つになる。

## 3. フレームワーク上の設計

### 3.1 守る原則（PHILOSOPHY.md、docs/ai/AGENT_RULES.md、各 README から）

- **イベントループ：** マクロに独自のイベントループを書かない。`StChain` の `Init` → `Make(i)` → `Finish` で回す。
- **Maker とマクロ：**
  - 物理はコンパイルした Maker と部品に置く。
  - マクロは `run_anaXxx.C`（ライブラリの読み込み）と `anaXxx.C`（ACLiC で連結）の 2 本組にする。
- **設定：**
  - 設定は YAML、入口は mainconf 1 つ。関心ごとに 1 ファイルに分ける。
  - 値は直書きしない。
  - 必須キーは既定値で埋めずに確かめる。設定が読めなければ止まる。
  - 値は環境変数でなく引数で渡す。解決した設定のパスを必ず表示する。
- **再構成と対作りの分離：**
  - 再構成は「部品」として作る。KFParticle は `StMaker/kfparticle/` の中だけで使う。
  - 1 回の KFParticle の処理から複数の粒子を出す（`KfParticleCandidateSource` に粒子を足す。Finder を 2 回走らせない）。
  - 対を作る Maker は新しく作らない（`StCandidateFemtoMaker` に species を足す）。
- **選択は Maker の外：** 窓、サイドバンド、純度、カットの選択は Maker の外（`common/macro/`）で決める。Maker は詰めるだけ。
- **picoDst は 1 回だけ読む：** 再構成段で候補ストアを書き、その後の段はストアを読む。ストアからの再実行は、1 回で通した結果と完全に一致しなければならない。
- **出力と投入：** 出力は `rootfile/<anaName>/`。投入は `job/run/submit.sh` で行い、configlog・joblistlog・runmeta を残す。
- **データ：** 3.85 GeV は 2021 P24iy だけを使う。

### 3.2 全体の形

```text
analysis/run_anaCandidateFemto.C → analysis/anaCandidateFemto.C（既存、変更なし）
  StChain: StPicoDstMaker + StCandidateFemtoMaker（既存、変更しない方針。3.4 の確認事項を参照）
    部品（マクロが作って Maker に渡す）
      OfficialEventSelection   事象選択（kf YAML の official* キー）
      KfParticleCandidateSource（拡張）
        1 回の Finder で: lambda_kf（Λ→pπ⁻）、he5l_kf（⁵ΛHe→⁴He p π⁻）、
                          he4l_kf（⁴ΛHe→³He p π⁻）、h3l_kf（³ΛH→³He π⁻）
      TrackPidCandidateSource  he4、he3 の飛跡（trackPid YAML）
  段 1（再構成、picoDst を 1 回）：writeCandidateStore: true → 候補ストア
  段 2（ストアを読む）：writeCandidateTrees: true → species ごとの候補ツリー
                       ＋ 対の THnSparse（channel lambda_kf_he4：Λ–⁴He の SE/ME）
common/macro/hypernucleus_kf/（新規、Maker の外）
  ピークの fit、Λ との対応づけ、k* と m(pπ⁻)、CF への寄与、トイ・シミュレーション
```

- **新しい Maker もマクロも作らない理由：** ⁵ΛHe は「再構成の部品に粒子を 1 つ足す」ことに当たる。Maker とマクロは既存の `StCandidateFemtoMaker` と `anaCandidateFemto.C` で足り、ルールにもそう書かれている。
- **Λ と ⁵ΛHe を同じ Finder で作る理由：** (p, π⁻) の飛跡が同じかどうかを、同じ事象・同じ飛跡番号で直接比べられる。
- **tight・moderate の Λ の扱い：** Λ は Imp5 の設定で作り、tight・moderate のカット量（娘の DCA、L/ΔL、nHits）を候補の変数として保存する。tight・moderate の判定は Maker の外で行う（12/18 の he5cut.C と同じ考え方）。

### 3.3 共有コードの変更と、既存の解析を変えないための約束

- **既存の解析を変えない：** 追加するキーはすべて「既定で無効」とする。既存の kf YAML と mainconf は、書き換えなしで今と同じ結果になる。
- **回帰の確認：** 変更の前後で、既存の構成の短い実行の出力が完全に一致することを確かめる。
  - Λ–⁴He の tree write：tight の mainconf で数ファイル。
  - candidate femto の Ξ/K0S。
- **新しい部分の確認：**
  - 段 1 → 段 2 が 1 回で通した結果と完全に一致すること（README の検証項目）。
  - 新しい species でも、ストアの再現性が保たれること。

### 3.4 実装前に確かめる点（確かめた結果で設計を微修正する）

1. **3 体の species：** `StCandidateFemtoMaker` と `CandidateStore` が、娘 3 本の species と娘の飛跡番号を、そのまま保存・再現できるか。
   - できない場合は、Maker を変えずに部品側の変数として持たせる。それも無理なら、Maker の変更が要るので相談する。
2. **事象選択の違い：** `OfficialEventSelection` と、CF の production の事象選択（`event_femtoLambda_imp5` と EPD 反応平面）の違い。
   - ⁵ΛHe のピークには影響しない。CF 試料との対応を数えるときは、両方を通る事象に限るか、差を記録する。
3. **Finder の内部カット：** Finder のハイパー核のカット（娘の χ²_prim、3 体の χ² など）のうち、YAML から変えられるものと、Finder 内の定数のもの。
   - `StRoot/KFParticle` は外部から写したもの（vendored）なので変えない。足りないカットは段 B（部品の Stage-B カット）で掛ける。
4. **候補ストアの大きさ：** 全事象の Λ 候補をすべて保存すると、数百 GB になるおそれがある（quota の残りは約 240 GB）。
   - pilot で 1 ファイルあたりの大きさを測る。
   - 多すぎる場合は、「³He か ⁴He を含む事象だけを保存する」選択を事象選択の部品に YAML のキーとして足す案を相談する。

## 4. 段 A：実データでの再構成

### A1. 実装（ファイルの一覧は 9 章）

- **⁴He と ³He を Finder に渡す（`StPicoKFParticleInterface`）：**
  - nuclearid の YAML（CF と同じ `StNuclearIdHelper` の判定）で ⁴He・³He と判定した飛跡に、PDG ±1000020040 / ±1000020030 の仮説を付けて渡す。
  - kf YAML のキーで、⁵ΛHe・⁴ΛHe・³ΛH の再構成を有効にする。
- **候補源（`KfParticleCandidateSource`）：**
  - キー lambda_kf、he5l_kf、he4l_kf、h3l_kf を足す（`SpeciesKeys`、`DaughterNames`、`VariableNames`、`ProcessEvent`）。
  - 変数として保存するもの：
    - 3 体 fit の χ²/ndf、2 本ずつの最近接距離。
    - L、L/ΔL、親の PV への χ²_prim と cos。
    - 各娘の DCA と χ²_prim、nHits、飛跡番号。
    - m(pπ⁻)。
    - Λ では tight・moderate の判定に使う量。
- **段 B のカット（`KfCandidateCuts`）：** ハイパー核のカットを kf YAML から読む。
- **⁴He の選択：** CF と同じ nuclearid（|nσ| < 2、TOF など）。y_Lab は候補の変数に入れ、選択は Maker の外で行う。
- **背景の評価：**
  - M(⁴He p π⁻) のサイドバンド。
  - p π⁻ の質量が Λ から離れた組み合わせ。
  - 反粒子の組（⁵ΛHe‾ は物理的にほぼ出ないので、背景の形の目安になる）。
  - 別事象の π⁻ を使う背景は、対作りの層を変える必要があるので、まずは行わない。必要なら Maker の外の試作として比べる（ルールの「特殊な方法は共通の対作りコードに入れない」に従う）。

### A2. pilot

- **実行：** 1 期間の一部（数十〜数百ファイル）を `./script/singularity_run_anaCandidateFemto.sh` で走らせる。段 1 と段 2 の両方。
- **確認すること：**
  - 処理時間、ストアの大きさ、候補数。
  - M(⁴He p π⁻) の分布。
  - ⁴ΛHe のピーク（方法の検証）。
  - 段 1 → 段 2 と 1 回で通した結果の一致。
  - 既存の構成の回帰が一致すること。

### A3. 全統計の処理

- **ジョブリスト：** `script/generate_joblist_from_list.py` で、CF の production と同じ 2021 P24iy の picoDst リスト（23 期間）から作る。
- **投入：** starsub02 から `job/run/submit.sh` で入れる。
- **投入前に相談すること：** pilot の時間と大きさ、quota の見込みを示してから投入する。

### A4. 解析（Maker の外）

- **ピークの最適化：** カットを段階的に締め、M(⁴He p π⁻) で Q ≈ −3.1 MeV のピークの有意度を最大にする。最適化は奇数事象、評価は偶数事象で行う。
- **背景を差し引いた分布：** ピーク領域とサイドバンドから、次の分布を作る。
  - m(pπ⁻) と k*（Λ 質量固定）。
  - ⁴He の y_Lab、pT、centrality。
  - 対応する Λ が tight・moderate の信号窓に入る割合。

## 5. 段 B：トイ・シミュレーション

GEANT の埋め込み（embedding）はすぐには使えないので、まずトイで行う（Maker の外、`common/macro/hypernucleus_kf/`）。

- **生成：** ⁵ΛHe の pT・y 分布は、A で測ったピーク事象の分布か、⁴He の分布を出発点にする。崩壊長は cτ（文献値を確認して使う）で振る。
- **崩壊のモデル（2 通りで比べて系統とする）：**
  - 3 体の位相空間（TGenPhaseSpace）。
  - 準自由の Λ → pπ⁻ 崩壊。⁵ΛHe 中の Λ に Fermi 運動量を与え、⁴He は反跳する。
- **検出器の近似：**
  - 運動量分解能を、Λ と ⁴He の質量幅に合わせて調整する。
  - 0.5 T の磁場中のらせん軌道で DCA と崩壊点を計算する。
  - アクセプタンス（η、pT の下限）を入れる。
- **出力：**
  - m(pπ⁻) と k*（Λ 質量固定）の分布。
  - 信号窓（とその下半分）に入る割合。
  - tight・moderate の Λ カットと、⁵ΛHe カットを通る効率の比。
- **検証：** トイの m(pπ⁻)、k*、Q の分布を、A のピーク事象の分布と比べる。

## 6. 段 C：CF への寄与

1. **直接の数え上げ：** A のピーク事象のうち、次の 2 つを満たすものを k* ごとに数え、背景を差し引く。
   - (p, π⁻) が tight（moderate）の信号窓の Λ と同じ飛跡の組。
   - ⁴He が CF の選択（y_Lab < −0.5、0–60%）を通る。
2. **効率の補正：** ⁵ΛHe のカットで取りこぼした分を、B の効率比で補う。
   - N₅(k*; tight) = N_overlap(k*) / ε(⁵ΛHe カット | tight を通る)。
3. **CF への影響：** ΔC(k*) = N₅(k*) / (ME の規格化後の対数) を、測った CF の最低 k* の持ち上がりと比べる。
4. **補正法の候補：**
   - (a) ⁵ΛHe の候補になる Λ–⁴He 対を除く。段 2 の channel lambda_kf_he4 で、Maker の外の選択として試作する。
   - (b) ΔC を差し引く。
   - (c) 信号窓の上半分（1.1125 以上）だけを使う。
   - それぞれで CF がどう変わるかを示す。

## 7. 方法の検証（既知の崩壊で）

同じ Finder 処理で次の 2 つを再構成し、ピークの位置・幅・量が既存の STAR 3 GeV の測定と合うかを確かめる。

- **⁴ΛHe → ³He p π⁻：** ⁵ΛHe と同じ型の 3 体崩壊。⁴He と ³He の運動量較正の確認にもなる。
- **³ΛH → ³He π⁻：** 2 体崩壊。

## 8. 成果物

- 共有リポジトリへの追加：部品の拡張、設定、Maker の外の解析マクロ、文書。いずれも検証のあとで push する（9 章）。
- 全 23 期間の候補ストアと候補ツリー（`rootfile/<anaName>/`）。
- 日本語の図付きレポート。内容は次のとおり。
  - ⁵ΛHe のピークと有意度、背景の評価。
  - 方法の検証（⁴ΛHe、³ΛH）。
  - m(pπ⁻) と k* の分布（データとトイ）。
  - tight・moderate の CF への寄与 ΔC(k*) と、補正の候補ごとの CF。
- Todo と analysis note の更新。

## 9. 作る・変えるディレクトリとファイル

anaName は `auau3p85_anaCandidateFemto_hypernucleusKF` とする（`{system}_{anaId}[_condition]`）。

### 9.1 既存ファイルの変更（共有コード。既定で無効、既存の結果は変えない）

| パス | 変更内容 |
|---|---|
| `include/cuts/KfParticleCutConfig.h`、`src/cuts/KfParticleCutConfig.cpp` | kf YAML の新しいキー：`reconstructHe5Lambda`、`reconstructHe4Lambda`、`reconstructH3Lambda`（既定 false）、Finder に原子核の飛跡を渡すかどうか、ハイパー核の段 B のカット |
| `StMaker/kfparticle/StPicoKFParticleInterface.{h,cxx}` | ⁴He・³He の飛跡を nuclearid の判定で選び、PDG 仮説を付けて Finder に渡す。Finder のハイパー核出力を、娘の飛跡番号付きの結果型で返す |
| `StMaker/kfparticle/KfParticleCandidateSource.{h,cxx}` | キー lambda_kf、he5l_kf、he4l_kf、h3l_kf と、その娘名・変数名・処理。ハイパー核の再構成 QA ヒストグラム |
| `StMaker/kfparticle/KfCandidateCuts.{h,cxx}` | ハイパー核と Λ の段 B のカット（YAML から） |
| `StMaker/kfparticle/README.md`、`StMaker/StCandidateFemtoMaker/README.md`（部品の表）、`docs/REFERENCE.md` | 新しい粒子キー、設定、実行手順の説明 |
| （3.4 の確認次第）`StMaker/StCandidateFemtoMaker/CandidateStore.h` など | 3 体の species が保存できない場合だけ。その場合は事前に相談する |

変えないもの：`StRoot/KFParticle/`（vendored）、`StFemtoMaker` と Λ–⁴He CF の production の経路、既存の mainconf・kf YAML、`analysis/anaCandidateFemto.C` と `run_anaCandidateFemto.C`。

### 9.2 新しい設定ファイル

| パス | 内容 |
|---|---|
| `config/analysis/analysis_info_auau3p85_anaCandidateFemto_hypernucleusKF.yaml` | anaName、macro 名（run_anaCandidateFemto / anaCandidateFemto）、2021 P24iy の starTag、log・err の場所 |
| `config/mainconf/main_auau3p85_anaCandidateFemto_hypernucleusKF_candidateStore.yaml` | 段 1（`writeCandidateStore: true`）。下の YAML を参照する |
| `config/mainconf/main_auau3p85_anaCandidateFemto_hypernucleusKF_trees.yaml` | 段 2（ストアを読み、`writeCandidateTrees: true`、channel lambda_kf_he4） |
| `config/cuts/kf/kf_auau3p85_hypernucleus_kf.yaml` | Λ（Imp5 相当）と ⁵ΛHe・⁴ΛHe・³ΛH の再構成と段 B のカット、official 事象選択のキー |
| `config/cuts/trackPid/trackPid_auau3p85_he4_he3.yaml`（既存の置き場に合わせる） | ⁴He と ³He の飛跡選択（CF と同じ nuclearid） |
| `config/candidate_femto/candidateFemto_auau3p85_hypernucleusKF.yaml`（既存の置き場に合わせる） | species（lambda_kf、he5l_kf、he4l_kf、h3l_kf、he4、he3）の PDG 質量、質量軸、窓、channel lambda_kf_he4、`candidateTreeSpecies` |
| `config/hist/hist_auau3p85_anaCandidateFemto_hypernucleusKF.yaml` | `script/generate_hist_anaCandidateFemto.py` で生成 |
| 再利用 | `config/cuts/nuclearid/nuclearid_femtoLambda_auau3p85_he4_accepted_20261022.yaml`、`config/cuts/centrality/centrality_auau3p85_femtoLambda.yaml`、mixing（`mixing_femtoLambda_epd8_pool100.yaml` が使えるか確かめる） |

### 9.3 Maker の外の解析（新規ディレクトリ `common/macro/hypernucleus_kf/`）

| パス | 内容 |
|---|---|
| `README.md` | 目的、入力（段 2 の候補ツリーと THnSparse）、実行手順、出力 |
| `HypernucleusPeak.C` | species ごとの質量（Q）分布とピークの fit。カット最適化（奇数事象）と評価（偶数事象）。カットは引数の YAML から |
| `He5LambdaMatch.C` | ⁵ΛHe 候補と lambda_kf 候補を、事象と飛跡番号で対応づける。m(pπ⁻)、k*（Λ 質量固定と実測）、tight・moderate の判定、⁴He の y_Lab を付けたツリーを書く |
| `He5OverlapCF.C` | CF の試料に入る ⁵ΛHe 由来の対を k* ごとに数え、ΔC(k*) と補正 (a)(b)(c) の CF を作る |
| `ToyHe5.C`、`toy_he5.yaml` | トイ・シミュレーション（5 章）。入力（cτ、Fermi 運動量、分解能など）は YAML に出典付きで書く |
| `hypernucleus_kf_cuts.yaml` | Maker の外の選択（ピーク窓、サイドバンド、最適化の範囲）。マクロは値を直書きしない |
| `script/singularity_hypernucleusKF.sh`（必要なら） | 上のマクロを容器内で順に走らせる薄いラッパー。足したら README.md と docs/REFERENCE.md の表も直す |

### 9.4 出力・記録の置き場

| パス | 内容 |
|---|---|
| `rootfile/auau3p85_anaCandidateFemto_hypernucleusKF/<version>/store/` | 段 1 の候補ストア |
| `rootfile/auau3p85_anaCandidateFemto_hypernucleusKF/<version>/{hist,tree}/` | 段 2 の THnSparse と候補ツリー |
| `job/joblist/joblist_<anaName>_<label>.xml` | ジョブリスト（`generate_joblist_from_list.py`） |
| `job/run/{configlog,joblistlog,runmeta}/` | 投入時の記録（submit.sh が自動で残す） |
| `share/figure/<anaName>/` と `share/figure/2026MMDD_he5_kfparticle/` | QA の PDF と、日本語レポート |
| `star_local/Todo/`、`star_local/analysisnote/` | 作業記録（STAR_ana_local） |

### 9.5 ログと容量

- **ログ：** ジョブのログは analysis_info の logDir・errDir（`log/<anaName>`、`err/<anaName>`）に出る。照合が終わったら削除する（ユーザーの指示）。マクロと部品の出力は最小限にする。
- **quota の確認方法：** `/usr/lpp/mmfs/bin/mmlsquota -u yichikawa -Y rcf.bnl.gov:gpfs:star-pwg`。引数なしの mmlsquota は使えない。
  - 制約になるのは個人の容量 quota。ファイル数の上限はない。
  - soft を超えて猶予期間が切れると、書き込みが止まる（11/04 に実際に起きた）。
- **12/19 時点の個人 quota：** 使用 2220 GB、soft 2464 GB、hard 3014 GB。soft までの残りは約 242 GB（blockInDoubt 1.9 GB を差し引き）、猶予期間は none。
  - 12/19 の削除（約 120 GB）の直後の値で、反映前の可能性がある。
- **見込み：** 候補ストアの大きさは pilot で測る（3.4 の 4）。
  - 小さなファイルは 1 つあたり 256 KiB を取るので、ジョブ 1 つにつき約 1 MB（csh、list、stdout、stderr）かかる。
- **投入の条件：** 投入前と期間ごとに quota を確かめ、soft までの残りが（予想出力＋100 GB）以上あることを条件にする。

## 10. 予定と判断が要る点

| 段階 | 内容 | 目安 | 判断 |
|---|---|---|---|
| 0 | 3.4 の確認、設計の微修正 | 半日 | この計画の承認（共有コードの変更を含む） |
| 1 | 部品と設定の実装、ビルド（`singularity_make.sh`）、回帰の確認、pilot、⁴ΛHe の検証 | 2–3 日 | — |
| 2 | 共有リポジトリへの push | — | 差分を示して承認をもらう |
| 3 | 全統計の投入（A3） | pilot から見積もる | 投入の承認（時間・容量を示す） |
| 4 | ピークの解析（A4）とトイ（B） | 1–2 日 | — |
| 5 | CF への寄与と補正（C）、レポート | 1 日 | 補正法の選択 |

## 11. 危険と対策

- **ピークが立たない：** tight・moderate では ⁵ΛHe は数十個程度と予想され、統計的に厳しい。
  - 対策：⁵ΛHe 専用のカットでは Λ カットを外すので、統計は Imp5 より増える見込み。それでも有意でない場合は、トイと上限で ΔC を見積もる。
- **背景の形：** 閾値付近（Q が小さい側）で背景の形がピークをまねる恐れがある。
  - 対策：サイドバンド、Λ から離れた pπ⁻、反粒子の組で形を確かめる。
- **⁴He の運動量の較正：** Imp5 の超過の中心は −4.2 MeV で、期待値（−3.1 MeV）とずれている。
  - 対策：⁴ΛHe の検証で、³He と ⁴He のエネルギー損失の補正を確かめる。
- **共有コードへの影響：** kf YAML の読み込みと KFParticle の部品は、ほかの解析も使っている。
  - 対策：新しいキーは既定で無効にし、回帰の完全一致を確かめてから push する。
- **候補ストアが大きすぎる：** 3.4 の 4 のとおり。pilot で測ってから判断する。
- **トイの限界：** 検出器の効率や分解能は近似にとどまる。
  - 対策：データのピーク事象の分布で調整し、2 つのモデルの差を系統誤差とする。必要なら embedding を別に検討する。
