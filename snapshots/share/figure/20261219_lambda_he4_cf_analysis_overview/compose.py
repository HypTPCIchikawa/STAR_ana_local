"""Compose the Japanese overview report: how the Lambda-He4 correlation function at 3.85 GeV is derived,
from picoDst to the final CF (He4 yLab < -0.5, tight and moderate, Method 5 and 6). 2026-12-19.
Figures: draw.gp (fig2-4, fig6), fig5 copied from the 12/18 high-k* report. Data: prepare.py, massfit_example.C."""
import json, re, subprocess
from pathlib import Path
D = Path(__file__).resolve().parent
H = D.parent/'20261218_lambda_he4_highk_tight_moderate'
N = json.loads((H/'numbers_y.json').read_text())
CNT = json.loads((D/'data/counts.json').read_text())
body = []; add = body.append
def fig(name, cap): add(r'\plot{' + name + '}'); add(r'\figcaption{' + cap + '}')
def table(head, rows, spec, size=''):
    add(size + r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}' + spec + r'}\toprule ' + ' & '.join(head) + r' \\ \midrule')
    for r in rows: add(' & '.join(r) + r' \\')
    add(r'\bottomrule\end{tabular*}' + ('\\normalsize' if size else ''))
def v(c, m, w, d=3):
    x = N['lowy|%s|c00_60|%s|%s' % (c, m, w)]; return ('%.' + str(d) + 'f$\\pm$%.' + str(d) + 'f') % (x['value'], x['jk'])
def sl(c, m): x = N['lowy|%s|c00_60|%s|slope 0.50-1.00' % (c, m)]; return '%+.3f$\\pm$%.3f' % (x['value'], x['jk'])
def cfrow(c, m, i):
    a, b, x, val, e = open(D/'data'/('cf_%s_%s.tsv' % (c, m))).read().split('\n')[i].split()
    return '%.3f$\\pm$%.3f' % (float(val), float(e))
def pur(c, i):
    t = open(D/'data'/('purity_%s.tsv' % c)).read().split('\n')[i].split(); return float(t[3]), float(t[5])

# ------------------------------------------------------------------ title
add(r'\vspace*{4mm}{\fontsize{20}{28}\selectfont\bfseries 3.85 GeV Au+Au 固定標的衝突の Λ–$^4$He 相関関数：解析の流れ\par}')
add(r'{\color{muted} STAR 2021 固定標的データ（P24iy）。データから最終的な相関関数（CF）までに、何をどの順で行っているかをまとめた資料。数値は全統計（23取得期間）。2026-12-19。\par}')
add(r'\callout{\textbf{要点}\quad '
    r'(1) Λ と $^4$He の対を、同じ衝突から作ったもの（SE）と別々の衝突から作ったもの（ME）で比べ、相対運動量 \ks の分布の比を CF とする。低\ks の CF の形に Λ–$^4$He の相互作用が現れる。'
    r'(2) Λ は崩壊 $\Lambda\to p\pi^-$ の再構成で選ぶため偽 Λ（背景）が混ざる。Λ 不変質量の fit から信号の割合（純度）を求めて補正する（Method 5）。補正しない参考の作り方が Method 6。'
    r'(3) 選択は、Λ カット tight と moderate、$^4$He の実験室系ラピディティ \ylow 、centrality 0–60\%。\ylow は高\ks で CF が 1 に近づくように選んだ。'
    r'(4) 現時点の CF（0–60\%、Method 5）：0–0.10 \unitk の平均は tight ' + v('tight', 'method5', 'lowk 0-0.10') + r'、moderate ' + v('moderate', 'method5', 'lowk 0-0.10') +
    r'。0.6–1.0 \unitk では tight ' + v('tight', 'method5', 'high 0.60-1.00') + r' で、1 からわずかに下がる傾き（' + sl('tight', 'method5') + r' /\unitk ）が残る。系統誤差の評価はまだ終わっていない。}')

add(r'\subtopic{用語}')
add(r'\begin{itemize}\setlength{\itemsep}{0.15em}'
    r'\item \textbf{\ks}：対の重心系での片方の粒子の運動量の大きさ（相対運動量の半分）。小さいほど 2 粒子が近い運動量で飛んでいる。'
    r'\item \textbf{CF} $C(\ks)$：$C(\ks)=\mathcal{N}\,A(\ks)/B(\ks)$。$A$ は SE の、$B$ は ME の \ks 分布。相関がなければ 1。$\mathcal{N}$ は 0.4–0.5 \unitk で $C=1$ にする規格化定数。'
    r'\item \textbf{SE / ME}：same event（同じ衝突の Λ と $^4$He）と mixed event（似た条件の別の衝突から取った Λ と $^4$He）。ME は「相関のない場合」の基準。'
    r'\item \textbf{純度} $P(\ks)$：Λ 質量の信号窓に入った候補のうち、本物の Λ の割合。'
    r'\item \textbf{期間ジャックナイフ}：データを 23 の取得期間に分け、1 期間ずつ抜いて同じ解析を 23 回繰り返し、そのばらつきから誤差を出す方法。\end{itemize}')

# ------------------------------------------------------------------ 1 flow
add(r'\nextpart{flow}{1. 全体の流れ}')
add(r'\begin{center}\begin{tikzpicture}[>=Stealth, node distance=4.2mm,'
    r'box/.style={draw=rulecolor, fill=light, rounded corners=2pt, align=left, text width=0.80\linewidth, inner sep=2.2mm, font=\small},'
    r'arr/.style={->, draw=muted, line width=0.6pt}]'
    r'\node[box] (a) {\textbf{1. データ}　2021 Au+Au $\sqrt{s_{NN}}$=3 GeV 固定標的（ビーム 3.85 GeV/核子）、picoDst（P24iy、SL24y）。従来 388 run＋初期 81 run、23 取得期間。};'
    r'\node[box, below=of a] (b) {\textbf{2. 事象選択}　トリガー、標的位置の PV、pileup・不良 run の除去、centrality（FXT 多重度、9 区分）、EPD による 1 次の反応平面 $\Psi_1$。};'
    r'\node[box, below=of b] (c) {\textbf{3. 粒子選択}　$^4$He：TPC の $dE/dx$（＋高運動量は TOF の質量）。Λ：KFParticle で $p\pi^-$ の崩壊点を再構成し、トポロジーのカット（tight / moderate）。};'
    r'\node[box, below=of c] (d) {\textbf{4. 縮約ツリー（write）}　期間ごとに、選んだ事象の Λ 候補と $^4$He を小さな ROOT ツリーに保存。};'
    r'\node[box, below=of d] (e) {\textbf{5. 対の作成（replay）}　ツリーを読み直し、SE 対と ME 対（同じ期間・centrality・PV z・$\Psi_1$ 区分、深さ 100）を作る。\ks・Λ 質量・centrality・$^4$He \yl のヒストグラムに詰める。};'
    r'\node[box, below=of e] (f) {\textbf{6. 純度}　\ks の区分（0.05 \unitk）ごとに Λ 質量分布を fit し、信号窓の純度を SE・ME 別に求める。};'
    r'\node[box, below=of f] (g) {\textbf{7. CF}　信号窓の SE・ME の \ks 分布に純度を掛けて比をとり、0.4–0.5 \unitk で規格化（Method 5）。誤差は統計誤差と期間ジャックナイフ。};'
    r'\foreach \i/\j in {a/b,b/c,c/d,d/e,e/f,f/g} \draw[arr] (\i) -- (\j);'
    r'\end{tikzpicture}\end{center}')
add(r'\figcaption{図1　解析の流れ。1–4 は STAR の計算機で期間ごとにバッチ処理し、5 も期間ごとに走らせて足し合わせる。6–7 は足し合わせたヒストグラムに対して行う。}')
add(r'各段の設定はすべて YAML ファイルにあり、1 つの mainconf（\texttt{config/mainconf/main\_auau3p85\_anaFemtoLambda\_4He\_tree\_method6\_\{tight,moderate\}\_\{write,replay\}.yaml}）から参照される。同じ設定から同じ結果を再現できるようにしている。')

# ------------------------------------------------------------------ 2 events
add(r'\nextpart{event}{2. データと事象選択}')
table(['項目', '内容'],
      [['データ', '2021 年 Au+Au 固定標的、トリガー集合 production\\_3p85GeV\\_fixedTarget\\_2021、picoDst（P24iy、SL24y）'],
       ['run', '従来の 388 run と初期の 81 run。取得時期で 23 期間に分ける（ME と誤差評価に使う）'],
       ['トリガー', '820010、820020、820030'],
       ['衝突点（PV）', '$198<V_z<202$ cm（金標的の位置）、横方向は (−0.42, −2.25) cm から 2 cm 以内'],
       ['pileup・不良 run', '多重度に対する上下限の曲線で pileup を除く。不良 run リストの run を除く'],
       ['centrality', 'FXT 多重度で 9 区分（0–5, 5–10, 10–20, …, 70–80\\%）。この資料は 0–60\\%'],
       ['反応平面', 'EPD の 1 次の事象平面 $\\Psi_1$（再中心化と shift 補正済み）。求まらない事象は除く。ME の区分に使う']],
      'l>{\\raggedright\\arraybackslash}p{0.72\\linewidth}', size='\\small')
add(r'\figcaption{表1　事象選択。}')
add(r'3.85 GeV/核子のビームを静止した金標的に当てるので、重心系は実験室系に対してラピディティ $y_{\mathrm{cm}}\approx-1.05$ だけずれている（STAR の座標で）。\yl $\approx-1$ が重心系の中央、\yl $\to0$ が標的側に近い。')

# ------------------------------------------------------------------ 3 particles
add(r'\vspace{4mm}\hypertarget{pid}{}\parttitle{3. 粒子の選択}')
add(r'\subtopic{$^4$He}')
add(r'\begin{itemize}\setlength{\itemsep}{0.15em}'
    r'\item TPC の $dE/dx$ を $^4$He の期待値と比べ、$|n\sigma_{^4\mathrm{He}}|<2$（この解析用に較正した $dE/dx$）。$dE/dx$ に使うヒット数 $\ge15$、$p_T>0.1$ \unitk 。'
    r'\item 剛性 $p/q>0.61$ \unitk 。$p/q>2$ \unitk では $dE/dx$ の分離が悪くなるので、TOF の $m^2/q^2$ が 3.27–3.69 (GeV/$c^2$)$^2$ にあることも要求する。'
    r'\item d、t、$^3$He と比べて $^4$He がもっとも近い場合だけ採用する。\end{itemize}')
add(r'\subtopic{Λ}')
add(r'Λ は $\Lambda\to p\pi^-$（分岐比 64\%）で再構成する。KFParticle で陽子と $\pi^-$ の飛跡から崩壊点を fit し、崩壊点が衝突点から離れていること（崩壊長）、Λ の運動量が衝突点を向いていることなどを要求する。娘粒子は TPC の $dE/dx$ で $|n\sigma|<3$。')
table(['カット', 'tight', 'moderate', '（参考）Imp5'],
      [['陽子の DCA（衝突点からの最近接距離）', '$\\ge$1.0 cm', '$\\ge$1.0 cm', '$\\ge$0.7 cm'],
       ['$\\pi^-$ の DCA', '$\\ge$2.5 cm', '$\\ge$2.0 cm', '$\\ge$1.0 cm'],
       ['崩壊長の有意度 $L/\\Delta L$', '$\\ge$10', '$\\ge$7', 'なし'],
       ['娘の TPC fit ヒット数', '$\\ge$25', '$\\ge$20', '$\\ge$15'],
       ['共通', '\\multicolumn{3}{l}{娘間距離 $<$0.5 cm、Λ の衝突点への DCA $<$0.5 cm、$\\cos\\theta_{\\mathrm{pointing}}>0.998$}']],
      'lccc', size='\\small')
add(r'\figcaption{表2　Λ のカット。tight $\subset$ moderate $\subset$ Imp5（tight の Λ はすべて moderate にも入る）。}')
add(r'Imp5 は統計がもっとも多いが、使っていない。Imp5 にだけ入る Λ（DCA の小さい陽子、短い崩壊長）には、ハイパー核 $^5_\Lambda$He $\to{}^4$He$\,p\,\pi^-$ の崩壊が混ざっている兆候がある。$^4$He$\,p\,\pi^-$ の 3 体の不変質量で、$^5_\Lambda$He の位置付近に約 3$\sigma$ の超過が見えた。この $p\pi^-$ は Λ 質量の近くに来て低\ks の CF を押し上げるため、Λ–$^4$He の相関と区別できない。tight と moderate ではこの混入は 1–2\% 程度。')

# ------------------------------------------------------------------ 4 pairs & mixing
add(r'\nextpart{pair}{4. 対の作り方と混合事象}')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item \textbf{\ks}：Λ と $^4$He の 4 元運動量から、対の重心系での運動量を計算する。Λ の質量は再構成値ではなく PDG 値（1.115683 GeV/$c^2$）に固定する。'
    r'\item \textbf{Λ 質量の窓}：信号窓は Λ 質量の平均 1.11596 GeV/$c^2$ の $\pm3\sigma$（$\sigma$=2.96 MeV/$c^2$）、すなわち 1.107–1.125 GeV/$c^2$。サイドバンド（3–12$\sigma$）も別に詰めて確認に使う。'
    r'\item \textbf{$^4$He のラピディティ}：SE・ME の両方で $^4$He の \yl $<-0.5$ を要求する（理由は 7 章）。'
    r'\item \textbf{ME}：Λ をある事象から、$^4$He を別の事象から取る。両方の事象が、同じ取得期間・同じ centrality 区分（9 区分）・同じ PV z 区分（198–202 cm を 10 区分）・同じ $\Psi_1$ 区分（8 区分）にあることを要求する。1 事象につき最大 100 事象と組み、Λ 側と $^4$He 側の両方向で組む。'
    r'\item \textbf{二段階処理}：picoDst から期間ごとに縮約ツリー（Λ 候補と $^4$He と事象情報）を書き出し（write）、ツリーから SE と ME を作り直す（replay）。カットや混合の条件を変えても、picoDst を読み直さずにすむ。\end{itemize}')
add(r'\ylow、0–60\%%、信号窓での SE 対の数は、tight で %.0f 万（うち 0–0.10 \unitk に %d）、moderate で %.0f 万（%d）。ME は SE の約 190 倍ある。' %
    (CNT['tight']['nSE']/1e4, CNT['tight']['nSE_0010'], CNT['moderate']['nSE']/1e4, CNT['moderate']['nSE_0010']))
fig('fig3_kstar.pdf', r'図2　tight（上）と moderate（下）の \ks 分布（左）と、その比（右）。0–60\%、\ylow 、Λ 信号窓。左の橙は ME を 0.4–0.5 \unitk（灰色の帯）の SE に合わせて縮めたもの。右は純度補正前の比（Method 6 に相当）。')
add(r'SE と ME の分布は低\ks から 0.9 \unitk までほぼ同じ形で、比はほぼ 1 になる。0.1 \unitk 以下の比が 1 からずれる部分が、ここで調べたい相関である。この領域の対は数百しかないので、誤差は SE の統計で決まる。')

# ------------------------------------------------------------------ 5 purity
add(r'\nextpart{purity}{5. Λ の純度}')
add(r'Λ の信号窓には、偶然に組まれた $p\pi^-$（偽 Λ）も入る。偽 Λ と $^4$He の対は Λ–$^4$He の相関を持たないので、そのままでは CF を 1 に近づける。そこで、Λ 不変質量の分布を fit して、信号窓の中の本物の Λ の割合（純度）を求める。')
fig('fig2_mass.pdf', r'図3　Λ–$^4$He 対の Λ 不変質量（tight、0–60\%、\ylow ）。上が SE、下が ME。左が \ks $<$1.0、右が \ks $<$0.1 \unitk 。青の帯が信号窓、薄橙の帯がサイドバンド。橙の破線が背景。縦軸は対数。')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item \textbf{fit のモデル}：信号は 2 つの Gauss の和。幅と振幅比は統計の多い ME で決めて固定し、SE・ME の fit では振幅と平均だけを動かす。背景は $p\pi^-$ の閾値（1.0778 GeV/$c^2$）で 0 から立ち上がる関数 $1-\exp(-((m-m_{\mathrm{th}})/c)^a)$ に 2 次式を掛けたもの（$c$, $a$ は ME で固定）。fit 範囲 1.08–1.15 GeV/$c^2$、Poisson 尤度。'
    r'\item \textbf{\ks 依存}：純度は \ks に依存するので、0.05 \unitk ごとに求める。統計を補うため、各区分の fit には前後 1 区分を含めた 0.15 \unitk 幅の分布を使う。'
    r'\item 信号窓の純度は、\ks $<$1.0 で SE %.3f・ME %.3f、\ks $<$0.1 で SE %.3f・ME %.3f（tight、図3 の fit）。\end{itemize}' % (0.9669, 0.9657, 0.9308, 0.9456))
fig('fig4_purity.pdf', r'図4　信号窓の純度の \ks 依存（0–60\%、\ylow ）。青が SE、橙が ME。誤差は fit の統計誤差。')
add(r'低\ks では SE の純度が ME より低い（tight の 0–0.05 \unitk で SE %.3f、ME %.3f）。偽 Λ と $^4$He の対が、同じ事象の中で低\ks に寄りやすいためと考えている。この差を正しく扱えるかどうかが、次の Method 5 と 6 の違いになる。' % pur('tight', 0))

# ------------------------------------------------------------------ 6 CF
add(r'\vspace{4mm}\hypertarget{cf}{}\parttitle{6. CF の定義と誤差}')
add(r'\subtopic{Method 5（標準）}')
add(r'\[ C(\ks)=\mathcal{N}\,\frac{P_{\mathrm{SE}}(\ks)\,A_{\mathrm{sig}}(\ks)}{P_{\mathrm{ME}}(\ks)\,B_{\mathrm{sig}}(\ks)} \]')
add(r'$A_{\mathrm{sig}}$、$B_{\mathrm{sig}}$ は信号窓の SE、ME の \ks 分布（0.02 \unitk 区分）、$P_{\mathrm{SE}}$、$P_{\mathrm{ME}}$ はそれぞれの純度（0.05 \unitk 区分、5 章）。分子と分母はどちらも「本物の Λ と $^4$He の対の数」の推定値になる。偽 Λ の対は $^4$He と相関しないと仮定しており、偽 Λ の対の分を差し引いたことに当たる。')
add(r'\subtopic{Method 6（参考）}')
add(r'ME の純度を SE と ME の両方に掛ける。純度は分子と分母で打ち消すので、信号窓の生の比 $\mathcal{N}A_{\mathrm{sig}}/B_{\mathrm{sig}}$ とほぼ同じになる。偽 Λ の対の寄与が残る代わりに、SE の fit の統計のゆらぎが入らない。Method 5 との差は、SE と ME で純度が違う低\ks だけに出る。')
add(r'\subtopic{規格化}')
add(r'$\mathcal{N}$ は 0.4–0.5 \unitk で $C=1$ になるように決める。Λ–$^4$He の相互作用はこの領域ではほぼ効かないと考える。')
add(r'\subtopic{誤差}')
add(r'\begin{itemize}\setlength{\itemsep}{0.15em}'
    r'\item 各 \ks 区分の誤差：SE・ME の数え上げと純度 fit の統計誤差を伝播したもの。'
    r'\item 区間平均と傾きの誤差：期間ジャックナイフ（23 組）。1 期間を除いた 23 通りの結果 $x_i$ から $\sigma^2=\frac{n-1}{n}\sum_i(x_i-\bar x)^2$（$n=23$）。区間平均は区間内の区分の逆分散重み平均、傾きは 0.5–1.0 \unitk の重み付き直線 fit。'
    r'\item 系統誤差（fit のモデル、規格化区間、高\ks の傾き、$^5_\Lambda$He 混入など）はまだ評価していない。\end{itemize}')

# ------------------------------------------------------------------ 7 y selection
add(r'\nextpart{ysel}{7. $^4$He ラピディティの選択}')
add(r'$^4$He の \yl で分けずに CF を作ると、0.4–0.5 \unitk で規格化しても高\ks で 1 に戻らず、大きく下がる。\yl で二分すると、この傾きはほとんど \yl $>-0.5$ から来ていた。')
fig('fig5_y_split.pdf', r'図5　0–60\%の CF を $^4$He の \yl で二分したもの（左 tight、右 moderate）。青が \ylow 、橙が \yhigh 。塗りつぶしが Method 5、白抜きが Method 6。灰色の帯が規格化区間。')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item 0.5–1.0 \unitk の傾きは、tight で \ylow が $-0.074\pm0.012$、\yhigh が $-0.254\pm0.006$ /\unitk 。\yhigh は 0.1–0.3 \unitk でも 1 を 3–13\% 超え、規格化区間をはさんで大きく傾く。'
    r'\item 閾値を $-0.5$ から $-0.375$ に緩めると低\ks の対は 1.4 倍になるが、高\ks の傾きは $-0.07$ から $-0.11$ に増える。\yl の 0.125 刻みで見ると、CF の形は \yl とともに連続的に変わり、$-0.5$ が特別な境目ではない。'
    r'\item 以上から \ylow を採用した。高\ks の傾きは ME で再現されない長距離の相関（集団運動、運動量保存など）によると考えている。標的側に近い \yl で大きいことは、これと矛盾しない。ただし確かめてはいない。\end{itemize}')

# ------------------------------------------------------------------ 8 final
add(r'\nextpart{final}{8. 最終的な CF}')
fig('fig6_final_cf.pdf', r'図6　Λ–$^4$He の CF（0–60\%、\ylow ）。上が tight、下が moderate。左が 0–1 \unitk 、右が 0–0.3 \unitk の拡大。青が Method 5（標準）、橙が Method 6。誤差は統計誤差。灰色の帯が規格化区間。')
table(['\\ks [\\unitk ]', 'tight M5', 'tight M6', 'moderate M5', 'moderate M6'],
      [['%.2f–%.2f' % (0.02*i, 0.02*(i+1)), cfrow('tight', 'method5', i), cfrow('tight', 'method6', i), cfrow('moderate', 'method5', i), cfrow('moderate', 'method6', i)] for i in range(8)] +
      [['0–0.10 平均', v('tight', 'method5', 'lowk 0-0.10'), v('tight', 'method6', 'lowk 0-0.10'), v('moderate', 'method5', 'lowk 0-0.10'), v('moderate', 'method6', 'lowk 0-0.10')],
       ['0.6–1.0 平均', v('tight', 'method5', 'high 0.60-1.00'), v('tight', 'method6', 'high 0.60-1.00'), v('moderate', 'method5', 'high 0.60-1.00'), v('moderate', 'method6', 'high 0.60-1.00')],
       ['傾き 0.5–1.0', sl('tight', 'method5'), sl('tight', 'method6'), sl('moderate', 'method5'), sl('moderate', 'method6')]],
      'lcccc', size='\\footnotesize\\setlength{\\tabcolsep}{3pt}')
add(r'\figcaption{表3　CF の値（0–60\%、\ylow ）。区分の誤差は統計誤差、平均と傾き（/\unitk ）の誤差は期間ジャックナイフ。tight は moderate の部分集合なので、両者は独立ではない。}')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item 0.02–0.06 \unitk では CF が 1 より 15–18\% 低い（tight Method 5 で 0.85$\pm$0.11、0.82$\pm$0.06）。0.06–0.10 \unitk はほぼ 1。誤差は大きく、形の解釈には系統誤差の評価が要る。'
    r'\item Method 5 は Method 6 より低\ks で 0.007–0.025 低い。SE の純度が ME より低いことの反映である。0.3 \unitk より上では両者の差は 0.005 以下。'
    r'\item 高\ks には約 $-0.07$ /\unitk の傾きが残る。これを 0.1 \unitk まで延ばすと基線は約 1.02 になり、低\ks の CF を約 2\% 低く見せている可能性がある。\end{itemize}')

# ------------------------------------------------------------------ 9 open
add(r'\vspace{4mm}\hypertarget{open}{}\parttitle{9. 残っている課題}')
add(r'\begin{itemize}\setlength{\itemsep}{0.25em}'
    r'\item \textbf{高\ks の基線}：\ylow でも残る傾きの扱い（規格化区間を変える、直線などの基線を掛ける）と、その系統誤差。'
    r'\item \textbf{純度 fit の設定}：Poisson 尤度・閾値付近の背景関数・2 重 Gauss の形の固定を、本番の解析ツールに入れるかどうか。この資料の値はこれらを入れた研究用の fit による。'
    r'\item \textbf{$^5_\Lambda$He の混入}：シミュレーションで、3 体質量の分解能と、tight・moderate に残る混入の量を確かめる。'
    r'\item \textbf{系統誤差全般}：Λ カット（tight と moderate の差）、質量窓、ME の区分、centrality の範囲。'
    r'\item \textbf{理論との比較}：Λ–$^4$He の相互作用のモデル（$^5_\Lambda$He の束縛を含む）から予想される CF との比較。\end{itemize}')
add(r'\subtopic{ファイル}')
add(r'\begin{itemize}\setlength{\itemsep}{0.15em}\small'
    r'\item 設定：\texttt{config/mainconf/main\_auau3p85\_anaFemtoLambda\_4He\_tree\_method6\_*.yaml} と、そこから参照される \texttt{config/cuts}、\texttt{config/maker}、\texttt{config/hist} 以下の YAML。'
    r'\item 対の作成：\texttt{StMaker/common/FemtoLambdaLegacy.\{h,cxx\}}。'
    r'\item 純度と CF：\texttt{rootfile/auau3p85\_anaFemtoLambda\_4He\_tree\_method6/fullstats\_method6\_20261217/purity\_model\_study/}（\texttt{macros/ExtractMassHalfCF.C}、\texttt{fits\_y/}）、集計は \texttt{tools/kfparticle\_summary/method6\_statistics.py}。'
    r'\item この資料：\texttt{share/figure/20261219\_lambda\_he4\_cf\_analysis\_overview/}（\texttt{prepare.py}、\texttt{massfit\_example.C}、\texttt{draw.gp}、\texttt{compose.py}）。詳しい検討は同じ場所の 12 月 18 日の 2 つのレポート。\end{itemize}')

pre = (D/'preamble.raw').read_text()
pre = pre.replace('Lambda-He4 CF at 3.85 GeV: analysis summary', 'Lambda-He4 CF at 3.85 GeV: analysis overview')
pre = pre.replace('Lambda purity fit model and smoothing study, 2026-12-18', 'how the correlation function is derived, 2026-12-19')
pre = pre.replace('2021 P24iy \\quad 2026-12-18', '2021 P24iy \\quad 2026-12-19')
pattern = re.compile(r'[\u3000-\u30ff\u3400-\u9fff\uff00-\uffef]+')
jp = lambda s: pattern.sub(lambda m: r'{\jp ' + m[0] + '}', s)
tex = D/'lambda_he4_cf_analysis_overview_20261219_ja.tex'
tex.write_text(jp(pre).replace('@@CONTENT@@', jp('\n\n'.join(body))))
for _ in range(2):
    subprocess.run(['xelatex', '-interaction=nonstopmode', '-halt-on-error', tex.name], cwd=D, check=True, stdout=open(D/'tex.log', 'w'))
print('REPORT_PASS')
