"""Compose the Japanese report: high-k* behaviour of the Lambda-He4 CF for He4 YLab < -0.5 and > -0.5,
tight and moderate, Method 5 vs Method 6, 0-60% / 0-20% / 20-60% (full statistics, 2026-12-18)."""
import json, re, subprocess
from pathlib import Path
D = Path(__file__).resolve().parent
N = json.loads((D/'numbers_y.json').read_text())
body = []; add = body.append
def fig(name, cap): add(r'\plot{' + name + '}'); add(r'\figcaption{' + cap + '}')
def table(head, rows, spec, size=''):
    add(size + r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}' + spec + r'}\toprule ' + ' & '.join(head) + r' \\ \midrule')
    for r in rows: add(' & '.join(r) + r' \\')
    add(r'\bottomrule\end{tabular*}' + ('\\normalsize' if size else ''))
def n(y, c, g, m, w): return N['%s|%s|%s|%s|%s' % (y, c, g, m, w)]
def v(y, c, g, m, w, d=3):
    x = n(y, c, g, m, w); return ('%.' + str(d) + 'f$\\pm$%.' + str(d) + 'f') % (x['value'], x['jk'])
def sl(y, c, g, m): x = n(y, c, g, m, 'slope 0.50-1.00'); return '%+.3f$\\pm$%.3f' % (x['value'], x['jk'])
def rows(y, c, g, m):
    out = []
    for l in open(D/'data'/('cfy_%s_%s_%s_%s.tsv' % (y, c, g, m))):
        a, b, x, val, e = l.split(); out.append((float(a), float(b), None if val == 'nan' else float(val), None if e == 'nan' else float(e)))
    return out
def cfb(y, c, m, i):
    r = rows(y, c, 'c00_60', m)[i]; return '—' if r[2] is None else '%.3f$\\pm$%.3f' % (r[2], r[3])
def m56(y, c, i):
    a = rows(y, c, 'c00_60', 'method5')[i][2]; b = rows(y, c, 'c00_60', 'method6')[i][2]
    return '—' if a is None or b is None else '%+.3f' % (a-b)
YL = {'lowy': '$y<-0.5$', 'highy': '$y>-0.5$'}
GL = {'c00_60': '0–60\\%', 'c00_20': '0–20\\%', 'c20_60': '20–60\\%'}

add(r'\vspace*{4mm}{\fontsize{20}{28}\selectfont\bfseries 高\ks のCF：$^4$He $Y_{\mathrm{Lab}}<-0.5$と$>-0.5$、tight・moderate、Method 5と6\par}')
add(r'{\color{muted} 3.85 GeV Λ–$^4$He、全統計（23期間）、EP8・混合深度100、規格化0.4–0.5 \unitk 。2026-12-18。11月22日版（EP分割・Centrality別の高\ks CF）の$^4$He $Y_{\mathrm{Lab}}$二分割部分を、今回の解析で作り直したもの。\par}')
add(r'\callout{\textbf{結論}\quad (1) \textbf{$^4$He $y<-0.5$のほうが高\ks で1に近い。}0–60\%のtight（Method 5）で、0.6–1.0 \unitk の平均は$y<-0.5$で' + v('lowy', 'tight', 'c00_60', 'method5', 'high 0.60-1.00') +
    r'、$y>-0.5$で' + v('highy', 'tight', 'c00_60', 'method5', 'high 0.60-1.00') + r'。0.5–1.0 \unitk の傾きは' + sl('lowy', 'tight', 'c00_60', 'method5') + r'と' + sl('highy', 'tight', 'c00_60', 'method5') +
    r' /(\unitk )で、$y>-0.5$は約3.4倍急。ただし$y<-0.5$でも平らではない。moderateも同じ。'
    r'(2) 高\ks ではMethod 5と6の差は0.005以下で、収束のようすは純度の扱いでは変わらない。差が出るのは0.1 \unitk 以下（Method 5のほうが$y<-0.5$で0.02–0.025、$y>-0.5$で0.03–0.06低い）。'
    r'(3) centrality別では、傾きは0–20\%で大きく、20–60\%で小さい。$y<-0.5$の20–60\%は高\ks で1と合う（0.6–1.0 \unitk でtight ' + v('lowy', 'tight', 'c20_60', 'method5', 'high 0.60-1.00') + r'）。'
    r'$y>-0.5$は20–60\%でも0.95まで下がる。'
    r'(4) 値は11月22日版（旧run群、背景差引き前。0.6–1.0 \unitk で$y<-0.5$が0.978、$y>-0.5$が0.910）を再現した。}')
add(r'\subtopic{この資料の条件}')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item 標本：2021 P24iy、従来388 run＋初期81 run（23取得期間）。tightとmoderateのΛカット（Imp5は$^5_\Lambda$He混入のため除外）。'
    r'\item $^4$Heの実験室系ラピディティで二分割：$y<-0.5$と$y>-0.5$（SE・ME両方の$^4$He候補に要求）。MEはEP8・同centrality・PV z 1 cm区分・深度100。'
    r'\item $y>-0.5$の（\ks 、Λ質量、centrality）分布は、全$y$の分布から$y<-0.5$の分布を引いて作った。差の質量射影は、replayで直接埋めた$y>-0.5$の\ks 分布とSE・MEの全bin・全ファイルで一致した（差0）。'
    r'\item CFは信号質量窓（1.107–1.125 GeV/$c^2$）のΛで作り、0.4–0.5 \unitk で1に規格化。\ks binは0.02 \unitk 。'
    r'\item 純度：Λ不変質量をPoisson尤度でfit（信号は2重Gauss、背景は閾値因子×pol2。形は同じ$y$区分のMEから固定）。純度binは0.05 \unitk で、前後1 binの窓でfitする（12月18日の改良版）。'
    r'\item Method 5：SEとMEの純度を別々に掛ける。背景（偽Λ）ペアの相関も除かれる。Method 6：MEの純度をSEとMEの両方に掛ける（純度は純度bin内で打ち消し、信号窓の生CFとほぼ同じ）。'
    r'\item 誤差：点の誤差は統計誤差。窓平均・傾きの誤差は1期間除外の期間ジャックナイフ（23組）。窓平均は窓内のbinの逆分散重み平均、傾きは0.5–1.0 \unitk の重み付き直線fit。\end{itemize}')

add(r'\nextpart{y}{1. $y<-0.5$と$y>-0.5$（0–60\%）}')
fig('figy1_cf_full.pdf', r'図1　0–60\%のCF。左がtight、右がmoderate。青が$^4$He $y<-0.5$、橙が$y>-0.5$。塗りつぶしがMethod 5、白抜きがMethod 6。網掛けが規格化窓。')
table(['', '', '0.5–0.6', '0.6–1.0', '0.6–0.8', '0.8–1.0', '傾き 0.5–1.0'],
      [[c if (y, m) == ('lowy', 'method5') else '', YL[y] + (' M5' if m == 'method5' else ' M6')] + [v(y, c, 'c00_60', m, w) for w in ('high 0.50-0.60', 'high 0.60-1.00', 'high 0.60-0.80', 'high 0.80-1.00')] + [sl(y, c, 'c00_60', m)]
       for c in ('tight', 'moderate') for y in ('lowy', 'highy') for m in ('method5', 'method6')],
      'llccccc', size='\\footnotesize\\setlength{\\tabcolsep}{3pt}')
add(r'\figcaption{表1　高\ks の窓平均CF（窓は\unitk ）と傾き（/\unitk ）。0–60\%。誤差は期間ジャックナイフ。}')
add(r'$y>-0.5$のCFは、規格化窓のすぐ上から直線的に下がり、0.8–1.0 \unitk で約0.885になる。逆に0.1–0.3 \unitk では1を超える（tightで1.03–1.13）。これは規格化窓をはさんだ大きな傾きで、低\ks の値は規格化窓の位置に強く依存する。'
    r'$y<-0.5$でも0.5 \unitk より上で下がるが、傾きは約1/3.4で、0.1–0.3 \unitk はほぼ1。')
add(r'したがって、$y<-0.5$を選ぶと高\ks の基線は大きく改善するが、完全には平らにならない。残る傾き（約$-$0.07 /\unitk ）は、0.4–0.5 \unitk で規格化した低\ks のCFを約2\%低く見せる可能性がある（傾きを0.1 \unitk まで延ばした基線は約1.02）。')

add(r'\nextpart{m56}{2. Method 5とMethod 6の違い}')
fig('figy3_m5_minus_m6.pdf', r'図2　CF(Method 5) $-$ CF(Method 6)（0–60\%）。青が$y<-0.5$、橙が$y>-0.5$。')
add(r'0.3 \unitk より上では、Method 5と6の差は$\pm$0.005以内で、0.5–1.0 \unitk の平均の差は$y<-0.5$のtightで' + '%+.4f' % n('lowy', 'tight', 'c00_60', 'method5', 'm5-m6 high 0.50-1.00')['value'] +
    r'、$y>-0.5$のtightで' + '%+.4f' % n('highy', 'tight', 'c00_60', 'method5', 'm5-m6 high 0.50-1.00')['value'] + r'。高\ks の形と傾きは純度の扱いでは変わらない。')
add(r'0.1 \unitk 以下ではMethod 5のほうが低い。SEの純度がMEより低い（背景（偽Λ）ペアが$^4$Heと正に相関する）ためで、$y>-0.5$（特にmoderate）で差が大きい。0.1–0.2 \unitk では$y>-0.5$でMethod 5がわずかに高い。')
fig('figy2_cf_low.pdf', r'図3　図1の0–0.3 \unitk 部分。')
table(['\\ks [\\unitk ]', '$y<-0.5$ M5', 'M6', 'M5$-$M6', '$y>-0.5$ M5', 'M6', 'M5$-$M6'],
      [['%.2f–%.2f' % (0.02*i, 0.02*(i+1)), cfb('lowy', 'tight', 'method5', i), cfb('lowy', 'tight', 'method6', i), m56('lowy', 'tight', i),
        cfb('highy', 'tight', 'method5', i), cfb('highy', 'tight', 'method6', i), m56('highy', 'tight', i)] for i in range(8)] +
      [['0–0.10平均', v('lowy', 'tight', 'c00_60', 'method5', 'lowk 0-0.10'), v('lowy', 'tight', 'c00_60', 'method6', 'lowk 0-0.10'), '', v('highy', 'tight', 'c00_60', 'method5', 'lowk 0-0.10'), v('highy', 'tight', 'c00_60', 'method6', 'lowk 0-0.10'), '']],
      'lcccccc', size='\\footnotesize\\setlength{\\tabcolsep}{2.5pt}')
add(r'\figcaption{表2　tightの低\ks のCF（0–60\%）。binの誤差は統計誤差、0–0.10平均の誤差は期間ジャックナイフ。Method 5と6は同じペアから作るので強く相関し、差の誤差は各誤差より小さい。}')
table(['\\ks [\\unitk ]', '$y<-0.5$ M5', 'M6', 'M5$-$M6', '$y>-0.5$ M5', 'M6', 'M5$-$M6'],
      [['%.2f–%.2f' % (0.02*i, 0.02*(i+1)), cfb('lowy', 'moderate', 'method5', i), cfb('lowy', 'moderate', 'method6', i), m56('lowy', 'moderate', i),
        cfb('highy', 'moderate', 'method5', i), cfb('highy', 'moderate', 'method6', i), m56('highy', 'moderate', i)] for i in range(8)] +
      [['0–0.10平均', v('lowy', 'moderate', 'c00_60', 'method5', 'lowk 0-0.10'), v('lowy', 'moderate', 'c00_60', 'method6', 'lowk 0-0.10'), '', v('highy', 'moderate', 'c00_60', 'method5', 'lowk 0-0.10'), v('highy', 'moderate', 'c00_60', 'method6', 'lowk 0-0.10'), '']],
      'lcccccc', size='\\footnotesize\\setlength{\\tabcolsep}{2.5pt}')
add(r'\figcaption{表3　表2と同じ、moderate。}')

add(r'\nextpart{cent}{3. Centrality別（0–20\%と20–60\%）}')
fig('figy4_cf_centrality.pdf', r'図4　centrality別のCF。上段tight、下段moderate。左が0–20\%、右が20–60\%。青が$y<-0.5$、橙が$y>-0.5$。塗りつぶしがMethod 5、白抜きがMethod 6。')
table(['', '', '', '0.5–0.6', '0.6–1.0', '0.8–1.0', '傾き 0.5–1.0'],
      [[c if (y, g) == ('lowy', 'c00_20') else '', YL[y] if g == 'c00_20' else '', GL[g]] + [v(y, c, g, 'method5', w) for w in ('high 0.50-0.60', 'high 0.60-1.00', 'high 0.80-1.00')] + [sl(y, c, g, 'method5')]
       for c in ('tight', 'moderate') for y in ('lowy', 'highy') for g in ('c00_20', 'c20_60')],
      'lllcccc', size='\\footnotesize\\setlength{\\tabcolsep}{3pt}')
add(r'\figcaption{表4　centrality別の高\ks の窓平均CFと傾き（Method 5。Method 6との差は高\ks で0.005以下）。誤差は期間ジャックナイフ。}')
add(r'0–20\%はペアが多く、0–60\%とほぼ同じ形になる。$y<-0.5$の0–20\%は0.6–1.0 \unitk で' + v('lowy', 'tight', 'c00_20', 'method5', 'high 0.60-1.00') + r'（tight）、傾き' + sl('lowy', 'tight', 'c00_20', 'method5') + r'。'
    r'20–60\%では、$y<-0.5$は' + v('lowy', 'tight', 'c20_60', 'method5', 'high 0.60-1.00') + r'で1と合い、傾きも' + sl('lowy', 'tight', 'c20_60', 'method5') + r'と0と合う。ただし誤差は0–20\%の約4–5倍あり、0–20\%と同じ傾きも否定できない。'
    r'$y>-0.5$は20–60\%でも' + v('highy', 'tight', 'c20_60', 'method5', 'high 0.60-1.00') + r'で、傾き' + sl('highy', 'tight', 'c20_60', 'method5') + r'は0から9$\sigma$離れる（0–20\%の約半分）。')

add(r'\nextpart{summary}{4. まとめ}')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item $^4$He $y<-0.5$を選ぶと、高\ks の傾きは$y>-0.5$の約1/3.4になり、0.6–1.0 \unitk の平均は0.91から0.977に近づく。tight・moderateで同じ。'
    r'\item それでも$y<-0.5$・0–20\%には約$-$0.07 /\unitk の傾きが残る。20–60\%は誤差の範囲で平ら。'
    r'\item 高\ks ではMethod 5と6の差は0.005以下。純度の扱いが効くのは0.1 \unitk 以下で、Method 5のほうが0.02–0.06低い。'
    r'\item 高\ks の傾きは、ME（混合）で再現されない長距離の相関（集団運動、運動量保存など）による可能性がある。$y>-0.5$で大きく、中心衝突で大きいことはこれと矛盾しない。'
    r'\item 低\ks の結論には、この基線の扱い（規格化窓の選択、または直線などの基線を掛ける）が系統誤差として入る。$y<-0.5$・0–20\%では、0.1 \unitk 付近で約2\%。\end{itemize}')
add(r'元の数値は\texttt{numbers\_y.json}と\texttt{data/cfy\_*}。$y>-0.5$の入力は\texttt{purity\_model\_study/macros/MakeHighYMethod6Input.C}、fitは\texttt{purity\_model\_study/fits\_y/}（\texttt{highy/run\_fits.sh}）。集計は\texttt{collect\_y.py}、作図は\texttt{draw\_y.gp}。')

pre = (D/'preamble.raw').read_text().replace('Lambda-He4 CF at 3.85 GeV: analysis summary', 'Lambda-He4 high-k CF, He4 y split, tight and moderate')
pattern = re.compile(r'[\u3000-\u30ff\u3400-\u9fff\uff00-\uffef]+')
jp = lambda s: pattern.sub(lambda m: r'{\jp ' + m[0] + '}', s)
tex = D/'lambda_he4_highk_tight_moderate_20261218_ja.tex'
tex.write_text(jp(pre).replace('@@CONTENT@@', jp('\n\n'.join(body))))
for _ in range(2):
    subprocess.run(['xelatex', '-interaction=nonstopmode', '-halt-on-error', tex.name], cwd=D, check=True, stdout=open(D/'tex.log', 'w'))
print('REPORT_PASS')
