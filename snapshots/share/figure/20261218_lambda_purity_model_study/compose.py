"""Compose the Japanese report of the 2026-12-18 purity fit-model / smoothing study."""
import json, math, re, subprocess
from pathlib import Path
D = Path(__file__).resolve().parent
N = json.loads((D/'numbers.json').read_text())
LK = json.loads((D/'lowk.json').read_text())
PMS = Path('/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/auau3p85_anaFemtoLambda_4He_tree_method6/fullstats_method6_20261217/purity_model_study')
JK = {v: json.loads((PMS/('jackknife_%s.json' % v)).read_text()) for v in ('fx_h1', 'Cfx_h1')}
CEN = {v: json.loads((PMS/('central_%s.json' % v)).read_text()) for v in ('fx_h1', 'Cfx_h1')}
N2 = json.loads((D/'numbers2.json').read_text())
body = []; add = body.append
def pm(v, e, n=3): return '—' if v is None or e is None else ('%+.' + str(n) + 'f$\\pm$%.' + str(n) + 'f') % (v, e)
def sig(v, e): return '' if not e else '（%+.1f$\\sigma$）' % (v/e)
def delta(c, i, key): return N['delta']['%s|%s' % (c, i)][key]
def pur(v, c, i): x = N['%s|%s' % (v, c)]; return '%.1f$\\pm$%.1f' % (100*x['purSE'][i], 100*x['purSEerr'][i])
def cferr(v, c, i): return '%.3f' % N['%s|%s' % (v, c)]['cferr'][i]
def chi(v, c, s): return '%.0f' % N['%s|%s' % (v, c)]['chi2ndf' + s] if N['%s|%s' % (v, c)]['chi2ndf' + s] >= 20 else '%.1f' % N['%s|%s' % (v, c)]['chi2ndf' + s]
def fig(name, cap): add(r'\plot{' + name + '}'); add(r'\figcaption{' + cap + '}')
def table(head, rows, spec, size=''):
    add(size + r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}' + spec + r'}\toprule ' + ' & '.join(head) + r' \\ \midrule')
    for r in rows: add(' & '.join(r) + r' \\')
    add(r'\bottomrule\end{tabular*}' + ('\\normalsize' if size else ''))
sb = N['sideband']
d = lambda i, k: delta('imp5', i, k)
add(r'\vspace*{4mm}{\fontsize{20}{28}\selectfont\bfseries Λ純度fitの信号モデルとスムージング幅の検証\par}')
add(r'{\color{muted} 3.85 GeV Λ–$^4$He、全統計（23期間）、EP8、0–60\%、$^4$He \ylow 。tight・moderate・Imp5。2026-12-18。\par}')
add(r'\callout{\textbf{結論}\quad (1) SEとMEで純度が違う主因は、背景（偽Λ）ペアが低\ks で$^4$Heと相関していること。centralityの構成はSEとMEで同じ。'
    r'(2) 信号モデルを形固定の2重Gaussにするとfitの質は大きく改善するが、条件差はほとんど変わらない。'
    r'(3) スムージング窓を前後2 binから1 binにすると、誤差をほぼ増やさずに最低binの薄まりが減り、Imp5$-$tightの差が縮む。窓なしは誤差が増え、fitが不安定。'
    r'(4) 改善版（形固定2重Gauss・前後1 bin）のMethod 5では、Imp5$-$tightは0.04–0.06 \unitk の1 bin（' + pm(*d(2, 'm5fx')) + sig(*d(2, 'm5fx')) + r'）を除き1.5$\sigma$以内。'
    r'(5) 現行の$\chi^2$ fitは0 countのbinを落としており、0–60\%でもtightとmoderateのSE（閾値付近）で起きている。Poisson尤度fitにすると、tightの最低binの純度が最大1.7ポイント下がるが、CFの変化は統計誤差より十分小さく、条件差の結論は変わらない。'
    r'(6) Imp5のCFが1に近いのは、Λピーク下半分に入る増大成分（$^5_\Lambda$He $\to$ $^4$He$\,p\,\pi^-$が候補。3体の不変質量では$Q=-3.1$ MeV付近にImp5で約3$\sigma$の超過）がtightと同じ減少を打ち消しているため。ピーク上半分だけでは、Imp5は0–0.05 \unitk で0.80$\pm$0.06とtightに一致する。}')
add(r'\subtopic{調べたこと}')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item SEとMEのペアのcentrality構成（event重みの違いの有無）。'
    r'\item 質量分布の信号モデル：Gauss 1つ（現行）、2重Gauss（幅自由）、2重Gauss（形をMEで固定）。背景はどれもpol2、fit範囲1.08–1.15 GeV/$c^2$。'
    r'\item Method 5のスムージング窓：前後2 bin（現行、窓幅0.25 \unitk ）、前後1 bin（0.15 \unitk ）、なし（0.05 \unitk ）。'
    r'\item それぞれでSE・ME純度、Method 5のCF、3条件の差（期間ジャックナイフ23組）を比較。Method 6とサイドバンド差し引きも並べた。\end{itemize}')
add(r'fitは研究用にコピーしたマクロで行い、元のツールは変えていない。現行設定では本番出力の背景推定を完全に再現する（差 0.0）。')
# ---- section 1
add(r'\nextpart{model}{1. 信号モデル：Gauss 1つは裾を表せない}')
fig('fig1_mass_fit.pdf', r'図1　MEの質量分布（0–60\%、\ks $<$1 \unitk ）とfit。左は分布（対数）、右はpull。赤は現行のGauss＋pol2、緑は2重Gauss＋pol2。')
add(r'Gauss 1つではピークの裾が合わず、$\chi^2$の大部分がピーク領域から来る（tightで全体の約95\%）。2重Gaussでピーク領域の$\chi^2$は約1/20になる。残りは1.08–1.09 GeV/$c^2$の閾値付近で背景が急に立ち上がる部分で、pol2では追えない。')
add(r'幅を自由にした2重Gaussは、統計の少ないSEのfitで広い成分が背景と区別できなくなり、Imp5の0–0.05 \unitk でSE純度が約75\%に跳ねるなど不安定だった。そこで各条件のMEで形（狭いGaussの幅$\sigma_1$、広いGaussの幅$\sigma_2$、振幅比）を決めて固定し、SEとMEのfitでは振幅・平均・背景だけを動かした。')
sh = {l.split()[0]: dict(x.split('=') for x in l.split()[1:] if '=' in x) for l in N['shape'].strip().splitlines()}
table(['条件', r'$\sigma_1$ [MeV/$c^2$]', r'$\sigma_2$ [MeV/$c^2$]', '振幅比'], [[c, '%.3f' % (1000*float(sh[c]['s1'])), '%.3f' % (1000*float(sh[c]['s2'])), '%.3f' % float(sh[c]['ratio'])] for c in ('tight', 'moderate', 'imp5')], 'lccc')
add(r'\figcaption{表1　MEから決めた2重Gaussの形（0–60\%、全\ks ）。}')
table(['$\\chi^2$/ndf（中央値、\\ks $<$0.5）', 'Gauss・±2（現行）', '固定2重Gauss・±2', '固定2重Gauss・±1'],
      [[c + ' ' + s, chi('h2', c, s), chi('fx_h2', c, s), chi('fx_h1', c, s)] for c in ('tight', 'imp5') for s in ('SE', 'ME')], 'lccc')
add(r'\figcaption{表2　純度binごとのfitの$\chi^2$/ndf。MEは統計が非常に多いため値が大きい。}')
# ---- section 2
add(r'\nextpart{cent}{2. event重み：centralityの構成はSEとMEで同じ}')
fig('fig2_centrality.pdf', r'図2　左：信号窓のペアのcentrality bin別の割合（\ks $<$0.1 \unitk ）。右：サイドバンド（1.080–1.100、1.132–1.150 GeV/$c^2$）と信号窓のペア数の比。')
add(r'信号窓のペアのcentrality構成は、SEとMEでbinごとに0.005以内で一致する（低\ks と規格化領域の両方）。SEとMEで純度が違うのはcentralityの重みの違いではない。')
add(r'一方、Imp5の低\ks では、どのcentrality binでもサイドバンド/信号窓の比がSEで高い（最中心binで0.640対0.577）。SEの低\ks には背景ペアが余分に入っており、背景ペアと$^4$Heの相関を示す。規格化領域（0.4–0.5 \unitk ）ではSEとMEの比はほぼ同じ。')
fig('fig7_sideband.pdf', r'図3　Imp5のΛ質量サイドバンドのCF（期間ジャックナイフ誤差）。背景ペアは低\ks で強く$^4$Heと相関し、特に低質量側（閾値寄り）で大きい。')
# ---- section 3
add(r'\nextpart{purity}{3. SE・ME純度とスムージング幅}')
fig('fig3_purity_models.pdf', r'図4　SE（点）とME（線）の純度。赤：現行（Gauss・±2）、紫：固定2重Gauss・±2、緑：固定2重Gauss・±1。右はSE$-$ME。')
add(r'固定2重GaussではSEとMEの純度がそろって約1ポイント上がり、SE$-$MEはほとんど変わらない。窓を±1にすると、最低binのSE純度が下がる（Imp5で' + pur('fx_h2', 'imp5', 0) + r'\% → ' + pur('fx_h1', 'imp5', 0) + r'\%）。±2の窓では0–0.05 \unitk の値が0–0.15 \unitk の平均で決まり、ペアの多い高\ks 側に引っ張られていたためである。')
fig('fig4_smoothing.pdf', r'図5　左：Imp5のSE純度の窓幅依存（固定2重Gauss）。右：Imp5のMethod 5 CFの統計誤差（対数）。')
table(['Imp5', '0–0.05 SE純度 [\\%]', 'CF誤差 0.00–0.02', '0.02–0.04', '0.04–0.06'],
      [[lab, pur(v, 'imp5', 0), cferr(v, 'imp5', 0), cferr(v, 'imp5', 1), cferr(v, 'imp5', 2)] for lab, v in
       (('Gauss・±2（現行）', 'h2'), ('Gauss・±1', 'h1'), ('Gauss・なし', 'h0'), ('固定2重Gauss・±2', 'fx_h2'), ('固定2重Gauss・±1', 'fx_h1'), ('固定2重Gauss・なし', 'fx_h0'))], 'lcccc')
add(r'\figcaption{表3　窓幅とモデルごとのImp5のSE純度とCFの統計誤差。}')
add(r'CFの誤差はペア数でほぼ決まるため、窓を±1にしても誤差はほとんど変わらない（0.04–0.06 \unitk で' + cferr('h2', 'imp5', 2) + ' → ' + cferr('fx_h1', 'imp5', 2) + r'）。窓なしでは誤差が1.2–1.5倍になり、Gauss 1つではSE純度が' + pur('h0', 'imp5', 0) + r'\%と不安定になる。前後1 binと形固定の組み合わせが、誤差と偏りの釣り合いがよい。')
# ---- section 4
add(r'\nextpart{cf}{4. CFと3条件の差}')
fig('fig5_cf.pdf', r'図6　Method 5のCF（0–60\%）。左は現行、右は改善版（固定2重Gauss・±1）。')
fig('fig6_delta.pdf', r'図7　tightとの差（期間ジャックナイフ誤差）。灰：Method 6、赤：Method 5現行、緑：Method 5改善版、紫：サイドバンド差し引き。')
rows = []
for i, lab in ((1, '0.02–0.04'), (2, '0.04–0.06'), (3, '0.06–0.08'), (4, '0.08–0.10'), (5, '0.10–0.12'), ('int', '0–0.3 積分')):
    sbk = {1: '0.02-0.04', 2: '0.04-0.06', 3: '0.06-0.08', 4: '0.08-0.10', 5: '0.10-0.12', 'int': 'int'}[i]
    rows.append([lab] + [pm(*d(i, k), n=3) + sig(*d(i, k)) for k in ('m6', 'm5h2', 'm5fx')] + [pm(*sb[sbk], n=3)])
table(['\\ks [\\unitk ]', 'Method 6', 'Method 5 現行', 'Method 5 改善版', 'サイドバンド'], rows, '@{}lcccc@{}', size='\\footnotesize\\setlength{\\tabcolsep}{2pt}')
add(r'\figcaption{表4　Imp5$-$tight（0–60\%）。誤差は期間ジャックナイフ。}')
add(r'改善版のMethod 5では、Imp5$-$tightは0.04–0.06 \unitk を除き1.5$\sigma$以内、積分は' + pm(*d('int', 'm5fx')) + r'。moderate$-$tightは全binで1.5$\sigma$以内。0.04–0.06 \unitk の差はサイドバンド差し引きでも' + pm(*sb['0.04-0.06']) + r'が残る。15 binのうち1 binが約3$\sigma$なので統計的なゆらぎの可能性もあり、Λ選択による物理的な違い（運動学や二次Λの混入）か、背景相関の残りかは区別できていない。')
add(r'Method 6は純度がSE・MEで打ち消し合うため、fitを変えても値は変わらず、背景ペアの相関がそのまま残る（0.04–0.06 \unitk で' + pm(*d(2, 'm6')) + r'）。')
# ---- section 5: low-k* mass fits, zero-count bins
lk = lambda v, c, m, k, g='c00_60': LK['%s|%s|%s|%s|%d' % (v, c, g, m, k)]
pp = lambda x: '%.2f$\\pm$%.2f' % (100*x['pur'], 100*x['purerr'])
add(r'\nextpart{lowk}{5. 低\ks の質量fit：0 count binの扱い}')
add(r'Method 5の純度fitは、ROOTの\texttt{TH1::Fit}をオプション\texttt{"SQNR0"}で呼んでいる。これはNeymanの$\chi^2$（各binの誤差を$\sqrt{n}$とする）で、\textbf{0 countのbinはfitから除かれる}。'
    r'統計の少ないbinでは、下にゆらいだbinほど重みが大きくなり、0のbinは無視されるため、背景の推定が偏りうる。'
    r'そこで低\ks （純度bin 0–0.05と0.05–0.10 \unitk ）のfitをすべて図にし、binごとのPoisson尤度（オプション\texttt{L}、0のbinも使う）でfitし直して比べた。')
add(r'尤度fitをそのまま走らせると、多くのbinでMINUITが収束しなかった（status 4）。原因はpol2を生の$x$（$\approx$1.1）で書いているため係数同士の相関がほぼ$\pm$1になることで、'
    r'pol2を$(x-m_\Lambda)$で書き直すと全fitが収束した。結果の係数と共分散は線形変換で元のpol2に戻しており、後段の背景積分はそのまま使う。')
fig('fig8_lowk_tight.pdf', r'図8　tight、0–60\%、改善版Method 5（固定2重Gauss・±1）。上段は\ks 0–0.05、下段は0.05–0.10 \unitk 、左がSE、右がME。赤が$\chi^2$ fit（現行のfit方法）、青がPoisson尤度fit、破線は背景（pol2）。橙の三角は0 countのbin（対数軸のため下端に表示）。下の小パネルはfit関数に対するpull。')
fig('fig9_lowk_moderate.pdf', r'図9　moderate。図8と同じ形式。')
fig('fig10_lowk_imp5.pdf', r'図10　Imp5。図8と同じ形式。')
rows = []
for c in ('tight', 'moderate', 'imp5'):
    for m in ('SE', 'ME'):
        for k in (0, 1):
            a, kk, b = lk('fx_h1', c, m, k), lk('Kfx_h1', c, m, k), lk('Cfx_h1', c, m, k)
            rows.append(['%s %s %s' % (c, m, ('0–0.05', '0.05–0.10')[k]), '%d' % a['ntot'], '%d' % a['nmin'], '%d' % a['nzero'],
                         '%d / %d' % (a['ndf'], b['ndf']), pp(a), pp(kk), pp(b)])
table(['0–60\\%、改善版', 'N', '最小', '0のbin', 'ndf $\\chi^2$/尤度', '純度 $\\chi^2$（現行）', '$\\chi^2$（中心化pol2）', '純度 Poisson尤度'], rows,
      '@{}lrrrcccc@{}', size='\\footnotesize\\setlength{\\tabcolsep}{2pt}')
add(r'\figcaption{表5　低\ks のfit（0–60\%、改善版）。Nとbin数はfit範囲1.08–1.15 GeV/$c^2$（70 bin）。ndfの差がfitから落ちた0のbinの数。純度の単位は\%。}')
t0, t1 = lk('fx_h1', 'tight', 'SE', 0), lk('Cfx_h1', 'tight', 'SE', 0)
add(r'\textbf{0 countのbinは実際に落ちている。}0–60\%でも、tightのSEでは0–0.05 \unitk のfitで' + '%d' % t0['nzero'] + r' bin、0.05–0.10 \unitk で' + '%d' % lk('fx_h1', 'tight', 'SE', 1)['nzero'] +
    r' bin、moderateで1 binが0で、$\chi^2$ fitのndfがその分減っている。0のbinは1つを除き1.08–1.095 GeV/$c^2$の閾値付近にある（図8）。Imp5とMEには0のbinはない。')
add(r'\textbf{影響は純度で最大1.7ポイント。}tightのSE、0–0.05 \unitk の純度は、$\chi^2$ fitで' + pp(t0) + r'\%、Poisson尤度で' + pp(t1) +
    r'\%。そのうち約0.4ポイントは元の$\chi^2$ fitが最小値まで収束していなかった分（pol2を中心化して同じ$\chi^2$ fitをすると' + pp(lk('Kfx_h1', 'tight', 'SE', 0)) + r'\%）で、残りがNeyman $\chi^2$の偏り。'
    r'統計の多いImp5とMEでは差は0.4ポイント以下で、誤差の範囲内。')
add(r'元の生係数pol2の$\chi^2$ fitは、status 0（成功）でも最小値に届いていないことがある（tightの全160 fitのうち62で、中心化pol2の方が$\chi^2$が小さい）。'
    r'また最小値が一致する場合でも、生係数の共分散から出す背景の誤差が過小になり、純度の誤差は本来の1/1.3–1/2に小さく出ていた（表5の左の2列の誤差の違い）。CFの誤差はペア数でほぼ決まるので、CFの誤差への影響は小さい。')
fig('fig11_lowk_current.pdf', r'図11　現行のMethod 5（Gauss 1つ・±2）でのSEのfit（0–60\%）。tightの0–0.05 \unitk では$\chi^2$ fitの背景が閾値で負になっている。')
rows = []
for g in ('c00_60', 'c00_10', 'c10_20', 'c20_60'):
    r = ['%d–%d\\%%' % (int(g[1:3]), int(g[4:6]))]
    for c in ('tight', 'moderate', 'imp5'):
        r.append('%d / %d' % (lk('fx_h1', c, 'SE', 0, g)['nzero'], lk('fx_h1', c, 'SE', 1, g)['nzero']))
    rows.append(r + ['%.1f / %.1f' % (100*lk('fx_h1', 'tight', 'SE', 0, g)['pur'], 100*lk('Cfx_h1', 'tight', 'SE', 0, g)['pur'])])
table(['centrality', 'tight', 'moderate', 'Imp5', 'tight 0–0.05 純度 $\\chi^2$/尤度'], rows, 'lcccc')
add(r'\figcaption{表6　SEのfit範囲で0 countのbinの数（0–0.05 / 0.05–0.10 \unitk 、改善版）と、tightの最低binの純度[\%]。}')
add(r'centrality別に分けると統計がさらに減り、0のbinが急に増える（tightの20–60\%では70 binのうち42 bin）。'
    r'このとき$\chi^2$ fitは0のbinを無視して残りの1–2 countのbinに背景を合わせるので、背景を大きく見積もり純度を大きく下げる（図12）。0–60\%とは偏りの向きが逆になる点に注意。図17は0–60\%だけを使うが、centrality別の結果を使う場合は尤度fitが必須。')
fig('fig12_lowk_c20_60.pdf', r'図12　最も統計の少ない20–60\%のSE（改善版）。tightとmoderateでは$\chi^2$ fit（赤）の背景がデータより明らかに高い。')
rows = []
for i, lab in ((0, '0.00–0.02'), (1, '0.02–0.04'), (2, '0.04–0.06'), (3, '0.06–0.08'), (4, '0.08–0.10'), (15, '0–0.3 積分')):
    r = [lab]
    for v in ('fx_h1', 'Cfx_h1'):
        t = CEN[v]['tight|all']['method5']
        r.append('%.3f$\\pm$%.3f' % (t[0][i], t[1][i]))
    for v in ('fx_h1', 'Cfx_h1'):
        d0, e = JK[v]['method5|imp5|%d' % i]
        r.append(pm(d0, e) + sig(d0, e))
    rows.append(r)
table(['\\ks [\\unitk ]', 'tight $\\chi^2$', 'tight 尤度', 'Imp5$-$tight $\\chi^2$', 'Imp5$-$tight 尤度'], rows, '@{}lcccc@{}', size='\\footnotesize\\setlength{\\tabcolsep}{2pt}')
add(r'\figcaption{表7　改善版Method 5のCF（0–60\%）を$\chi^2$ fitとPoisson尤度fitで比べたもの。差の誤差は期間ジャックナイフ（尤度fitも23期間すべてでやり直した）。尤度fitでは、tightのSE 0.05–0.10 \unitk のfitが3つのジャックナイフ標本（P00、P10、P11を除いたもの）で誤差行列を出せなかった。最小値には全ての最小化手法で同じ値に収束しており、閾値でpol2が0を横切るところで尤度に折れ目があるためである。この3標本は0.04–0.10 \unitk と積分の誤差計算から除き、残り20標本で分散を$(N-1)/n\sum$（$N=23$、$n=20$）として求めた。}')
dl = JK['Cfx_h1']['method5|imp5|2']
add(r'CFへの影響は小さい。尤度fitではCFが全条件で少し下がる（tightで0–0.02 \unitk が$-$0.017、0.04–0.06 \unitk が$-$0.006、積分が$-$0.001）が、低\ks のCFの統計誤差（0.04–0.31）に比べて十分小さい。Imp5$-$tightの0.04–0.06 \unitk の差は尤度fitで' + pm(*dl) + sig(*dl) + r'となり、結論は変わらない。')
# ---- section 6: threshold background
th = {l.split()[0]: dict(x.split('=') for x in l.split()[1:]) for l in N2['thrparams'].strip().splitlines()}
add(r'\nextpart{thr}{6. 閾値付近の背景関数}')
add(r'pol2の背景は、$p\pi^-$の閾値$m_{\rm th}=m_p+m_\pi=1.0778$ GeV/$c^2$の近くで急に立ち上がる形を表せず、統計の少ないSEでは負になることがあった（5章）。'
    r'そこで背景を$B(x)=T(x)\,[b_0+b_1(x-m_\Lambda)+b_2(x-m_\Lambda)^2]$、$T(x)=1-\exp\{-[(x-m_{\rm th})/c]^a\}$とした。'
    r'$T$は閾値のすぐ上で$[(x-m_{\rm th})/c]^a$のように立ち上がり、$x-m_{\rm th}\gg c$では1に飽和する。'
    r'$c$と$a$は信号の形と同時に統計の多いMEで決めて固定した。$B$は$b_0$–$b_2$について線形なので、背景の積分と誤差はこれまでと同じ式で出せる（基底関数の積分だけ数値で行う。Pythonでの独立計算と一致）。fitはPoisson尤度。')
table(['条件', '$a$', '$c$ [GeV/$c^2$]', r'$\sigma_1$ [MeV]', r'$\sigma_2$ [MeV]', '振幅比'],
      [[c, th[c]['a'], th[c]['c'], '%.3f' % (1000*float(th[c]['s1'])), '%.3f' % (1000*float(th[c]['s2'])), th[c]['ratio']] for c in ('tight', 'moderate', 'imp5')], 'lccccc')
add(r'\figcaption{表8　MEで決めた閾値因子と信号の形（0–60\%、全\ks ）。Imp5のMEのfitはMINUITがstatus 4だが、$c$と$b$係数が縮退しているためで、形$T(x)$は決まっている。}')
fig('fig13_threshold_bg.pdf', r'図13　MEの質量分布に対するpull。赤がpol2、緑が閾値因子×pol2。信号はどちらも2重Gauss。')
add(r'1.08–1.095 GeV/$c^2$の$\chi^2$は、tightで21195→5514、moderateで23805→2366、Imp5で54804→29455と下がった。純度binごとのfitの$\chi^2$/ndf（中央値）はSEで3.5→3.1、MEで396→338（tight）。'
    r'SEの低\ks で閾値の背景が負になることはなくなり、誤差行列が出せないジャックナイフ標本（tight SE 0.05–0.10）は3つから1つに減った。純度の変化は0.8ポイント以下、CFの変化は0.011以下で、Imp5$-$tightは0.04–0.06 \unitk で' + pm(*N2['jkT']['method5|imp5|2']) + sig(*N2['jkT']['method5|imp5|2']) + r'。')
# ---- section 7: signal yields
Y = N2['yields']
add(r'\nextpart{yield}{7. 低\ks の信号Λの数}')
add(r'SEの質量fit（Poisson尤度、閾値背景、固定2重Gauss）で、背景を除いた信号の数を\ks の範囲ごとに数えた。centralityの選択はしていない（cent9 bin 0–8）。'
    r'ただしこの入力では60–80\%のペアはほとんど無く（0–60\%との差は1対以下）、実質的に0–60\%と同じである。')
rows = []
for lab, kk in (('0–0.05', '0-0.05'), ('0–0.10', '0-0.10'), ('0–0.20', '0-0.20')):
    for c in ('tight', 'moderate', 'imp5'):
        x = Y['%s|%s|c00_80|SE' % (c, kk)]
        rows.append([lab if c == 'tight' else '', c, '%.0f$\\pm$%.0f' % (x['Sg'], x['Sge']), '%.0f$\\pm$%.0f' % (x['Sw'], x['Swe']), '%.0f' % x['B'], '%d' % x['N'], '%.1f' % (100*x['P']),
                     '%.2f' % (x['Sg']/Y['tight|%s|c00_80|SE' % kk]['Sg'])])
table(['\\ks [\\unitk ]', '条件', '信号（2重Gaussの積分）', '信号窓 $N-B$', '窓の背景$B$', '窓の全数$N$', '純度[\\%]', '対tight'], rows, '@{}llcccccc@{}', size='\\footnotesize\\setlength{\\tabcolsep}{3pt}')
add(r'\figcaption{表9　SEのΛ–$^4$Heペアのうち、信号Λを含むものの数（全centrality）。信号窓は1.107–1.125 GeV/$c^2$。誤差はfitの統計誤差。}')
add(r'Imp5の信号Λはどの\ks 範囲でもtightの約2.0倍、moderateは約1.3倍ある。統計はImp5が一番多いが、増えた分と同じくらい背景も増え、純度は51–64\%に下がる。')
# ---- section 8: why imp5 CF ~ 1
C = N2['comp']; Hh = N2['half']; RG = N2['regions']
cx = lambda nm, lab: '%.3f$\\pm$%.3f' % (C['%s|%s' % (nm, lab)]['cf'], C['%s|%s' % (nm, lab)]['err'])
add(r'\nextpart{imp5}{8. Imp5のCFはなぜ1に近く見えるか}')
add(r'カットはtight $\subset$ moderate $\subset$ Imp5の関係にある（Imp5は娘のDCAがp 0.7・$\pi$ 1.0 cmと緩く、崩壊長有意度のカットがない。tightは1.0・2.5 cmと$L/\Delta L>10$）。'
    r'そこでImp5の信号ペア数からtightの分を引き、「Imp5にだけ入るΛ」のCFを求めた（$C_x=(S_{\rm Imp5}-S_{\rm tight})/(E_{\rm Imp5}-E_{\rm tight})$、$S$はMethod 5のSE信号ペア数、$E$は規格化したMEの信号ペア数）。')
table(['\\ks [\\unitk ]', 'tight', 'Imp5', 'Imp5$\\setminus$tight', 'Imp5$\\setminus$moderate'],
      [[l.replace('-', '–'), cx('tight', l), cx('imp5', l), cx('imp5\\tight', l), cx('imp5\\moderate', l)] for l in ('0.00-0.04', '0.04-0.06', '0.06-0.08', '0.08-0.10', '0.10-0.20')], 'lcccc')
add(r'\figcaption{表10　Method 5のCF（0–60\%、Poisson尤度・中心化pol2）。誤差は期間ジャックナイフ。}')
add(r'Imp5にだけ入るΛは、0.04–0.08 \unitk で\textbf{CFが1より大きい}（Imp5$\setminus$moderateで0.04–0.06 \unitk が' + cx('imp5\\moderate', '0.04-0.06') + r'）。'
    r'Imp5全体のCFが1に近いのは、tightと同じ減少（CF $\approx$ 0.82）と、追加されたΛの増大が打ち消し合っているためで、Imp5のΛ全体が無相関なわけではない。')
add(r'\subtopic{増大の候補：$^5_\Lambda$He $\to$ $^4$He $+\,p+\pi^-$}')
add(r'$^5_\Lambda$Heの中間子崩壊では、Λがほぼ自由粒子として崩壊し、$^4$Heの芯がほぼ同じ速度で残る。このため$p\pi^-$の組は低\ks で$^4$Heと並ぶ。'
    r'3体の不変質量は$M(^5_\Lambda{\rm He})=4.840$ GeV/$c^2$に固定されるので、$p\pi^-$の質量は$m(k^*)=\sqrt{(M-\sqrt{m_{\rm He}^2+k^{*2}})^2-k^{*2}}$に乗る（\ks =0で1.1126、0.06で1.1105、0.10で1.1067 GeV/$c^2$）。'
    r'これはΛピークのすぐ低質量側で、信号窓（1.107–1.125）に入るので、Method 5では「信号Λ」として数えられる。')
fig('fig15_ridge.pdf', r'図14　SEの超過（SE $-$ 規格化したME。規格化は質量binごとに\ks 0.4–0.5で行った）。橙はImp5からtightを引いたもの、青はtight。紫の破線が$^5_\Lambda$He崩壊の予測位置、灰の点線がΛの質量。')
rr = lambda c, k, r: RG['%s|%.2f|%s' % (c, k, r)]
fl = lambda c, k: '%+.0f$\\pm$%.0f' % (rr(c, k, 'flank 1.107-1.113')[0]-rr(c, k, 'flank 1.107-1.113')[1], math.sqrt(rr(c, k, 'flank 1.107-1.113')[0]))
add(r'予測位置（ピークの低質量側1.107–1.113 GeV/$c^2$）には、\ks $<$0.08 \unitk で3条件すべてに超過がある（0–0.04 \unitk でtight ' + fl('tight', 0.0) + '、moderate ' + fl('moderate', 0.0) + '、Imp5 ' + fl('imp5', 0.0) +
    r'対）。超過は\ks $\geq$0.08 \unitk のtight・moderateでは見えない。一方、ピーク中心（1.113–1.119）はどの条件でも不足しており、これが本来のΛ–$^4$Heの減少である。'
    r'Imp5には、これとは別に質量全体に広がる超過（背景ペアの相関）もある。$^5_\Lambda$Heの$p$か$\pi^-$が別の粒子と偽Λを組むと、質量は広がるが速度は$^4$Heに近いので、この成分も同じ崩壊で説明できる。')
add(r'\subtopic{確認：Λピークの上半分と下半分でCFを分ける}')
add(r'$^5_\Lambda$He由来の組は$m_{p\pi}\leq 1.1126$ GeV/$c^2$なので、信号窓の上半分（1.116–1.125）には入らない。純度は同じfitから半分ずつ求めた。')
fig('fig14_half_cf.pdf', r'図15　信号窓の下半分（橙、1.107–1.116）と上半分（青、1.116–1.125）だけで作ったMethod 5のCF（0–60\%、純度bin 0.05 \unitk 、閾値背景・Poisson尤度）。誤差は期間ジャックナイフ。')
hv = lambda c, h, b: '%.3f$\\pm$%.3f' % tuple(Hh['%s|%s|%d' % (c, h, b)])
dv = lambda c, h, b: pm(*Hh['%s-tight|%s|%d' % (c, h, b)]) + sig(*Hh['%s-tight|%s|%d' % (c, h, b)])
table(['\\ks [\\unitk ]', '', 'tight', 'moderate', 'Imp5', 'Imp5$-$tight'],
      [[('0–0.05', '0.05–0.10', '0.10–0.15')[b-1] if h == 'low' else '', {'low': '下半分', 'high': '上半分', 'full': '全体'}[h], hv('tight', h, b), hv('moderate', h, b), hv('imp5', h, b), dv('imp5', h, b)]
       for b in (1, 2, 3) for h in ('low', 'high', 'full')], '@{}llcccc@{}', size='\\footnotesize\\setlength{\\tabcolsep}{3pt}')
add(r'\figcaption{表11　信号窓の半分ごとのCF。}')
add(r'\textbf{上半分だけを使うと、Imp5のCFはtightと一致する。}0–0.05 \unitk で上半分のCFはtight ' + hv('tight', 'high', 1) + '、Imp5 ' + hv('imp5', 'high', 1) +
    r'で、Imp5は1より3.5$\sigma$小さい。Imp5$-$tightの差はすべて下半分から来ており（0.05–0.10 \unitk で' + dv('imp5', 'low', 2) + r'）、上半分では全binで0と一致する。')
add(r'したがって「Imp5はどの\ks でもCF $\approx$ 1」ではなく、下半分に入る増大成分（$^5_\Lambda$He崩壊が候補）が減少を打ち消していると考えられる。'
    r'注意点：(1) tightでも0.05–0.10 \unitk で下半分が上半分より低い（' + pm(*Hh['tight low-high|2']) + r'）という逆向きの差があり、ピークの形のSE・ME差など別の効果も残っている可能性がある。'
    r'(2) 上半分だけを使うと信号の数は全体の約4–5割になる。$^5_\Lambda$Heの直接の確認は次節。')
HF = json.load(open(D/'data/he5fit.json'))
hf = lambda c, t: '%+.0f$\\pm$%.0f（%+.1f$\\sigma$）' % (HF['%s|%s' % (c, t)][0], HF['%s|%s' % (c, t)][1], HF['%s|%s' % (c, t)][0]/HF['%s|%s' % (c, t)][1])
add(r'\subtopic{直接の確認：3体の不変質量$M(^4{\rm He}\,p\,\pi^-)$}')
add(r'Imp5のreduced tree（23期間すべて、1.81$\times10^9$事象）から、0–60\%・低rapidityの$^4$HeとΛ候補（Imp5、およびmoderate・tightのカットを再現したもの）を組み、$Q=M(^4{\rm He}\,p\,\pi^-)-m_{\rm He}-m_\Lambda$を計算した。'
    r'$^5_\Lambda$Heの崩壊なら$Q=-B_\Lambda=-3.12$ MeVにピークが立つ。'
    r'$Q$は$p\pi^-$の質量の分解能でぼけるので、分解能に左右されない相対運動エネルギー$T=Q-(m_{p\pi}-m_\Lambda)\approx k^{*2}/2\mu$で0–3 MeVの組（\ks $\leq$0.07 \unitk ）に絞り、$p\pi^-$の質量は1.095–1.135 GeV/$c^2$と広く取った。'
    r'MEの期待値は質量binごとに$Q=30$–60 MeVでSEに規格化し、超過（SE$-$期待値）を、$Q=-3.12$ MeVのピーク（形はΛピークの2重Gaussで固定）、$Q=T$のピーク（通常のΛ–$^4$He相関）、定数の和でfitした。')
fig('fig16_he5_q.pdf', r'図16　$T$=0–3 MeVの組の$Q$分布の超過。上段は各カット、下段はカットの差（緩いカットにだけ入る組）。緑の線がfit全体、紫の破線が$^5_\Lambda$Heの項。紫の縦線が$Q=-3.12$ MeV。$Q\approx 0$–3 MeVのくぼみは本来のΛ–$^4$Heの減少。')
NL = {'tight': 'tight', 'moderate': 'moderate', 'imp5': 'Imp5', 'moderate\\tight': 'moderate$\\setminus$tight', 'imp5\\moderate': 'Imp5$\\setminus$moderate', 'imp5\\tight': 'Imp5$\\setminus$tight'}
table(['', '$T$=0–3 MeV', '3–6 MeV', '0–6 MeV'],
      [[NL[c]] + [hf(c, t) for t in ('0-3', '3-6', '0-6')] for c in NL], 'lccc', size='\\footnotesize')
add(r'\figcaption{表12　$Q=-3.12$ MeVのピークの組数（fit）。誤差はPoisson統計のみ。}')
add(r'Imp5では$Q=-3.12$ MeV付近に' + hf('imp5', '0-3') + r'の超過がある。tightとmoderateでも同じ位置に約2$\sigma$の超過がある。moderateの超過はほぼtightの分で、moderateにだけ入る組（moderate$\setminus$tight）は' + hf('moderate\\tight', '0-3') + r'と小さい。信号Λ（0–0.10 \unitk ）あたりの割合はtight 0.9\%、moderate 1.0\%、Imp5 2.6\%で、Imp5で増えた分（Imp5$\setminus$moderate、' + hf('imp5\\moderate', '0-3') + r'）が大半を占める。$Q\approx 0$–3 MeVには本来のΛ–$^4$Heの減少が見える。'
    r'ただし、確定とは言えない。(a) 有意度はImp5で3$\sigma$程度で、超過は$-7$ MeVから$-1$ MeVまで広がる（中心と幅を自由にすると中心$-4.2$ MeV、幅1.2 MeV）。$Q$の分解能と$^4$Heの運動量の較正はMCで確かめていない。'
    r'(b) 低\ks の組では、$^4$Heの飛跡がΛの崩壊点の近くを通るのは運動学だけで起こる（距離1 cm以内の割合は$Q$とともに滑らかに増え、$Q<0$で特別に増えない）ので、崩壊点の位置では区別できない。'
    r'(c) 束縛されたΛの運動量は$\sqrt{2\mu B_\Lambda}\approx 0.07$ \unitk なので、$^5_\Lambda$Heの組は$T\approx$0–6 MeV、\ks $\approx$0.04–0.08 \unitk に集まる。これはImp5$\setminus$tightのCFが1を超えた\ks 範囲と合う。')
add(r'\nextpart{summary}{9. 判断材料のまとめ}')
add(r'\begin{itemize}\setlength{\itemsep}{0.2em}'
    r'\item 背景ペアの相関を除くには、SEとMEで純度を別々に決めるMethod 5（またはサイドバンド差し引き）が必要。Method 6はImp5のように背景の多い条件では使えない。'
    r'\item 改善版（固定2重Gauss・±1）は、現行と比べて統計誤差を増やさずに偏りを減らす。tightとmoderateではほとんど変わらない（0.04–0.06 \unitk のtightのCFは0.827で同じ）。'
    r'\item 現行の$\chi^2$ fitは0 countのbinを落としている（0–60\%ではtightとmoderateのSEの閾値付近）。Poisson尤度fit＋中心化pol2に替えると、全fitが収束し、tightの最低binの純度が最大1.7ポイント下がるが、CFと条件差はほとんど変わらない。centrality別に使う場合は尤度fitが必須。'
    r'\item 背景を閾値因子×pol2にすると、閾値付近のfitが改善し、尤度fitの失敗が減る。CFへの影響は0.011以下。'
    r'\item 信号Λの数はImp5がtightの約2倍だが、増えたΛの一部は$^4$Heと正に相関し、Λ–$^4$Heの相互作用を見るには除く必要がある。3体の不変質量では$Q=-3.1$ MeV付近にImp5で約3$\sigma$の超過があり、$^5_\Lambda$He崩壊と矛盾しないが、MCでの分解能の確認がまだ。信号窓の上半分を使う、または$Q<0$の組を除くのが候補。'
    r'\item 残る系統要因：信号と背景の形を全\ks で固定したこと、±1窓でも最低binは0–0.10 \unitk の平均であること、fit範囲の変更は未確認。背景関数はpol2と閾値因子×pol2で比べた（6章）。\end{itemize}')
add(r'元の数値は\texttt{numbers.json}と\texttt{data/}。fitは\texttt{fullstats\_method6\_20261217/purity\_model\_study/}（\texttt{run\_variant.sh}、\texttt{macros/}、\texttt{jackknife\_variant.py}）。')
pre = (D/'preamble.raw').read_text()
pattern = re.compile(r'[\u3000-\u30ff\u3400-\u9fff\uff00-\uffef]+')
jp = lambda s: pattern.sub(lambda m: r'{\jp ' + m[0] + '}', s)
tex = D/'lambda_purity_model_study_20261218_ja.tex'
tex.write_text(jp(pre).replace('@@CONTENT@@', jp('\n\n'.join(body))))
for _ in range(2):
    subprocess.run(['xelatex', '-interaction=nonstopmode', '-halt-on-error', tex.name], cwd=D, check=True, stdout=open(D/'tex.log', 'w'))
print('REPORT_PASS')
