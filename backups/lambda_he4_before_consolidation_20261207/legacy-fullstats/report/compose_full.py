"""Compose the Japanese full-statistics update from audited tables."""
import json
from pathlib import Path
import re
import sys

D=Path(__file__).resolve().parent
G=Path(sys.argv[1]) if len(sys.argv)>1 else D/'full'
R=json.loads((G/'raw_metrics.json').read_text())
M=json.loads((G/'method6_metrics.json').read_text())
P=json.loads((G/'invariant_mass_metrics.json').read_text())
C=('tight','moderate','imp5')
CN=('tight','moderate','Imp5')
figs={
 1:'ep_windows',2:'ep_tails',3:'ep_cent',4:'ep_planes',5:'y_scan',
 6:'y_cf_low',7:'y_cf_full',8:'retention',9:'merging_fullstats',10:'merging_change',
 11:'cohort_cf',12:'final_low',13:'final_full',14:'m6_mass_inclusive_0',15:'m6_mass_SE_0.3',
 16:'m6_purity_060',17:'m6_cf_060_low',18:'m6_estimates',19:'m6_cf_centralities',20:'scaled_pairs',
}
assert all((G/(name+'.pdf')).stat().st_size>5000 for name in figs.values())
body=[]
seen=[]
def add(s):
    body.append(s)
def page(anchor,title):
    add(r'\nextpart{'+anchor+'}{'+title+'}')
def fig(n,cap):
    assert n not in seen
    seen.append(n)
    add(r'\plot{'+figs[n]+'.pdf}')
    add(r'\figcaption{図'+str(n)+'　'+cap+'}')
def table(heading,rows,width):
    add(r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+width+'}')
    for el in (r'\toprule',' & '.join(heading)+r' \\',r'\midrule'):
        add(el)
    for row in rows:
        add(' & '.join(str(x) for x in row)+r' \\')
    add(r'\bottomrule\end{tabular*}')
def v(x,n=4):
    return '欠測' if x is None else f'{x:.{n}f}'
def pct(a):
    return f'{100*a:.1f}'+r'\%'
def nfmt(n):
    return f'{int(n):,}'
def pm(n,e):
    return '欠測' if n is None else '$'+v(n)+(r'\pm'+v(e) if e is not None else '')+'$'
def raw(x):
    return pm(x['CF'],x['err'])

Y=R['Y']
E=R['ep']
S=r'従来20期間＋初期3期間'
US=r' GeV/$c$'
labels=(r'全\yl{}',r'\ylow{}',r'\yhigh{}')
m6rows=[M[c]['c00_60'] for c in C]
imp=m6rows[2]['low']

add(r'\vspace*{6mm}{\fontsize{25}{35}\selectfont\bfseries 3.85 GeV Λ–$^4$He相関関数\\ 全統計で見直す高$k^*$のCFと低$k^*$の精度\par}')
add(r'{\large 11月22日～12月1日の解析まとめ・全統計版\par}')
add(r'\callout{従来の較正済み388 run群と追加81 run群の、検証済み23取得期間を使って再比較した。tight・moderate・Imp5の入力も同じPicoDstにそろえた。}')
table(['標本','取得期間','検証済みPicoDst','候補tree保存event'],
      [('従来群','20','72,442','1,819,447,887'),('初期群','3','7,925','234,155,998'),
       ('合計','23','80,367','2,053,603,885')],'lrrr')
add(r'従来群の388較正runのうち、成功出力に現れるrunは387。未回収34件と初期群で除外した3 PicoDstは既存の検証記録に従う。全統計は、回収と検証が完了したこの標本を指す。')
add(r'\subtopic{高$k^*$と低$k^*$}')
table(['選択','高$k^*$ 積分CF','低$k^*$ SEペア'],
      [(labels[j],raw(y['high']),nfmt(y['lowest']['SE'])+'（最初のbin）') for j,y in enumerate(Y)],'lrr')
add(r'高$k^*$は0.5–1.0'+US+r'。最初のbinは0–0.02'+US+r'。EP8・0–60\%で、規格化と各窓の定義は全図に共通して記載した。')

page('reading','同じ標本で比較する条件')
add(r'同一event内のSEと、同じ取得期間・centrality・$V_z$・EP区分の別eventを混ぜるMEを用いる。区分ごとのSEとMEを足し、信号質量窓の生CFでは0.4–0.5'+US+r'で規格化する。EP区分の効果を調べるときは、対象event・粒子選択をそろえてMEの分け方を変える。')
add(r'Λ cut比較は同じ入力から候補を再構成した三条件で行う。Method 6は、質量fit由来のME純度をSEとMEに掛けてから再bin化し、同じ規格化窓を使う。')
add(r'\subtopic{解析の進行}')
table(['期間','作業'],[
 ('11/22','EP1/8/16/32、centrality、⁴Heのラピディティ分割、track mergingを比較。'),
 ('11/24–28','初期81 runのEP再較正と3期間の候補treeを検証し、既存20期間と合わせた。'),
 ('11/27–30','初期81 runの同一入力でΛ cut三条件のMethod 6を比較。'),
 ('12/01','図12と図17の標本差を切り分け、同じ標本でのMethod 6前後差を確認。'),
 ('全統計版','EP・原点cutの不足比較を追加し、Λ cut三条件をすべての取得期間へ拡張。')],'lp{.72\linewidth}')

page('ep','EP分割と高$k^*$')
fig(1,S+r'、0–60\%、全\yl{}。原点cutなし。各点は二つの高$k^*$窓の積分CF。')
fig(2,r'図1と同じ標本の微分CF。灰青帯が0.4–0.5'+US+r'の規格化窓。')
table(['EP分割','0.6–1.0','0.8–1.0','0.5–1.0'],
      [(str(k),*(raw(E[str(k)]['off'][w]) for w in ('tail','tailH','high'))) for k in (1,8,16,32)],'lrrr')

page('epcent','CentralityとEP8の角度区分')
fig(3,S+r'、全\yl{}、0.6–1.0'+US+r'。0–60\%は個別区分の生SE・MEを加算した値。')
fig(4,S+r'、EP8・0–60\%、0.6–1.0'+US+r'。8区分を個別に規格化した。')
add(r'角度別の異なり方と全体のCFは別々に読める。EP8全体は8区分の生SE・MEを合算して求める。')

page('yscan','⁴Heのラピディティ依存性')
fig(5,S+r'、EP8・0–60\%。高$k^*$積分は0.6–1.0'+US+r'。4区分は隣接する2区分の生SE・MEを合算。')
table(['⁴He条件','0.6–0.8','0.8–1.0','0.6–1.0'],
      [(labels[j],*(raw(y[k]) for k in ('tailL','tailH','tail'))) for j,y in enumerate(Y)],'lrrr')
add(r'ラピディティ区分で規格化後の高$k^*$の形を比較する。次の図では$Y_{\rm Lab}=-0.5$を境界にした厳密な選択を示す。')

page('ycf','全ラピディティと厳密な上下選択のCF')
fig(6,S+r'、EP8・0–60\%、0–0.3'+US+r'。上下の点は表示上横に0.002'+US+r'ずらした。')
fig(7,r'図6と同じCFの0–1.0'+US+r'表示。誤差は同じSE・ME規格化窓の計数を伝播。')

page('retention','低ラピディティ選択で残るペア数')
fig(8,S+r'、EP8・0–60\%。厳密な低\yl{}に入るSE・MEを全\yl{}の計数で割った。')
table(['$k^*$窓［GeV/$c$］','全Y SE','低Y SE','高Y SE','低Y SE保持率'],
      [(lbl,*(nfmt(y[k]['SE']) for y in Y),pct(Y[1][k]['SE']/Y[0][k]['SE']))
       for lbl,k in [('0–0.30','low'),('0.40–0.50','norm'),('0.50–1.00','high'),('0.00–1.00','regular')]],'lrrrr')
add(r'傾きを抑える効果と、低$k^*$の精度を分けて比較する。極低$k^*$の統計は図12の最初の20 MeV/$c$ binも参照。')

page('angles','Track mergingの原点近傍')
fig(9,S+r'のEP8、Λ信号質量窓内のraw SE。左は娘陽子–⁴He、右は娘π⁻–⁴He。矩形は原点cutに対応する。')
table(['組合せ','原点矩形／リングの面積補正密度比'],
      [('p–⁴He',pm(R['angles_proton']['ratio'],R['angles_proton']['error'])),
       ('π⁻–⁴He',pm(R['angles_pion']['ratio'],R['angles_pion']['error']))],'lr')
add(r'内側は$|\Delta\phi^*|<0.05$ radかつ$|\Delta\eta|<0.05$。周囲は両辺を2倍に広げた矩形から内側を除いたリング。ヒストの面積按分を用いる。')

page('trackcut','原点cutによるCFの変化')
fig(10,S+r'、EP8・0–60\%・全\yl{}。生CFの相対変化$100(C_{\rm on}/C_{\rm off}-1)$。')
rows=[]
for ep in (1,8,16,32):
    x=E[str(ep)]
    a,b=(x[j]['tail']['CF'] for j in ('off','on'))
    rows.append((str(ep),v(a,6),v(b,6),f'{100*(b/a-1):+.3f}'+r'\%'))
table(['EP分割','cutなし','cutあり','相対変化'],rows,'lrrr')
add(r'陽子–⁴Heだけの原点cutを、SEとMEの両方に適用した。表は0.6–1.0'+US+r'積分。')

page('cohort','初期と従来の取得期間を照合')
fig(11,r'0–60\%、0.5–1.0'+US+r'の積分CF。従来20期間、初期3期間、および全23期間を併記。')
table(['EP・選択','従来群','初期群','全23期間'],
      [(f'EP{ep} '+lbl,*(raw(x) for x in R['cohort'][f'{k}_{ep}']))
       for ep in (1,8) for k,lbl in [('low',labels[1]),('high',labels[2])]],'lrrr')
add(r'初期81 runはPicoDstから求めたrecenter・shiftを使う。取得期間の比較ではそれぞれの標本の規格化、全23期間では生SE・MEの合算と共通規格化を用いる。')

page('final','全統計の最終EP8スペクトル')
fig(12,S+r'、EP8・0–60\%・$Y_{\rm Lab}(^4\mathrm{He})<-0.5$。Λ信号窓の生CF。0–0.3'+US+r'。')
fig(13,r'同じ信号窓の生CF。0–1.0'+US+r'。')
table(['$k^*$窓','SE','ME','CF'],
      [(lbl,nfmt(Y[1][k]['SE']),nfmt(Y[1][k]['ME']),raw(Y[1][k]))
       for lbl,k in [('0–0.02','lowest'),('0–0.30','low'),('0.50–1.00','high')]],'lrrr')

page('mass','Λの不変質量と選択別の純度')
fig(14,S+r'、0–60\%のΛ候補の不変質量。実線は観測、破線は質量fitの背景成分。')
fig(15,r'同じ23期間・低\yl{}、0–60\%・0–0.3'+US+r'でのSEペアのΛ質量。灰青帯は信号窓。')
def massval(c,kind):
    a=P.get(c,{}).get(kind)
    return ('欠測','欠測') if a is None else (nfmt(a['N']),pct(a['purity']))
table(['Λ cut','候補の窓内計数','候補純度','SE窓内計数','SE純度'],
      [(name,*massval(c,'inclusive'),*massval(c,'SE')) for c,name in zip(C,CN)],'lrrrr')

page('purity','Method 6の質量fitと共有する純度')
fig(16,S+r'、EP8、0–60\%、厳密な低\yl{}。実線はSE・MEに共通適用するME純度。破線はSE独立fit。')
add(r'Λの質量分布にGaussian＋二次式をfitし、信号質量窓の観測数$N$と背景推定$B$から$P=(N-B)/N$を得る。純度区分は50 MeV/$c$。近傍を含むfitで得たMEの$P$を、SE・ME両方の元の5 MeV/$c$ binに掛ける。20 MeV/$c$幅で合算後に規格化する。')
add(r'共通の$P$は同一の純度区間内の比で相殺する。複数の純度区間を含む積分や規格化では重みが残る。')
add(r'図12–13と図17–19のtightは同じPicoDst母集団。図12–13は厳密なΛ候補質量窓、Method 6の図は同じ窓を1 MeV/$c^2$の保存binに投影するため実効1.107–1.125 GeV/$c^2$を使う。')

page('loose','Λ cutを緩めたときの低$k^*$の精度')
fig(17,S+r'の同一入力、EP8・0–60\%、低\yl{}。Method 6のCFを0–0.3'+US+r'で表示。')
fig(18,r'同じ標本の積分CFのtightとの差と誤差の比。差の誤差は23期間の対応ジャックナイフ。')
rows=[]
for i,(name,q) in enumerate(zip(CN,m6rows)):
    value,e,errRatio,delta,jack=q['low']
    rows.append((name,pm(value,e),pm(delta,jack) if i else '–',
                 '欠測' if errRatio is None else pct(1-errRatio)))
table(['Λ cut','0–0.3の積分CF','tightとの差','誤差縮小率'],rows,'lrrr')
add('0–0.02'+US+'のSEペアは'+r'、'.join(name+' '+nfmt(q['firstSE']) for name,q in zip(CN,m6rows))+r'。SEが0の点は省略。')

page('m6cent','CentralityごとのMethod 6')
fig(19,S+r'の同一入力。0–10\%、10–20\%、20–60\%を表示。左は0–0.3、右は0–1.0'+US+r'。')
missing=[(c,g,len(a['missing'])) for c,x in M.items() for g,a in x.items() if a['missing']]
if missing:
    add(r'有効なfit・規格化条件を満たさないbinは省略した。欠測状況は添付の集計JSONに記録。')
add(r'狭いcentrality区分ごとに、三つのΛ選択が同じ試料を使う。')

page('seme','割り算前のSEとME')
fig(20,S+r'、EP8・0–60\%。全\yl{}・低\yl{}・高\yl{}のSE・MEをそれぞれ0.4–0.5'+US+r'の計数で割った。')
table(['$k^*$窓','全Y CF','低Y CF','高Y CF'],
      [(lbl,*(raw(y[k]) for y in Y)) for lbl,k in [('0.50–1.00','high'),('0.60–0.80','tailL'),('0.80–1.00','tailH')]],'lrrr')
add(r'同じ規格化窓でSEとMEの面積を合わせて比較した。CFの低下を、規格化窓から離れたところの形で確認できる。')

page('inputs','入力、誤差と検証')
add(r'収録したCFは、23期間の生SE・MEを合算してから計算。centralityやEPの区分間でも同じ順序を使う。同じeventとMEペアの共有に由来する追加相関は、計数誤差に含めていない。')
add(r'原点cutなしの低ラピディティ最終EP8は、従来の最終出力と20 MeV/$c$幅の50 binを照合した。原点cutを固定すると、EP分割を変えたSEは全binで一致した。')
add(r'図1–13・20の元計数は\texttt{counts.tsv}、図14–19の数値は\texttt{method6\_metrics.json}。純度fit、期間ごとの入力、対応ジャックナイフの元出力も解析記録に保持した。')
add(r'元版では前半の従来標本と後半の初期81 runによる比較が並んでいた。全統計版では、単独の新旧比較を除き、同じ23取得期間を対象に更新した。')

assert seen==list(range(1,21)),seen
pre=(D/'reference/preamble.raw').read_text()
pattern=re.compile(r'[\u3000-\u30ff\u3400-\u9fff\uff00-\uffef]+')
jp=lambda s: pattern.sub(lambda m:r'{\jp '+m[0]+'}',s)
built=jp(pre).replace('@@CONTENT@@',jp('\n\n'.join(body)))
assert '@@CONTENT@@' not in built
(G/'lambda_he4_cf_synthesis_fullstats_ja.tex').write_text(built)
print('FULL_REPORT_TEX_PASS',len(seen))
