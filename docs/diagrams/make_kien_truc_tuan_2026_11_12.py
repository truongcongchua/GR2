"""Generate docs/diagrams/kien-truc-tong-the-tuan-2026-11-12.drawio: overall architecture of the week of 2026-11-12
(multi-drug MIC model with optional G1 gene-context graph and optional ML-GCN drug graph).
Same visual language as kien-truc-tong-the-G1.drawio.   python make_kien_truc_tuan_2026_11_12.py
"""
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).with_name('kien-truc-tong-the-tuan-2026-11-12.drawio')
W, H = 1540, 640
cells, n = [], [1]

BASE = 'whiteSpace=wrap;html=1;fontFamily=Helvetica;fontColor=#222222;align=center;verticalAlign=middle;'
C = {   # fill, stroke
    'panel': ('#FAFAFA', '#C8C8C8'), 'data': ('#E3ECF7', '#5B7FB5'), 'enc_in': ('#FFF2CC', '#C9A227'),
    'enc': ('#FBE7A1', '#B8941F'), 'tok': ('#C9A227', '#8A7420'), 'g1': ('#FBEFEF', '#C0504D'), 'g1box': ('#F4D6D5', '#B85450'),
    'pool': ('#E2EFD9', '#548235'), 'drug': ('#FCE4D6', '#C55A11'), 'gcn': ('#EAF2FB', '#2E75B6'),
    'head': ('#EEEEEE', '#666666'), 'eval': ('#FFFFFF', '#999999'), 'white': ('#FFFFFF', '#999999'),
}


def nid():
    n[0] += 1
    return f'n{n[0]}'


def box(x, y, w, h, label, kind, size=12, bold=False, dashed=False, extra='', shape='rounded=1;arcSize=12;'):
    i = nid(); f, s = C[kind]
    st = (f'{shape}{BASE}fillColor={f};strokeColor={s};fontSize={size};strokeWidth=1.5;'
          + ('fontStyle=1;' if bold else '') + ('dashed=1;dashPattern=6 4;' if dashed else '') + extra)
    cells.append(f'<mxCell id="{i}" value="{escape(label, {chr(34): "&quot;"})}" style="{st}" vertex="1" parent="1">'
                 f'<mxGeometry x="{x}" y="{y}" width="{w}" height="{h}" as="geometry"/></mxCell>')
    return i


def circle(x, y, d, label, kind, size=12, extra=''):
    return box(x, y, d, d, label, kind, size, shape='ellipse;', extra=extra)


def text(x, y, w, h, label, size=11, color='#333333', bold=False, italic=False, align='center'):
    i = nid()
    fs = (1 if bold else 0) + (2 if italic else 0)
    st = f'text;html=1;strokeColor=none;fillColor=none;whiteSpace=wrap;fontFamily=Helvetica;align={align};verticalAlign=middle;fontSize={size};fontColor={color};fontStyle={fs};'
    cells.append(f'<mxCell id="{i}" value="{escape(label, {chr(34): "&quot;"})}" style="{st}" vertex="1" parent="1">'
                 f'<mxGeometry x="{x}" y="{y}" width="{w}" height="{h}" as="geometry"/></mxCell>')
    return i


def panel(x, y, w, h, title, kind='panel', dashed=False):
    box(x, y, w, h, '', kind, dashed=dashed, extra='arcSize=3;')
    text(x, y + 6, w, 22, title, size=13, bold=True, color=C[kind][1] if kind != 'panel' else '#333333')


def edge(src, tgt, color='#555555', width=1.5, points=(), label='', dashed=False, arrow=True, exit=None, entry=None,
         curved=False, size=10):
    i = nid()
    st = (f'html=1;rounded=0;strokeColor={color};strokeWidth={width};fontFamily=Helvetica;fontSize={size};fontColor=#444444;'
          f'endArrow={"block" if arrow else "none"};endFill=1;endSize=5;'
          + ('curved=1;' if curved else 'edgeStyle=orthogonalEdgeStyle;')
          + ('dashed=1;dashPattern=5 3;' if dashed else '') + 'labelBackgroundColor=#FFFFFF;')
    if exit:
        st += f'exitX={exit[0]};exitY={exit[1]};exitDx=0;exitDy=0;'
    if entry:
        st += f'entryX={entry[0]};entryY={entry[1]};entryDx=0;entryDy=0;'
    pts = ''.join(f'<mxPoint x="{px}" y="{py}"/>' for px, py in points)
    geo = f'<mxGeometry relative="1" as="geometry">{"<Array as=" + chr(34) + "points" + chr(34) + ">" + pts + "</Array>" if pts else ""}</mxGeometry>'
    cells.append(f'<mxCell id="{i}" value="{escape(label, {chr(34): "&quot;"})}" style="{st}" edge="1" parent="1" source="{src}" target="{tgt}">{geo}</mxCell>')
    return i


# ───────────────────────────── ① Data ─────────────────────────────
panel(10, 20, 200, 600, 'Data')
g = box(30, 62, 160, 44, '<b>Genome</b> (FASTA)<br><span style="font-size:10px">1,306 isolates (train+val)</span>', 'data', 11)
b = box(30, 128, 160, 44, '<b>Bakta</b> + <b>AMRFinderPlus</b>', 'data', 11)
inv = box(30, 194, 160, 58, '<b>Protein inventory</b><br><span style="font-size:10px">~5.2k proteins / isolate<br>seq · contig · start · end · strand</span>', 'data', 11)
lab = box(30, 290, 160, 58, '<b>MIC labels</b><br><span style="font-size:10px">20 antibiotics · 25,338 pairs<br>exact · ≤ · &gt; (censored)</span>', 'head', 11)
edge(g, b, C['data'][1]); edge(b, inv, C['data'][1])
text(22, 360, 176, 62, 'Split: Mash groups (species QC)<br><b>1,142 train · 164 validation</b><br>test isolates held out, never read', 10, '#555555', italic=False)
# legend
text(22, 440, 176, 20, 'Legend', 11, '#333333', bold=True, align='left')
for k, (lbl, col, dsh) in enumerate((('always on', '#555555', False), ('② G1 graph (toggled)', C['g1'][1], True),
                                      ('⑤ ML-GCN (toggled)', C['gcn'][1], True), ('drug signal e_d', C['drug'][1], False))):
    y = 468 + k * 26
    a = text(26, y, 1, 18, ''); z = text(66, y, 1, 18, '')
    edge(a, z, col, 1.8, dashed=dsh, exit=(1, 0.5), entry=(0, 0.5))
    text(72, y, 130, 18, lbl, 10, '#333333', align='left')
text(22, 574, 176, 40, 'Configs: attn_set · gate2ir_{real, shuffled, noedges} · mlgcn_{class, shuffled, learned}', 9, '#777777', italic=True, align='left')

# ───────────────────────────── ② Encoder ─────────────────────────────
panel(220, 20, 250, 600, '① Shared protein encoder')
ins = []
for k, lbl in enumerate(('Variants vs. reference<br><span style="font-size:9px">hashed, 128-d</span>',
                         'Sequence CNN<br><span style="font-size:9px">128-d, frozen</span>',
                         'Family embedding<br><span style="font-size:9px">Panaroo, 16-d</span>',
                         'Allele embedding<br><span style="font-size:9px">AMRFinder, 8-d</span>',
                         'Quality flags<br><span style="font-size:9px">12-d</span>')):
    ins.append(box(234, 62 + k * 50, 122, 40, lbl, 'enc_in', 10))
enc = box(376, 112, 80, 140, '<b>Linear<br>+ ReLU</b>', 'enc', 12)
for i_ in ins:
    edge(inv, i_, C['data'][1], 1.2, exit=(1, 0.5), entry=(0, 0.5))
    edge(i_, enc, '#8A7420', 1.2, exit=(1, 0.5), entry=(0, 0.5))
for k in range(6):
    box(242 + k * 26, 340, 20, 56, '', 'tok', extra='arcSize=20;' + ('opacity=70;' if k % 2 else ''))
text(234, 402, 222, 34, '<i>h<sub>p</sub></i> ∈ ℝ<sup>64</sup>: one vector per protein<br>(all ~5.2k proteins of an isolate)', 10, '#555555')
text(234, 450, 222, 150, '<b>Set view</b>: the isolate is an unordered set of proteins; without ② every protein keeps <i>u<sub>p</sub></i> = <i>h<sub>p</sub></i> (baseline <i>attn_set</i>).', 10, '#555555', align='left')

# ───────────────────────────── ② G1 ─────────────────────────────
panel(480, 20, 470, 345, '② Gene-context graph G1 (optional)', 'g1', dashed=True)
# mini contig graph
names = (('tnpR', 'mge'), ('tnpA', 'mge'), ('ISKpn7', 'mge'), ('blaKPC', 'amr'), ('ISKpn6', 'mge'), ('gene', 'other'), ('gene', 'other'))
fill = {'mge': ('#B6D7A8', '#38761D'), 'amr': ('#E06666', '#990000'), 'other': ('#DDDDDD', '#888888')}
nodes = []
for k, (nm, t) in enumerate(names):
    x = 500 + k * 38
    f, s = fill[t]
    nodes.append(box(x, 104, 22, 22, '', 'white', shape='ellipse;', extra=f'fillColor={f};strokeColor={s};'))
    text(x - 12, 128, 46, 14, nm, 8, '#444444')
for k in range(len(nodes) - 1):
    edge(nodes[k], nodes[k + 1], '#B85450', 1.2, arrow=False, exit=(1, 0.5), entry=(0, 0.5))
for k in range(len(nodes) - 2):           # distance-2 arcs above
    x0 = 511 + k * 38
    edge(nodes[k], nodes[k + 2], '#D99594', 1.0, arrow=False, curved=True, points=((x0 + 38, 80),), exit=(0.5, 0), entry=(0.5, 0))
edge(nodes[3], nodes[6], '#E6B8B7', 1.0, arrow=False, curved=True, points=((682, 66),), exit=(0.5, 0), entry=(0.5, 0))
text(492, 46, 280, 16, 'genes along one contig · edge if ≤ 3 genes apart', 10, '#7F3F3E', italic=True)
text(492, 144, 288, 58,
     '<b>Nodes</b>: genes within 5 of an AMR / MGE seed (median 566 of ~5.2k)<br>'
     '<b>Node feat.</b> (22): AMRFinder class, carbapenem / cephalosporin, point mutation, MGE type, position on contig<br>'
     '<b>Edge feat.</b> (4): rank gap, bp gap, same strand, direction', 9, '#444444', align='left')
ctrl = box(790, 52, 148, 92, '<b>Controls</b> (same budget)<br><span style="font-size:10px">real edges<br>shuffled genes<br>no edges</span>',
           'white', 11, dashed=True, extra=f'strokeColor={C["g1"][1]};')
c0 = box(494, 238, 104, 52, '<i>c</i><sup>(0)</sup> = <i>h</i> + <i>W</i>·<i>x</i><sub>node</sub>', 'g1box', 11)
mp = box(616, 230, 128, 68, '<b>Edge-gated MP × L</b><br><span style="font-size:10px">+ initial residual α<br>c ← (1−α)·MP(c) + α·c<sup>(0)</sup></span>', 'g1box', 11)
fu = box(764, 214, 174, 100, '<b>Fusion → </b><i>u<sub>p</sub></i><br><span style="font-size:10px">'
     '<span style="color:#888888">replace: u = c (first version → oversmoothing)</span><br>'
     '<b>gated: u = h + g ⊙ W<sub>c</sub>c</b><br>g = σ(W<sub>g</sub>[h ‖ c]), starts ≈ closed</span>', 'g1box', 11)
edge(c0, mp, C['g1'][1], 1.6); edge(mp, fu, C['g1'][1], 1.6, label='c<sub>p</sub>')
edge(enc, c0, C['g1'][1], 1.6, exit=(1, 0.42), entry=(0, 0.5), points=((470, 171), (470, 264)), dashed=True)
text(494, 220, 104, 16, '~566 genes in, per isolate', 9, '#7F3F3E', italic=True)
edge(enc, fu, '#8A7420', 1.2, exit=(1, 0.25), entry=(0.5, 0), points=((474, 147), (474, 208), (851, 208)), dashed=True,
     label='<i>h<sub>p</sub></i> (own vector, kept by gated fusion)', size=9)
text(492, 318, 446, 40, 'This week: <b>gate2ir</b> = gated fusion, L = 2, α = 0.2 (first version: replace, L = 2).<br>'
     'Edge structure counts only if <b>real</b> beats both <b>shuffled</b> and <b>no edges</b>.', 9, '#7F3F3E', align='left')

# ───────────────────────────── ③ Pooling ─────────────────────────────
panel(960, 20, 250, 345, '③ Drug-conditioned pooling')
sett = box(978, 58, 214, 46, '<b>Protein set</b> {<i>u<sub>p</sub></i>}<br><span style="font-size:10px">~5.2k vectors per isolate</span>', 'pool', 11)
att = box(978, 128, 214, 104, '<b>Per-drug attention</b> (4 heads)<br><span style="font-size:10px">'
      'a<sub>p,d</sub> = softmax<sub>p</sub>(q<sub>d</sub>·k<sub>p</sub> / √d)<br>'
      'z<sub>i,d</sub> = Σ<sub>p</sub> a<sub>p,d</sub> v<sub>p</sub><br>q<sub>d</sub> = W<sub>q</sub> e<sub>d</sub>: drug asks “which proteins?”</span>', 'pool', 11)
alt = box(978, 244, 214, 34, 'alt.: mean ‖ max, shared by all drugs<br><span style="font-size:9px">(meanmax_*)</span>', 'white', 10, dashed=True)
z = circle(1065, 294, 40, '<i>z<sub>i,d</sub></i>', 'pool', 12)
text(1110, 300, 96, 30, '20 vectors<br>per isolate', 9, '#3B5E2B', align='left')
edge(sett, att, C['pool'][1], 1.6)
edge(att, z, C['pool'][1], 1.6, exit=(0.5, 1), entry=(0.5, 0), points=((1085, 286),))
edge(fu, sett, C['g1'][1], 1.6, exit=(1, 0.5), entry=(0, 0.3), points=((950, 264), (950, 72)))
edge(enc, sett, '#555555', 1.6, exit=(0.5, 1), entry=(0, 0.75), points=((416, 384), (968, 384), (968, 92)),
     label='other ~4.6k proteins: u<sub>p</sub> = h<sub>p</sub> (set branch)')

# ───────────────────────────── ④/⑤ Drug ─────────────────────────────
panel(480, 404, 730, 216, '④ Drug representation  ·  ⑤ drug graph (optional)')
df = box(496, 452, 178, 104, '<b>Drug features</b> (20 drugs)<br><span style="font-size:10px">one-hot (20)<br>class one-hot (7)<br>Morgan fingerprint (1,024)<br>fingerprint + one-hot</span>', 'drug', 11)
mlp = box(696, 478, 70, 52, '<b>MLP</b>', 'drug', 12)
edge(df, mlp, C['drug'][1], 1.6)
panel_g = box(788, 440, 268, 158, '', 'gcn', dashed=True, extra='arcSize=4;')
text(794, 444, 256, 18, '⑤ ML-GCN over the 20 drugs', 11, C['gcn'][1], bold=True)
dn = []
for k, (x, y, col) in enumerate(((808, 492, '#F4B183'), (842, 470, '#F4B183'), (850, 516, '#F4B183'),
                                 (890, 482, '#9DC3E6'), (920, 520, '#9DC3E6'), (912, 462, '#A9D18E'))):
    dn.append(box(x, y, 18, 18, '', 'white', shape='ellipse;', extra=f'fillColor={col};strokeColor=#666666;'))
for a_, b_ in ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (1, 5)):
    edge(dn[a_], dn[b_], '#7F7F7F', 1, arrow=False, curved=True)
text(946, 462, 106, 76, '<b>e ← e + GCN(A, e)</b><br>A: drug class<br>/ shuffled (ctrl)<br>/ learned', 9, '#1F4E79', align='left')
text(796, 548, 256, 44, 'nodes = drugs, edges = same class / β-lactam family; residual keeps each drug’s identity', 9, '#1F4E79', italic=True, align='left')
ed = circle(1102, 482, 44, '<i>e<sub>d</sub></i>', 'drug', 13)
edge(mlp, panel_g, C['drug'][1], 1.6, exit=(1, 0.5), entry=(0, 0.42))
edge(panel_g, ed, C['drug'][1], 1.6, exit=(1, 0.32), entry=(0, 0.5))
edge(mlp, ed, C['drug'][1], 1.2, exit=(0.5, 1), entry=(0.5, 1), points=((731, 609), (1124, 609)), dashed=True,
     label='without ⑤', size=9)
edge(ed, att, C['drug'][1], 1.6, exit=(0.5, 0), entry=(1, 0.75), points=((1124, 390), (1200, 390), (1200, 206)), label='q<sub>d</sub>', size=10)

# ───────────────────────────── ⑥ Prediction ─────────────────────────────
panel(1220, 20, 310, 600, '⑥ Shared head  ·  ⑦ Censored loss')
cat = circle(1234, 296, 34, '⊕', 'white', 16)
head = box(1290, 286, 92, 54, '<b>Shared head</b><br><span style="font-size:10px">MLP 128→64→2</span>', 'head', 11)
out = box(1404, 286, 112, 54, '<i>μ<sub>i,d</sub></i>, <i>σ<sub>i,d</sub></i>', 'head', 13, bold=False)
text(1290, 344, 226, 32, 'μ = mean<sub>train</sub>(d) + Δ<sub>i,d</sub>,  σ = softplus(·) + 0.1', 10, '#444444')
edge(z, cat, C['pool'][1], 1.6, exit=(1, 0.5), entry=(0, 0.5), points=((1214, 314),))
edge(ed, cat, C['drug'][1], 1.6, exit=(1, 0.5), entry=(0.5, 1), points=((1251, 504),))
edge(cat, head, '#555555', 1.6); edge(head, out, '#555555', 1.6)
dist = box(1262, 392, 254, 40, 'log<sub>2</sub> MIC<sub>i,d</sub> ~ 𝒩(μ<sub>i,d</sub>, σ<sup>2</sup><sub>i,d</sub>)', 'white', 13, extra='strokeColor=#666666;')
edge(out, dist, '#555555', 1.6, exit=(0.5, 1), entry=(0.779, 0))
loss = box(1262, 452, 254, 92, '', 'white', extra='strokeColor=#666666;')
text(1262, 456, 254, 18, '<b>Censored Gaussian NLL</b>', 12, '#222222')
for k, lbl in enumerate(('exact', '≤ (left)', '&gt; (right)'.replace('&gt;', '>'))):
    box(1274 + k * 80, 480, 72, 24, lbl, 'head', 10)
text(1266, 508, 246, 34, 'mean within each drug, then across drugs;<br>missing (isolate, drug) pairs masked', 9, '#555555')
edge(dist, loss, '#555555', 1.6)
ev = box(1234, 556, 282, 56, '<b>Evaluation</b> (validation, 3 seeds): macro NLL over 20 drugs; '
     '<b>VME</b> / <b>ME</b> vs. CLSI 2017 breakpoints (I excluded)', 'eval', 10, extra='dashed=1;dashPattern=2 2;align=left;spacingLeft=8;')
text(1234, 64, 282, 200,
     '<b>One model, 20 drugs.</b><br><br>Input to the head is [<i>z<sub>i,d</sub></i> ‖ <i>e<sub>d</sub></i>]: the pooled isolate vector '
     'for drug <i>d</i> and the drug vector itself.<br><br>Training: AdamW, lr 10<sup>−3</sup>, batch 16 isolates, ≤ 120 epochs, early stop after 20 '
     'epochs without validation macro-NLL gain; width 64 for every config.', 10, '#444444', align='left')

xml = (f'<mxfile host="app.diagrams.net"><diagram id="week-2026-11-12" name="Architecture 2026-11-12">'
       f'<mxGraphModel dx="{W}" dy="{H}" grid="0" gridSize="10" guides="1" tooltips="1" connect="1" arrows="1" fold="1" page="1" '
       f'pageScale="1" pageWidth="{W}" pageHeight="{H}" math="0" shadow="0" background="#FFFFFF"><root><mxCell id="0"/><mxCell id="1" parent="0"/>'
       + ''.join(cells) + '</root></mxGraphModel></diagram></mxfile>\n')
OUT.write_text(xml, encoding='utf-8')
print('wrote', OUT, len(cells), 'cells')
