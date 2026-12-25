"""Render the offline Chinese summary with Pandoc from the validation folder."""
import argparse
import csv
from html import escape
from pathlib import Path
import re
import subprocess

CSS = """
*{box-sizing:border-box}body{background:#f4f5f2;margin:0;color:#172f3b;font:16px/1.85 system-ui,'PingFang SC','Microsoft YaHei',sans-serif}
header{background:#103344;color:white;border-bottom:4px solid #d58b49}header>div,main{max-width:1130px;padding:36px 28px;margin:auto}
header p{color:#dcebec;margin:8px 0}h1{font-size:clamp(24px,3.2vw,36px);line-height:1.4;margin:13px 0}
small{letter-spacing:1px;color:#a1d8d4}h2{font-size:22px;line-height:1.5;margin:26px 0 12px}article h2{margin:0 0 14px}
h3{font-size:17px;line-height:1.5;color:#205b5e}article,section{border:1px solid #d9e0dc;border-radius:10px;padding:24px 27px;background:white;min-width:0}
section{margin-top:16px;overflow-wrap:anywhere}section h2{border-top:1px solid #c6d6d8;padding-top:20px}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:16px}.tabs{display:flex;flex-wrap:wrap;gap:6px}label{padding:5px 11px;background:#edf2f1;font-size:14px;border-radius:6px;cursor:pointer}
input{position:absolute;opacity:0}input:focus-visible+label{outline:3px solid #d58b49}input:checked+label{background:#006a62;color:#fff}
.pane{display:none;width:100%}.pane p{margin:8px 0;color:#38515a;font-size:15px}
.bar>div,.axis{display:flex;justify-content:space-between;gap:6px;flex-wrap:wrap;font-size:14px}
.rail{background:#e8eeeb;border-radius:4px;margin:3px 0 12px;overflow:hidden;height:10px}.rail i{display:block;height:100%}
.axis{color:#56666d;font-size:12px}svg{width:100%;display:block;margin-top:15px}
.wide{overflow:auto}table{border-collapse:collapse;width:100%;font-size:14px;line-height:1.65}th,td{padding:9px 12px;border-bottom:1px solid #e0e9e8;text-align:left;min-width:96px;overflow-wrap:normal}
th{background:#e6eeef}tr:nth-child(even){background:#f7f9f8}p{margin:12px 0}li{margin-bottom:7px}code{font:14px monospace;color:#08504e}
@media(max-width:850px){.grid{grid-template-columns:1fr}header>div,main{padding:20px 14px}article,section{padding:17px}td,th{padding:6px 8px}}
@media print{header,body{background:#fff;color:#173442}header p,small{color:#173442}.grid{display:block}article,table{break-inside:avoid}.wide{overflow:visible}td,th{min-width:0}}
""" + ''.join('input:nth-of-type(%d):checked~.p%d{display:block}'%(i+1,i) for i in range(4))


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def tabs(group,options):
    fields,panes = [],[]
    for i,(label,body) in enumerate(options):
        k = group+str(i)
        fields.append(f'<input id="{k}" type="radio" name="{group}" '+('checked ' if not i else '')+
                      f'><label for="{k}">{escape(label)}</label>')
        panes.append(f'<div class="pane p{i}">{body}</div>')
    return '<div class="tabs">'+''.join(fields+panes)+'</div>'


def bar(label,n,total,color='#00776c'):
    return (f'<div class="bar"><div><span>{escape(label)}</span><b>{n} / {total}</b></div>'
            f'<div class="rail"><i style="background:{color};width:{100*n/total:.2f}%"></i></div></div>')


def samples(root):
    opts=[]
    for k,name in [('F0023','S033455'),('F0024','F0024'),('F0014','Pao 内部'),('F0019','S032538')]:
        rows=[r for r in table(root/'batch/counts.tsv') if r['id']==k]
        metrics=[r for r in table(root/'illumina/junctions.tsv') if r['id']==k]
        body='<h3>PacBio　·　每条跨过两个切点的代表计一次</h3>'
        limit=max(1,max(int(r[c]) for r in rows for c in ('long','short')))
        for r in rows:
            label='2017 原混池' if r['sample']=='SAMN15573791' else '2016 另一份样本'
            for c,t,color in [('long','长','#00776c'),('short','短','#b56825')]:
                n=int(r[c])
                body+=(f'<div class="bar"><div><span>{label}　{t}型</span>'
                       f'<b>{n}　<small style="color:#516168">＋{int(r[c+"_plus"])}　−{int(r[c+"_minus"])}</small></b></div>'
                       f'<div class="rail"><i style="background:{color};width:{100*n/limit:.2f}%"></i></div></div>')
        body+='<h3>Illumina　·　原混池不同起点数</h3>'
        names={'left':'长型左端','right':'长型右端','short':'短型接头'}
        body+='<div class="ends">'
        for r in metrics:
            color='#00776c' if r['status']=='SUPPORTED' else '#975217'
            label={'SUPPORTED':'双向达标','LIMITED':'有限支持','UNRESOLVED':'未检出'}[r['status']]
            body+=(f'<div>{names[r["state"]]}<strong>{int(r["starts"])}</strong>'
                   f'<span style="color:{color}">{label}</span></div>')
        body+='</div><p>两份材料来自同一品系。柱长按所选位置的最大读段数缩放，不代表群体频率。零观测不能判为缺失。</p>'
        if k=='F0019':
            body+='<p>第二份样本有 10 条记录在核心内多出 793–1,029 bp，无法归入长短两类。</p>'
        opts.append((name,body))
    return tabs('host',opts)


def history(root):
    by_id={r['id']:r for r in table(root/'focus.tsv')}
    parts=[]
    for k,name in [('F0023','S033455'),('F0024','F0024')]:
        r=by_id[k]
        parts.append(bar(name+'　两套替代参考均吻合',int(r['both_refs']),int(r['tested_reads'])))
    opts=[('宿主核验','<h3>更换参考后，长短型是否一致</h3>'+''.join(parts)+
           '<p>只计原混池中通过宿主筛查的读段。同一读段在两套组装上检验，计为一次。</p>'
           '<p><b>S033455</b>　旧组装的短型切点为 chr3R 的 4010821，左右各有独立远锚。</p>'
           '<p><b>F0024</b>　左侧存在竞争定位，延伸到 32 kb 仍有歧义。即使跨接稳定，也需要区分替代单倍型和重复拷贝。</p>')]
    r,=[r for r in table(root/'pao/nested.tsv') if r['target']=='GCF_016746365']
    length=int(r['outer_end'])-int(r['outer_start'])
    body=f"""<h3>F0014　·　{length:,} bp 外层元件</h3>
<svg viewBox="0 0 440 140" role="img" aria-label="Pao 两个长末端重复之间，靠右侧有一段 212 bp 核心">
<path stroke="#56666d" stroke-width="3" d="M0 65H440"/>
<rect x="24" y="45" width="392" height="40" rx="3" fill="#cce4df"/>
<path fill="#127568" d="M24 45h15v40H24zM401 45h15v40h-15z"/>
<rect x="365" y="45" width="11" height="40" fill="#bc6c22"/>
<g font-size="15" fill="currentColor" text-anchor="middle">
<text x="203" y="70">Pao 内部</text><text x="325" y="22">短核心　212 bp</text>
<path stroke="#bc6c22" d="M370 26V45"/><text x="71" y="108">LTR　294 bp</text>
<text x="369" y="108">LTR　292 bp</text></g></svg>
<p>外层靶位重复长 5 bp，内层长 2 bp。按三个组装的同位宿主背景合并后，仅有一个携带短核心的位置。图按 GCF 正链近似比例绘制。</p>"""
    opts.append(('嵌套结构',body))
    body='<h3>分段重采样　·　F0014 的近邻</h3>'
    names={'whole':'全段','left':'左近端','right':'右近端','distal':'远端'}
    for r in table(root/'pao/splits.tsv'):
        if r['panel']!='conservative':continue
        near=r['split'].split('|')[0].split(',')[1]
        body+=bar(names[r['segment']]+'　'+escape(near),int(r['frequency']),int(r['replicates']),
                  '#00776c' if near=='S02' else '#b56825')
    body+='<p>四拷贝面板。S02 来自 santomea，P18 来自 yakuba。不同区段给出不同的近邻。无根树不能确定插入顺序。</p>'
    opts.append(('拷贝关系',body))
    return tabs('tests',opts)


CSS+='.ends{display:grid;grid-template-columns:repeat(3,1fr);text-align:center;gap:5px;font-size:14px}.ends div{background:#f3f5f2;padding:8px 2px}.ends strong{display:block;font-size:22px}'

def render(root,dest):
    md = Path(__file__).resolve().parents[3]/'docs/POPULATION.zh-CN.md'
    text = re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',md.read_text().split('\n',1)[1])
    html = subprocess.check_output(['pandoc','--wrap=none','-f','gfm','-t','html5'],input=text,text=True)
    html = html.replace('<table','<div class="wide"><table').replace('</table>','</table></div>')
    dest.write_text(f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>TEvoX alpha.23 · 果蝇 TE 插入证据复核</title><style>{CSS}</style></head>
<body><header><div><small>TEvoX　 /　 0.5.0-alpha.23　　 果蝇比较基因组</small>
<h1>长短型共存与 Pao 嵌套史</h1>
<p>排除 DNAREP1_DM 和 TART_DV 后，未新增能独立支持 <i>D. yakuba</i> 与 <i>D. erecta</i> 分支的 TE 插入。</p></div></header>
<main><div class="grid"><article><h2>样本与接头</h2>{samples(root)}</article>
<article><h2>重复背景与插入方向</h2>{history(root)}</article></div>
<section>{html}</section></main></body></html>""")


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('validation',type=Path)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('choose a new file')
    render(a.validation,a.output)
