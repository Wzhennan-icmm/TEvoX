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


def host(root):
    blocks = table(root/'ancestral/marina/blocks.tsv')
    rows = {r['locus_id']:r for r in table(root/'ancestral/marina/summary.tsv') if r['level']=='deep'}
    options = []
    for key,label in [('MARINA','dm6'),('sim_pivot','droSim1'),('sec_pivot','droSec1'),('merge_clades','合并外群')]:
        r = rows[key]
        a,b = int(r['left_missing']),int(r['right_missing'])
        bars = []
        for t in blocks:
            if t['locus_id']==key and t['level']=='deep':
                x,w = int(t['start_offset']),int(t['length'])
                bars.append(f'<rect x="{900+x}" width="{w}" height="118"><title>{x} … {x+w} bp</title></rect>')
        body = f"""<h3>重建 {r['called_bp']} / 1,800 bp，中心缺 {a+b} bp</h3>
        <svg viewBox="0 0 1800 118" role="img" aria-label="远缘恢复区块，橙色为接头两侧未解析区">
        <rect width="1800" height="118" fill="#e8eeeb"/><rect x="{900-a}" width="{a+b}" height="118" fill="#f7d8b6"/>
        <g fill="#006a62">{''.join(bars)}</g><path stroke="#8c4214" stroke-width="6" d="M900 0v118"/></svg>
        <div class="axis"><span>−900 bp</span><span>假定接头</span><span>+900 bp</span></div>
        <p>绿色为有支持的区块，橙色区间从接头向左延伸 {a} bp，向右延伸 {b} bp。{r['spanning_groups']} 个外群组连续跨越。</p>"""
        options.append((label,body))
    return tabs('host',options)


def contamination(root):
    rows = table(root/'paired/metrics.tsv')
    options = []
    for k,label,measure,total in [('blind','留出基因','any_tp','genes'),('blind','留出碱基','tp_bp','truth_bp'),
                                  ('pilot','首轮基因','any_tp','genes'),('pilot','首轮碱基','tp_bp','truth_bp')]:
        body = '<h3>已知宿主片段的检出率</h3>'
        for method,title,shade in [('names','产物同名','#647d95'),('paired','双向配对','#006a62')]:
            r, = [r for r in rows if r['panel']==k and r['group']=='spliced' and r['method']==method]
            n,m = int(r[measure]),int(r[total])
            body+=f'<div class="bar"><div>{title}<b>{n:,} / {m:,}　{n/m:.1%}</b></div>'
            body+=f'<div class="rail"><i style="width:{100*n/m}%;background:{shade}"></i></div></div>'
        body+='<p>每组 48 个基因。基因计数以覆盖至少一个真值碱基为准。详见下文的误屏蔽统计。</p>'
        options.append((label,body))
    return tabs('size',options)


def render(root,dest):
    md = Path(__file__).resolve().parents[3]/'docs/STRUCTURE.zh-CN.md'
    text = re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',md.read_text().split('\n',1)[1])
    html = subprocess.check_output(['pandoc','--wrap=none','-f','gfm','-t','html5'],input=text,text=True)
    html = html.replace('<table','<div class="wide"><table').replace('</table>','</table></div>')
    dest.write_text(f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>TEvoX alpha.20 · 果蝇 TE 插入证据复核</title><style>{CSS}</style></head>
<body><header><div><small>TEvoX　 /　 0.5.0-alpha.20　　 果蝇比较基因组</small>
<h1>祖先宿主区块与 TE 参考库净化</h1>
<p>排除 DNAREP1_DM 和 TART_DV 后，未新增能独立支持 <i>D. yakuba</i> 与 <i>D. erecta</i> 分支的 TE 插入。</p></div></header>
<main><div class="grid"><article><h2>MARINA 断点两侧恢复了多少</h2>{host(root)}</article>
<article><h2>转录本筛查可以补回多少漏检</h2>{contamination(root)}</article></div>
<section>{html}</section></main></body></html>""")


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('validation',type=Path)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('choose a new file')
    render(a.validation,a.output)
