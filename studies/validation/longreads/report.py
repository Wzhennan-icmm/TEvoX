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


def chart(rows,caption,color):
    n=int(rows[0]['n'])
    assert len(rows)==24 and [int(r['offset']) for r in rows]==list(range(-12,12))
    values=[int(r['exact']) for r in rows]
    bars=[]
    for i,y in enumerate(values):
        x=16*i+4
        h=52*y/n
        bars.append(f'<rect x="{x}" y="{56-h:.2f}" width="12" height="{h:.2f}" '
                    f'rx="2" fill="{color}"><title>{i-12:+d} bp · {y}/{n}</title></rect>')
    return (f'<div class="axis"><span>{caption}</span><strong>每列 {min(values)}–{max(values)} / {n}</strong></div>'
            f'<svg style="margin:0" viewBox="0 0 388 60" role="img" aria-label="{caption}">'
            +''.join(bars)+'<path d="M0 30H388" opacity=".7" stroke="#364753" stroke-dasharray="3 3"/>'
            '<path d="M194 0V60" stroke="#bd6c27" stroke-width="2"/></svg>')


def loci(root):
    options=[]
    for k,label in [('F0019','S032538'),('F0006','S013793'),('F0026','F0026')]:
        row,=[r for r in table(root/'focus.tsv') if r['id']==k]
        body=f'<h3>{k}　·　{row["core_bp"]} bp 核心</h3>'
        path=root/'reads'
        yak=[r for r in table(path/'SRR12277927/positions.tsv') if r['id']==k]
        for c,side in enumerate(('左','右')):
            body+=chart([r for r in yak if int(r['cut'])==c],f'yakuba　长型{side}端','#00776c')
        ere=[r for r in table(path/'SRR10523781/isolated_positions.tsv') if r['id']==k]
        if ere:
            body+=chart(ere,'erecta　短型单记录组','#526e96')
        else:
            body+='<p>erecta 未得到可靠投影，短型未测。</p>'
        body+=('<div class="axis"><span>−12 bp</span><span>切点</span><span>+11 bp</span></div>'
               '<p>每条柱表示该位置匹配本种组装的读段比例。虚线为 50%。长型的两端来自同一批代表读段。'
               '图中按各自组装的正链显示。</p>')
        options.append((label,body))
    return tabs('locus',options)


def tests(root):
    rows=[r for r in table(root/'reads/zmw.tsv') if r['id']=='F0019' and r['row_gap']=='4']
    all_spots=int(rows[0]['spans'])
    body='<h3>S032538　·　erecta 短型</h3>'+bar('通过的记录',all_spots,all_spots,'#526e96')
    for r in rows:
        body+=bar('相邻行或任一端点 ≤ '+r['end_gap']+' bp',int(r['clusters']),all_spots,'#526e96')
    body+=bar('仅保留 200 bp 归并后的单记录组',int(r['singleton_plus'])+
              int(r['singleton_minus']),all_spots)
    body+='<p>相邻行取行号差 ≤4。合并后仍有正反两向支持。记录数与分组数仅用于检查重复计数的影响。</p>'
    results=[('归并',body)]
    body='<h3>yakuba　·　两个长度冲突</h3>'
    for r in table(root/'reads/evidence.tsv'):
        if r['status']!='DISCORDANT':continue
        n,m=int(r['independent']),int(r['opposed'])
        name=escape(r['id'])
        body+=bar(name+'　长型代表',n,n+m)+bar(name+'　相反长度',m,n+m,'#b66225')
    body+='<p>只比较通过质控的两类证据。相反长度还需确定序列来源。条形长度不能解释为群体等位频率。</p>'
    results.append(('冲突',body))
    data=table(root/'assay/metrics.tsv')
    body='<h3>模拟　·　每组 30 个位置</h3>'
    for pairs,caption,status in [(('intact','empty'),'与组装相符，判为支持','SUPPORTED'),
            (('alternate_long','alternate_short'),'与组装相反，判为冲突','DISCORDANT'),
            (('one_molecule',),'同一分子，保留为跨接','SPAN_ONLY'),
            (('split_host','duplicate_host','wrong_body'),'错误或不唯一，未获支持','NO_SUPPORT')]:
        hits=[r for r in data if r['scenario'] in pairs]
        body+=bar(caption,sum(int(r[status]) for r in hits),sum(int(r['n']) for r in hits))
    body+='<p>按预期判定的模拟位置占比。真实群体的变异和重复背景更复杂。</p>'
    results.append(('对照',body))
    return tabs('tests',results)


def render(root,dest):
    md = Path(__file__).resolve().parents[3]/'docs/LONGREADS.zh-CN.md'
    text = re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',md.read_text().split('\n',1)[1])
    html = subprocess.check_output(['pandoc','--wrap=none','-f','gfm','-t','html5'],input=text,text=True)
    html = html.replace('<table','<div class="wide"><table').replace('</table>','</table></div>')
    dest.write_text(f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>TEvoX alpha.22 · 果蝇 TE 插入证据复核</title><style>{CSS}</style></head>
<body><header><div><small>TEvoX　 /　 0.5.0-alpha.22　　 果蝇比较基因组</small>
<h1>S032538 的原始长读段与嵌套短型重复</h1>
<p>排除 DNAREP1_DM 和 TART_DV 后，未新增能独立支持 <i>D. yakuba</i> 与 <i>D. erecta</i> 分支的 TE 插入。</p></div></header>
<main><div class="grid"><article><h2>断点附近逐位匹配率</h2>{loci(root)}</article>
<article><h2>读段去重与反向证据</h2>{tests(root)}</article></div>
<section>{html}</section></main></body></html>""")


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('validation',type=Path)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('choose a new file')
    render(a.validation,a.output)
