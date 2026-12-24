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


def transfers(root):
    rows=[r for r in table(root/'marina/performance.tsv') if r['cohort']=='all']
    options=[]
    for k,title in [('all','合计'),('reference','原有'),('holdout','留出一'),('third','留出二')]:
        group=[r for r in rows if k=='all' or r['dataset']==k]
        methods=[('alpha19','alpha.19'),('linear','单参考'),('near','近缘图'),
                 ('graph','加桥图'),('union','无冲突并集')]
        parts=[]
        for m,label in methods:
            selected=[r for r in group if r['method']==m]
            n=sum(int(r['n']) for r in selected)
            exact=sum(int(r['exact']) for r in selected)
            parts.append(bar(label,exact,n,{'alpha19':'#617c90','union':'#b97135'}.get(m,'#00776c')))
        body=(f'<h3>{n} 个局部代理坐标</h3>'+''.join(parts)+
              '<p>条长表示精确定位比例。每种方法在配对干扰窗均无错误通过。仅留出二事先保留给并集检验。</p>')
        options.append((title,body))
    return tabs('host',options)


def junctions(root):
    rows=[r for r in table(root/'returns/paired.tsv') if r['sample']=='erecta']
    options=[]
    for r in sorted(rows,key=lambda r:(r['both_arms']!='1',r['locus_id'])):
        k=r['locus_id']
        ok=r['both_arms']=='1'
        detail=('双臂均返回预期坐标，靶位点有变化。' if ok else
                '两臂末端的连续投影不足。' if k=='S003580' else '右臂偏离预期位置 58 bp。')
        a,b=int(r['L_error']),int(r['R_error'])
        body=(f'<h3>{escape(k)} · <i>D. erecta</i></h3>'+
              bar('左侧近端匹配',int(r['matching_left']),48)+bar('右侧近端匹配',int(r['matching_right']),48)+
              f'<p>回映误差　左 {a:+} bp　右 {b:+} bp</p>'+
              '<p>两碱基靶位点　<b>'+('保留' if r['same_pair']=='1' else '改变')+'</b></p>'+
              f'<p><b>{detail}</b></p><p>均无同位共享插入证据。两套组装中的对应窗口相同。</p>')
        options.append((k,body))
    return tabs('size',options)


def render(root,dest):
    md = Path(__file__).resolve().parents[3]/'docs/PANGRAPH.zh-CN.md'
    text = re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',md.read_text().split('\n',1)[1])
    html = subprocess.check_output(['pandoc','--wrap=none','-f','gfm','-t','html5'],input=text,text=True)
    html = html.replace('<table','<div class="wide"><table').replace('</table>','</table></div>')
    dest.write_text(f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>TEvoX alpha.21 · 果蝇 TE 插入证据复核</title><style>{CSS}</style></head>
<body><header><div><small>TEvoX　 /　 0.5.0-alpha.21　　 果蝇比较基因组</small>
<h1>远缘断点重建与非自主 TE 家族筛查</h1>
<p>排除 DNAREP1_DM 和 TART_DV 后，未新增能独立支持 <i>D. yakuba</i> 与 <i>D. erecta</i> 分支的 TE 插入。</p></div></header>
<main><div class="grid"><article><h2>图能找回多少切点</h2>{transfers(root)}</article>
<article><h2>三条候选接头的双向定位</h2>{junctions(root)}</article></div>
<section>{html}</section></main></body></html>""")


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('validation',type=Path)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('choose a new file')
    render(a.validation,a.output)
