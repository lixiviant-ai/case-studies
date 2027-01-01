"""Create an offline teaching figure from assignments.csv. No data entry or network."""
from pathlib import Path
import csv
from itertools import product
from collections import Counter
from fractions import Fraction as F
from html import escape

ROOT=Path(__file__).resolve().parent
def card(block,text):
    key,title,lead,explanation,action=text
    rows=[r for r in block if r['design']==key]
    observed=next(r["treatment_positions"] for r in rows if r["observed"]=="1")
    grid={}
    for r in rows:
        code=tuple(int(a!=b) for a,b in zip(observed,r["treatment_positions"],strict=True))
        grid[code]=int(r["extreme_for_observed"])
    n=len(rows)
    extreme=sum(grid.values())
    assert extreme==2
    p=F(extreme,n)
    stat="0.10" if p==F(1,10) else f"{float(p):g}"
    values=Counter(int(r["signed_sum"]) for r in rows)
    classes={None:"off",1:"hit",0:"in"}
    dots=''.join('<span class="'+classes[grid.get(code)]+'"></span>' for code in product((0,1),repeat=6))
    hist="".join(f'<td>{values[j]}</td>' for j in range(-6,7,2))
    return f"""<section id="{key}" aria-labelledby="{key}-h">
  <div class="copy"><h2 id="{key}-h">{escape(title)}</h2><p>{escape(lead)}</p>
  <p class="p">p = {stat}</p><b>{extreme} of {n} assignments tie the observed absolute sum.</b>
  <p>{escape(explanation)}</p></div>
  <div class="visual"><div class="grid" role="img" aria-label="{extreme} extreme, {n-extreme} other allowed and {64-n} impossible swap patterns.">{dots}</div>
  <div class="legend"><span><i class="hit"></i>Extreme</span><span><i class="in"></i>Other allowed</span><span><i class="off"></i>Impossible</span></div>
  <table><caption>Assignments by signed sum</caption><thead><tr><th>−6</th><th>−4</th><th>−2</th><th>0</th><th>2</th><th>4</th><th>6</th></tr></thead>
  <tbody><tr>{hist}</tr></tbody></table></div>
  <p class="next"><strong>Check the protocol.</strong> {escape(action)}</p></section>"""

template="""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Six positive differences | A paired sign-flip example</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#fcfbf7;color:#122d3e;font:17px/1.55 system-ui,sans-serif}
main{max-width:1030px;margin:0 auto;padding:3rem 2rem}small{font-weight:750;letter-spacing:.1em;font-size:.8rem;color:#00665f}
h1,h2,.p{font-family:Georgia,serif;line-height:1.07;letter-spacing:-.02em}h1{font-size:clamp(2.35rem,5vw,3.7rem);margin:.4em 0 .3em}
h2{font-size:1.85rem;margin:0}.p{font-size:3rem;margin:.36em 0 .12em;color:#a33a10;font-weight:bold}
header p{max-width:790px;margin:0 0 1.5rem}fieldset{border:0;padding:0;margin:0;display:flex;gap:.6rem;flex-wrap:wrap}
legend{padding:0 0 .65rem;color:#395460;font-weight:600;font-size:.94rem}
label{position:relative;cursor:pointer;display:block}input{position:absolute;opacity:0}
label span{display:block;border:1px solid #87999c;padding:.55em .98em;border-radius:6px;font-weight:600}
input:checked+span{background:#075c5a;border-color:#075c5a;color:white}input:focus-visible+span{outline:3px solid #af440f;outline-offset:3px}
section{border-top:1px solid #adc0bb;padding-top:1.7rem;margin-top:1.6rem;display:grid;grid-template-columns:1fr 1fr;gap:1.4rem 2.6rem}
.copy p:last-child{margin-bottom:0}.visual{align-self:center;margin-top:.5rem}
.grid{display:grid;grid-template-columns:repeat(16,1fr);align-items:center;gap:clamp(4px,.72vw,9px);margin:0 .2rem}
.grid span,i{display:inline-block;border-radius:100%;aspect-ratio:1}
.hit{background:#a33a10;transform:rotate(45deg);border-radius:0!important}.in{background:#006c69}.off{border:1.4px solid #92a6ab}
.legend{display:flex;justify-content:space-between;gap:.3em;flex-wrap:wrap;margin:1rem 0 1.6rem;font-size:.84rem}
i{width:.78em;margin-right:.5em}table{width:100%;border-collapse:collapse;text-align:center;table-layout:fixed;font-size:1rem}
caption{text-align:left;font-size:.92rem;font-weight:650;margin:.3rem 0}.next{grid-column:1/-1;background:#e6efeb;padding:.9rem 1.1rem;margin:0}
th,td{padding:.38em 0;border-bottom:1px solid #c8d7d2}th{background:#eff3f0}
footer{font-size:.93rem;color:#405968;margin-top:1.2rem}summary{cursor:pointer;font-weight:650}
@media(max-width:780px){main{padding:1.6rem 1rem}section{grid-template-columns:1fr}fieldset{display:grid;grid-template-columns:1fr}
.visual{width:100%;max-width:520px}body{font-size:16px}.legend{font-size:.77rem}.p{font-size:2.6rem}}
@media screen {main:has(#d1:checked) section:not(#independent),main:has(#d2:checked) section:not(#balanced),main:has(#d3:checked) section:not(#shared){display:none}}
@media print{fieldset{display:none}section{break-inside:avoid}.grid,.legend{print-color-adjust:exact}}
</style></head>
<body><main><header><small>LIXIVIANT &nbsp; / &nbsp; SYNTHETIC EXAMPLE</small><h1>Six positive differences. What could flip?</h1>
<p>Every B minus A difference is +1. The observed sum is +6. Keep all six numbers fixed and change the rule that assigned the labels.</p></header>
<fieldset><legend>Choose the assignment rule</legend>
<label><input type="radio" name="rule" id="d1" checked><span>Six independent choices</span></label>
<label><input type="radio" name="rule" id="d2"><span>Exactly three on the left</span></label>
<label><input type="radio" name="rule" id="d3"><span>One choice, six readings</span></label></fieldset>
<!--CARDS-->
<footer><details><summary>How the example works</summary>
<p>Under the sharp null, treatment changes no response. The first two designs have fixed left minus right contrasts of +1, +1, +1, −1, −1, −1. Treatment B was observed on the left for pairs 1–3 and on the right for pairs 4–6. In the third design the left value exceeds the right by one at every reading and B was assigned once to the left.</p>
<p>Each position represents a subset of the six label swaps relative to the observed data. The top left is no swaps and the bottom right swaps everything. Within each design, all allowed assignments have the same probability. Count both tails, including ties, of the absolute sum. The small table counts assignments before taking absolute values.</p></details>
<p>This illustration uses synthetic numbers and a specified sharp null. It cannot identify the assignment rule from the measurements. All calculations are local.</p></footer></main></body></html>"""
cases=[
 ("independent","Six independently randomized pairs","Each pair has its own fair choice of which side receives B. All 64 swap patterns are possible.",
 "Only the observed labels and their complete reversal reach an absolute sum of six.",
 "Could the third pair have switched sides on its own, with probability one half given all the others? Check every pair."),
 ("balanced","Six pairs with a balance constraint","The protocol randomly picks exactly three of the six left positions for B. Each of the 20 choices has the same probability.",
 "The protocol rules out 44 patterns. A lone switch would break the balance even though each side has a 50% chance within a pair.",
 "Was balance required in advance, or did it happen by chance? Use the recorded allocation rule."),
 ("shared","One randomized pair measured six times","One fair choice assigned B. All six technical readings inherit that choice.",
 "Either all signs stay put or all reverse. Both allowed outcomes have absolute sum six, so this test cannot distinguish them.",
 "Which rows share the same assignment? Repeated readings can improve measurement precision while leaving the number of assignments unchanged.")]
if __name__=="__main__":
    with (ROOT/"tables/assignments.csv").open(encoding="utf-8",newline="") as f:
        data=list(csv.DictReader(f))
    cards="\n".join(card(data,c) for c in cases)
    (ROOT/"explore.html").write_bytes(template.replace("<!--CARDS-->",cards).encode())

