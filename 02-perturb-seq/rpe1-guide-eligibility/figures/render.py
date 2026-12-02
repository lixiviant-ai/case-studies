"""Render the two guide and batch eligibility panels from the public tables."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
results = here.parent / "results"
batch = pd.read_csv(results / "batch_coverage.csv")
summary = pd.read_csv(results / "comparison_summary.csv")
screen = summary[summary.method == "Lixiviant Screen"].set_index("policy")
inc, exc = screen.loc["include"], screen.loc["exclude"]
cut = int(batch.minimum_per_arm.iloc[0])
passed = batch.SLC1A5_qualifies.astype(bool)
example = batch.loc[batch.gem_group == 18].iloc[0]

paper, ink, muted, accent = "#fbfaf5", "#1c2528", "#535e60", "#00695e"
mpl.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","svg.hashsalt":"rpe1-batches"})
fig = plt.figure(figsize=(16,9),dpi=100,facecolor=paper)
def label(x,y,s,size=16,color=ink,weight="normal"):
    fig.text(x,y,s,fontsize=size,color=color,weight=weight,va="center")
label(.055,.93,"Which cells stay, and which batches qualify?",34,weight="bold")
label(.055,.858,f"RPE1 Perturb-seq   /   {inc.file_cells:,} cells in file   /   {inc.in_scope:,} across three selected groups",17,muted)
fig.add_artist(plt.Line2D([.055,.945],[.805,.805],transform=fig.transFigure,color="#b7c0bc"))
label(.055,.748,"A   Guide rule",22,weight="bold")
label(.49,.748,"B   SLC1A5 cells per GEM group",22,weight="bold")
label(.055,.648,f"{exc.retained:,}",36,weight="bold")
label(.055,.589,"cells with a single guide",16,muted)
label(.055,.493,f"{inc.retained:,}",36,accent,"bold")
label(.055,.432,"cells with annotated pairs allowed",16,muted)
colors=["#afb9b7","#556768",accent]
ax=fig.add_axes([.055,.337,.355,.045],facecolor=paper)
offset=0
for key,c in zip(["controls","TFAM","SLC1A5"],colors):
    ax.barh(0,inc[key],left=offset,color=c,height=1)
    offset+=inc[key]
ax.set(xlim=(0,inc.retained),ylim=(-.5,.5)); ax.axis("off")
for idx,(key,name,c) in enumerate(zip(["controls","TFAM","SLC1A5"],["Controls","TFAM","SLC1A5"],colors)):
    x=.055+.121*idx
    label(x,.294,name,15,muted)
    label(x,.25,f"{inc[key]:,}",18,weight="bold")
ax=fig.add_axes([.528,.31,.412,.328],facecolor=paper)
ax.set_axisbelow(True)
ax.grid(axis="y",color="#dfe2db")
ax.scatter(batch.gem_group[passed],batch.SLC1A5[passed],s=41,color=accent,zorder=3)
ax.scatter(batch.gem_group[~passed],batch.SLC1A5[~passed],s=55,marker="D",facecolor=paper,edgecolor=ink,zorder=4)
ax.axhline(cut,color=ink,linestyle=(0,(5,4)),lw=1.3)
ax.set(xlim=(-1,58),ylim=(0,60),xticks=[1,10,20,30,40,50,56],yticks=[0,12,24,36,48,60])
ax.set_xlabel("GEM group",fontsize=13,color=muted)
ax.tick_params(labelsize=12,colors=muted,length=0,pad=6)
for side in ax.spines.values(): side.set_visible(False)
ax.annotate("18",xy=(18,example.SLC1A5),xytext=(16,7),fontsize=14,weight="bold",
            arrowprops=dict(arrowstyle="->",color=ink,lw=1.4),color=ink)
label(.49,.212,f"GEM 18     {example.controls} controls  /  {example.SLC1A5} treated  /  one cell short",16,weight="bold")
label(.49,.161,f"●  {sum(passed)} qualify     ◇  {sum(~passed)} below minimum     – –  {cut} cells per arm",14,muted)
fig.add_artist(plt.Line2D([.055,.945],[.113,.113],transform=fig.transFigure,color="#b7c0bc"))
label(.055,.065,"Replogle et al. (2022)  ·  Lederer & La Manno (2024)  ·  Zenodo 12517650  ·  CC BY 4.0  ·  lixiviant.ai",13,muted)
fig.savefig(here/"eligibility.png",metadata={"Software":"Matplotlib"})
svg=here/"eligibility.svg"
fig.savefig(svg,metadata={"Date":None,"Creator":"Matplotlib","Title":"Guide and batch eligibility in Replogle RPE1"})
svg.write_bytes(("\n".join(line.rstrip() for line in svg.read_text(encoding="utf-8").splitlines())+"\n").encode())
