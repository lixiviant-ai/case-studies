"""Synthetic five-plex capacity exercise for offline verification. No service calls.
Limited to one shared pool and equally bounded physical reference channels.
The companion README explains the elementary necessity and sufficiency checks.
"""
import argparse
from itertools import product
from math import ceil
from pathlib import Path
from pilot import ROOT, table, require

def exercise(dest):
    dest.mkdir(exist_ok=True,parents=True)
    price_menu(dest)
    rows=[]
    # Each ten-channel plex starts with one required copy. All copies use
    # the same pool. Only one named channel or one unknown channel may fail.
    # 30 and 120 below are thousandths of a log2 unit.
    for scope,use in (("A-B",(0,1)),("all_pairs",range(5))):
        for fault,need in (("none",1),("one_located_loss",2),("one_unlocated_error",3)):
            for eps in (20,30,50):
                for limit in (80,120,200):
                    eligible=[]
                    for layout in product((1,2,3),repeat=5):
                        if min(layout[j] for j in use)>=need and 4*eps<=limit:
                            eligible.append(layout)
                    best=min(eligible,key=lambda x:(sum(x),x),default=None)
                    if best:
                        cost=sum(best)
                        require(cost==5+len(use)*(need-1),"minimum slot count")
                        if scope=="A-B":
                            # Keep A and B fixed. Every other plex uses one slot.
                            n=max(2,ceil((43+2*(need-1))/9))
                            total_refs=n+2*(need-1)
                            slots=lambda m: 9*m-2*(need-1)
                        else:
                            # Adding a plex extends the protection requirement.
                            n=ceil(43/(10-need))
                            total_refs=n*need
                            slots=lambda m:(10-need)*m
                        require(slots(n-1)<43<=slots(n),"43-position capacity")
                    else:
                        require(4*eps>limit,"unexpected shortfall")
                    rows.append(dict(scope=scope,scenario=fault,per_channel_bound=eps/1000,
                        diameter_limit=limit/1000,finite_worst_diameter_if_protected=4*eps/1000,
                        tested_layouts=243,passing_layouts=len(eligible),
                        minimum_layout_A_to_E=" ".join(map(str,best)) if best else "none",
                        total_refs_at_five_plexes=cost if best else "",
                        nonref_slots_at_five_plexes=50-cost if best else "",
                        min_plexes_for_43_nonrefs=n if best else "",
                        total_refs_at_that_capacity=total_refs if best else ""))
    table(dest,"illustrative_layouts.csv",rows)
    core=[r for r in rows if r["per_channel_bound"]==0.03 and r["diameter_limit"]==0.12]
    require([r["total_refs_at_five_plexes"] for r in core]==[5,7,9,5,10,15],"main comparison")
    require([r["min_plexes_for_43_nonrefs"] for r in core]==[5,5,6,5,6,7],"capacity comparison")
    table(dest,"capacity.csv",core)
    # One didactic contradiction. Inputs are offsets from a common origin.
    # Keep the two admissible ranges separate.
    examples=[]
    for omitted,good_A in (("A2",0),("A1",300)):
        c_lo, c_hi=good_A-60,good_A+60
        examples.append(dict(omitted=omitted,correction_low=c_lo/1000,
                         correction_high=c_hi/1000,corrected_low=(150-c_hi)/1000,
                         corrected_high=(150-c_lo)/1000))
    table(dest,"disagreement.csv",examples)
    print("Illustrative slot counts for A-B then all pairs")
    print([r["total_refs_at_five_plexes"] for r in core])
    print("Layouts are hypothetical, subject to the stated bounds and loss assumptions.")

def price_menu(dest):
    # A and B each start with a permanent budgeted position (which can
    # still fail). Each can take zero or one additional position.
    choices={"A":{"none":(0,None),"standard":(1,30),"tighter":(4,10)},
             "B":{"none":(0,None),"standard":(2,30),"tighter":(5,10)}}
    plans=[]
    for a,b in product(choices["A"],choices["B"]):
        eps={"A0":30,"B0":30}
        price=0
        for side,tier in (("A",a),("B",b)):
            cost,e=choices[side][tier]
            price+=cost
            if e is not None:
                eps[side+"1"]=e
        for k in (0,1):
            cases=[]
            for lost in (["none"]+list(eps) if k else ["none"]):
                remaining=[[e for c,e in eps.items() if c!=lost and c[0]==s] for s in ("A","B")]
                width=2*sum(min(vals) for vals in remaining) if all(remaining) else float("inf")
                cases.append((lost,width))
            worst=max(w for c,w in cases)
            plans.append(dict(located_losses=k,spare_A=a,spare_B=b,added_price_units=price,
                              total_ref_slots=3+len(eps),worst_diameter_log2="unbounded" if worst==float("inf") else worst/1000,
                              example_worst_loss=next(c for c,w in cases if w==worst)))
    table(dest,"price_menu.csv",plans)
    summary=[]
    for k in (0,1):
        for limit in (40,60,80,100,120):
            eligible=[r for r in plans if r["located_losses"]==k and r["worst_diameter_log2"]!="unbounded" and r["worst_diameter_log2"]<=limit/1000]
            best=min(eligible,key=lambda r:r["added_price_units"],default={})
            summary.append(dict(located_losses=k,diameter_limit=limit/1000,eligible_layouts=len(eligible),
                                minimum_added_price_units=best.get("added_price_units","no feasible layout"),
                                spare_A=best.get("spare_A",""),spare_B=best.get("spare_B","")))
    require([s["minimum_added_price_units"] for s in summary]==[9,9,4,4,0,"no feasible layout","no feasible layout",9,9,3],"price grid")
    table(dest,"price_frontier.csv",summary)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT/"replayed")
    exercise(p.parse_args().out)
