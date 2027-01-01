"""Optional independent SciPy/statsmodels comparison. No networking or API calls."""
import csv
import sys
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import numpy as np
import scipy
from scipy import stats
import statsmodels
from statsmodels.stats.multitest import multipletests

HERE=Path(__file__).resolve().parent

def read(name):
    with (HERE/name).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def scipy_signs(d,alt="two-sided"):
    d=np.asarray(d,dtype=np.int64)
    r=stats.permutation_test((d,),np.sum,permutation_type="samples",alternative=alt,
                             n_resamples=np.inf,vectorized=True)
    check(len(r.null_distribution)==2**d.size, "assignment count")
    # A second invocation treats A and B as paired arrays instead of a single vector.
    if alt=="two-sided":
        s=stats.permutation_test((d+30, np.full(d.size,30,dtype=np.int64)),
             lambda b,a,axis: np.mean(b-a,axis=axis), permutation_type="samples",
             alternative="two-sided",n_resamples=np.inf,vectorized=True)
        check(r.pvalue==s.pvalue,"mean v. sum")
    return r.pvalue

def main():
    print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__,
          "statsmodels",statsmodels.__version__)
    check(scipy_signs([1]*6)==1/32, "independent signs")
    check(scipy_signs([1]*6,"greater")==1/64 and scipy_signs([-1]*6,"greater")==1,"orientation")
    check(scipy_signs([1]*5+[0])==1/16 and scipy_signs([0]*6)==1,"zero multiplicity")
    # Independently build the 20 allowed assignments by choosing positions.
    left=np.array([31,31,31,30,30,30])
    right=np.array([30,30,30,31,31,31])
    z=np.zeros((20,6),dtype=bool)
    for j,positions in enumerate(combinations(range(6),3)):
        z[j,list(positions)]=True
    scores=(np.where(z,left,right)-np.where(z,right,left)).sum(axis=1)
    check(sorted(scores.tolist())==[-6]+[-2]*9+[2]*9+[6], "balanced assignment law")
    check(np.mean(abs(scores)>=6)==.1 and np.mean(abs(np.array([6,-6]))>=6)==1,"restricted tails")
    check(np.mean([scipy_signs(d)<=.05 for d in np.where(z,left-right,right-left)])==.1,"naive size")
    # Read all 64 ordered samples and recompute their weights without using source probabilities.
    raw=read("tables/skew_samples.csv")
    check(len({r["sample"] for r in raw})==64,"sample support")
    weight=0
    for r in raw:
        d=list(map(int,r["sample"].split()))
        p=scipy_signs(d)
        check(p==float(F(r["full_flips_p"])),"sample tail")
        if p<=.05:
            weight+=9**d.count(1)
    check(weight==531442,"rejection mass per million")
    votes=[1,2,3,4,5,6,7,-20]
    values=[stats.binomtest(7,8,p=.5,alternative="two-sided").pvalue,
            stats.wilcoxon(votes,alternative="two-sided",method="exact").pvalue,
            scipy_signs(votes)]
    check(values==[float(F(x["p"])) for x in read("tables/statistics.csv")],"three tests")
    # Verify SciPy lower-tail folding convention on signed two-sided, absolute greater, and absolute two-sided.
    def abs_sum(x, axis=None):
        return np.abs(np.sum(x, axis=axis))
    for vec, expected_triple in [
        ([1] * 6, (1 / 32, 1 / 32, 1 / 16)),
        ([1, 1, 1, 1, 1, 1, -6], (1.0, 1.0, 1 / 32)),
        (votes, (55 / 64, 55 / 64, 3 / 8)),
    ]:
        arr = np.asarray(vec, dtype=np.int64)
        got_triple = tuple(
            float(stats.permutation_test(
                (arr,), fn, permutation_type="samples",
                n_resamples=np.inf, alternative=alt, vectorized=True,
            ).pvalue)
            for fn, alt in ((np.sum, "two-sided"), (abs_sum, "greater"), (abs_sum, "two-sided"))
        )
        check(got_triple == expected_triple, "SciPy folded-statistic convention")
    rows=read("data/paired_panel.csv")
    base_raw_p=None
    for case in ("base","one_sign_changed"):
        results=[r for r in read("tables/panel.csv") if r["panel"]==case]
        raw_p=[]
        for r in results:
            subset=[a for a in rows if a["protein"]==r["protein"]]
            check([a["pair"] for a in subset]==["D"+str(i) for i in range(1,7)],"pair order")
            # Work in integer eighths to keep all inclusive tail comparisons exact.
            v=np.array([8*(float(a["B_log2"])-float(a["A_log2"])) for a in subset])
            check(np.array_equal(v,np.rint(v)),"quantization")
            if case!="base" and r["protein"]=="P04":
                v[0]*=-1
            raw_p.append(scipy_signs(v))
            check(raw_p[-1]==float(F(r["p"])),"raw panel")
        if case=="base":
            base_raw_p=list(raw_p)
        for method in ("BH","BY"):
            want=np.array([float(F(r[method])) for r in results])
            want_selected=np.array([bool(int(r[method+"_call"])) for r in results])
            alt=stats.false_discovery_control(raw_p,method=method.lower())
            selected,q=multipletests(raw_p,alpha=.05,method="fdr_"+method.lower())[:2]
            np.testing.assert_allclose(alt,want,rtol=0,atol=1e-14)
            np.testing.assert_allclose(q,want,rtol=0,atol=1e-14)
            np.testing.assert_array_equal(alt<=.05,want_selected)
            np.testing.assert_array_equal(selected,want_selected)
    # Verify library defaults on base six-protein p-values: SciPy BH (4) vs. statsmodels Holm-Sidak (0).
    default_scipy = stats.false_discovery_control(base_raw_p)
    with np.errstate(divide="ignore"):
        default_sm_sel, default_sm_q = multipletests(base_raw_p, alpha=.05)[:2]
    check(np.all(np.isfinite(default_sm_q)) and int(np.sum(default_scipy <= .05)) == 4 and int(np.sum(default_sm_sel)) == 0, "library defaults")
    # Verify 9-pair 1,000-protein 5% BY boundary (584 -> 0, 585 -> 585) in both libraries.
    for k_min, expect_calls in ((584, 0), (585, 585)):
        ps_9 = [2 / 512] * k_min + [20 / 512] * (1000 - k_min)
        q_sp = stats.false_discovery_control(ps_9, method="by")
        sel_sm = multipletests(ps_9, alpha=.05, method="fdr_by")[0]
        check(int(np.sum(q_sp <= .05)) == expect_calls and int(np.sum(sel_sm)) == expect_calls, "9-pair BY crossing")
    print("PASS | 64 samples, constrained control, reversal, zeros, SciPy folding and three statistics")
    print("PASS | 2 panels x 6 rows x 2 corrections, defaults and 9-pair 584/585 BY boundary agree")

if __name__=="__main__":
    main()
