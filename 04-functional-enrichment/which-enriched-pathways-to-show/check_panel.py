"""Check decoded pathway IDs against a shipped request and the exhaustive local results.
This checks set membership after decoding. It does not parse workflow reply files.
"""
import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path
from check_ten import check

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / "results" / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def minima(n, s):
    if n == 58 and s == 59:
        return [{r["id"] for r in read("panels.csv") if r["method"] == "coverage"}]
    if n == 58 and s == 58:
        return [set(r["ids"].split()) for r in read("slack58_panels.csv")]
    return [
        set(r["panel"].split())
        for r in read("minimum_covers.csv")
        if int(r["terms"]) == n and int(r["slack"]) == s
    ]


def evaluate(request, ids):
    raw = request.read_bytes()
    rows = [r for r in read("request_targets.csv") if r["sha256"] == sha256(raw).hexdigest()]
    check(len(rows) == 1, "request bytes must match one of the six packaged examples")
    data = json.loads(raw)
    active = set(data["active_genes"])
    sets = {t["id"]: set(t["genes"]) & active for t in data["terms"]}
    check(len(set(ids)) == len(ids) and set(ids) <= sets.keys() and ids, "empty, repeated or unknown ID")
    missed = active - set().union(*(sets[i] for i in ids))
    private = {i: sorted(sets[i].difference(*(sets[j] for j in ids if j != i))) for i in ids}
    s = data["unexplained_gene_slack"]
    opt = minima(len(sets), s)
    panel = set(ids)
    minimum = int(rows[0]["local_min_size"])
    check(opt and all(len(p) == minimum for p in opt), "local minima")
    feasible = len(missed) <= s
    check(not feasible or len(ids) >= minimum, "feasible panel better than local minimum")
    check((panel in opt) == (feasible and len(ids) == minimum), "objective or local table conflict")
    return dict(
        example=rows[0]["file"],
        actual_size=len(ids),
        unexplained_gene_slack=s,
        covered=len(active) - len(missed),
        missed=len(missed),
        omitted=sorted(missed),
        feasible=feasible,
        private_hits=private,
        each_has_private_hit=all(private.values()),
        matches_a_local_optimum=panel in opt,
        local_min_size=minimum,
        local_optima=len(opt),
        in_every_local_optimum=sorted(set.intersection(*opt)),
        workflow_reply_checked=False,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("request", type=Path, help="one unchanged JSON file under examples")
    p.add_argument("ids", type=Path, help="text file containing whitespace-separated decoded term IDs only")
    args = p.parse_args()
    try:
        result = evaluate(args.request, args.ids.read_text(encoding="utf-8-sig").split())
        print(json.dumps(result, indent=2))
        if not result["feasible"]:
            raise SystemExit(1)
    except (ValueError, OSError) as exc:
        p.error(str(exc))
