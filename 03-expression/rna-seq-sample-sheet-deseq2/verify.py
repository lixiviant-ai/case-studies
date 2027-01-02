"""Independent arithmetic, contrast, deletion, shortlist, and manifest checks. Standard library only."""
import argparse, csv, hashlib, math
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
RAW_PINS = {
    'pasilla_gene_counts.tsv': 'ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad',
    'pasilla_sample_annotation.csv': '1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745',
}
DIRECTIONS_SHA256 = '5ccbfe88831f5cfca831aba2b3dbb4fb2d7743a4d920d0b78d5d2b48c858df01'


def read(name):
    with (root / name).open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter='\t' if name.endswith('.tsv') else ','))


def check_files():
    manifest = root / 'SHA256SUMS.txt'
    lines = [ln.strip() for ln in manifest.read_text(encoding='utf-8').splitlines() if ln.strip()]
    for line in lines:
        digest, name = line.split('  ', 1)
        actual = hashlib.sha256((root / name).read_bytes()).hexdigest()
        assert actual == digest, f"SHA-256 mismatch for {name}: {actual} != {digest}"
    print(f"SHA256SUMS.txt verified ({len(lines)} files).")


def rank(A):
    # Normalize only pivot rows. Retain all original columns after a deletion.
    B = {}
    for row in A:
        x = list(map(F, row))
        for j in range(len(x)):
            v = x[j]
            if v:
                if j not in B:
                    B[j] = [z / v for z in x]
                    break
                x = [z - v * w for z, w in zip(x, B[j])]
    return len(B)


def verify_bundled():
    # 1. Crosswalk and neutral mapping
    cw = read('results/crosswalk.csv')
    assert len(cw) == 7
    assert sum(r['keyed_condition'] != r['positional_condition'] for r in cw) == 6
    assert sum(r['keyed_layout'] != r['positional_layout'] for r in cw) == 2
    assert len(read('results/neutral_crosswalk.csv')) == 7

    # 2. Frozen 14,599-gene direction ledger -> exact sensitivity table
    mat = read('results/directions.csv')
    assert len(mat) == 14599
    assert hashlib.sha256((root / 'results/directions.csv').read_bytes()).hexdigest() == DIRECTIONS_SHA256
    sens_rows = read('results/sensitivity.csv')
    expected_sens = [(1, 8781, 7432, 232, 4), (3, 8148, 6912, 147, 0), (4, 7920, 6732, 131, 0), (7, 7456, 6337, 85, 0)]
    for row, (k, ret, opp, big, zero_arm) in zip(sens_rows, expected_sens):
        assert int(row['min_libraries_ge10']) == k
        sel = [r for r in mat if int(r['libraries_ge10']) >= k]
        opp_n = sum(int(r['id_direction']) * int(r['position_direction']) < 0 for r in sel)
        big_n = sum(int(r['id_twofold']) * int(r['position_twofold']) < 0 for r in sel)
        assert (len(sel), opp_n, big_n) == (ret, opp, big)
        assert (int(row['retained']), int(row['opposite_direction']), int(row['opposite_both_ge2x']), int(row['strong_with_zero_arm'])) == (ret, opp, big, zero_arm)

    # 3. Exploratory focal gene FBgn0000071 via Fraction arithmetic from focal.csv
    focal = read('results/focal.csv')
    assert len(focal) == 7
    cpms = [F(int(r['count']) * 1_000_000, int(r['depth'])) for r in focal]
    fm = {r['case']: r for r in read('results/focal_means.csv')}
    for case, idx in [('keyed', (4, 5, 6)), ('false_positional', (0, 1, 2))]:
        t_mean = sum(cpms[i] for i in idx) / 3
        u_mean = sum(cpms[i] for i in range(7) if i not in idx) / 4
        ratio = t_mean / u_mean
        assert math.isclose(float(t_mean), float(fm[case]['treated_mean_cpm']), rel_tol=1e-12)
        assert math.isclose(float(u_mean), float(fm[case]['untreated_mean_cpm']), rel_tol=1e-12)
        assert math.isclose(float(ratio), float(fm[case]['ratio']), rel_tol=1e-12)

    # 4. Single-exchange histogram & fixed-layout ledger consistency
    by_gene = read('results/single_exchange_by_gene.csv')
    assert len(by_gene) == 8148
    hist = Counter(int(r['reversals_of_6']) for r in by_gene)
    assert [hist[j] for j in range(7)] == [1994, 1878, 2498, 1338, 388, 49, 3]
    strong_genes = {r['gene_id'] for r in by_gene if int(r['strong_reversals_of_6']) > 0}
    all6_genes = {r['gene_id'] for r in by_gene if int(r['reversals_of_6']) == 6}
    assert strong_genes == {'FBgn0052700', 'FBgn0052939', 'FBgn0053868', 'FBgn0259740'}
    assert all6_genes == {'FBgn0030109', 'FBgn0037489', 'FBgn0261530'}
    assert sum(int(r['reversals_of_6']) > 0 for r in by_gene) == 6154

    opts = read('results/fixed_layout.csv')
    assert len(opts) == 18
    assert Counter(int(r['changed_labels']) for r in opts) == {0: 1, 2: 6, 4: 9, 6: 2}
    single_opts = [r for r in opts if int(r['changed_labels']) == 2]
    assert sum(int(r['reversals']) for r in single_opts) == sum(int(r['reversals_of_6']) for r in by_gene)
    assert sum(int(r['strong_reversals']) for r in single_opts) == sum(int(r['strong_reversals_of_6']) for r in by_gene) == 4

    # 5. Bundled R constructor/rank records & local intake summary table
    rc = {r['case']: r['outcome'] for r in read('results/r_constructor.tsv')}
    assert rc == {'out_of_order': 'error', 'keyed': 'accepted', 'false_positional': 'accepted'}
    rr = {r['case']: (int(r['rank']), int(r['columns'])) for r in read('results/r_rank.tsv')}
    assert rr == {'keyed': (3, 3), 'false_positional': (3, 3)}
    intake = read('results/expression_intake_summary.csv')
    assert len(intake) == 8
    outcome_counts = Counter(r['intake_outcome'] for r in intake)
    assert outcome_counts == {
        'completed_clean': 5,
        'stopped_at_inspection': 2,
        'completed_with_blocking_design_finding': 1,
    }

    # 6. Bundled shortlist_results/ tables (7 CSVs)
    sl = {r['metric']: r for r in read('shortlist_results/shortlist.csv')}
    assert [int(sl['ordinary_means'][k]) for k in (
        'keyed_ge2x', 'same_direction_but_ever_below_2x', 'reverses_never_strong_opposite',
        'reverses_strongly', 'same_and_ge2x_all_six', 'ever_below_2x', 'any_reversal_of_8148'
    )] == [284, 244, 36, 4, 0, 284, 6154]
    assert [int(sl['fixed_layout_mix'][k]) for k in (
        'keyed_ge2x', 'same_direction_but_ever_below_2x', 'reverses_never_strong_opposite',
        'reverses_strongly', 'same_and_ge2x_all_six', 'ever_below_2x', 'any_reversal_of_8148'
    )] == [293, 236, 52, 5, 0, 292, 6438]

    sc = {(r['metric'], r['case']): r for r in read('shortlist_results/scenarios.csv')}
    assert len(sc) == 38
    s2 = sc[('ordinary_means', 'single_2')]
    assert [int(s2[k]) for k in (
        'reversals_of_8148', 'both_strong_of_8148', 'retained_same_ge2',
        'same_below2', 'opposite_below2', 'opposite_ge2'
    )] == [2324, 2, 26, 245, 11, 2]
    pos_sc = sc[('ordinary_means', 'positional')]
    assert [int(pos_sc[k]) for k in (
        'reversals_of_8148', 'both_strong_of_8148', 'retained_same_ge2',
        'same_below2', 'opposite_below2', 'opposite_ge2'
    )] == [6912, 147, 0, 0, 137, 147]

    mem = read('shortlist_results/membership.csv')
    assert len(mem) == 284 + 293
    assert Counter(r['class'] for r in mem if r['metric'] == 'ordinary_means') == {
        'same_but_smaller': 244, 'reverse_only_smaller': 36, 'reverse_big': 4,
    }
    assert Counter(r['class'] for r in mem if r['metric'] == 'fixed_layout_mix') == {
        'same_but_smaller': 236, 'reverse_only_smaller': 52, 'reverse_big': 5,
    }

    conf_rows = read('shortlist_results/confirmations.csv')
    assert len(conf_rows) == 21
    ord_2x = [r for r in conf_rows if r['metric'] == 'ordinary_means' and r['claim'] == 'at_least_twice']
    assert len(ord_2x) == 1 and ord_2x[0]['minimum'] == '2' and ord_2x[0]['agreed_ids'] == 'treated1 treated3'
    assert ord_2x[0]['compatible_allocations'] == '3'
    mix_2x = [r for r in conf_rows if r['metric'] == 'fixed_layout_mix' and r['claim'] == 'at_least_twice']
    assert all(r['minimum'] == '3' for r in mix_2x) and len(mix_2x) == 4

    assert len(read('shortlist_results/focal.csv')) == 38
    assert len(read('shortlist_results/filters.csv')) == 8
    mqc = {r['case']: r for r in read('shortlist_results/matrix_qc.csv')}
    assert (int(mqc['full']['cells']), int(mqc['full']['all_zero']), int(mqc['full']['constant'])) == (102193, 2240, 2240)
    assert (int(mqc['confounded']['cells']), int(mqc['confounded']['all_zero']), int(mqc['confounded']['constant'])) == (58396, 2697, 2712)

    print("Bundled results and shortlist_results verified (284 initial >=2x, L02/L03 26/245/11/2, 6,912/8,148 positional, 147 strong).")


def duality():
    # Compare label confirmations and loss of the treated-minus-untreated contrast across all 128 subsets.
    md = read('examples/keyed.tsv')
    ids = [r['sample_id'] for r in md]
    truth = {4, 5, 6}
    mask = [{s, *p} for s in [0, 1, 4] for p in combinations([2, 3, 5, 6], 2)]
    X = [[1, int(r['batch'] == 'paired-end'), int(r['condition'] == 'treated')] for r in md]
    goodsets = []
    for n in range(8):
        for deleted in combinations(range(7), n):
            S = set(deleted)
            confirms = sum(t & S == truth & S for t in mask) == 1
            keep = [x for i, x in enumerate(X) if i not in S]
            destroys = rank(keep + [[0, 0, 1]]) > rank(keep)
            assert confirms == destroys
            if confirms:
                goodsets.append({ids[i] for i in S})
    smallest = [s for s in goodsets if len(s) == 3]
    assert min(map(len, goodsets)) == 3 and len(smallest) == 2
    assert {frozenset(s) for s in smallest} == {
        frozenset(r['confirming_set'].split()) for r in read('results/label_checks.csv')
    }
    print("All 128 subsets agree on confirmation and loss of estimability. Two minima of size three.")


def arithmetic_raw(*, require_raw: bool = False):
    counts_path = root / 'raw' / 'pasilla_gene_counts.tsv'
    meta_path = root / 'raw' / 'pasilla_sample_annotation.csv'
    if not (counts_path.is_file() and meta_path.is_file()):
        if require_raw:
            raise FileNotFoundError(
                "Pinned source files missing from raw/. Run 'python -B fetch_pasilla.py' first."
            )
        print("Pinned source counts not present in raw/ (offline consistency mode; run 'python -B fetch_pasilla.py' to fetch and replay all 14,599 genes).")
        return
    for name, pin in RAW_PINS.items():
        actual = hashlib.sha256((root / 'raw' / name).read_bytes()).hexdigest()
        assert actual == pin, f"Changed pasilla source bytes: {name}"
    raw = read('raw/pasilla_gene_counts.tsv')
    ids = list(raw[0])[1:]
    meta = read('raw/pasilla_sample_annotation.csv')
    ix = [3, 4, 5, 6, 0, 1, 2]
    assert [meta[j]['file'] for j in ix] == [s + 'fb' for s in ids]
    truth = {4, 5, 6}
    assert {i for i, j in enumerate(ix) if meta[j]['condition'] == 'treated'} == truth
    assert [meta[j]['type'] == 'single-read' for j in ix] == [i in {0, 1, 4} for i in range(7)]
    depth = [sum(int(row[s]) for row in raw) for s in ids]
    assert depth == [13972512, 21911438, 8358426, 9841335, 18670279, 9571826, 10343856]
    mat = read('results/directions.csv')
    assert len(mat) == len(raw) == 14599
    mask = [{s, *p} for s in [0, 1, 4] for p in combinations([2, 3, 5, 6], 2)]
    by_gene = {r['gene_id']: r for r in read('results/single_exchange_by_gene.csv')}
    all_changes = [Counter() for _ in mask]
    checks = Counter()
    total = Counter()
    for row, stored in zip(raw, mat):
        g = row['gene_id']
        x = [int(row[s]) for s in ids]
        cps = [F(y, d) for y, d in zip(x, depth)]
        whole = sum(cps)

        def test(t):
            a = sum(cps[j] for j in t)
            b = (whole - a) / 4
            a = a / 3
            return (
                1 if a > b else -1 if b > a else 0,
                1 if a > b and a >= 2 * b else -1 if b > a and b >= 2 * a else 0,
            )

        u, v = test(truth)
        a, b = test({0, 1, 2})
        ge = sum(z >= 10 for z in x)
        assert list(stored.values()) == list(map(str, [g, ge, u, a, v, b])), g
        if ge < 3:
            continue
        hits = big = 0
        for t, counts in zip(mask, all_changes):
            j, k = test(t)
            counts[0] += int(j * u < 0)
            counts[1] += int(k * v < 0)
            if len(t ^ truth) == 2:
                hits += int(j * u < 0)
                big += int(k * v < 0)
        assert (hits, big) == tuple(int(by_gene[g][k]) for k in ['reversals_of_6', 'strong_reversals_of_6'])
        total[hits] += 1
        checks[big] += 1
    assert [total[j] for j in range(7)] == [1994, 1878, 2498, 1338, 388, 49, 3]
    assert checks == {0: 8144, 1: 4}
    opts = read('results/fixed_layout.csv')
    assert len(opts) == len(mask) == 18
    for t, counts in zip(mask, all_changes):
        (r,) = [r for r in opts if set(r['treated_ids'].split()) == {ids[j] for j in t}]
        assert [int(r['reversals']), int(r['strong_reversals'])] == [counts[0], counts[1]]
    print("Fraction arithmetic matched all 14,599 gene decisions and all 18 fixed-layout scenarios.")


def contrasts():
    seen = 0
    for line in read('results/design.csv'):
        name = line['layout']
        D = read('examples/' + name + ('.tsv' if name in ('keyed', 'confounded') else '.csv'))
        batches = sorted({r['batch'] for r in D})
        types = sorted({r['condition'] for r in D})
        X = [[int(r['batch'] == b) for b in batches] + [int(r['condition'] == c) for c in types] for r in D]
        C = [0] * len(batches) + [int(c == line['left']) - int(c == line['right']) for c in types]

        def ok(dropped):
            nonlocal seen
            seen += 1
            Y = [x for j, x in enumerate(X) if j not in dropped]
            return rank(Y + [C]) == rank(Y)

        assert len(D) == int(line['n']) and rank(X) == int(line['rank'])
        assert len(C) - 1 == int(line['columns'])
        est = ok(set())
        assert est == bool(int(line['estimable']))
        cut = line['example_row_cut'].split()
        assert len(cut) == int(line['min_row_loss']) and not ok({i for i, r in enumerate(D) if r['sample_id'] in cut})
        failed = [r['sample_id'] for i, r in enumerate(D) if est and not ok({i})]
        bad = [b for b in batches if est and not ok({i for i, r in enumerate(D) if r['batch'] == b})]
        assert failed == line['critical_rows'].split() and bad == line['critical_batches'].split()
        assert bool(failed) == (int(line['min_row_loss']) == 1)
        assert bool(bad) == (int(line['min_batch_loss']) == 1)
    print("Evaluative rank checks of contrast estimability including row and batch losses:", seen)


def compare_r(folder):
    def read_r(name):
        with (Path(folder) / name).open(newline='', encoding='utf-8-sig') as f:
            return list(csv.DictReader(f, delimiter='\t'))

    for local, rname in [('directions.csv', 'gene_ledger.tsv'), ('sensitivity.csv', 'sensitivity.tsv')]:
        a, b = read('results/' + local), read_r(rname)
        assert len(a) == len(b) and a == b, rname
    a, b = read('results/focal_means.csv'), read_r('focal.tsv')
    assert len(a) == len(b) == 2
    for x, y in zip(a, b):
        assert x['case'] == y['case']
        for k in ('treated_mean_cpm', 'untreated_mean_cpm', 'ratio'):
            assert math.isclose(float(x[k]), float(y[k]), rel_tol=1e-10)
    print("R arithmetic matched. Review constructor.tsv and sessionInfo.txt separately.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--r-results')
    p.add_argument('--manifest', action='store_true')
    p.add_argument('--require-raw', action='store_true')
    a = p.parse_args()
    if a.manifest:
        check_files()
    verify_bundled()
    duality()
    contrasts()
    arithmetic_raw(require_raw=a.require_raw)
    if a.r_results:
        compare_r(a.r_results)
