"""Run with python -B test_controls.py in the companion directory (zero network required)."""
import csv, itertools, random, subprocess, sys, tempfile, unittest
from pathlib import Path
from check_sheet import audit
from design_check import inspect, read_sheet, report

ROOT = Path(__file__).resolve().parent
EX = ROOT / 'examples'
RAW_COUNTS = ROOT / 'raw' / 'pasilla_gene_counts.tsv'
COUNTS_HEADER = RAW_COUNTS if RAW_COUNTS.is_file() else (EX / 'pasilla_counts_header.tsv')
NEUTRAL_COUNTS = EX / 'neutral_counts.tsv'
NEUTRAL_HEADER = NEUTRAL_COUNTS if NEUTRAL_COUNTS.is_file() else (EX / 'neutral_counts_header.tsv')


class TestControls(unittest.TestCase):
    def test_order(self):
        z = audit(COUNTS_HEADER, EX / 'reordered.tsv')
        self.assertEqual(z['status'], 'reorder_by_id')
        self.assertEqual(z['metadata_rows_in_count_order_1based'], [4, 5, 6, 7, 1, 2, 3])
        self.assertEqual(audit(COUNTS_HEADER, EX / 'keyed.tsv')['status'], 'aligned')
        self.assertEqual(audit(COUNTS_HEADER, EX / 'missing.tsv')['status'], 'different_sets')
        with self.assertRaises(ValueError):
            audit(COUNTS_HEADER, EX / 'duplicate.tsv')

    def test_blind(self):
        for f, n in [('false_positional', 8), ('one_exchange', 2)]:
            s = EX / (f + '.tsv')
            self.assertEqual(audit(COUNTS_HEADER, s)['status'], 'aligned')
            check = audit(COUNTS_HEADER, s, reference=EX / 'keyed.tsv')
            self.assertEqual(check['status'], 'disputed_fields')
            self.assertEqual(len(check['disputed_fields']), n)

    def test_cli(self):
        for name, code in [('keyed', 0), ('reordered', 1), ('missing', 2), ('false_positional', 0), ('duplicate', 2)]:
            z = subprocess.run(
                [sys.executable, '-B', str(ROOT / 'check_sheet.py'), str(COUNTS_HEADER), str(EX / (name + '.tsv'))],
                capture_output=True,
            )
            self.assertEqual(z.returncode, code)

    def test_invalid_and_literal(self):
        with tempfile.TemporaryDirectory() as p:
            a, b = Path(p) / 'a.tsv', Path(p) / 'b.csv'

            def save(head='gene\t001\tNA', rows='001,x,y\nNA,m,n\n'):
                a.write_text(head + '\n', encoding='utf8')
                b.write_text('sample_id,batch,condition\n' + rows, encoding='utf8')

            save()
            self.assertEqual(audit(a, b)['status'], 'aligned')
            for head in ['gene\tNA\tNA', 'gene\t\tNA', 'gene\t001\tNA ', 'gene\t001\tN\u200bA']:
                save(head)
                with self.assertRaises(ValueError):
                    audit(a, b)
            for data in ['001,x,y\n NA,m,n', '001,x,y\nNA,,n', '001,x,y\nNA,m', '001,x,y\nNA,m,n,o']:
                save(rows=data)
                with self.assertRaises(ValueError):
                    audit(a, b)
            save(rows='001,x,y\nZ,m,n')
            self.assertEqual(audit(a, b)['key_differences']['metadata'], {'extra': ['Z'], 'missing': ['NA']})

    def test_controls_design(self):
        for f, expected in [('keyed', 3), ('false_positional', 3), ('one_exchange', 3), ('confounded', 0)]:
            a = inspect(read_sheet(EX / (f + '.tsv')), 'treated', 'untreated')
            self.assertEqual(a['minimum_row_losses'], expected)
            self.assertEqual(a['additive_rank'], 3 if expected else 2)
        for f in [[('z', 'b', 'A'), ('z', 'c', 'B')], [('z', 'b', 'A')], [('z', 'b', 'A'), ('y', '', 'B')]]:
            with self.assertRaises(ValueError):
                inspect(f, 'A', 'B')

    def test_projections(self):
        for label in ['keyed', 'one_exchange']:
            self.assertEqual(audit(NEUTRAL_HEADER, EX / ('neutral_' + label + '.tsv'))['status'], 'aligned')
        mm = audit(NEUTRAL_HEADER, EX / 'neutral_one_exchange.tsv', reference=EX / 'neutral_keyed.tsv')
        self.assertEqual({r['sample_id'] for r in mm['disputed_fields']}, {'L02', 'L03'})
        if RAW_COUNTS.is_file() and (EX / 'confounded_counts.tsv').is_file() and NEUTRAL_COUNTS.is_file():
            def data(path):
                with path.open(newline='') as f:
                    return list(csv.reader(f, delimiter='\t'))
            original = data(RAW_COUNTS)
            conf = data(EX / 'confounded_counts.tsv')
            neutral = data(NEUTRAL_COUNTS)
            self.assertEqual(conf, [[x[i] for i in (0, 1, 2, 6, 7)] for x in original])
            self.assertEqual(neutral[1:], original[1:])

    def test_cli_report(self):
        r = report(read_sheet(EX / 'add_2.csv'), 'D5', 'M8')
        self.assertEqual(r['critical_single_rows'], ['bridge1', 'bridge2'])
        self.assertEqual(r['critical_single_batches'], ['B05', 'B10'])
        r = report(read_sheet(EX / 'keyed.tsv'), 'treated', 'untreated')
        choices = r['binary_confirmation_if_independent_margins_known']['choices_by_batch']
        self.assertEqual([d['minimum'] for d in choices], [2, 1])
        self.assertEqual(choices[1]['choices'], [['treated1']])

    def test_cut(self):
        # Compare the flow to exhaustive deletions on small designs.
        rng = random.Random(995)
        for _ in range(100):
            rows = [(str(j), str(rng.randrange(3)), c) for j, c in enumerate('AB' + ''.join(rng.choices('ABC', k=6)))]

            def connected(drop):
                seen = {'A'}
                for _ in rows:
                    for s, b, c in rows:
                        if s not in drop and (b in seen or c in seen):
                            seen.update([b, c])
                return 'B' in seen

            v = next(
                k for k in range(9) if any(not connected(sub) for sub in itertools.combinations([s for s, b, c in rows], k))
            )
            z = inspect(rows, 'A', 'B')
            self.assertEqual(v, z['minimum_row_losses'])
            self.assertFalse(connected(z['one_minimum_cut']))


if __name__ == '__main__':
    unittest.main()
