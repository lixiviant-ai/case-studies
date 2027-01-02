"""Run directly with Python 3.10+ beside choose_labels.py."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import json
import unittest
import choose_labels as cli

HEADER = "id,name,full_bh,active_hits\n"
ROWS = ["A,Alpha,.01,a b c d", "B,Beta,2e-2,a b e", "C,Gamma,.02,c d f"]


class Panels(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "terms.csv"
        self.path.write_text(HEADER + "\n".join(ROWS), encoding="utf8")
        self.terms = cli.read_terms(self.path)

    def test_greedy_can_miss_the_best_pair(self):
        info, steps, _ = cli.compare(self.terms, 2, [])
        self.assertEqual([s[3] for s in steps[2:]], ["A", "B"])
        self.assertEqual(info["greedy"]["covered"], 5)
        self.assertEqual(len(self.terms["B"].hits | self.terms["C"].hits), 6)

    def test_tie_and_reordering(self):
        base = cli.compare(self.terms, 2, [])
        self.assertEqual(base[0]["ranked_cutoff_tie"],
                         {"full_bh": "0.02", "taken": ["B"], "left_out": ["C"]})
        self.path.write_text(HEADER + "\n".join(reversed(ROWS)), encoding="utf8")
        self.assertEqual(base, cli.compare(cli.read_terms(self.path), 2, []))

    def test_decimal_comparison(self):
        self.path.write_text(HEADER + "A,A,.0100000000000000000001,a\nB,B,.01,b", encoding="utf8")
        info, steps, _ = cli.compare(cli.read_terms(self.path), 1, [])
        self.assertIsNone(info["ranked_cutoff_tie"])
        self.assertEqual(steps[0][3], "B")
        self.assertEqual(steps[1][3], "A")

    def test_pins_and_saturation(self):
        info, steps, genes = cli.compare(self.terms, 3, ["C", "B"])
        self.assertEqual(info["greedy"], {"used": 2, "covered": 6, "missed": 0, "saturated": True})
        self.assertEqual(info["ranked"]["used"], 3)
        self.assertEqual([r[3] for r in steps], ["C", "B", "A", "C", "B"])
        self.assertEqual(steps[2][-3:], [0, 6, 0])
        self.assertEqual(steps[3][-3:], [3, 3, 3])
        self.assertTrue(all(g[1:3] == [1,1] for g in genes))

    def test_invalid_options(self):
        for slots, pins in [(0, []), (4, []), (1, ["A", "B"]), (2, ["A", "A"]), (1, ["D"])]:
            with self.subTest(slots=slots, pins=pins), self.assertRaises(ValueError):
                cli.compare(self.terms, slots, pins)

    def test_bad_csv(self):
        for row in ["", "\n", "A,,.1,a", "A,A,NaN,a", "A,A,.1,a a", "A,A,.1, ",
                    "A,A,1.1,a", "A,A,.1", "A,A,.1,a,b", "A,A,.1,a\nA,B,.2,b", ',A,.1,a',
                    'A,A,.1,"bad']:
            with self.subTest(row=row), self.assertRaises((ValueError, csv.Error)):
                self.path.write_text(HEADER + row, encoding="utf8")
                cli.read_terms(self.path)
        for header in ["", "id,full_bh,active_hits\n", HEADER.rstrip() + ",id\n"]:
            with self.subTest(header=header), self.assertRaises(ValueError):
                self.path.write_text(header + ROWS[0], encoding="utf8")
                cli.read_terms(self.path)

    def test_files_and_no_overwrite(self):
        out = self.root / "report"
        text = cli.run(self.path, 2, [], out)
        self.assertEqual(json.loads(text), json.loads((out / "summary.json").read_text()))
        with (out / "genes.csv").open(newline="", encoding="utf8") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["gene"] for r in rows if r["greedy"] == "0"], ["f"])
        self.assertEqual(rows[0]["greedy_ids"], "A B")
        with self.assertRaises(FileExistsError):
            cli.run(self.path, 1, [], out)


if __name__ == "__main__":
    unittest.main()
