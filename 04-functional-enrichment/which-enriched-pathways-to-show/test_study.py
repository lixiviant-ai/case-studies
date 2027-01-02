"""Concrete checks for public labels, ID mapping, omissions, and invalid inputs."""
import csv
import json
import unittest
from copy import deepcopy
from pathlib import Path
from check_panel import evaluate, minima
from check_ten import verify_marks
from choose_labels import compare, read_terms

base = Path(__file__).resolve().parent


def table(name):
    with (base / "results" / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class Study(unittest.TestCase):
    def setUp(self):
        self.terms = read_terms(base / "results" / "shortlist.csv")
        self.sets = {i: t.hits for i, t in self.terms.items()}
        self.marks = json.loads((base / "input" / "ten_marks.json").read_text(encoding="utf-8"))
        self.rows = {r["symbol"]: r for r in table("genes.csv")}

    def test_reader(self):
        info, steps, genes = compare(self.terms, 10, [])
        self.assertEqual((info["ranked"]["covered"], info["greedy"]["covered"]), (514, 912))
        self.assertEqual([s[3] for s in steps[10:]], self.marks["optimal_panel"])
        self.assertEqual(
            [(s[0], s[1], s[2]) for s in genes],
            [(g, int(r["ranked"]), int(r["coverage"])) for g, r in self.rows.items()],
        )
        self.assertEqual({g for g, a, b, *_ in genes if not b}, {r["symbol"] for r in table("omitted_59.csv")})
        self.assertEqual({g for g, a, b, *_ in genes if b and not a}, {r["symbol"] for r in table("new_398.csv")})
        self.assertEqual({s[1] for s in steps[:10] if s[-3] == 0}, {3, 4, 6, 9})
        self.assertEqual({s[1] for s in steps[:10] if s[-1] == 0}, {3, 4, 6, 7, 9})

    def test_pins(self):
        for r in table("pins.csv"):
            info, steps, _ = compare(self.terms, 10, [r["id"]])
            self.assertEqual(info["greedy"]["covered"], int(r["best"]))
            self.assertEqual({s[3] for s in steps[10:]}, set(r["example_panel"].split()))

    def test_story(self):
        self.assertEqual(len(self.rows["COL1A1"]["ranked_ids"].split()), 7)
        self.assertEqual(len(self.rows["COL1A1"]["coverage_ids"].split()), 3)
        self.assertEqual(self.rows["MYH10"]["all_ids"], "R-HSA-2682334")
        self.assertEqual((self.rows["MYH10"]["coverage"], self.rows["MYH10"]["runner_up"]), ("0", "1"))
        self.assertEqual(self.rows["MAGED1"]["all_ids"], "R-HSA-193648")
        self.assertTrue(self.sets["R-HSA-445355"] < self.sets["R-HSA-397014"])
        self.assertEqual(self.sets["R-HSA-9658195"], self.sets["R-HSA-9824443"])
        self.assertNotIn("R-HSA-9658195", self.marks["optimal_panel"])
        self.assertNotIn("R-HSA-9824443", self.marks["optimal_panel"])

    def test_six_requests(self):
        for r in table("request_targets.csv"):
            groups = minima(int(r["terms"]), int(r["slack"]))
            f = base / "examples" / r["file"]
            for group in groups:
                result = evaluate(f, sorted(group, reverse=True))
                self.assertTrue(result["matches_a_local_optimum"] and result["each_has_private_hit"])
                self.assertFalse(result["workflow_reply_checked"])
        winner = self.marks["optimal_panel"]
        f = base / "examples" / "cover_58_slack_58.json"
        self.assertFalse(evaluate(f, winner)["feasible"])
        for v in [winner + winner[:1], ["UNKNOWN"]]:
            with self.assertRaises(ValueError):
                evaluate(f, v)

    def test_marks_must_fail(self):
        for kind in ("weight", "id", "cap", "denominator", "wrong_gene"):
            p = deepcopy(self.marks)
            s = deepcopy(self.sets)
            if kind == "weight":
                p["weights"]["AAMP"] = 2
            if kind == "id":
                p["optimal_panel"][1] = p["optimal_panel"][0]
            if kind == "cap":
                p["integer_cap"] += 1
            if kind == "denominator":
                p["denominator"] = 2
            if kind == "wrong_gene":
                s[p["optimal_panel"][0]] |= {"UNLISTED_HIT"}
            with self.subTest(kind=kind), self.assertRaises(ValueError):
                verify_marks(s, p)


if __name__ == "__main__":
    unittest.main()
