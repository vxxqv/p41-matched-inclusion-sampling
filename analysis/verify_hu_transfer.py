"""Verify the released contrasts with frozen independent code and direct pair counts."""
import argparse
import csv
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path


def cells_in(center):
    return sum(count for sizes in center.values() for count in sizes.values())


def risk(centers, depth, frozen):
    n = sum(map(cells_in, centers))
    signature = tuple(sorted(frozen.incidence_spectrum(centers).elements()))
    return 1 - Fraction(frozen.outside_shared_signature(signature, depth)[depth], comb(n, depth))


def direct_pairs(centers):
    cells = [(protein, g) for center in centers for protein, sizes in center.items()
             for g, count in sizes.items() for _ in range(count)]
    return sum(p == q and g != h for (p, g), (q, h) in combinations(cells, 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("frozen_code", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.frozen_code.resolve()))
    import verify as frozen

    root = args.output
    tables = json.loads((root / "anonymous_nested_counts.json").read_text(encoding="utf-8"))
    flow = json.loads((root / "eligibility_flow.json").read_text(encoding="utf-8"))
    eligible = {
        row["sample"]: {name: table for name, table in tables[row["sample"]].items()
                        if cells_in(table) >= row["depth"]}
        for row in flow if row["depth"] is not None
    }
    checks = Counter()
    for file in ("external_all_depths.csv", "external_leave_one_center_out.csv"):
        with (root / file).open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                depth = int(row["depth"])
                centers = [c for name, c in eligible[row["sample"]].items()
                           if name != row.get("excluded_center")]
                n = sum(map(cells_in, centers))
                assert n == int(row["cells"])
                assert len(centers) == int(row["centers"])
                pooled = risk(centers, depth, frozen)
                focused = sum(Fraction(cells_in(c), n) * risk([c], depth, frozen)
                              for c in centers)
                assert pooled == Fraction(row["pooled"])
                assert focused == Fraction(row["one_center"])
                assert focused - pooled == Fraction(row["contrast"])
                assert Fraction(depth, n) == Fraction(row["marginal_inclusion"])
                checks["frozen_exact_risk_rows_checked"] += 1
                if depth == 2:
                    edges = direct_pairs(centers)
                    local_edges = sum(direct_pairs([c]) for c in centers)
                    assert edges == int(row["whole_frame_qualifying_pairs"])
                    assert local_edges == int(row["within_center_qualifying_pairs"])
                    assert pooled == Fraction(edges, comb(n, 2))
                    assert pooled == Fraction(row["expected_pairs_pooled"])
                    assert focused == Fraction(row["expected_pairs_one_center"])
                    checks["exhaustive_depth2_rows_checked"] += 1
    (root / "independent_exact_verification.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf-8",
    )
    print(dict(checks))


if __name__ == "__main__":
    main()
