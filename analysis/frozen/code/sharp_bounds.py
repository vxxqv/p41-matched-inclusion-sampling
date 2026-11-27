"""Exact endpoint-overlap bounds using only the locked anonymous count spectra."""

import argparse
import csv
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys


LOCK = "8b0b4ac5446a5de28d47f45b6e7ee52719c844f1b7dfae89aa802d14c2f576c0"
DAYS = ("d15", "d20")


@lru_cache(maxsize=100000)
def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def multiply(left, right, degree):
    output = [0] * (degree + 1)
    for i, x in enumerate(left):
        if x and i <= degree:
            for j, y in enumerate(right[:degree + 1 - i]):
                output[i + j] += x*y
    return output


def class_factor(sizes, degree):
    return [1] + [sum(choose(n, k) for n in sizes) for k in range(1, degree + 1)]


def endpoint_risks(center, depth):
    """Conditional within-center detection for each anonymously typed endpoint."""
    assert 1 <= depth <= center["cell_count"]
    degree = depth - 1
    patterns = [(tuple(group["genotype_sizes"]), group["protein_groups"]) for group in center["patterns"]]
    polynomial = [1] + [0]*degree
    for sizes, copies in patterns:
        factor = class_factor(sizes, degree)
        for _ in range(copies):
            polynomial = multiply(polynomial, factor, degree)
    denominator = choose(center["cell_count"] - 1, degree)
    pattern_risks = []
    for sizes, _ in patterns:
        factor = class_factor(sizes, degree)
        other = [1]
        for k in range(1, degree + 1):
            other.append(polynomial[k] - sum(other[k-j]*factor[j] for j in range(1, k + 1)))
        assert all(n >= 0 for n in other)
        histogram = []
        for genotype_size in set(sizes):
            count = sum(other[degree-j]*choose(genotype_size-1, j) for j in range(degree + 1))
            risk = Fraction(denominator - count, denominator)
            assert 0 <= risk <= 1
            histogram.extend([risk] * (genotype_size*sizes.count(genotype_size)))
        pattern_risks.append(sorted(histogram))
    return pattern_risks


def center_envelope(risk_patterns):
    """Cheap kth endpoint risk relaxed across possible protein blocks."""
    return [min(group[k] for group in risk_patterns if len(group) > k)
            for k in range(max(map(len, risk_patterns), default=0))]


def center_risk_costs(centers, depth):
    spectra = [[(row["genotype_sizes"], row["protein_groups"], risks)
                for row, risks in zip(center["patterns"], endpoint_risks(center, depth))]
               for center in centers]
    return [risk for profile in spectra for _, count, risks in profile
            for risk in risks*count], spectra


def compatible_block(local, whole_day):
    """A restriction may lose genotype classes and decrease each surviving size."""
    return len(local) <= len(whole_day) and all(
        a <= b for a, b in zip(sorted(local, reverse=True), sorted(whole_day, reverse=True)))


def minimum_cost(capacity_order, degree, edges):
    """Ignore coupling between compatible blocks and fill the cheapest capabilities."""
    cost = Fraction(0)
    for risk in capacity_order:
        used = min(edges, degree)
        cost += risk*used
        edges -= used
        if edges == 0:
            return cost
    raise ValueError("capacity relaxation infeasible given authenticated counts")


def pair_mass(sizes):
    return sum(a*b for a, b in combinations(sizes, 2))


def frame_mass(frame):
    return sum(row["protein_groups"] * pair_mass(row["genotype_sizes"])
               for row in frame["patterns"])


def size_counts(frame):
    output = {}
    for row in frame["patterns"]:
        pattern = tuple(row["genotype_sizes"])
        output.setdefault(sum(pattern), Counter())[pattern] += row["protein_groups"]
    return output


@dataclass(frozen=True)
class ForcedGroup:
    pooled_size: int
    patterns: tuple
    cross_edges: int


def forced_groups(pooled, day1, day2):
    """Certify size-forced spectrum fragments without assigning any center linkage."""
    p, a, b = (size_counts(frame) for frame in (pooled, day1, day2))
    answer = []
    for total, pool_pattern in sorted(p.items(), reverse=True):
        if pool_pattern.total() != 1:
            continue
        compatible = [(k, total-k) for k in (0, *a) if
                      (k == 0 or a[k].total()) and (total-k == 0 or b.get(total-k, Counter()).total())]
        if len(compatible) != 1:
            continue
        x, y = compatible[0]
        if (x and a[x].total() != 1) or (y and b[y].total() != 1):
            continue
        pattern1 = next(iter(a[x])) if x else ()
        pattern2 = next(iter(b[y])) if y else ()
        cross = pair_mass(next(iter(pool_pattern))) - pair_mass(pattern1) - pair_mass(pattern2)
        assert 0 <= cross <= x*y
        if x:
            del a[x]
        if y:
            del b[y]
        if cross:
            answer.append(ForcedGroup(total, (pattern1, pattern2), cross))
    return answer


def overlap_bound(c1, c2, groups, cross):
    """Lower bound on the unscaled mean number of cross pairs within detections."""
    risk1, spectra1 = c1
    risk2, spectra2 = c2
    a, b = min(risk1), min(risk2)
    u_a, u_b = max(risk1), max(risk2)
    overlap = cross * (a + b - a*b)
    increments = []
    for group in groups:
        left, right = group.patterns
        s1, s2, edges = sum(left), sum(right), group.cross_edges
        cap1 = sorted(risk for center in spectra1 for risk in center_envelope(
            [risks for pattern, _, risks in center if compatible_block(pattern, left)]))
        cap2 = sorted(risk for center in spectra2 for risk in center_envelope(
            [risks for pattern, _, risks in center if compatible_block(pattern, right)]))
        a_delta = minimum_cost(cap1, s2, edges) - edges*a
        b_delta = minimum_cost(cap2, s1, edges) - edges*b
        assert a_delta >= 0 and b_delta >= 0
        increased = max(
            (1-u_b)*a_delta + (1-a)*b_delta,
            (1-b)*a_delta + (1-u_a)*b_delta,
        )
        increments.append(increased)
    return overlap, sum(increments), increments


def load_json(path):
    return json.loads(path.read_bytes())


def validate_endpoint():
    toy = [('P', 1), ('P', 1), ('P', 2), ('Q', 1), ('Q', 2), ('R', 1)]
    center = {"cell_count": 6, "patterns": [
        {"genotype_sizes": [1, 2], "protein_groups": 1},
        {"genotype_sizes": [1, 1], "protein_groups": 1},
        {"genotype_sizes": [1], "protein_groups": 1},
    ]}
    checks = 0
    for depth in range(1, 7):
        risks = endpoint_risks(center, depth)
        for j, tag in enumerate(("P", "Q", "R")):
            empirical = []
            for fixed, (label, _) in enumerate(toy):
                if label != tag:
                    continue
                samples = list(combinations([i for i in range(6) if i != fixed], depth - 1))
                detected = sum(any(toy[x][0] == toy[y][0] and toy[x][1] != toy[y][1]
                                   for x,y in combinations((*sample, fixed), 2)) for sample in samples)
                empirical.append(Fraction(detected, len(samples)))
                checks += len(samples)
            assert sorted(empirical) == risks[j]
        capacity = center_envelope(risks)
        assert all(capacity[k] <= risk for pattern in risks for k, risk in enumerate(pattern))
    return checks


def profile(cells):
    labels = {}
    for label, genotype in cells:
        labels.setdefault(label, Counter())[genotype] += 1
    patterns = Counter(tuple(sorted(v.values())) for v in labels.values())
    return {"cell_count": len(cells), "patterns": [{"genotype_sizes": list(pattern), "protein_groups": count}
                                                       for pattern, count in sorted(patterns.items())]}


def validate_overlap():
    first = [[('P', 'p1'), ('P', 'p2'), ('Q', 'q1')],
             [('P', 'p1'), ('P', 'p3'), ('Q', 'q2')]]
    second = [[('P', 'p2'), ('P', 'p4'), ('R', 'r1')],
              [('P', 'p4'), ('P', 'p4'), ('R', 'r2')]]
    left, right = [c for center in first for c in center], [c for center in second for c in center]

    def alias(a, b):
        return a[0] == b[0] and a[1] != b[1]

    groups = forced_groups(profile(left + right), profile(left), profile(right))
    total = sum(alias(a,b) for a in left for b in right)
    assert len(groups) == 1 and groups[0].cross_edges == total == 15
    enumerated = 0
    for k in range(1, 4):
        for l in range(1, 4):
            left_samples = [s for c in first for s in combinations(c, k)]
            right_samples = [s for c in second for s in combinations(c, l)]
            expected, overlap, within, detected = 0, 0, 0, 0
            for a in left_samples:
                for b in right_samples:
                    event = any(alias(*pair) for sample in (a,b) for pair in combinations(sample, 2))
                    c = sum(alias(x,y) for x in a for y in b)
                    expected += c
                    overlap += c*event
                    within += event
                    detected += event or c > 0
            n = len(left_samples)*len(right_samples)
            enumerated += n
            s = Fraction(k*l, len(left)*len(right))
            base, plus, _ = overlap_bound(center_risk_costs(list(map(profile, first)), k),
                                          center_risk_costs(list(map(profile, second)), l), groups, total)
            assert s*total == Fraction(expected,n)
            assert s*(base+plus) <= Fraction(overlap,n)
            assert Fraction(detected,n) <= Fraction(within+expected,n)-s*(base+plus)
    return enumerated


def solve(snapshot, baseline):
    days = {x["day"]: x for x in snapshot["by_day"]}
    centers = {day: [x for x in snapshot["by_center"] if x["day"] == day] for day in DAYS}
    sizes = {d: days[d]["cell_count"] for d in DAYS}
    groups = forced_groups(snapshot["pooled"], *(days[d] for d in DAYS))
    cross = next(x["across_days_pairs"] for x in baseline["pair_location"] if x["population"] == "pooled")
    assert cross == frame_mass(snapshot["pooled"]) - sum(frame_mass(day) for day in days.values())
    assert sum(x.cross_edges for x in groups) <= cross

    @lru_cache(maxsize=40)
    def risk_costs(day, m):
        return center_risk_costs(centers[day], m)

    output = []
    for row in baseline["two_day_bounds_all_depths"]:
        depth = row["depth"]
        lower = Fraction(row["whole_detection_lower"]["exact"])
        prior_upper = Fraction(row["whole_detection_upper"]["exact"])
        upper, basic_gain, group_gain = Fraction(0), Fraction(0), Fraction(0)
        for item in row["allocations"]:
            m1, m2 = item["m1"], item["m2"]
            p = Fraction(item["weight"]["exact"])
            q = Fraction(item["within_day_detect"]["exact"])
            saved = Fraction(item["upper"]["exact"])
            scale = Fraction(m1*m2, sizes[DAYS[0]]*sizes[DAYS[1]])
            y = cross*scale
            assert y == Fraction(item["cross_day_mean_pairs"]["exact"])
            if not scale or depth <= 2:
                upper += p*saved
                continue
            risks = (risk_costs(DAYS[0], m1), risk_costs(DAYS[1], m2))
            # Averaging endpoint-conditioned detection over all cells recovers
            # each day's size-weighted detection because sample size is fixed.
            assert all(len(profile[0]) == sizes[day] for day, profile in zip(DAYS, risks))
            q1, q2 = (sum(day_risks)/len(day_risks) for day_risks, _ in risks)
            assert q == 1-(1-q1)*(1-q2)
            basic, extra, _ = overlap_bound(*risks, groups, cross)
            improved = min(saved, q+y-scale*(basic+extra))
            assert Fraction(item["lower"]["exact"]) <= improved <= saved
            upper += p*improved
            basic_gain += p*scale*basic
            group_gain += p*scale*extra
        output.append({"depth": depth, "lower": lower, "old_upper": prior_upper, "new_upper": upper,
                       "tightening": prior_upper-upper, "global_overlap_gain": basic_gain,
                       "forced_groups_overlap_gain": group_gain})
    return groups, output


def main():
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("baseline", type=Path, help="V6 sampling summary.json.")
    parser.add_argument("output", type=Path, help="Exact CSV with 20 depth rows.")
    args = parser.parse_args()
    content = args.snapshot.read_bytes()
    assert sha256(content).hexdigest() == LOCK, "frozen spectrum mismatch"
    baseline = load_json(args.baseline)
    assert baseline["input"]["sha256"] == LOCK
    checks = validate_endpoint()
    synthetic = validate_overlap()
    groups, rows = solve(json.loads(content), baseline)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as fh:
        cols = list(rows[0]) + [k+"_decimal" for k in rows[0] if k != "depth"]
        writer = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, **{k+"_decimal": float(v) for k,v in row.items() if k != "depth"}})
    print("enumerated endpoint-conditioned subsets", checks)
    print("enumerated complete two-day selections", synthetic)
    print("forced anonymous group sizes and cross-edge masses", [
        (g.pooled_size, *map(sum, g.patterns), g.cross_edges) for g in groups])
    result = rows[-1]
    print("depth20 lower/old upper/new upper", *(float(result[k]) for k in ("lower", "old_upper", "new_upper")))
    print("depth20 gains in probability", *(float(result[k]) for k in (
        "tightening", "global_overlap_gain", "forced_groups_overlap_gain")))


if __name__ == "__main__":
    main()
