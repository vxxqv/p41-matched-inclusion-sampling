"""Exact pair counts, one-pair coefficients and equal-inclusion sampling diagnostics."""
import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys

SHA = "8b0b4ac5446a5de28d47f45b6e7ee52719c844f1b7dfae89aa802d14c2f576c0"
DEPTH = 20
DAYS = ("d15", "d20")


@lru_cache(maxsize=50000)
def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def inclusion(n, m, r):
    return F(choose(m, r), choose(n, r)) if n >= r else F(0)


def convolution(left, right, maximum):
    result = [0] * min(len(left) + len(right) - 1, maximum + 1)
    for i, x in enumerate(left):
        if x:
            for j, y in enumerate(right[:len(result) - i]):
                result[i + j] += x * y
    return result


def add(left, right):
    result = [0] * max(len(left), len(right))
    for values in (left, right):
        for i, value in enumerate(values):
            result[i] += value
    return result


@dataclass(frozen=True)
class Profile:
    n: int
    edges: int
    adjacent_edges: int
    zero_coefficients: tuple
    one_coefficients: tuple
    one_label_coefficients: tuple
    patterns: tuple

    @classmethod
    def create(cls, spec, maximum):
        zero, one, one_label, free = [1], [0], [0], 0
        edges, adjacent, cell_sum, protein_count, genotype_count = 0, 0, 0, 0, 0
        reduced_patterns = []
        for row in spec["patterns"]:
            sizes = tuple(row["genotype_sizes"])
            count = row["protein_groups"]
            assert sizes and all(size >= 1 for size in sizes) and count >= 1
            total = sum(sizes)
            cell_sum += count * total
            protein_count += count
            genotype_count += count * len(sizes)
            reduced_patterns.append((sizes, count))
            if len(sizes) == 1:
                free += count * total
                continue
            edge = sum(k * l for k, l in combinations(sizes, 2))
            edges += count * edge
            adjacent += count * sum(k * choose(total - k, 2) for k in sizes)
            factor = [1] + [sum(choose(k, r) for k in sizes)
                            for r in range(1, min(maximum, total) + 1)]
            label_factor = [choose(total, r) - f for r, f in enumerate(factor)]
            exactly_one = [0, 0, edge]
            for _ in range(count):
                one = add(convolution(one, factor, maximum), convolution(zero, exactly_one, maximum))
                one_label = add(convolution(one_label, factor, maximum), convolution(zero, label_factor, maximum))
                zero = convolution(zero, factor, maximum)
        fixed = [choose(free, k) for k in range(min(maximum, free) + 1)]
        zero = convolution(zero, fixed, maximum)
        one = convolution(one, fixed, maximum)
        one_label = convolution(one_label, fixed, maximum)
        assert cell_sum == spec["cell_count"]
        assert protein_count == spec["protein_count"] and genotype_count == spec["genotype_count"]
        assert 0 <= adjacent <= choose(edges, 2)
        return cls(cell_sum, edges, adjacent, tuple(zero), tuple(one), tuple(one_label), tuple(reduced_patterns))

    def evaluate(self, m):
        n = self.n
        denominator = choose(n, m)
        assert denominator and m <= DEPTH
        zero = self.zero_coefficients[m] if m < len(self.zero_coefficients) else 0
        one = self.one_coefficients[m] if m < len(self.one_coefficients) else 0
        one_label = self.one_label_coefficients[m] if m < len(self.one_label_coefficients) else 0
        detect, one_prob = F(denominator - zero, denominator), F(one, denominator)
        one_label_prob = F(one_label, denominator)
        mean = self.edges * inclusion(n, m, 2)
        cross_products = (self.adjacent_edges * inclusion(n, m, 3)
                          + (choose(self.edges, 2) - self.adjacent_edges) * inclusion(n, m, 4))
        second = mean + 2 * cross_products
        diff, label_count = 0, 0
        for sizes, count in self.patterns:
            fine = sum(denominator - choose(n - k, m) for k in sizes)
            coarse = denominator - choose(n - sum(sizes), m)
            diff += count * (fine - coarse)
            if len(sizes) > 1:
                complement = n - sum(sizes)
                # Subsets drawing from at most one class count zero draws once.
                no_alias = choose(complement, m) + sum(
                    choose(complement + k, m) - choose(complement, m) for k in sizes)
                label_count += count * (denominator - no_alias)
        richness = F(diff, denominator)
        aliases_by_label = F(label_count, denominator)
        assert 0 <= one_prob <= detect <= aliases_by_label <= richness <= mean
        assert one_prob <= one_label_prob <= detect
        assert detect - one_prob <= cross_products
        return (detect, one_prob, mean, second, richness, aliases_by_label, one_label_prob)


def cluster_metrics(profiles, m):
    population = sum(p.n for p in profiles)
    values = [p.evaluate(m) for p in profiles]
    return tuple(sum(F(p.n, population) * row[i] for p, row in zip(profiles, values))
                 for i in range(len(values[0])))


def annotate(p, prefix=''):
    detect, one, mean, square, richness, aliases_by_label, one_label = p
    at_least_two = detect - one
    return {prefix + key: value for key, value in {
        "detect": detect,
        "exactly_one": one,
        "at_least_two": at_least_two,
        "at_least_two_given_detection": at_least_two / detect if detect else None,
        "exactly_one_implicated_label": one_label,
        "multiple_implicated_labels": detect - one_label,
        "repeat_pairs_one_label": one_label - one,
        "one_label_given_repeat_pairs": (one_label - one) / at_least_two if at_least_two else None,
        "mean_pairs": mean,
        "var_pairs": square - mean**2,
        "mean_pairs_given_detection": mean / detect if detect else None,
        "mean_repeat_pairs": mean - detect,
        "mean_implicated_labels": aliases_by_label,
        "mean_implicated_labels_given_detection": aliases_by_label / detect if detect else None,
        "mean_pairs_beyond_first_per_label": mean - aliases_by_label,
        "mean_labels_beyond_first_per_sample": aliases_by_label - detect,
        "mean_richness_difference": richness,
        "mean_richness_difference_given_detection": richness / detect if detect else None,
    }.items()}


def profile_from_cells(cells, indices):
    from collections import Counter, defaultdict
    groups = defaultdict(Counter)
    for i in indices:
        protein, genotype = cells[i]
        groups[protein][genotype] += 1
    return Profile.create({"cell_count": len(indices), "protein_count": len(groups),
                           "genotype_count": sum(map(len, groups.values())),
                           "patterns": [{"genotype_sizes": list(v.values()), "protein_groups": 1}
                                        for v in groups.values()]}, DEPTH)


def alias(cells, i, j):
    return cells[i][0] == cells[j][0] and cells[i][1] != cells[j][1]


def product_controls():
    cells = [('P', 'p1'), ('P', 'p1'), ('P', 'p2'), ('P', 'p3'),
             ('Q', 'q1'), ('Q', 'q1'), ('Q', 'q2'), ('R', 'r1')]
    c = profile_from_cells(cells, list(range(len(cells))))
    subset_count = 0
    for m in range(len(cells) + 1):
        table = list(combinations(range(len(cells)), m))
        compare = []
        for ids in table:
            aliasing_labels = [cells[i][0] for i, j in combinations(ids, 2) if alias(cells, i, j)]
            edges = len(aliasing_labels)
            richness = len({cells[i][1] for i in ids}) - len({cells[i][0] for i in ids})
            labels = len(set(aliasing_labels))
            compare.append((int(edges > 0), int(edges == 1), edges, edges**2, richness, labels, int(labels == 1)))
        expect = tuple(F(sum(metrics), len(table)) for metrics in zip(*compare))
        assert c.evaluate(m) == expect, (m, c.evaluate(m), expect)
        subset_count += len(table)
    assert subset_count == 256
    n = 8
    # All centers have two cells of one protein and one unique genotype.
    # Relink only protein membership between centers across the two controls.
    layouts = ((0, 0, 1, 1), (0, 1, 0, 1))
    spectra = []
    actual = []
    for layout in layouts:
        synthetic = [(layout[i // 2], i // 2) for i in range(n)]
        spectra.append((profile_from_cells(synthetic, list(range(n))),
                        [profile_from_cells(synthetic, [2*i, 2*i+1]) for i in range(4)]))
        selected = [(i, j) for origin in (0, 4) for i in range(origin, origin + 2)
                    for j in range(origin + 2, origin + 4)]
        assert all(F(sum(i in pair for pair in selected), len(selected)) == F(1, 4) for i in range(n))
        actual.append(F(sum(alias(synthetic, i, j) for i, j in selected), len(selected)))
    # Profile.pattern order can encode construction order, so compare the sorted spectrum.
    signatures = [(a.n, a.edges, a.adjacent_edges, tuple(sorted(a.patterns)),
                   [(b.n, b.edges, b.adjacent_edges, tuple(sorted(b.patterns))) for b in bs])
                  for a, bs in spectra]
    assert signatures[0] == signatures[1]
    assert actual == [F(1), F(0)]
    return {"enumerated_subset_count": subset_count, "two_center_ambiguity_event_probabilities": actual,
            "two_center_marginal_each": F(1, 4)}


def allocations(m, n1, n2):
    exact = F(m * n1, n1 + n2)
    k = exact.numerator // exact.denominator
    r = exact - k
    return [(k, m - k, 1-r)] + ([(k+1, m-k-1, r)] if r else [])


def split_frame(pool, d1, d2, centers, m):
    cross = pool.edges - d1.edges - d2.edges
    assert 0 <= cross <= d1.n * d2.n
    within_q, cross_mean, upper_q, lower_q, within_mean = F(0), F(0), F(0), F(0), F(0)
    details = []
    for m1, m2, weight in allocations(m, d1.n, d2.n):
        a, b = cluster_metrics(centers[DAYS[0]], m1), cluster_metrics(centers[DAYS[1]], m2)
        q = 1 - (1 - a[0]) * (1 - b[0])
        y = F(cross * m1 * m2, d1.n * d2.n)
        low = q + y if m <= 2 else max(q, y / (m1*m2) if m1 and m2 else 0)
        high = min(1, q + y)
        within_q += weight*q
        cross_mean += weight*y
        upper_q += weight*high
        lower_q += weight*low
        within_mean += weight*(a[2] + b[2])
        details.append({"m1": m1, "m2": m2, "weight": weight, "within_day_detect": q,
                        "cross_day_mean_pairs": y, "lower": low, "upper": high})
    assert sum(row["weight"] * row["m1"] / d1.n for row in details) == F(m, pool.n)
    assert sum(row["weight"] * row["m2"] / d2.n for row in details) == F(m, pool.n)
    return {"depth": m, "marginal_per_cell": F(m, pool.n), "within_day_detection": within_q,
            "cross_day_mean_pairs": cross_mean, "whole_detection_lower": lower_q,
            "whole_detection_upper": upper_q, "whole_mean_pairs": within_mean + cross_mean,
            "allocations": details}


def split_control():
    cells = [('P', 'p1'), ('P', 'p2'), ('Q', 'q1'), ('Q', 'q1'), ('P', 'p3'), ('P', 'p4'), ('Q', 'q2')]
    idx = [[0, 1], [2, 3], [4, 5], [6]]
    center_profiles = [profile_from_cells(cells, ids) for ids in idx]
    centers = {DAYS[0]: center_profiles[:2], DAYS[1]: center_profiles[2:]}
    d1 = profile_from_cells(cells, sorted(idx[0] + idx[1]))
    d2 = profile_from_cells(cells, sorted(idx[2] + idx[3]))
    pool = profile_from_cells(cells, list(range(len(cells))))
    # m=2 admits only the 1+1 or 2+0 allocation. The latter is restricted to day 1.
    m = 2
    bound = split_frame(pool, d1, d2, centers, m)
    subset_probabilities = {}
    for m1, m2, weight in allocations(m, d1.n, d2.n):
        for left, right in ((l, r) for l in idx[:2] for r in idx[2:]):
            if (m1 > len(left)) or (m2 > len(right)):
                assert weight == 0
                continue
            w = weight * F(len(left), d1.n) * F(len(right), d2.n)
            for part1 in combinations(left, m1):
                for part2 in combinations(right, m2):
                    pair = tuple(sorted(part1 + part2))
                    subset_probabilities[pair] = subset_probabilities.get(pair, F(0)) + w / (choose(len(left), m1)*choose(len(right), m2))
    assert sum(subset_probabilities.values()) == 1
    assert all(sum(w for pair, w in subset_probabilities.items() if i in pair) == F(m, pool.n)
               for i in range(pool.n))
    exact = sum(w for pair, w in subset_probabilities.items() if alias(cells, *pair))
    assert bound["whole_detection_lower"] <= exact <= bound["whole_detection_upper"]
    assert exact == bound["whole_mean_pairs"]
    assert exact == bound["whole_detection_lower"] == bound["whole_detection_upper"]
    return {"bounded": True, "marginals": True, "enumerated_sample_sets": len(subset_probabilities),
            "toy_exact_detect": exact, "toy_bounds": [bound["whole_detection_lower"], bound["whole_detection_upper"]]}


def serial(value):
    if isinstance(value, F):
        return {"exact": str(value), "decimal": float(value)}
    if isinstance(value, list):
        return [serial(x) for x in value]
    if isinstance(value, dict):
        return {k: serial(x) for k, x in value.items()}
    return value


def verify_v5_results(directory, results):
    candidates = {(row["population"], row["depth"]): row for row in results}
    pooled_detection_checks, historical_pool_checks = 0, 0
    with (directory / "matched_depth_mixtures.csv").open(encoding="utf-8", newline="") as fh:
        for old in csv.DictReader(fh):
            row = candidates[("pooled", int(old["depth"]))]
            weight = F(old["one_center_probability"])
            assert (1 - weight) * row["pool_detect"] + weight * row["one_center_detect"] == F(old["detection"])
            assert row["marginal_per_cell"] == F(old["per_cell_inclusion"])
            pooled_detection_checks += 1
    with (directory / "finite_sampling_all_depths.csv").open(encoding="utf-8", newline="") as fh:
        for old in csv.DictReader(fh):
            if old["group"] not in ("pooled", *DAYS) or old["depth"] != "fixed_20":
                continue
            now = candidates[(old["group"], 20)]
            assert now["pool_detect"] == F(old["detect_probability"])
            assert now["pool_mean_richness_difference"] == F(old["expected_difference"])
            historical_pool_checks += 1
    assert (pooled_detection_checks, historical_pool_checks) == (100, 3)
    return {"checked_v5_pooled_mixture_rows": pooled_detection_checks,
            "checked_v5_pooled_and_day_detection_and_richness_rows": historical_pool_checks}


def run(args):
    content = args.snapshot.read_bytes()
    assert sha256(content).hexdigest() == SHA, "immutable v5 snapshot mismatch"
    snapshot = json.loads(content)
    full = Profile.create(snapshot["pooled"], DEPTH)
    specs_day = {s["day"]: s for s in snapshot["by_day"]}
    days = {d: Profile.create(specs_day[d], DEPTH) for d in DAYS}
    centers = {d: [Profile.create(s, DEPTH) for s in snapshot["by_center"] if s["day"] == d] for d in DAYS}
    assert full.n == sum(p.n for p in days.values()) == 8744
    assert sum(map(len, centers.values())) == 119
    assert all(sum(p.n for p in ps) == days[d].n for d, ps in centers.items())
    labels = [("pooled", full, centers[DAYS[0]] + centers[DAYS[1]])]
    labels += [(d, days[d], centers[d]) for d in DAYS]
    masses, results = [], []
    for label, pool, cluster in labels:
        same_center = sum(p.edges for p in cluster)
        same_day = sum(p.edges for p in days.values()) if label == "pooled" else pool.edges
        assert 0 <= same_center <= same_day <= pool.edges
        masses.append({"population": label, "cells": pool.n, "centers": len(cluster), "total_alias_pairs": pool.edges,
                       "within_center_pairs": same_center, "across_centers_same_day_pairs": same_day - same_center,
                       "across_days_pairs": pool.edges - same_day, "within_center_pair_share": F(same_center, pool.edges)})
        for m in range(1, DEPTH + 1):
            pool_row, local_row = pool.evaluate(m), cluster_metrics(cluster, m)
            scale = inclusion(pool.n, m, 2)
            gain, net_pairs = local_row[0] - pool_row[0], local_row[2] - pool_row[2]
            net_repeat = (local_row[2] - local_row[0]) - (pool_row[2] - pool_row[0])
            net_same_label = (local_row[2] - local_row[5]) - (pool_row[2] - pool_row[5])
            net_extra_label = (local_row[5] - local_row[0]) - (pool_row[5] - pool_row[0])
            assert gain == net_pairs - net_repeat
            assert net_repeat == net_same_label + net_extra_label
            same_local = local_row[2] - same_center*scale
            lost_cross = (pool.edges - same_center)*scale
            assert gain == same_local - lost_cross - net_repeat
            results.append({"population": label, "depth": m, "marginal_per_cell": F(m, pool.n),
                            **annotate(pool_row, "pool_"), **annotate(local_row, "one_center_"),
                            "pooled_within_center_mean_pairs": same_center*scale,
                            "pooled_other_center_same_day_mean_pairs": (same_day-same_center)*scale,
                            "pooled_other_day_mean_pairs": (pool.edges-same_day)*scale,
                            "within_center_mean_pair_uplift": same_local, "lost_cross_center_mean_pairs": lost_cross,
                            "net_mean_pair_difference": net_pairs, "net_repeat_pair_penalty": net_repeat,
                            "net_same_label_pair_penalty": net_same_label,
                            "net_extra_label_penalty": net_extra_label,
                            "same_label_fraction_of_incremental_repeats": net_same_label/net_repeat if net_repeat else None,
                            "detection_probability_gap": gain,
                            "penalty_fraction_of_expected_pair_advantage": net_repeat/net_pairs if net_pairs else None})
    two_route = [split_frame(full, days[DAYS[0]], days[DAYS[1]], centers, m) for m in range(1, DEPTH+1)]
    args.output.mkdir(parents=True, exist_ok=True)
    def csv_table(name, rows):
        keys = list(rows[0])
        cols = [value for key in keys
                for value in ([key, key+"_decimal"] if any(isinstance(row[key],F) for row in rows) else [key])]
        with (args.output / name).open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
            w.writeheader()
            for row in rows:
                w.writerow({**row, **{key+"_decimal": float(value) for key, value in row.items() if isinstance(value,F)}})
    csv_table("mechanism_by_depth.csv", results)
    split_rows = [{k:v for k,v in row.items() if k!="allocations"} for row in two_route]
    csv_table("two_day_by_depth.csv", split_rows)
    csv_table("pair_location.csv", masses)
    split_primary = {f"two_day_{key}": value for key, value in split_rows[-1].items()
                     if key not in ("depth", "marginal_per_cell")}
    primary_results = [row for row in results if row["depth"] == DEPTH]
    csv_table("depth20_summary.csv",
              [{**row, **(split_primary if row["population"] == "pooled"
                         else dict.fromkeys(split_primary))}
               for row in primary_results])
    pool_depth = {row["depth"]: row for row in results if row["population"] == "pooled"}
    separated = [row["depth"] for row in two_route
                 if pool_depth[row["depth"]]["pool_detect"] < row["whole_detection_lower"]
                 and row["whole_detection_upper"] < pool_depth[row["depth"]]["one_center_detect"]]
    result = {"input": {"sha256":SHA, "name":"cohort_spectra.json"}, "control": product_controls(),
              "split_control": split_control(),
              "pair_location": masses, "primary_depth":DEPTH,
              "primary_results": primary_results,
              "two_day_bounds_all_depths": two_route,
              "depths_with_strict_pool_split_one_center_separation": separated,
              "v5_reference_check": verify_v5_results(args.verify_v5, results) if args.verify_v5 else None}
    (args.output / "summary.json").write_text(json.dumps(serial(result), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify-v5", type=Path, help="Optional v5 results directory for exact baseline comparisons.")
    run(parser.parse_args())
