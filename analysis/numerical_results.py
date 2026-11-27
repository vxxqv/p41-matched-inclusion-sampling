"""Calculate ten secondary results tables from the archived numerical inputs.

Run from the repository root with Python 3.9 or later:
    python analysis/numerical_results.py --analysis analysis --out derived-results

The three-center example counts each labeled link matrix once. Its frequencies
refer to a finite enumeration rather than a probability model for the archive.
"""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json
from math import comb
from pathlib import Path


def read_csv(root, name):
    with (root / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(root, name):
    return json.loads((root / name).read_bytes())


def archive_base(root):
    sampling = [r for r in read_csv(root, "clean_run/mechanism/mechanism_by_depth.csv")
                if r["population"] == "pooled"]
    bounds = read_csv(root, "clean_run/overlap_bounds.csv")
    bound, = (r for r in bounds if int(r["depth"]) == 20)
    attained = sorted(Fraction(r["risk_exact"])
                      for r in read_csv(root, "witnesses/witnesses.csv"))
    assert len(attained) == 2 and Fraction(bound["lower"]) <= attained[0] < attained[1] <= Fraction(bound["new_upper"])
    identification = [dict(frame="archive", outer_lo=bound["lower"], outer_hi=bound["new_upper"],
                           attained_lo=str(attained[0]), attained_hi=str(attained[1]))]
    comparators = {r["depth"]: r for r in read_csv(root, "clean_run/baselines/center_conditioned_comparators.csv")
                   if r["population"] == "pooled"}
    benchmark = []
    for match in read_csv(root, "math/sharp_linkage_depth.csv"):
        if (match["centers_per_day"], match["cells_per_center"], match["cross_matches"]) != ("4", "10", "40"):
            continue
        depth = match["depth"]
        identification.append(dict(frame="disjoint matching model", depth=depth,
                                   attained_lo=match["sharp_lower"], attained_hi=match["sharp_upper"],
                                   pooled=match["pooled"]))
        observed = comparators[depth]
        benchmark.append(dict(depth=depth, exact=observed["one_center_exact_exact"],
                              conditional=observed["conditional_poisson"], marginal=observed["marginal_poisson"],
                              sharp_width=match["sharp_width"], comparator_width=match["strong_comparator_width"]))
    return sampling, identification, benchmark


def _ordered(rows):
    ordered = sorted(rows, key=lambda r: int(r["depth"]))
    assert [int(r["depth"]) for r in ordered] == list(range(1, 21))
    return ordered


def _avoidance_probabilities(center):
    """Integer coefficients for subsets that use at most one genotype of each protein."""
    n = center["cell_count"]
    limit = min(n, 20)
    polynomial = [1] + [0] * limit
    for pattern in center["patterns"]:
        counts = pattern["genotype_sizes"]
        factor = [1] + [sum(comb(s, j) for s in counts if s >= j)
                        for j in range(1, min(max(counts), limit) + 1)]
        for _ in range(pattern["protein_groups"]):
            for degree in range(limit, 0, -1):
                polynomial[degree] += sum(
                    polynomial[degree - j] * factor[j]
                    for j in range(1, min(degree + 1, len(factor)))
                )
    return [Fraction(x, comb(n, k)) for k, x in enumerate(polynomial)]


def sampling_extra_tables(rows, root):

    source = read_json(root, "frozen/inputs/cohort_spectra.json")
    centers = source["by_center"]
    archive = _ordered(rows)
    assert len(centers) == 119 and sum(c["cell_count"] for c in centers) == 8744
    results = []
    sums = defaultdict(Fraction)
    for c in centers:
        n = c["cell_count"]
        risks = [1 - q for q in _avoidance_probabilities(c)]
        assert len(risks) == 21 and all(0 <= q <= 1 for q in risks)
        for depth in range(1, 21):
            risk = risks[depth]
            sums[depth] += n * risk
            results.append(dict(center=c["group"], day=int(c["day"][1:]),
                                cells=n, depth=depth, detection_exact=str(risk),
                                detection_percent=100*float(risk)))
    for row in archive:
        depth = int(row["depth"])
        assert sums[depth] / 8744 == Fraction(row["one_center_detect"])
    return {"sampling_center_depth": results}


def benchmark_extra_tables(rows, root):

    archive = {int(r["depth"]):r for r in _ordered(rows)}
    contrasts = read_csv(root, "math/archive_design_contrast_benchmark.csv")
    lookup = {(r["population"], int(r["depth"])):r for r in contrasts}
    frames = []
    for r in read_csv(root, "clean_run/baselines/center_conditioned_comparators.csv"):
        frame, depth = r["population"], int(r["depth"])
        c = lookup[frame, depth]
        entry = dict(frame=frame, depth=depth, exact=r["one_center_exact_exact"],
                     conditional=r["conditional_poisson"], marginal=r["marginal_poisson"],
                     exact_contrast=c["exact_contrast"],
                     conditional_contrast_error_pp=100*float(c["center_conditioned_poisson_error"]),
                     marginal_contrast_error_pp=100*float(c["marginal_poisson_error"]))
        if frame == "pooled":
            assert all(Fraction(entry[k]) == Fraction(archive[depth][k])
                       for k in ("exact", "conditional", "marginal"))
        frames.append(entry)
    assert len(frames) == len(lookup) == 60
    widths = []
    for r in read_csv(root, "math/sharp_linkage_depth.csv"):
        centers, size, links, depth = [int(r[k]) for k in ("centers_per_day","cells_per_center","cross_matches","depth")]
        if (depth+1)//2 > size:
            continue
        sharp, moments, gain = map(Fraction, (r["sharp_width"],r["strong_comparator_width"],r["width_reduction"]))
        assert 0 <= gain == moments-sharp
        if (centers,size,links)==(4,10,40):
            assert sharp == Fraction(archive[depth]["sharp_width"])
            assert moments == Fraction(archive[depth]["comparator_width"])
        widths.append(dict(centers_per_day=centers, cells_per_center=size, cross_day_pairs=links,
                           depth=depth, sharp_width=str(sharp), moment_width=str(moments),
                           excess_width_pp=100*float(gain)))
    return {"benchmark_frame_depth": frames, "benchmark_model_grid": widths}


@cache
def conditional_risk(s, k, r):
    """Pair detection with r disjoint links in the two selected centers."""
    a, b = k // 2, (k + 1) // 2
    # The two odd-depth quota assignments have the same risk by symmetry.
    miss = sum(comb(r, j) * comb(s-r, a-j) * comb(s-j, b)
               for j in range(max(0, a + r - s), min(r, a) + 1))
    return 1 - Fraction(miss, comb(s,a) * comb(s,b))


@cache
def explicit_subsets(s, k, r):
    a, b = k // 2, (k + 1) // 2
    left = list(combinations(range(s), a))
    right = list(combinations(range(s), b))
    # Link each of the first r cells in one center to its namesake in the other.
    found = sum(any(i < r and i in B for i in A) for A in left for B in right)
    return Fraction(found, len(left) * len(right))


def full_matching_pooled(n_pairs, k):
    return 1 - Fraction(2**k * comb(n_pairs, k), comb(2*n_pairs, k))


def matrix_risk(matrix, s, k):
    C = len(matrix)
    return sum(conditional_risk(s, k, r) for line in matrix for r in line) / C**2


def matrices_of_three_centers(s):
    # The first two complete rows fix the third by the equal column margins.
    row_options = [row for row in product(range(s+1), repeat=3) if sum(row) == s]
    matrices = set()
    for first, second in product(row_options, repeat=2):
        third = tuple(s - x - y for x, y in zip(first, second))
        if min(third) >= 0:
            matrices.add((first, second, third))
    # An independent parametrization takes just the four top-left entries as
    # free variables and completes every other entry from the six margins.
    alternative = set()
    for a, b, c, d in product(range(s+1), repeat=4):
        rows = ((a, b, s-a-b), (c, d, s-c-d), (s-a-c, s-b-d, a+b+c+d-s))
        if all(n >= 0 for row in rows for n in row):
            alternative.add(rows)
    assert matrices == alternative
    return sorted(matrices)


@cache
def small_model():
    """Count each labelled admissible matrix once (not a population model)."""
    C, s = 3, 4
    matrices = matrices_of_three_centers(s)
    assert len(matrices) == 120
    distribution, ranking = [], []
    packed = [[s if i == j else 0 for j in range(C)] for i in range(C)]
    balanced = [[1 + int(i == j) for j in range(C)] for i in range(C)]
    for k in range(1, 2*s+1):
        pooled = full_matching_pooled(C*s, k)
        for r in range(s+1):
            assert conditional_risk(s, k, r) == explicit_subsets(s, k, r)
        counts = Counter(matrix_risk(matrix, s, k) for matrix in matrices)
        assert min(counts) == matrix_risk(packed, s, k)
        assert max(counts) == matrix_risk(balanced, s, k)
        ordered = Counter()
        for risk, count in sorted(counts.items()):
            comparison = ("split_lower" if risk < pooled else
                          "split_higher" if risk > pooled else "equal")
            ordered[comparison] += count
            distribution.append(dict(centers_per_day=C, cells_per_center=s,
                                     cross_matches=C*s, depth=k, split_risk=str(risk),
                                     matrix_count=count, all_matrices=len(matrices),
                                     pooled_risk=str(pooled), ordering=comparison))
        assert sum(ordered.values()) == len(matrices)
        ranking.append(dict(centers_per_day=C, cells_per_center=s, cross_matches=C*s,
                            depth=k, distinct_risks=len(counts), pooled_risk=str(pooled),
                            all_matrices=len(matrices), split_lower=ordered["split_lower"],
                            equal=ordered["equal"], split_higher=ordered["split_higher"]))
    return distribution, ranking


def large_model(model):
    C, s = 4, 10
    packed = [[s if i == j else 0 for j in range(C)] for i in range(C)]
    balanced = [[2 + int((j-i) % C < 2) for j in range(C)] for i in range(C)]
    cells = []
    for name, key, matrix in (("packed", "attained_lo", packed),
                              ("balanced", "attained_hi", balanced)):
        assert all(sum(row) == s for row in matrix)
        assert all(sum(col) == s for col in zip(*matrix))
        for row in model:
            k = int(row["depth"])
            assert matrix_risk(matrix, s, k) == Fraction(row[key])
            assert full_matching_pooled(C*s, k) == Fraction(row["pooled"])
        for i, values in enumerate(matrix):
            for j, count in enumerate(values):
                cells.append(dict(layout=name, centers_per_day=C, cells_per_center=s,
                                  cross_matches=C*s, day_1_center=i+1, day_2_center=j+1,
                                  linked_pairs=count))
    return cells


def identification_extra_tables(rows, root):
    risk = {int(r["depth"]): r for r in read_csv(root, "clean_run/mechanism/mechanism_by_depth.csv")
            if r["population"] == "pooled"}
    bounds = {int(r["depth"]): r for r in read_csv(root, "clean_run/overlap_bounds.csv")}
    assert set(risk) == set(bounds) == set(range(1,21))
    archived, = (r for r in rows if r["frame"] == "archive")
    assert Fraction(archived["outer_lo"]) == Fraction(bounds[20]["lower"])
    assert Fraction(archived["outer_hi"]) == Fraction(bounds[20]["new_upper"])
    curves = [dict(depth=k, pooled=risk[k]["pool_detect"], one_center=risk[k]["one_center_detect"],
                   split_outer_lower=bounds[k]["lower"], split_outer_upper=bounds[k]["new_upper"],
                   witness_1=archived["attained_lo"] if k == 20 else "",
                   witness_2=archived["attained_hi"] if k == 20 else "") for k in sorted(risk)]
    model = sorted((r for r in rows if r["frame"] == "disjoint matching model"),
                   key=lambda r: int(r["depth"]))
    assert [int(r["depth"]) for r in model] == list(range(1,21))
    distribution, ranking = small_model()
    return {"identification_archive_depths":curves, "identification_link_matrices":large_model(model),
            "identification_attainable_risks":distribution, "identification_matrix_rankings":ranking}


CASES = ("mature_original", "leader_same_cells", "leader_same_centers_enlarged")


def transfer_extra_tables(rows, root):
    primary = {r["sample"] for r in rows if int(r["depth"]) == 20}
    all_depth = sorted((r for r in read_csv(root, "Hu_transfer/external_all_depths.csv")
                        if r["sample"] in primary), key=lambda r: (r["sample"], int(r["depth"])))
    depth_keys = ("sample", "depth", "cells", "centers", "pooled", "one_center", "contrast")
    contrasts = [{k: r[k] for k in depth_keys} for r in all_depth]
    cases = read_csv(root, "Hu_transfer/exploratory_region_and_ascertainment.csv")
    region_keys = ("sample", "case", "depth", "cells", "centers", "pooled", "one_center", "contrast")
    coverage = [{k: r[k] for k in region_keys} for r in cases if r["case"] in CASES]
    omissions = read_csv(root, "Hu_transfer/external_leave_one_center_out.csv")
    omit_keys = ("sample", "excluded_center", "depth", "cells", "centers", "contrast")
    deletions = [{k: r[k] for k in omit_keys} for r in omissions]
    assert len(contrasts) == 160 and len(coverage) == 30 and len(deletions) == 28
    return {"transfer_depth": contrasts, "transfer_coverage": coverage, "transfer_deletions": deletions}


def main():
    parser = argparse.ArgumentParser(description="Calculate finite-population secondary results.")
    parser.add_argument("--analysis", type=Path, default=Path("analysis"),
                        help="Directory containing the frozen numerical inputs and reference tables.")
    parser.add_argument("--out", type=Path, default=Path("derived-results"),
                        help="Directory to receive the ten CSV results tables.")
    args = parser.parse_args()
    sampling, identification, benchmark = archive_base(args.analysis)
    transfer = [r for r in read_csv(args.analysis, "Hu_transfer/external_all_depths.csv")
                if r["is_max_depth"].lower() in ("true", "1")]
    assert len(transfer) == 10
    results = {}
    for calculate, rows in [(sampling_extra_tables, sampling),
                            (identification_extra_tables, identification),
                            (benchmark_extra_tables, benchmark),
                            (transfer_extra_tables, transfer)]:
        results.update(calculate(rows, args.analysis))
    args.out.mkdir(parents=True, exist_ok=True)
    for table, records in results.items():
        with (args.out / (table + ".csv")).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    print(f"Wrote {len(results)} tables ({sum(len(x) for x in results.values())} rows) to {args.out}.")


if __name__ == "__main__":
    main()
