"""Recompute external exact risks and center-deletion results from anonymous counts."""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


RECURRENCE = Path(__file__).with_name('independent_recurrence.py')
EXACT = run_path(str(RECURRENCE))
independent_risks = EXACT['independent_risks']
graph_summary = EXACT['graph_summary']
choose = EXACT['choose']


def check(found, recorded, location):
    if found != recorded:
        raise ValueError(f'{location}: independently obtained {found!r}; released {recorded!r}')


def profile(centers):
    grouped = defaultdict(Counter)
    for center in centers:
        for protein, genotypes in center.items():
            grouped[protein].update(genotypes)
    genotypes_to_protein = {}
    for protein, counts in grouped.items():
        for genotype, multiplicity in counts.items():
            if not isinstance(multiplicity, int) or multiplicity <= 0:
                raise ValueError('Each count must be positive and integral.')
            check(protein, genotypes_to_protein.setdefault(genotype, protein), f'genotype {genotype}')
    patterns = Counter(tuple(sorted(group.values())) for group in grouped.values())
    return {'cell_count':sum(sum(sizes)*copies for sizes, copies in patterns.items()),
            'patterns':[{'genotype_sizes': list(sizes), 'protein_groups': copies}
                        for sizes, copies in sorted(patterns.items())]}


def result(whole, local, depth):
    n, total_edges, _, _ = whole[0]
    risk = whole[1][depth]
    edge_sum = sum(summary[1] for summary, _ in local)
    focus = sum(Fraction(summary[0], n)*risks[depth] for summary, risks in local)
    expected = Fraction(total_edges * choose(depth, 2), choose(n, 2))
    local_expected = sum(Fraction(c*edges*choose(depth, 2), n*choose(c, 2))
                         for (c, edges, _, _), _ in local)
    return {'cells':n, 'centers':len(local), 'pooled':risk, 'one_center':focus, 'contrast':focus-risk,
            'marginal_inclusion':Fraction(depth, n), 'expected_pairs_pooled':expected,
            'expected_pairs_one_center':local_expected, 'expected_pairs_change':local_expected-expected,
            'excess_pairs_pooled':expected-risk, 'excess_pairs_one_center':local_expected-focus,
            'excess_pairs_change':(local_expected-focus)-(expected-risk),
            'whole_frame_qualifying_pairs':total_edges, 'within_center_qualifying_pairs':edge_sum}


def evaluate_frame(centers, maximum):
    spec = profile(centers)
    return graph_summary(spec), independent_risks(spec, maximum)


def reconstruct(raw, expected):
    by_sample = {}
    results = {}
    deletions = {}
    summaries = []
    for flow in expected:
        sample = flow['sample']
        centers = raw[sample]
        center_sizes = {name:profile([center])['cell_count'] for name, center in centers.items()}
        check(center_sizes, flow['center_sizes_before_depth'], (sample, 'center sizes'))
        check(sum(center_sizes.values()), flow['eligible_cells_before_depth'], (sample, 'pre-depth denominator'))
        maximum = next((m for m in range(20, 1, -1)
                        if sum(size >= m for size in center_sizes.values()) >= 2), None)
        check(maximum, flow['depth'], (sample, 'maximum feasible depth'))
        if maximum is None:
            by_sample[sample] = None
            continue
        selected = {name:center for name, center in centers.items() if center_sizes[name] >= maximum}
        by_sample[sample] = maximum
        whole = evaluate_frame(selected.values(), maximum)
        locals_by_id = {name:evaluate_frame([center], maximum) for name, center in selected.items()}
        local = list(locals_by_id.values())
        for m in range(1, maximum+1):
            results[sample, m] = result(whole, local, m)
        sample_deletions = []
        if len(local) >= 3:
            for excluded in selected:
                keep = [name for name in selected if name != excluded]
                remaining = evaluate_frame([selected[name] for name in keep], maximum)
                row = result(remaining, [locals_by_id[name] for name in keep], maximum)
                deletions[sample, excluded, maximum] = row
                sample_deletions.append(100*row['contrast'])
        primary = results[sample, maximum]
        summaries.append({'sample':sample, 'analysis_depth':maximum, 'center_count':len(selected),
                          'cells':primary['cells'], 'pooled_percent':float(100*primary['pooled']),
                          'one_center_percent':float(100*primary['one_center']),
                          'contrast_pp':float(100*primary['contrast']),
                          'deletions':len(sample_deletions),
                          'deletion_contrast_pp_min':float(min(sample_deletions)) if sample_deletions else None,
                          'deletion_contrast_pp_max':float(max(sample_deletions)) if sample_deletions else None})
    check(set(by_sample), set(raw), 'sample inventory')
    check(len(by_sample), len(expected), 'unique sample inventory')
    return results, deletions, by_sample, summaries


def verify_csv(path, expected, maximums, is_deletion):
    seen = set()
    n_exact = n_rounded = 0
    with path.open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream):
            sample, depth = row['sample'], int(row['depth'])
            key = (sample, row['excluded_center'], depth) if is_deletion else (sample, depth)
            if key in seen or key not in expected:
                raise ValueError(f'Unexpected or repeated row {key}')
            seen.add(key)
            for field, calculated in expected[key].items():
                parse = Fraction if isinstance(calculated, Fraction) else int
                check(calculated, parse(row[field]), (*key, field))
                n_exact += 1
            exact = expected[key]
            decimals = {'contrast_pp':100*exact['contrast']}
            if not is_deletion:
                check(str(depth == 20), row['is_primary_depth'], (*key, 'is_primary_depth'))
                check(str(depth == maximums[sample]), row['is_max_depth'], (*key, 'is_max_depth'))
                decimals.update(pooled_percent=100*exact['pooled'], one_center_percent=100*exact['one_center'])
            for name, value in decimals.items():
                check(float(value), float(row[name]), (*key, name))
                n_rounded += 1
    check(seen, set(expected), path.name)
    return {'rows':len(seen), 'exact_fields':n_exact, 'rounded_fields':n_rounded}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--transfer', type=Path, required=True, help='Directory of frozen anonymous counts and released CSVs')
    parser.add_argument('--output', type=Path, required=True, help='Path to write verification receipt')
    args = parser.parse_args()
    paths = {path:args.transfer/path for path in (
        'anonymous_nested_counts.json', 'eligibility_flow.json', 'external_all_depths.csv',
        'external_leave_one_center_out.csv'
    )}
    counts = json.loads(paths['anonymous_nested_counts.json'].read_bytes())
    flow = json.loads(paths['eligibility_flow.json'].read_bytes())
    all_depths, deletions, maxima, summaries = reconstruct(counts, flow)
    result = {
        'method':'independent formal logarithmic derivative in exact integer arithmetic',
        'verification_scope':'anonymous count stage; raw cell joins and region QC assessed separately',
        'input_sha256':{name:sha256(path.read_bytes()).hexdigest() for name, path in paths.items()},
        'independent_recurrence_sha256':sha256(RECURRENCE.read_bytes()).hexdigest(),
        'source_samples':len(maxima),
        'depth_20_frames':sum(value == 20 for value in maxima.values()),
        'fallback_frames':sum(2 <= value < 20 for value in maxima.values() if value is not None),
        'samples_without_comparable_frame':sum(value is None for value in maxima.values()),
        'all_depths':verify_csv(paths['external_all_depths.csv'], all_depths, maxima, False),
        'leave_one_center_out':verify_csv(paths['external_leave_one_center_out.csv'], deletions, maxima, True),
        'discrepancies':0,
        'frames':summaries,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
