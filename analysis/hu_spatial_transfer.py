"""Reconstruct the frozen paired-label assessment from Hu's released tables."""
import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


SAMPLES = (
    "D1_WT_1", "D1_WT_2", "D1_KO_1", "D1_KO_2",
    "D2_WT", "D2_KO",
    "D3_WT_1", "D3_WT_2", "D3_KO_1", "D3_KO_2",
)
CODONS = dict(zip(
    map("".join, product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    strict=True,
))
CELL_ID = re.compile(r"([ACGT]{16}-[0-9]+)$")
GC_ID = re.compile(r"GC[1-9][0-9]*")
CODING = re.compile(r"[ACGT]+")


def read_rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter=delimiter)


def index_records(records, field):
    index = defaultdict(list)
    for record in records:
        match = CELL_ID.search(record[field])
        if match is None:
            raise ValueError(f"Unknown cell barcode form in {field}.")
        index[match[1]].append(record)
    return index


def translate(nucleotides):
    return "".join(CODONS[nucleotides[i:i + 3]] for i in range(0, len(nucleotides), 3))


def enclone_pair(row):
    if row["nchains_present"] != "2":
        return None
    chains = {}
    for i in (1, 2, 3):
        constant = row[f"const{i}"]
        if constant.startswith("IGH"):
            kind = "heavy"
        elif constant.startswith(("IGK", "IGL")):
            kind = "light"
        else:
            continue
        if kind in chains:
            return None
        chains[kind] = (row[f"vj_seq{i}"], row[f"vj_aa{i}"])
    if set(chains) != {"heavy", "light"}:
        return None
    return chains


def mature_label(row, full_label, kind):
    if (row["productive"] != "TRUE" or row["vj_in_frame"] != "TRUE"
            or row["stop_codon"] != "FALSE" or row["rev_comp"] != "FALSE"):
        return None
    if row["locus"] not in ({"IGH"} if kind == "heavy" else {"IGK", "IGL"}):
        return None
    if row["v_germline_start"] != "1" or not row["fwr1"] or not row["fwr4"]:
        return None
    try:
        begin, end = int(row["v_sequence_start"]) - 1, int(row["j_sequence_end"])
    except ValueError:
        return None
    if not 0 <= begin < end <= len(row["sequence"]):
        return None
    observed = row["sequence"][begin:end]
    if (len(observed) % 3 != 1 or not CODING.fullmatch(observed)
            or not observed.startswith(re.sub(r"[-.]", "", row["fwr1"]))
            or not observed.endswith(re.sub(r"[-.]", "", row["fwr4"]))):
        return None
    nucleotide = observed[:-1]
    protein = translate(nucleotide)
    if ("*" in protein or not full_label[0].endswith(observed)
            or not full_label[1].endswith(protein)):
        return None
    return nucleotide, protein


def collect_cells(source, metadata, sample):
    enclone = index_records(
        read_rows(source / f"enclone_{sample.lower()}_complete_pcell_melt.csv"), "barcodes",
    )
    airr = {
        kind: index_records(
            read_rows(source / f"{sample}_bcr_{kind}_igblast_db-pass.tsv", "\t"), "sequence_id",
        )
        for kind in ("heavy", "light")
    }
    excluded = Counter()
    center_cells = defaultdict(list)
    for barcode, records in metadata.items():
        if len(records) != 1:
            excluded["nonunique_metadata_barcode"] += 1
            continue
        center = records[0]["GC.call"]
        if not GC_ID.fullmatch(center):
            excluded["missing_or_ambiguous_physical_center"] += 1
            continue
        e_rows = enclone.get(barcode, ())
        if len(e_rows) != 1:
            excluded["missing_or_nonunique_enclone_barcode"] += 1
            continue
        pair = enclone_pair(e_rows[0])
        if pair is None:
            excluded["no_unambiguous_two_chain_enclone_pair"] += 1
            continue
        a_rows = {kind: index.get(barcode, ()) for kind, index in airr.items()}
        if any(len(rows) != 1 for rows in a_rows.values()):
            excluded["missing_or_nonunique_mature_paired_annotations"] += 1
            continue
        labels = [
            mature_label(a_rows[kind][0], pair[kind], kind)
            for kind in ("heavy", "light")
        ]
        if any(label is None for label in labels):
            excluded["mature_region_coverage_or_sequence_disagreement"] += 1
            continue
        nucleotide, protein = map(tuple, zip(*labels, strict=True))
        center_cells[center].append((protein, nucleotide))

    depths = [depth for depth in range(20, 1, -1)
              if sum(len(cells) >= depth for cells in center_cells.values()) >= 2]
    depth = depths[0] if depths else None
    protein_ids = {}
    genotype_ids = {}
    anonymous = {}
    for gc, cells in sorted(center_cells.items()):
        table = defaultdict(Counter)
        for protein, nucleotide in cells:
            p = protein_ids.setdefault(protein, len(protein_ids))
            g = genotype_ids.setdefault(nucleotide, len(genotype_ids))
            table[p][g] += 1
        anonymous[gc] = dict(table)
    denominator = sum(len(cells) for cells in center_cells.values())
    if sum(excluded.values()) + denominator != len(metadata):
        raise ArithmeticError("Metadata cell totals do not reconcile.")
    return anonymous, {
        "sample": sample,
        "source_metadata_cells": len(metadata),
        "source_enclone_cells": len(enclone),
        "source_heavy_annotations": len(airr["heavy"]),
        "source_light_annotations": len(airr["light"]),
        "unassigned_enclone_cells": len(enclone.keys() - metadata.keys()),
        "eligible_cells_before_depth": denominator,
        "center_sizes_before_depth": {gc: len(cells) for gc, cells in sorted(center_cells.items())},
        "first_exclusion_reason": dict(excluded),
        "depth": depth,
    }


def pool(tables):
    result = defaultdict(Counter)
    for table in tables:
        for protein, genotypes in table.items():
            result[protein].update(genotypes)
    return result


def moments(table, depth):
    sizes = [list(group.values()) for group in table.values()]
    n = sum(sum(group) for group in sizes)
    d = [1] + [0] * depth
    free = 0
    edges = 0
    for counts in sizes:
        if len(counts) == 1:
            free += counts[0]
            continue
        edges += comb(sum(counts), 2) - sum(comb(c, 2) for c in counts)
        factor = [1] + [sum(comb(c, k) for c in counts) for k in range(1, depth + 1)]
        d = [sum(d[i] * factor[k - i] for i in range(k + 1)) for k in range(depth + 1)]
    no_hit = sum(d[i] * comb(free, depth - i) for i in range(depth + 1))
    probability = 1 - Fraction(no_hit, comb(n, depth))
    expected = Fraction(edges * comb(depth, 2), comb(n, 2))
    return n, probability, expected, edges


def compare(tables, depth):
    whole = moments(pool(tables), depth)
    individual = [moments(table, depth) for table in tables]
    n, pooled, pooled_pairs, all_edges = whole
    focused = sum(Fraction(c, n) * p for c, p, _, _ in individual)
    focused_pairs = sum(Fraction(c, n) * e for c, _, e, _ in individual)
    focal_edges = sum(e for _, _, _, e in individual)
    return {
        "cells": n,
        "centers": len(tables),
        "pooled": pooled,
        "one_center": focused,
        "contrast": focused - pooled,
        "marginal_inclusion": Fraction(depth, n),
        "expected_pairs_pooled": pooled_pairs,
        "expected_pairs_one_center": focused_pairs,
        "expected_pairs_change": focused_pairs - pooled_pairs,
        "excess_pairs_pooled": pooled_pairs - pooled,
        "excess_pairs_one_center": focused_pairs - focused,
        "excess_pairs_change": (focused_pairs - focused) - (pooled_pairs - pooled),
        "whole_frame_qualifying_pairs": all_edges,
        "within_center_qualifying_pairs": focal_edges,
    }


def cells_in(table):
    return sum(sum(genotypes.values()) for genotypes in table.values())


def write_rows(path, rows):
    if rows:
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--eligibility-only", action="store_true")
    args = parser.parse_args()
    metadata_rows = defaultdict(list)
    for row in read_rows(args.metadata):
        metadata_rows[row["sample"]].append(row)
    if set(metadata_rows) != set(SAMPLES):
        raise ValueError("Observed samples do not match the deposit inventory.")
    args.output.mkdir(parents=True, exist_ok=True)
    all_anonymous = {}
    flow = []
    for sample in SAMPLES:
        metadata = index_records(metadata_rows[sample], "cell")
        tables, record = collect_cells(args.source, metadata, sample)
        all_anonymous[sample] = tables
        flow.append(record)
    (args.output / "eligibility_flow.json").write_text(json.dumps(flow, indent=2) + "\n", encoding="utf-8")
    (args.output / "anonymous_nested_counts.json").write_text(
        json.dumps(all_anonymous, indent=2) + "\n", encoding="utf-8",
    )
    if args.eligibility_only:
        return
    results, omitted = [], []
    for record in flow:
        sample = record["sample"]
        if record["depth"] is None:
            continue
        selected = {gc: table for gc, table in all_anonymous[sample].items()
                    if cells_in(table) >= record["depth"]}
        for depth in range(1, record["depth"] + 1):
            result = compare(list(selected.values()), depth)
            results.append({
                "sample": sample, "depth": depth, "is_primary_depth": depth == 20,
                "is_max_depth": depth == record["depth"], **result,
                "pooled_percent": float(100 * result["pooled"]),
                "one_center_percent": float(100 * result["one_center"]),
                "contrast_pp": float(100 * result["contrast"]),
            })
        if len(selected) >= 3:
            for gc in selected:
                remainder = [table for other, table in selected.items() if other != gc]
                result = compare(remainder, record["depth"])
                omitted.append({
                    "sample": sample, "excluded_center": gc, "depth": record["depth"], **result,
                    "contrast_pp": float(100 * result["contrast"]),
                })
    write_rows(args.output / "external_all_depths.csv", results)
    write_rows(args.output / "external_leave_one_center_out.csv", omitted)


if __name__ == "__main__":
    main()
