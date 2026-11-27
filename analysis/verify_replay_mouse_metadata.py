"""Compare pinned replay center metadata with animal totals in the article."""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path
from urllib.request import urlopen


DATA = (
    "https://raw.githubusercontent.com/matsengrp/gcreplay/"
    "5ff0d7639d555a970ecf336e6948df608c97fd09/gc_metadata.csv"
)
ARTICLE = "https://doi.org/10.1016/j.cell.2026.05.013"
PUBLISHED = {"d15": {"centers": 52, "mice": 18}, "d20": {"centers": 67, "mice": 6}}


def audit(data):
    periods = {}
    all_rows = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    for day, report in PUBLISHED.items():
        rows = [row for row in all_rows
                if row["imm_duration"] == day and row["strain"] == "wt" and row["cell_type"] == "GC"]
        assert len(rows) == len({row["uid"] for row in rows}) == report["centers"]
        assert all(row["uid"].split("_")[1] == f"M{row['mouse']}" for row in rows)
        counts = Counter(row["mouse"] for row in rows)
        periods[day] = {
            "metadata_center_count": len(rows),
            "metadata_mouse_label_count": len(counts),
            "centers_per_mouse_label": dict(sorted(counts.items(), key=lambda item: int(item[0]))),
            "article_center_count": report["centers"],
            "article_animal_count": report["mice"],
            "label_and_animal_counts_equal": len(counts) == report["mice"],
        }
    return {
        "source": DATA,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "article": ARTICLE,
        "periods": periods,
        "day15_biological_crosswalk_status": "unresolved",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with urlopen(DATA, timeout=30) as response:
        record = audit(response.read())
    args.output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
