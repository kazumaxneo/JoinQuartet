"""Summarize support independently by sample and for the pooled reads."""

import csv
import sys
from collections import Counter


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit("python3 summary.py results.tsv [domains.tsv]")
    hits = set()
    if len(sys.argv) == 3:
        with open(sys.argv[2]) as f:
            hits = {r["id"] for r in csv.DictReader(f, delimiter="\t")}
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        ["scope", "minimum", "quartets", "unshared", "profile_hits", "unshared_hits"]
    )
    n = positives = controls = 0
    tally = Counter()
    with open(sys.argv[1]) as f:
        reader = csv.DictReader(f, delimiter="\t")
        labels = [k for k in reader.fieldnames if k.startswith("sample")]
        for row in reader:
            n += 1
            positives += int(row["control_hits2"])
            controls += int(row["control_valid"])
            vals = [min(map(int, row[k].split(","))) for k in labels]
            vals.extend([min(vals), int(row["minimum"])])
            for i, val in enumerate(vals):
                for t in [2, 5]:
                    if val >= t:
                        unique = int(row["unique"])
                        hit = row["id"] in hits
                        for j, weight in enumerate([1, unique, hit, unique * hit]):
                            tally[i, t, j] += weight
    for i, label in enumerate(labels + ["every_sample", "pooled"]):
        for t in [2, 5]:
            out.writerow([label, t, *[tally[i, t, j] for j in range(4)]])
    print(
        f"{n} graph quartets. Pooled controls with >=2 fragments: {positives}/{controls}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
