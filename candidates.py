"""Review quartets where exactly one edge has a spanning HMM hit."""

import csv
import sys
from collections import defaultdict

if len(sys.argv) not in (3, 4):
    sys.exit("python3 candidates.py results.tsv domains.tsv [reference.tsv]")
hits = defaultdict(set)
refs = defaultdict(set)
for path, field, store in zip(sys.argv[2:], ["profile", "subject"], [hits, refs]):
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            store[r["id"], r["edge"]].add(r[field])

labels = ["00", "01", "10", "11"]
out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
with open(sys.argv[1]) as f:
    data = csv.DictReader(f, delimiter="\t")
    samples = [k for k in data.fieldnames if k.startswith("sample")]
    header = ["id", "overlap", "unique", "minimum", "edge", "profile", "reference"]
    for k in samples:
        header += [
            k + "_" + v for v in ("joined", "border1", "border2", "opposite", "ratio")
        ]
    out.writerow(header)
    for r in data:
        q = r["id"]
        candidates = [i for i, l in enumerate(labels) if (q, l) in hits]
        if len(candidates) != 1:
            continue
        i = candidates[0]
        key = q, labels[i]
        row = [
            q,
            r["overlap"],
            r["unique"],
            r["minimum"],
            key[1],
            ",".join(sorted(hits[key])),
            ",".join(sorted(refs.get(key, ()))),
        ]
        for k in samples:
            n = list(map(int, r[k].split(",")))
            joined, a, b, opp = [n[i ^ j] for j in range(4)]
            den = joined + (a + b) / 2
            row.extend([joined, a, b, opp, round(joined / den, 5) if den else "NA"])
        out.writerow(row)
