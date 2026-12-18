"""Filter DIAMOND blastp hits that cover both sides of the inferred join."""

import csv
import sys

if len(sys.argv) != 2:
    sys.exit("python3 reference.py outfmt6.tsv")
out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(
    [
        "id",
        "edge",
        "frame",
        "subject",
        "pident",
        "aligned",
        "Evalue",
        "bits",
        "aa_left",
        "aa_right",
    ]
)
with open(sys.argv[1]) as f:
    for line in f:
        q, subject, pid, length, _, _, start, end, _, _, ev, score = line.split()
        name, edge, frame, cut = q.split("_")
        left = (int(cut) - 3 * (int(start) - 1)) // 3
        right = (3 * int(end) - int(cut)) // 3
        if (
            min(left, right) >= 10
            and float(ev) <= 1e-5
            and int(length) >= 50
            and float(pid) >= 60
        ):
            out.writerow(
                [name, edge, frame, subject, pid, length, ev, score, left, right]
            )
