"""Create probes or report four-way support. Python >=3.9."""

import argparse
import csv
import sys
from collections import Counter

DNA = str.maketrans("ACGT", "TGCA")
LABELS = ("00", "01", "10", "11")


def rc(s):
    return s.translate(DNA)[::-1]


def canonical(s):
    return min(s, rc(s))


def records(path):
    with open(path) as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            h = int(r["overlap"])
            left = [r["L" + i] for i in "01"]
            right = [r["R" + i] for i in "01"]
            if any(l[len(l) - h :] != t[:h] for l in left for t in right):
                raise ValueError("inconsistent overlap " + r["id"])
            # Split the invariant tract near its midpoint.
            yield (
                r["id"],
                h,
                [l[: len(l) - h // 2] for l in left],
                [t[h - h // 2 :] for t in right],
            )


def signatures(left, right):
    return [canonical(a[-15:] + b[:15]) for a in left for b in right]


def pairs(path):
    # Rotate right sides by one record for reproducible cross-site controls.
    it = records(path)
    first = prev = next(it, None)
    if first is None:
        return
    for new in it:
        yield prev, new
        prev = new
    yield prev, first if prev != first else None


def emit(args):
    for (name, h, left, right), other in pairs(args.graph):
        print(*signatures(left, right), sep="\n")
        if other:
            print(*signatures(left, other[3]), sep="\n")


def report(args):
    totals = Counter()
    samples = []
    for path in args.counts:
        with open(path) as f:
            sample = {k: int(v) for k, v in map(str.split, f)}
        totals.update(sample)
        samples.append(sample)
    freq = Counter(p for _, _, l, r in records(args.graph) for p in signatures(l, r))
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        [
            "id",
            "overlap",
            "unique",
            *["n" + v for v in LABELS],
            "minimum",
            "pass2",
            "pass5",
            "control_hits2",
            "control_valid",
            *["sample" + str(i + 1) for i in range(len(samples))],
            *["probe" + v for v in LABELS],
        ]
    )
    for (name, h, l, r), other in pairs(args.graph):
        keys = signatures(l, r)
        controls = signatures(l, other[3]) if other else []
        valid = [k for k in controls if k not in freq]
        if any(k not in s for s in samples for k in keys + controls):
            raise ValueError("missing counts for " + name)
        vals = [totals[k] for k in keys]
        unique = all(freq[k] == 1 for k in keys)
        m = min(vals)
        out.writerow(
            [
                name,
                h,
                int(unique),
                *vals,
                m,
                int(m >= 2),
                int(m >= 5),
                sum(totals[k] >= 2 for k in valid),
                len(valid),
                *[",".join(str(s[k]) for k in keys) for s in samples],
                *keys,
            ]
        )


def translate(args):
    from Bio.Seq import Seq

    with open(args.results) as f:
        keep = {
            r["id"]
            for r in csv.DictReader(f, delimiter="\t")
            if int(r["minimum"]) >= args.threshold
        }
    for name, h, l, r in records(args.graph):
        if name not in keep:
            continue
        for label in LABELS:
            a, b = l[int(label[0])], r[int(label[1])]
            for strand, dna, cut in [("p", a + b, len(a)), ("m", rc(a + b), len(b))]:
                for j in range(3):
                    aa = str(Seq(dna[j : j + 3 * ((len(dna) - j) // 3)]).translate())
                    mid = (cut - j) // 3
                    start = aa.rfind("*", 0, mid) + 1
                    stop = aa.find("*", mid)
                    if stop < 0:
                        stop = len(aa)
                    if min(mid - start, stop - mid) >= 5:
                        print(
                            f">{name}_{label}_{strand}{j}_{cut - j - start * 3}\n{aa[start:stop]}"
                        )


def domains(args):
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        ["id", "edge", "frame", "profile", "i_Evalue", "bits", "aa_left", "aa_right"]
    )
    with open(args.domtbl) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            v = line.split()
            name, edge, frame, cut = v[0].split("_")
            left = (int(cut) - 3 * (int(v[17]) - 1)) // 3
            right = (3 * int(v[18]) - int(cut)) // 3
            if min(left, right) >= args.margin and float(v[12]) <= args.evalue:
                out.writerow([name, edge, frame, v[4], v[12], v[13], left, right])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    for cmd in (emit, report, translate, domains):
        p = sub.add_parser(cmd.__name__)
        p.set_defaults(func=cmd)
        if cmd != domains:
            p.add_argument("graph")
        if cmd == report:
            p.add_argument("counts", nargs="+")
        if cmd == translate:
            p.add_argument("results")
            p.add_argument("--threshold", type=int, default=2)
        if cmd == domains:
            p.add_argument("domtbl")
            p.add_argument("--margin", type=int, default=10)
            p.add_argument("--evalue", type=float, default=1e-3)
    options = parser.parse_args()
    options.func(options)
