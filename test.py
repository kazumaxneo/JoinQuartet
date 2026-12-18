"""End-to-end tests with seeded artificial sequences, no downloads."""

import csv
import gzip
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from quartet import canonical, rc

root = Path(__file__).resolve().parent
os.environ["OMP_NUM_THREADS"] = "2"
py = [sys.executable, str(root / "quartet.py")]
binfile = str(root / "jq4")


def run(dest, *args):
    with open(dest, "w") as out:
        subprocess.run(args, check=True, stdout=out)


def test():
    rng = random.Random(719)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    expected = {}
    with gzip.open("reads.gz", "wt") as f:
        count = 0
        for h, depth in [(0, 5), (4, 2), (7, 0), (16, 8), (1, 1)]:
            core = dna(h)
            left = [dna(59) + "C", dna(59) + "A"]
            right = ["G" + dna(59), "T" + dna(59)]
            cut = 60 + h - h // 2
            keys = []
            reverse_keys = []
            for i, s in enumerate(a + core + b for a in left for b in right):
                keys.append(canonical(s[cut - 15 : cut + 15]))
                reverse_keys.append(canonical(s[cut - 15 - h % 2 : cut + 15 - h % 2]))
                for _ in range(8 if i < 3 else depth):
                    count += 1
                    for mate, seq in enumerate((s, rc(s)), 1):
                        f.write(f"@r{count}/{mate}\n{seq}\n+\n{'I' * len(seq)}\n")
            expected[h] = (depth, [set(keys), set(reverse_keys)])
    run("graph", binfile, "discover", "16", "i:reads.gz")
    run("probes", *py, "emit", "graph")
    run("counts", binfile, "count", "probes", "i:reads.gz")
    run("results", *py, "report", "graph", "counts")
    with open("results") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == len(expected), len(rows)
    for row in rows:
        depth, keys = expected.pop(int(row["overlap"]))
        assert {row["probe" + x] for x in ("00", "01", "10", "11")} in keys
        assert int(row["minimum"]) == depth
        assert int(row["pass2"]) == (depth >= 2)
        assert int(row["pass5"]) == (depth >= 5)
        assert int(row["control_hits2"]) == 0
    assert not expected
    # The two reads in each pair must count once, including after sharding.
    names = ["mate1.fq", "mate2.fq"]
    with (
        gzip.open("reads.gz", "rt") as f,
        open(names[0], "w") as a,
        open(names[1], "w") as b,
    ):
        for i, line in enumerate(f):
            (a if i % 8 < 4 else b).write(line)
    run("split", binfile, "count", "probes", ",".join(names))
    assert Path("split").read_bytes() == Path("counts").read_bytes()
    run("pooled", *py, "report", "graph", "counts", "split")
    with open("pooled") as f:
        merged = list(csv.DictReader(f, delimiter="\t"))
    assert [int(r["minimum"]) for r in merged] == [2 * int(r["minimum"]) for r in rows]
    Path("bad").write_text("@wrong\nACTG\n+\nIIII\n")
    result = subprocess.run(
        [binfile, "count", "probes", "bad,mate2.fq"], capture_output=True, check=False
    )
    assert result.returncode and b"pair mismatch" in result.stderr
    # A simple SNP with no reciprocal fourth join must not be called.
    l, r = dna(65), dna(65)
    with open("snp", "w") as f:
        for i, c in enumerate("AC" * 8):
            s = l + c + r
            f.write(f"@{i}\n{s}\n+\n{'I' * len(s)}\n")
    run(
        "wrapper",
        *py[:1],
        str(root / "run.py"),
        "--bits",
        "16",
        "--out",
        "cli",
        "--sample",
        "snp",
    )
    assert len(Path("cli/results.tsv").read_text().splitlines()) == 1
    print(
        "PASS: five quartets, reverse complements, pair counting, thresholds and controls"
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        test()
