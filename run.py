"""Run JoinQuartet on one discovery sample and optional independent samples."""

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--sample",
        action="append",
        nargs="+",
        required=True,
        help="one or more shards (FILE, R1,R2 or i:INTERLEAVED). Repeat for other samples",
    )
    p.add_argument(
        "--bits", type=int, required=True, choices=range(10, 37), metavar="10..36"
    )
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--hmm", type=Path, help="optional amino acid profile HMMs for hmmsearch"
    )
    a = p.parse_args()
    if a.threads < 1:
        p.error("threads must be positive")
    os.environ["OMP_NUM_THREADS"] = str(a.threads)
    seen = set()
    for sample in a.sample:
        for shard in sample:
            paths = [shard[2:]] if shard.startswith("i:") else shard.split(",")
            if len(paths) > 2 or any("," in path for path in paths):
                p.error("invalid shard " + shard)
            for fn in paths:
                path = Path(fn).resolve()
                if not path.is_file() or path in seen:
                    p.error("missing or duplicated input " + fn)
                seen.add(path)
    a.out.mkdir(parents=True, exist_ok=False)
    log = (a.out / "run.log").open("w")

    def run(dst, *args):
        cmd = [str(x) for x in args]
        print(shlex.join(cmd), file=log, flush=True)
        path = a.out / dst
        with path.with_suffix(".partial").open("w") as output:
            subprocess.run(cmd, check=True, stdout=output, stderr=log)
        path.with_suffix(".partial").rename(path)
        return path

    exe = ROOT / "jq4"
    py = (sys.executable, ROOT / "quartet.py")
    graph = run("graph.tsv", exe, "discover", a.bits, *a.sample[0])
    probes = run("probes.txt", *py, "emit", graph)
    if probes.stat().st_size:
        counts = [
            run(f"sample{i + 1}.counts", exe, "count", probes, *files)
            for i, files in enumerate(a.sample)
        ]
    else:
        counts = [probes] * len(a.sample)
    results = run("results.tsv", *py, "report", graph, *counts)
    if a.hmm:
        proteins = run("proteins.fa", *py, "translate", graph, results)
        dom = a.out / "hits.dom"
        if proteins.stat().st_size:
            run(
                "hmmer.txt",
                "hmmsearch",
                "--noali",
                "--cpu",
                a.threads,
                "--domtblout",
                dom,
                a.hmm,
                proteins,
            )
        else:
            dom.touch()
        run("domains.tsv", *py, "domains", dom)
    log.close()
    print(results)


if __name__ == "__main__":
    main()
