#!/usr/bin/env bash
# Supply the two local NCBI SRA archives, a profile file, and a fresh work directory.
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "usage: bash benchmark.sh SRR10663364.sra SRR10663367.sra kinases.hmm NEW_DIR" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")" && pwd)
a=$(realpath "$1")
b=$(realpath "$2")
profiles=$(realpath "$3")
mkdir "$4"
cd "$4"
convert(){
    local file=$1 sample=$2 n i
    local -a jobs=()
    mkdir "$sample"
    vdb-validate "$file" >"$sample/validate.log" 2>&1
    sra-stat --quick -x "$file" >"$sample/run.xml"
    n=$(python3 -c 'import sys,xml.etree.ElementTree as et;print(int(et.parse(sys.argv[1]).getroot().attrib["spot_count"]))' "$sample/run.xml")
    test "$n" -gt 16
    for ((i=0;i<16;i++)); do
        (fastq-dump -Z --split-spot --skip-technical -N $((1+n*i/16)) -X $((n*(i+1)/16)) "$file" | gzip -1 >"$sample/$i.fq.gz") &
        jobs+=($!)
    done
    for i in "${jobs[@]}"; do wait "$i"; done
}
convert "$a" A
convert "$b" B
left=(A/*.fq.gz)
right=(B/*.fq.gz)
python3 "$root/run.py" --bits 33 --threads 16 --out result --hmm "$profiles" --sample "${left[@]/#/i:}" --sample "${right[@]/#/i:}"
python3 "$root/summary.py" result/results.tsv result/domains.tsv >summary.tsv
cat summary.tsv
