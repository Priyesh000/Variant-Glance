"""Run from the repository root after downloading the source files."""

import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pysam


def read_gzip(path):
    with gzip.open(path, "rt") as src:
        yield from src


genes = defaultdict(dict)
for build, assembly in [("hg38", "GRCh38"), ("hg19", "GRCh37")]:
    genes.clear()
    for line in read_gzip(f"work/{build}.gz"):
        a = line.split("\t")
        c, name = a[2][3:], a[12]
        if not re.fullmatch(r"([1-9]|1[0-9]|2[0-2]|X|Y)", c):
            continue
        lo, hi = int(a[4]), int(a[5])
        old = genes[c].get(name, (lo, hi))
        genes[c][name] = min(lo, old[0]), max(hi, old[1])
    with open(f"assets/{assembly}.bed", "w") as out:
        for c, spans in genes.items():
            for name, (lo, hi) in sorted(spans.items(), key=lambda x: x[1]):
                print(c, lo, hi, name, sep="\t", file=out)

small, clin = [
    pysam.TabixFile(
        encoding="utf-8", filename="work/" + n + ".gz", index="work/" + n + ".tbi"
    )
    for n in ("small", "clin")
]
sv = defaultdict(list)
for line in read_gzip("work/sv.gz"):
    if line.startswith("#"):
        continue
    a = line.strip().split("\t")
    if a[6] == "PASS" and len(a[4].split(",")) == 1:
        sv[a[0]].append(a)
names = [
    "BRCA1",
    "BRCA2",
    "TP53",
    "CFTR",
    "APOE",
    "LDLR",
    "ATM",
    "DMD",
    "FBN1",
    "TTN",
    "NF1",
    "MLH1",
    "MSH2",
    "PALB2",
    "CHEK2",
    "HBB",
    "EGFR",
    "KCNQ1",
    "SCN5A",
    "RYR1",
    "BRIP1",
    "PARK2",
    "SMN1",
    "RET",
    "MYH7",
    "APC",
    "TSC2",
    "BRAF",
    "DMD",
    "FANCA",
    "CYP2D6",
]
rows = {}
for c, spans in genes.items():
    if not c.isdigit():
        continue
    for name, (lo, hi) in spans.items():
        if name not in names:
            continue
        ids = {
            (a[1], a[3], a[4]): a[2]
            for a in (s.split("\t") for s in clin.fetch(c, lo, hi))
            if a[2].isdigit()
        }
        calls = defaultdict(list)
        for a in (s.split("\t") for s in small.fetch(c, lo, hi)):
            if a[6] != "PASS" or "," in a[4]:
                continue
            vid = ids.get((a[1], a[3], a[4]))
            kind = "indel" if len(a[3]) != len(a[4]) else "snv"
            gt = a[9].split(":")[0]
            calls[("clin" if vid else kind, gt.replace("|", "/"))].append(
                (a, "CLNVID=" + vid if vid else ".")
            )
        for a in sv[c]:
            if lo < int(a[1]) <= hi:
                info = ";".join(
                    i
                    for i in a[7].split(";")
                    if i.split("=")[0] in ("SVTYPE", "END", "SVLEN")
                )
                calls["sv"].append((a, info))
        print(name, {str(k): len(v) for k, v in calls.items()}, flush=True)
        for entries in calls.values():
            for a, info in entries[:2]:
                rows[int(c), int(a[1]), a[3], a[4]] = "\t".join(
                    a[:7] + [info, "GT", a[9].split(":")[0]]
                )
with open("demo/HG002.GRCh37.vcf", "w") as out:
    print(
        """##fileformat=VCFv4.2
##reference=GRCh37
##source=GIAB_HG002_v4.2.1_and_SV_v0.6_subset
##INFO=<ID=CLNVID,Number=A,Type=Integer,Description="ClinVar Variation ID exact allele match">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT HG002""".replace(
            "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT HG002",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
        ),
        file=out,
    )
    for k in sorted(rows):
        print(rows[k], file=out)
regions = []
for c, p, _, _ in sorted(rows):
    if regions and regions[-1][0] == c and regions[-1][2] + 3000 > p:
        regions[-1][2] = p + 450
    else:
        regions.append([c, p - 450, p + 450])
print(len(rows), "calls in", len(regions), "windows", flush=True)
b = pysam.AlignmentFile(sys.argv[1], index_filename="work/reads.bai")
with pysam.AlignmentFile("demo/HG002.bam", "wb", template=b) as out:
    for i, (c, start, end) in enumerate(regions):
        print(i, c, start, end, flush=True)
        for r in b.fetch(str(c), start, end):
            out.write(r)
pysam.index("demo/HG002.bam")


with open("assets/lengths.json", "w") as sizes:
    json.dump(
        {
            b: {
                c[3:]: int(n)
                for c, n in (
                    l.split()
                    for l in Path("work/" + g + ".sizes").read_text().splitlines()
                )
                if re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2]|X|Y)", c)
            }
            for b, g in [("GRCh37", "hg19"), ("GRCh38", "hg38")]
        },
        sizes,
    )
