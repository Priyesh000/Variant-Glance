"""Rebuild the annotated public fixtures from pinned local resource snapshots."""

import os
import re
import subprocess
from collections import Counter
from pathlib import Path

import pysam

clin = pysam.TabixFile("work/clin.gz", index="work/clin.tbi", encoding="utf-8")
tr = pysam.TabixFile("work/tr.gz", index="work/tr.tbi", encoding="utf-8")


def regions(build):
    with open(f"assets/{build}.bed") as f:
        for line in f:
            c, start, end, gene = line.split()
            if gene in {
                "BRCA1",
                "BRCA2",
                "CFTR",
                "MSH2",
                "TP53",
                "FBN1",
                "HTT",
                "ATM",
                "NF1",
                "DMPK",
                "ATXN1",
                "FMR1",
                "FXN",
                "ATXN3",
                "APOE",
                "HBB",
                "TSC2",
                "TTN",
                "LDLR",
                "AR",
                "RET",
                "C9orf72",
                "DMD",
            }:
                yield c, int(start), int(end), gene


def info(a):
    return dict(x.split("=", 1) for x in a[7].split(";") if "=" in x)


def annotate(name, header, rows):
    # Feed only public example files to the local maintainer-side SnpEff installation.
    raw = Path("work") / (name + ".input.vcf")
    raw.write_text("\n".join(header + rows) + "\n")
    jar = Path(os.environ.get("SNPEFF_JAR", "work/eff/snpEff/snpEff.jar")).resolve()
    with open(f"demo/{name}.GRCh37.vcf", "w") as out:
        subprocess.run(
            [
                "java",
                "-Xmx5g",
                "-jar",
                str(jar),
                "ann",
                "-noStats",
                "-noLog",
                "-noDownload",
                "-no-upstream",
                "-no-downstream",
                "-no-intergenic",
                "GRCh37.75",
                str(raw.relative_to("work")),
            ],
            cwd="work",
            stdout=out,
            check=True,
        )


header = [
    x
    for x in clin.header
    if x.startswith(
        ("##INFO=<ID=CLNSIG,", "##INFO=<ID=CLNREVSTAT,", "##INFO=<ID=CLNDN,")
    )
]
src = Path("demo/HG002.GRCh37.vcf").read_text().splitlines()
hg = []
for row in src:
    if row.startswith("#"):
        continue
    a = row.split("\t")
    if "CLNVID=" in row:
        c, p, _, ref, alt = a[:5]
        match = next(
            r
            for r in (x.split("\t") for x in clin.fetch(c, int(p) - 1, int(p)))
            if r[1:5] == [p, info(a)["CLNVID"], ref, alt]
        )
        a[7] += ";" + ";".join(
            x
            for x in match[7].split(";")
            if x.split("=")[0] in ("CLNSIG", "CLNREVSTAT", "CLNDN")
        )
    hg.append("\t".join(a))
public = []
for c, start, end, gene in regions("GRCh37"):
    if gene not in {"BRCA1", "BRCA2", "MSH2", "CFTR", "TP53", "HBB"}:
        continue
    groups = set()
    for row in clin.fetch(c, start, end):
        a = row.split("\t")
        d = info(a)
        sig = d.get("CLNSIG")
        if sig not in {
            "Pathogenic",
            "Likely_pathogenic",
            "Pathogenic/Likely_pathogenic",
            "Uncertain_significance",
            "Conflicting_classifications_of_pathogenicity",
            "Benign",
            "Likely_benign",
        }:
            continue
        if not d.get("GENEINFO", "").startswith(gene + ":") or not re.fullmatch(
            "[ACGT]+", a[4]
        ):
            continue
        if not any(
            x in d.get("MC", "")
            for x in (
                "missense_variant",
                "synonymous_variant",
                "frameshift_variant",
                "nonsense",
                "stop_gained",
                "splice_acceptor_variant",
                "splice_donor_variant",
                "inframe_deletion",
            )
        ):
            continue
        if max(len(a[3]), len(a[4])) > 140:
            continue
        key = (
            sig,
            "del"
            if len(a[3]) > len(a[4])
            else "snv"
            if len(a[3]) == len(a[4]) == 1
            else "other",
        )
        if key in groups or key[1] == "other":
            continue
        groups.add(key)
        a[7] = ";".join(
            x
            for x in a[7].split(";")
            if x.split("=")[0] in ("CLNSIG", "CLNDN", "CLNREVSTAT", "GENEINFO")
        )
        public.append("\t".join(a))
print("ClinVar", len(public), flush=True)
repeats = []
for c, start, end, gene in regions("GRCh38"):
    motifs = set()
    for row in tr.fetch("chr" + c, start, end):
        a = row.split("\t")
        d = info(a)
        m = d.get("TRFrepeat", "")
        if (
            not 2 <= len(m) <= 6
            or m in motifs
            or d.get("TRFperiod") != str(len(m))
            or d.get("TRFdiff", "0") == "0"
        ):
            continue
        if (
            a[6] != "PASS"
            or ":PASS:" not in a[9]
            or "." in a[9].split(":")[0]
            or "," in a[4]
        ):
            continue
        if len(motifs) >= 3 and m != "CAG":
            continue
        motifs.add(m)
        repeats.append(row)
print(
    "Repeats",
    len(repeats),
    Counter(info(x.split("\t"))["TRFrepeat"] for x in repeats),
    flush=True,
)


def order(row):
    c, p = row.split("\t")[:2]
    return (int(c.replace("chr", "").replace("X", "23")), int(p))


Path("demo/Repeats.vcf").write_text(
    "\n".join([*tr.header, *sorted(set(repeats), key=order)]) + "\n"
)
annotate(
    "ClinicalExamples",
    [
        x
        for x in clin.header
        if x.startswith(
            (
                "##fileformat",
                "##fileDate",
                "##source=",
                "##reference=",
                "##INFO=<ID=GENEINFO,",
                "##ID=",
            )
        )
    ]
    + header
    + [clin.header[-1]],
    sorted(public, key=order),
)
annotate(
    "AnnotatedHG002",
    [x for x in src if x.startswith("##")]
    + header
    + [next(x for x in src if x.startswith("#CHROM"))],
    hg,
)
