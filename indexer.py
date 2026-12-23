"""One immutable dataset per sample, with one row per ALT/gene association."""

import bisect
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
from collections import defaultdict
from functools import lru_cache
from itertools import islice
from pathlib import Path

import duckdb
import pysam

from annotations import clinical, effects, origin, population, quality, repeats

VERSION = 4
METRICS = {
    "dp": "INTEGER",
    "gq": "DOUBLE",
    "vaf": "DOUBLE",
    "popaf": "DOUBLE",
    "father": "VARCHAR",
    "mother": "VARCHAR",
    "parent_dp": "INTEGER",
    "origin": "VARCHAR",
}
PHASE = {"file_no": "INTEGER", "phase_set": "VARCHAR"}
EXTRA = {
    "clnsig": "VARCHAR",
    "category": "VARCHAR",
    "review": "VARCHAR",
    "conditions": "VARCHAR",
    "effects": "VARCHAR",
    "motif": "VARCHAR",
    "copies": "DOUBLE",
    "repeat_label": "VARCHAR",
    "repeat_data": "VARCHAR",
}
# Counts of calls carrying each value, in the order quality() and population() give.
MEASURED = ("depths", "qualities", "fractions", "frequencies")
BUILDS = {"GRCh37": "hg19", "GRCh38": "hg38"}
COLUMNS = {
    "call_id": "BIGINT",
    "gene": "VARCHAR",
    "mapping": "VARCHAR",
    "chrom": "VARCHAR",
    "pos": "BIGINT",
    "stop": "BIGINT",
    "kind": "VARCHAR",
    "ref": "VARCHAR",
    "alt": "VARCHAR",
    "gt": "VARCHAR",
    "zyg": "VARCHAR",
    "status": "VARCHAR",
    "clin": "VARCHAR",
    "source": "VARCHAR",
    "record": "VARCHAR",
    "allele": "INTEGER",
    "size": "BIGINT",
    **EXTRA,
    **PHASE,
    **METRICS,
}
SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,79}")
PRIMARY = re.compile(r"(?:[1-9]|1[0-9]|2[0-2]|X|Y)")
# Far above a heavily annotated record, low enough to stop a decompression bomb.
MAX_LINE = 64 * 1024 * 1024
RESERVE = 1024**3


def room(path, need=0):
    if shutil.disk_usage(path).free < need + RESERVE:
        raise ValueError("Not enough free disk space for this import.")


def silent(stage, fraction=None):
    pass


def lines(f):
    while line := f.readline(MAX_LINE + 1):
        if len(line) > MAX_LINE:
            raise ValueError("VCF line exceeds 64 million characters.")
        yield line


def database():
    return duckdb.connect(config={"threads": 3, "memory_limit": "1GB"})


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def chromosome(c):
    return re.sub("^chr", "", c, flags=re.IGNORECASE)


@lru_cache(maxsize=2)
def intervals(build):
    table = defaultdict(list)
    with open(f"assets/{build}.bed") as f:
        for line in f:
            c, a, b, g = line.rstrip().split("\t")
            table[c].append((int(a) + 1, int(b), g.upper()))
    result = {}
    for c, rows in table.items():
        # Prefix maximum end lets nested gene spans survive the backwards scan.
        bounds = []
        for start, end, _ in rows:
            bounds.append(max(end, bounds[-1] if bounds else 0))
        result[c] = (rows, bounds)
    return result


def overlap(build, c, p, end):
    rows, bounds = intervals(build).get(c, ([], []))
    j = bisect.bisect_left(bounds, p)
    while j < len(rows) and rows[j][0] <= end:
        if rows[j][1] >= p:
            yield rows[j][2]
        j += 1


def classify(ref, alt, tag):
    if "[" in alt or "]" in alt or alt.startswith(".") or alt.endswith("."):
        return "BND"
    if alt.startswith("<"):
        tag = alt[1:-1].split(":")[0]
    if tag and tag != ".":
        return tag if tag in ("DEL", "DUP", "INV", "INS", "CNV", "BND", "TRA") else "SV"
    if len(ref) == len(alt):
        return "SNV" if len(ref) == 1 else "MNV"
    if abs(len(ref) - len(alt)) >= 50:
        return "DEL" if len(ref) > len(alt) else "INS"
    return "INDEL"


def parse(path, source, reference, meta, writer, folder, report=silent):
    build, sizes = reference["build"], reference["lengths"]
    with path.open("rb") as raw:
        zipped = raw.read(2) == b"\x1f\x8b"
    sample_idx = None
    parents = ()
    fields = None
    clinvar = False
    numbers = {}
    csq = {}

    def value(key):
        vals = info.get(key, "").split(",")
        if numbers.get(key) == "R" and len(vals) == len(alts) + 1:
            return vals[idx]
        if len(alts) == 1:
            return info.get(key, "")
        if numbers.get(key) == "A" and len(vals) == len(alts):
            return vals[idx - 1]
        return ""

    total = path.stat().st_size or 1
    with (
        path.open("rb") as raw,
        io.TextIOWrapper(gzip.open(raw) if zipped else raw, encoding="utf-8") as f,
    ):
        for line_no, line in enumerate(lines(f), 1):
            if line_no % 5000 == 0:
                room(folder)
                report(f"Converting {source}", raw.tell() / total)
            if line.startswith("##"):
                if line.strip() == "##source=ClinVar":
                    clinvar = True
                if (
                    build
                    and line.startswith("##reference=")
                    and re.search(
                        "GRCh38|hg38" if build == "GRCh37" else "GRCh37|hg19|hs37",
                        line,
                        re.IGNORECASE,
                    )
                ):
                    raise ValueError(
                        "VCF reference disagrees with the selected assembly."
                    )
                contig = re.match(
                    r"##contig=<ID=([^,]+),length=(\d+)", line, re.IGNORECASE
                )
                if contig and sizes.get(chromosome(contig[1]), int(contig[2])) != int(
                    contig[2]
                ):
                    raise ValueError(
                        "VCF contig length disagrees with the selected assembly."
                    )
                m = re.match(r"##INFO=<ID=([^,]+),Number=([^,]+)", line)
                if m:
                    numbers[m[1]] = m[2]
                    if m[1] == "CSQ" and "Format: " in line:
                        csq = {
                            k: i
                            for i, k in enumerate(
                                line.split("Format: ")[1].strip('">\n ').split("|")
                            )
                        }
                continue
            if line.startswith("#CHROM"):
                if fields is not None:
                    raise ValueError("Unexpected second VCF header.")
                fields = line.rstrip("\r\n").split("\t")
                if (
                    fields[:8]
                    != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                    or len(fields) == 9
                ):
                    raise ValueError("Invalid VCF column header.")
                names = fields[9:]
                if len(set(names)) != len(names):
                    raise ValueError("Duplicate VCF sample names.")
                chosen = meta["sample"] or (names[0] if len(names) == 1 else None)
                if names and chosen not in names:
                    raise ValueError(
                        "Enter one exact VCF sample name. Available samples include "
                        + ", ".join(names[:15])
                    )
                if not names and chosen:
                    raise ValueError(
                        "A sites-only VCF cannot be mixed with a named sample."
                    )
                if names and meta.get("sites"):
                    raise ValueError("Use a separate import for sites-only records.")
                meta["sites"] = not names
                meta["sample"] = chosen
                sample_idx = 9 + names.index(chosen) if names else None
                if meta["parents"] and set(meta["parents"]) <= set(names):
                    if chosen in meta["parents"]:
                        raise ValueError("The sample cannot be its own parent.")
                    parents = [9 + names.index(p) for p in meta["parents"]]
                continue
            a = line.rstrip("\r\n").split("\t")
            if not fields or len(fields) != len(a) or len(a) < 8:
                raise ValueError(f"Invalid VCF header or row at line {line_no}.")
            c = chromosome(a[0])
            p = int(a[1])
            ref = a[3]
            alts = a[4].split(",")
            if not all(alts):
                raise ValueError("Empty ALT allele.")
            if p < 1 or not ref or not (c in sizes or SYMBOL.fullmatch(c)):
                raise ValueError(f"Invalid locus at line {line_no}.")
            if c in sizes:
                meta["placed"] = True
                if p > sizes[c]:
                    raise ValueError(
                        f"Position outside {meta['assembly']} at line {line_no}."
                    )
            meta["records"] += 1
            if a[6] != ".":
                meta["has_filter"] = True
            info = dict(x.split("=", 1) for x in a[7].split(";") if "=" in x)
            gt = zyg = ""
            sample = {}
            alleles = []
            if sample_idx is not None:
                sample = dict(zip(a[8].split(":"), a[sample_idx].split(":")))
                gt = sample.get("GT", ".")
                if not re.fullmatch(r"(?:\d+|\.)(?:[/|](?:\d+|\.))*", gt):
                    raise ValueError(f"Malformed GT on line {line_no}.")
                alleles = re.split(r"[/|]", gt)
                if "." in alleles:
                    meta["missing"] += 1
                    continue
                if max(map(int, alleles)) > len(alts):
                    raise ValueError("GT refers to a missing ALT.")
                zyg = (
                    "HET"
                    if len(set(alleles)) > 1
                    else ("HOM" if len(alleles) > 1 else "HAP")
                )
            family = [dict(zip(a[8].split(":"), a[i].split(":"))) for i in parents]
            parent_gt = [p.get("GT", ".") for p in family]
            parent_alleles = [re.split(r"[/|]", g) for g in parent_gt]
            parent_dp = [quality({}, p, 1, len(alts), False)[0] for p in family]
            for idx, alt in enumerate(alts, 1):
                if alt in (".", "*", "<NON_REF>", "<*>") or (
                    gt and str(idx) not in alleles
                ):
                    continue
                kind = classify(ref, alt, value("SVTYPE") or info.get("SVTYPE", ""))
                repeat = repeats(info, sample, alt, idx, alleles)
                if repeat:
                    # Keep the original sequence class for TRF overlap annotations.
                    if not info.get("TRFrepeat"):
                        kind = "STR"
                    meta["strs"] += 1
                    if repeat[1] is not None:
                        meta["counted"] += 1
                    if repeat[0]:
                        meta["motifs"] += 1
                size = (
                    abs(int(value("SVLEN")))
                    if re.fullmatch("-?\\d+", value("SVLEN"))
                    else None
                )
                end = p + len(ref) - 1
                if kind not in ("SNV", "MNV", "INDEL", "INS", "BND", "TRA"):
                    end = int(
                        (info.get("END") if kind == "STR" else value("END"))
                        or (p + size if size and kind == "DEL" else end)
                    )
                if end < p or (c in sizes and end > sizes[c]):
                    raise ValueError(f"Invalid END at line {line_no}.")
                if size is None and not alt.startswith("<") and kind != "BND":
                    size = abs(len(alt) - len(ref)) or len(ref)
                links = set()
                for key in ("CLNVID", "CLINVAR_VARIATION_ID", "CLINVAR_VCV", "VCV"):
                    for v in value(key).split(","):
                        if key in ("VCV", "CLINVAR_VCV") and not v.startswith("VCV"):
                            continue
                        if re.fullmatch(r"[1-9]\d{0,11}|VCV\d{9}(?:\.\d+)?", v):
                            links.add(v)
                if clinvar and len(alts) == 1 and re.fullmatch("[1-9][0-9]*", a[2]):
                    links.add(a[2])
                genes = defaultdict(set)
                for k in ("GENE", "GENEINFO", "SYMBOL", "Gene.refGene"):
                    for g in re.split("[,|&]", value(k)):
                        name = g.split(":")[0]
                        if SYMBOL.fullmatch(name):
                            genes[name.upper()].add(k)
                evidence = defaultdict(list)
                reported = []
                for name, annotation, found in effects(
                    info, csq, alt, idx, len(alts) > 1
                ):
                    reported += found
                    if SYMBOL.fullmatch(name):
                        genes[name].add(annotation[0])
                    else:
                        name = ""
                    evidence[name].append(annotation)
                    meta[annotation[0].lower()] = True
                significance = (
                    clinical(value)
                    if ("CLNSIG" in info or "CLINVAR_CLNSIG" in info)
                    else ("",) * 4
                )
                if significance[0]:
                    meta["classified"] += 1
                if evidence:
                    if any(item[1] for items in evidence.values() for item in items):
                        meta["impacts"] += 1
                    if any(item[2] for items in evidence.values() for item in items):
                        meta["consequences"] += 1
                if not genes and build:
                    for g in overlap(build, c, p, end):
                        genes[g].add("RefSeq span")
                if "" in evidence or not genes:
                    genes[""].add("Unmapped")
                measures = [
                    *quality(info, sample, idx, len(alts), len(fields) <= 10),
                    population(info, value, reported),
                ]
                for key, measure in zip(MEASURED, measures):
                    meta[key] += measure is not None
                if family:
                    source_parent = origin(c, alleles, *parent_alleles, idx)
                    meta["trio"] += source_parent != "unknown"
                    known = None not in parent_dp
                    measures += [
                        *parent_gt,
                        min(parent_dp) if known else None,
                        source_parent,
                    ]
                else:
                    measures += [""] * 4
                meta["calls"] += 1
                for g, src in genes.items():
                    width = writer.writerow(
                        [
                            meta["calls"],
                            g,
                            " + ".join(sorted(src)),
                            c,
                            p,
                            end,
                            kind,
                            ref,
                            alt,
                            gt,
                            zyg,
                            a[6],
                            ",".join(sorted(links)),
                            source,
                            a[2],
                            idx,
                            size,
                            *significance,
                            json.dumps(evidence[g], ensure_ascii=False)
                            if g in evidence
                            else "",
                            *(repeat or ("", None, "", "")),
                            len(meta["files"]),
                            sample.get("PS")
                            if "|" in gt and re.fullmatch(r"\d+", sample.get("PS", ""))
                            else "",
                            *measures,
                        ]
                    )
                    # Characters to UTF-8 bytes.
                    width *= 1 if line.isascii() else 4
                    meta["width"] = max(meta["width"], width)

    if fields is None:
        raise ValueError("Missing #CHROM header.")


@lru_cache(maxsize=2)
def lengths(build):
    return json.loads(Path("assets/lengths.json").read_text())[build]


def phase_tags(path, index=None):
    """Sample reads across the genome for haplotype (HP) and phase set (PS) tags."""
    seen = set()
    with open_reads(path, index) as b:
        stats = [s for s in b.get_index_statistics() if s.mapped]
        for entry in sorted(stats, key=lambda s: -s.mapped)[:30]:
            size = b.get_reference_length(entry.contig)
            for i in range(5):
                for read in islice(b.fetch(entry.contig, size * i // 5), 50):
                    seen.update(t for t in ("HP", "PS") if read.has_tag(t))
                if len(seen) == 2:
                    return sorted(seen)
    return sorted(seen)


def open_reads(path, index=None):
    index = str(index) if index else None
    return pysam.AlignmentFile(
        str(path), "rb", index_filename=index, require_index=True
    )


def check_bam(folder, meta, sizes, report=silent, linked=None):
    path = linked or folder / "reads.bam"
    if not path.exists():
        return
    with gzip.open(path, "rb") as stream:
        if stream.read(4) != b"BAM\x01":
            raise ValueError("Provide a coordinate-sorted BAM.")
    index = folder / "reads.bam.bai"
    if linked:
        beside = [Path(f"{linked}.bai"), linked.with_suffix(".bai")]
        index = next((p for p in beside if p.is_file()), index)
    if not index.exists():
        report("Indexing reads")
        pysam.index(str(path), str(index))
    if linked:
        stat = linked.stat()
        meta["linked"] = {
            "bam": str(linked),
            "bai": str(index) if index.parent != folder else None,
            "size": stat.st_size,
            "mtime": int(stat.st_mtime),
        }
    report("Checking reads")
    with open_reads(path, index) as b:
        samples = {r["SM"] for r in b.header.to_dict().get("RG", []) if "SM" in r}
        if samples and samples != {meta["sample"]}:
            raise ValueError(
                "BAM read-group sample must match the selected VCF sample."
            )
        contigs = {}
        for name, n in zip(b.references, b.lengths):
            c = chromosome(name)
            if c in sizes:
                if sizes[c] != n:
                    raise ValueError(
                        "BAM contig length disagrees with the selected assembly."
                    )
                contigs[c] = name
        if not contigs:
            raise ValueError("BAM has no contigs from the selected assembly.")
        meta.update(bam=True, contigs=contigs, verified_sample=bool(samples))
        # Exercise the actual BAI, including an alignment seek.
        for entry in b.get_index_statistics():
            if entry.mapped:
                if next(b.fetch(entry.contig), None) is None:
                    raise ValueError("BAM index does not match alignments.")
                break
    meta["tags"] = phase_tags(path, index)


def build_index(
    folder,
    files,
    label,
    assembly,
    sample,
    custom=None,
    report=silent,
    parents=(),
    linked=None,
):
    reference = custom or {"build": assembly, "lengths": lengths(assembly)}
    meta = {
        "name": label,
        "assembly": custom["name"] if custom else assembly,
        "build": reference["build"],
        "sample": sample or None,
        "schema": VERSION,
        "records": 0,
        "has_filter": False,
        "missing": 0,
        "calls": 0,
        "bam": False,
        "files": [],
        "contigs": {},
        "classified": 0,
        "impacts": 0,
        "consequences": 0,
        "strs": 0,
        "counted": 0,
        "motifs": 0,
        "width": 0,
        "trio": 0,
        "parents": list(parents),
        **dict.fromkeys(MEASURED, 0),
    }
    if custom:
        meta.update(reference=custom["id"], names=custom["names"])
    tmp = folder / "rows.csv"
    with tmp.open("w") as f:
        writer = csv.writer(f)
        for path, name in files:
            report(f"Converting {name}", 0)
            parse(path, name, reference, meta, writer, folder, report)
            report("Computing checksums")
            meta["files"].append({"name": name, "sha256": digest(path)})
    width = max(4_000_000, meta.pop("width") + 1000)
    if not meta["calls"]:
        raise ValueError(
            "No alternate calls for this sample. Check GT, sample and ALT fields."
        )
    if not meta.pop("placed", False) and custom:
        raise ValueError("VCF has no contigs from the selected reference.")
    if parents and not meta["trio"]:
        raise ValueError(
            "No genotypes for both parents. Use a joint VCF with all three samples."
        )
    check_bam(folder, meta, reference["lengths"], report, linked)
    report("Building the search index")
    parquet = folder / f"calls-v{VERSION}.parquet"
    with database() as db:
        db.execute("SET temp_directory = ?", [str(folder / "spill")])
        # DuckDB otherwise reserves 16 times the longest row as one buffer.
        columns = ",".join(f"'{k}':'{v}'" for k, v in COLUMNS.items())
        db.execute(
            f"""COPY (SELECT * FROM read_csv(?, columns={{{columns}}}, header=false,
                auto_detect=false, quote='"', escape='"', delim=',',
                max_line_size={width}, buffer_size={max(32_000_000, 2 * width)}))
                TO '{parquet}' (FORMAT parquet, COMPRESSION zstd)""",
            [str(tmp)],
        )
        genes, svs, clin = db.execute(
            """SELECT count(distinct gene),
            count(distinct call_id) FILTER (WHERE kind NOT IN ('SNV','MNV','INDEL','STR')),
            count(distinct call_id) FILTER (WHERE clin IS NOT NULL) FROM read_parquet(?)""",
            [str(parquet)],
        ).fetchone()
        if meta["bam"]:
            shared = db.execute(
                "SELECT count(*) FROM read_parquet(?) WHERE chrom IN (SELECT unnest(?))",
                [str(parquet), list(meta["contigs"])],
            ).fetchone()[0]
            if not shared:
                raise ValueError(
                    "BAM has no primary contigs in common with these calls."
                )
        meta.update(genes=genes, svs=svs, clin=clin)
    tmp.unlink()
    (folder / "meta.json").write_text(json.dumps(meta))
