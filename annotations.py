"""Read reported evidence only. No predictions, clinical inferences or imputation."""

import json
import re
from urllib.parse import unquote

IMPACTS = {"HIGH", "MODERATE", "LOW", "MODIFIER"}
SIG = {
    "pathogenic": "Pathogenic",
    "likely pathogenic": "Likely pathogenic",
    "pathogenic/likely pathogenic": "Pathogenic/Likely pathogenic",
    "benign": "Benign",
    "likely benign": "Likely benign",
    "benign/likely benign": "Benign/Likely benign",
    "uncertain significance": "Uncertain significance",
    "conflicting classifications of pathogenicity": "Conflicting",
    "conflicting interpretations of pathogenicity": "Conflicting",
}


def display(val):
    return unquote(val).replace("_", " ").strip() if val and val != "." else ""


def clinical(value):
    raw = display(value("CLNSIG") or value("CLINVAR_CLNSIG"))
    # Compare full aggregate labels only. CLNSIGCONF can mention pathogenic
    # submissions even when the aggregate is conflicting.
    keys = []
    for part in raw.split("|"):
        key = SIG.get(part.strip().lower())
        if key:
            keys.append(key)
    if "Conflicting" in keys or len(set(keys)) > 1:
        category = "Conflicting" if "Conflicting" in keys else "Mixed"
    else:
        category = keys[0] if keys else ""
    return raw, category, display(value("CLNREVSTAT")), display(value("CLNDN"))


GNOMAD = re.compile(
    r"(?:gnomad(?:[eg]|_?exomes?|_?genomes?)?(?:_?v?\d+(?:\.\d+)*)?_af"
    r"|af_gnomad(?:[eg]|_?exomes?|_?genomes?)?)",
    re.IGNORECASE,
)


def number(text):
    text = (text or "").strip()
    return (
        float(text)
        if re.fullmatch(r"\d{1,9}(\.\d+)?(e-?\d{1,3})?", text, re.IGNORECASE)
        else None
    )


def population(info, value, reported):
    """Highest overall gnomAD frequency given, so exomes and genomes must both be low."""
    texts = [value(k) for k in info if GNOMAD.fullmatch(k)] + reported
    found = [number(part) for text in texts for part in re.split("[&,]", text)]
    return max((n for n in found if n is not None and n <= 1), default=None)


def quality(info, sample, idx, alts, single):
    """Depth, genotype quality and allele fraction of one ALT in the chosen sample."""

    def counts(key):
        found = [number(x) for x in sample.get(key, "").split(",")]
        return None if None in found else found

    depth = number(sample.get("DP"))
    fraction = None
    # INFO/AF is a cohort or population value in many callers. Never use it here.
    for key in ("AF", "VAF"):
        found = counts(key)
        if fraction is None and found and len(found) == alts and found[idx - 1] <= 1:
            fraction = found[idx - 1]
    split = counts("AD")
    if split and len(split) != alts + 1:
        split = None
    if not split and alts == 1 and counts("DR") and counts("DV"):
        split = [counts("DR")[0], counts("DV")[0]]
    if split:
        if fraction is None and sum(split):
            fraction = split[idx] / sum(split)
        if depth is None:
            depth = sum(split)
    if depth is None and single:
        depth = number(info.get("DP"))
    return (
        None if depth is None else int(depth),
        number(sample.get("GQ")),
        None if fraction is None else round(fraction, 4),
    )


def origin(chrom, child, father, mother, idx):
    """Which parent transmitted this ALT, from complete genotypes only."""
    allele = str(idx)
    chrom = chrom.upper()
    alternate_only = len(set(child)) == 1
    if chrom == "Y":
        if "." in father:
            return "unknown"
        return "paternal" if allele in father else "de novo"
    if chrom in ("M", "MT"):
        if "." in mother:
            return "unknown"
        if allele in mother:
            return "maternal"
        return "inconsistent" if allele in father else "de novo"
    if "." in father or "." in mother:
        return "unknown"
    dad, mum = allele in father, allele in mother
    if not dad and not mum:
        return "de novo"
    if chrom == "X" and alternate_only:
        # A male can be called haploid or homozygous. His X is maternal.
        return "ambiguous" if dad and mum else "maternal" if mum else "inconsistent"
    ways = {
        (f == allele, m == allele)
        for f in father
        for m in mother
        if sorted((f, m)) == sorted(child)
    }
    if ways == {(True, False)}:
        return "paternal"
    if ways == {(False, True)}:
        return "maternal"
    if ways == {(True, True)}:
        return "biparental"
    if ways:
        return "ambiguous"
    if alternate_only or (dad and mum):
        return "inconsistent"
    # The other allele of a two-ALT genotype can be new while this one is inherited.
    return "paternal" if dad else "maternal"


def effects(info, csq, alt, idx, multi):
    for tag in ("ANN", "CSQ"):
        if tag not in info:
            continue
        for entry in info[tag].split(","):
            parts = entry.split("|")
            frequencies = []

            def get(col, parts=parts):
                return parts[col] if col is not None and col < len(parts) else ""

            if tag == "ANN":
                if get(0) != alt:
                    continue
                gene, impact, effect, transcript, c, p = map(get, (3, 2, 1, 6, 9, 10))
            else:

                def field(name):
                    return get(csq.get(name))

                num = field("ALLELE_NUM")
                if num and num.isdigit():
                    if int(num) != idx:
                        continue
                elif field("Allele") != alt and (multi or not field("Allele")):
                    continue
                gene, impact, effect, transcript, c, p = map(
                    field,
                    ("SYMBOL", "IMPACT", "Consequence", "Feature", "HGVSc", "HGVSp"),
                )
                frequencies = [get(i) for k, i in csq.items() if GNOMAD.fullmatch(k)]
            yield (
                gene.upper(),
                [
                    tag,
                    impact.upper() if impact.upper() in IMPACTS else "",
                    effect,
                    transcript,
                    unquote(c),
                    unquote(p),
                ],
                frequencies,
            )


def repeats(info, sample, alt, idx, alleles):
    """Retain the raw caller fields. Treat repeat counts and bp separately."""
    symbolic = re.fullmatch(r"<STR(\d*)>", alt)
    trf = info.get("TRFrepeat", "")
    if trf and (len(trf) > 6 or info.get("TRFperiod", str(len(trf))) != str(len(trf))):
        trf = ""
    motifs = info.get("MOTIFS") or info.get("RU") or trf
    explicit = bool(symbolic or info.get("SVTYPE") == "STR")
    if not (explicit or motifs or "REPCN" in sample or "TRID" in info):
        return None
    motif_list = [m for m in motifs.upper().split(",") if re.fullmatch("[ACGTN]+", m)]
    if not explicit and motif_list and min(map(len, motif_list)) > 6:
        return None
    raw = {
        k: info[k]
        for k in (
            "TRID",
            "REPID",
            "VARID",
            "RU",
            "MOTIFS",
            "TRFrepeat",
            "TRFcopies",
            "TRFdiff",
            "TRFperiod",
            "RPA",
            "REF",
        )
        if k in info
    }
    raw.update(
        {k: sample[k] for k in ("REPCN", "REPCI", "MC", "AL", "ALLR") if k in sample}
    )
    number = None
    label = ""
    # REPCN and MC are ordered like GT, not like ALT. Never sum multi-motif MC.
    for key in ("REPCN", "MC"):
        if key not in sample:
            continue
        vals = re.split("[/|,]", sample[key])
        if len(vals) == len(alleles) and str(idx) in alleles:
            val = vals[alleles.index(str(idx))]
            if len(motif_list) <= 1 and re.fullmatch(r"\d+(?:\.\d+)?", val):
                number = float(val)
                label = val + " repeats"
            elif val not in ("", "."):
                label = key + " " + val
        break
    if number is None and symbolic and symbolic[1]:
        number = float(symbolic[1])
        label = symbolic[1] + " repeats"
    if not label and "RPA" in info and len(motif_list) == 1:
        vals = info["RPA"].split(",")
        if idx < len(vals) and vals[idx].isdigit():
            number = float(vals[idx])
            label = vals[idx] + " repeats"
    if not label and trf and re.fullmatch(r"\d+(?:\.\d+)?", info.get("TRFcopies", "")):
        number = float(info["TRFcopies"])
        label = "TRF " + info["TRFcopies"] + " copies"
    if not label and "AL" in sample:
        label = sample["AL"] + " bp (GT)"
    return ",".join(motif_list), number, label, json.dumps(raw, ensure_ascii=False)
