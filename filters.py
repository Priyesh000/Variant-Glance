"""Allowlisted predicates for existing annotations. Never interpret missing values."""

import re

CATEGORIES = {
    "pathogenic": ["Pathogenic"],
    "likely pathogenic": ["Likely pathogenic"],
    "p/lp": ["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"],
    "benign": ["Benign"],
    "likely benign": ["Likely benign"],
    "b/lb": ["Benign", "Likely benign", "Benign/Likely benign"],
    "vus": ["Uncertain significance"],
    "uncertain significance": ["Uncertain significance"],
    "conflicting": ["Conflicting"],
}
CONSEQUENCES = {
    "missense": ["missense_variant"],
    "frameshift": ["frameshift_variant"],
    "synonymous": ["synonymous_variant"],
    "stop gained": ["stop_gained"],
    "splice donor": ["splice_donor_variant"],
    "splice acceptor": ["splice_acceptor_variant"],
    "splice site": ["splice_donor_variant", "splice_acceptor_variant"],
    "intronic": ["intron_variant"],
    "inframe deletion": ["inframe_deletion"],
    "inframe insertion": ["inframe_insertion"],
}
SMALL_DEL = "(kind='INDEL' AND length(ref)>length(alt) AND (starts_with(ref,alt) OR ends_with(ref,alt)))"
ANY_DEL = f"(kind='DEL' OR {SMALL_DEL})"
SV = "kind NOT IN ('SNV','INDEL','MNV','STR')"


OPS = {
    "more than": ">",
    "greater than": ">",
    "over": ">",
    "above": ">",
    "at least": ">=",
    "≥": ">=",
    "at most": "<=",
    "up to": "<=",
    "≤": "<=",
    "less than": "<",
    "lower than": "<",
    "under": "<",
    "below": "<",
}
OP = "(" + "|".join([*OPS, ">=", "<=", ">", "<", "="]) + ")"
DEPTH = "(?:read )?(?:depth|coverage)"
MEASURES = {
    "parent_dp": rf"parent(?:s|al)? (?:{DEPTH}|dp)",
    "dp": rf"(?:{DEPTH}|dp)",
    "gq": "(?:genotype quality|gq)",
    "vaf": "(?:(?:variant )?allele (?:fraction|balance)|variant allele frequency|vaf)",
    "popaf": "(?:gnomad(?: af| (?:allele )?frequency)?|(?:population )?(?:allele )?frequency)",
}
MEASURE_LABELS = {
    "parent_dp": "Depth in both parents",
    "dp": "Depth",
    "gq": "GQ",
    "vaf": "Allele fraction",
    "popaf": "gnomAD AF",
}
ORIGINS = {
    "de novo": r"de[- ]?novo",
    "biparental": r"(?:biparental|(?:inherited )?from both parents)",
    "paternal": r"(?:paternal(?:ly)?(?: inherited)?|(?:inherited )?from (?:the |their )?(?:father|dad))",
    "maternal": r"(?:maternal(?:ly)?(?: inherited)?|(?:inherited )?from (?:the |their )?(?:mother|mum|mom))",
    "inconsistent": r"mendelian (?:errors?|violations?|inconsistenc(?:y|ies))",
}


def measure_terms(s):
    """Numeric and inheritance terms. Runs before words like depth are rejected."""
    found = []

    def measure(key, op, value, percent=None):
        value = float(value)
        if key in ("vaf", "popaf"):
            value = value / 100 if percent else value
            if value > 1:
                raise ValueError("Give a fraction from 0 to 1, or a percentage.")
            if key == "popaf" and not op:
                raise ValueError("Specify gnomAD under or over a frequency.")
        elif percent:
            raise ValueError("Depth and GQ are not percentages.")
        found.append((key, (OPS.get(op, op) or ">=", value)))
        return " "

    s = re.sub(
        r"\b(?:absent from|not in|missing from) gnomad\b",
        lambda m: found.append(("absent", True)) or " ",
        s,
    )
    for key, words in MEASURES.items():
        s = re.sub(
            rf"\b{words}\s*(?:is |of )?{OP}?\s*(\d*\.?\d+)(?:\s*(%)|x\b|(?![\w.]))",
            lambda m, key=key: measure(key, *m.groups()),
            s,
        )
    s = re.sub(
        rf"{OP}\s*(\d+)(?:x(?: {DEPTH})?| {DEPTH}| reads)\b",
        lambda m: measure("dp", *m.groups()),
        s,
    )
    s = re.sub(r"\brare\b", lambda m: measure("popaf", "<", 0.01), s)
    for name, words in ORIGINS.items():
        s = re.sub(
            rf"\b{words}\b",
            lambda m, name=name: found.append(("origin", name)) or " ",
            s,
        )
    return " ".join(s.split()), found


def extra_terms(s, filters, add):
    s = re.sub(r"\bclin var\b", "clinvar", s)
    s = re.sub(
        r"\b(?:pathogenic\s*(?:or|/|and)\s*likely[ _-]pathogenic|likely[ _-]pathogenic or pathogenic|p\s*/\s*lp)\b",
        "p/lp",
        s,
    )
    s = re.sub(r"\bbenign\s*(?:or|/|and)\s*likely[ _-]benign\b", "b/lb", s)
    s = re.sub(r"\blikely[_-](pathogenic|benign)\b", r"likely \1", s)
    s = s.replace("conflicting classifications of pathogenicity", "conflicting")
    s = s.replace("conflicting interpretations of pathogenicity", "conflicting")

    def category(m):
        add("significance", m[0])
        return " "

    s = re.sub(
        r"\b(?:" + "|".join(sorted(CATEGORIES, key=len, reverse=True)) + r")\b",
        category,
        s,
    )
    if "significance" in filters or re.search(
        r"\b(?:clnsig|clinical significance|clinvar (?:significance|classifications?))\b",
        s,
    ):
        if "significance" not in filters:
            add("classified", True)
        s = re.sub(
            r"\b(?:clnsig|clinical significance|classifications?|classified as|labeled as|labelled as)\b",
            " ",
            s,
        )
        if not re.search(r"\b(?:links?|ids?)\b", s):
            s = re.sub(r"\bclinvar\b", " ", s)
    s = re.sub(r"\bclinvar ids?\b", "clinvar", s)
    # A second call anywhere in the same gene is different from a variant type filter.
    if (
        re.search(r"\bgenes\b", s)
        and re.search(
            r"\b(?:and|also)\s+(?:(?:that|have|has|with|a|an|also|contain)\s+)*deletions?\b",
            s,
        )
        and (
            "significance" in filters
            or "impact" in filters
            or re.search(r"\b(?:high|moderate|low|modifier)\b", s)
        )
    ):
        add("gene_del", True)
        s = re.sub(r"\bdeletions?\b", " ", s)
    s = re.sub(
        r"\b(?:short tandem repeats?|tandem repeats?|microsatellites?)\b", "str", s
    )
    s = re.sub(r"\bstructural variants?\b", "sv", s)
    s = re.sub(r"\b(?:svs? (?:and|or) strs?|strs? (?:or|and) svs?)\b", "svstr", s)
    if re.search(r"\b(?:strs?|repeats?|motifs?)\b", s) or filters.get("str"):
        if "svstr" not in s:
            add("str", True)
        if re.search(r"\bexpansions?\b", s):
            raise ValueError(
                "Expansion status is unavailable. Use a reported repeat count or motif."
            )

        def motif(m):
            add("motif", m[1].upper())
            return " "

        s = re.sub(
            r"\b(?:motif\s+)?([acgt]{2,6})\b(?=\s+(?:repeats?|motifs?|strs?)\b|$)",
            motif,
            s,
        )
        s = re.sub(r"\bmotif\s+([acgt]{1,6})\b", motif, s)

        def threshold(m):
            op = {
                "more than": ">",
                "over": ">",
                "above": ">",
                "at least": ">=",
                "at most": "<=",
                "less than": "<",
                "under": "<",
                "below": "<",
            }.get(m[1], m[1])
            add("repeat_count", (op, int(m[2])))
            return " "

        s = re.sub(
            r"(more than|over|above|at least|at most|less than|under|below|>=|<=|>|<|=)\s*(\d{1,7})\s*(?:copies|repeats?|units?)?\b",
            threshold,
            s,
        )
        s = re.sub(r"\b(?:strs?|repeats?|units?|motifs?|copies|count)\b", " ", s)
    if re.search(r"\bsvstr\b", s):
        add("both_kinds", True)
        s = s.replace("svstr", " ")
    s = re.sub(
        r"\b(?:ann|csq)[:=] *(?=high|moderate|low|modifier)",
        lambda m: m[0][:3] + " ",
        s,
    )
    s = (
        s.replace("in-frame", "inframe")
        .replace("nonsense", "stop gained")
        .replace("stop_gained", "stop gained")
    )

    def consequence(m):
        add("consequence", m[0])
        return " "

    s = re.sub(r"\b(?:" + "|".join(CONSEQUENCES) + r")\b", consequence, s)
    s = re.sub(r"\b(?:structural|sv) deletions?\b", "del", s)
    s = re.sub(r"\bsmall deletions?\b", "smalldel", s)
    if re.search(r"\b(?:ann|csq|impact|impacts|high|moderate|low|modifier)\b", s):
        s = re.sub(r"[- ]impacts?\b", " ", s)
        for term in ("ann", "csq"):
            if re.search(r"\b" + term + r"\b", s):
                add("annotation", term.upper())
        s = re.sub(r"\b(?:ann|csq|impact|impacts|classification|predicted)\b", " ", s)
        match = re.search(
            r"\b(?:high|moderate|low|modifier)(?:\s*(?:or|/)\s*(?:high|moderate|low|modifier))*\b",
            s,
        )
        if match:
            add(
                "impact",
                sorted(
                    set(
                        re.findall(
                            r"high|moderate|low|modifier",
                            match[0].upper(),
                            re.IGNORECASE,
                        )
                    )
                ),
            )
            s = s[: match.start()] + " " + s[match.end() :]
        elif not filters.get("annotation"):
            add("has_impact", True)
    return " ".join(s.split())


def available(f, meta):
    for key, metric, label in (
        ("significance", "classified", "ClinVar significance (CLNSIG)"),
        ("classified", "classified", "ClinVar significance (CLNSIG)"),
        ("impact", "impacts", "Transcript impact (ANN or CSQ)"),
        ("has_impact", "impacts", "Transcript impact (ANN or CSQ)"),
        ("annotation", f.get("annotation", "").lower(), f.get("annotation")),
        ("consequence", "consequences", "Transcript consequences"),
        ("motif", "motifs", "Repeat motifs"),
        ("repeat_count", "counted", "Comparable repeat counts"),
        ("dp", "depths", "Read depth (DP)"),
        ("gq", "qualities", "Genotype quality (GQ)"),
        ("vaf", "fractions", "Allele fraction (AF, VAF or AD)"),
        ("popaf", "frequencies", "gnomAD frequency"),
        ("absent", "frequencies", "gnomAD frequency"),
        ("origin", "trio", "Inheritance (father and mother samples)"),
        ("parent_dp", "trio", "Parent depth (father and mother samples)"),
    ):
        if key in f and not meta.get(metric):
            help_text = (
                " Reimport the original file to index annotations."
                if meta["schema"] < 4
                else ""
            )
            raise ValueError(f"{label} unavailable in this dataset." + help_text)
    if f.get("both_kinds") and ("type" in f or "str" in f):
        raise ValueError("Use SVs and STRs together or select one type.")
    if (f.get("str") or f.get("both_kinds")) and meta.get("schema") == 1:
        raise ValueError("Reimport this VCF to index STRs.")
    if f.get("str") and not meta.get("strs"):
        raise ValueError(
            "No STR annotations indexed. Import a repeat VCF or select the tandem repeat demo."
        )


def predicates(f, where, args, labels):
    if f.get("significance"):
        key = f["significance"]
        where.append("category IN (SELECT unnest(?))")
        args.append(CATEGORIES[key])
        labels.append(
            "ClinVar · "
            + (
                "Pathogenic or likely pathogenic"
                if key == "p/lp"
                else "Benign or likely benign"
                if key == "b/lb"
                else CATEGORIES[key][0]
            )
        )
    if f.get("classified"):
        where.append("clnsig IS NOT NULL")
        labels.append("CLNSIG present")
    if f.get("gene_del"):
        where.append(
            f"gene IN (SELECT gene FROM calls WHERE {ANY_DEL} AND gene IS NOT NULL)"
        )
        labels.append("Same gene also has a deletion")
    if f.get("both_kinds"):
        where.append(f"({SV} OR repeat_data IS NOT NULL)")
        labels.append("SVs + STRs")
    if f.get("str"):
        where.append("repeat_data IS NOT NULL")
        labels.append("STR")
    if f.get("motif"):
        where.append("list_contains(string_split(motif,','),?)")
        args.append(f["motif"])
        labels.append("Motif " + f["motif"])
    if f.get("repeat_count"):
        op, n = f["repeat_count"]
        if op not in {">=", "<=", ">", "<", "="}:
            raise ValueError("Unsupported comparison.")
        where.append("copies " + op + " ?")
        args.append(n)
        labels.append(f"Copies {op} {n}")
    for key, name in MEASURE_LABELS.items():
        if key not in f:
            continue
        op, n = f[key]
        if op not in {">=", "<=", ">", "<", "="}:
            raise ValueError("Unsupported comparison.")
        # A call missing from gnomAD is at least as rare as any threshold.
        rare = key == "popaf" and op in ("<", "<=")
        where.append(f"({key} {op} ?{' OR popaf IS NULL' if rare else ''})")
        args.append(n)
        shown = f"{n * 100:g}%" if key in ("vaf", "popaf") else f"{n:g}"
        labels.append(f"{name} {op} {shown}" + (" or absent" if rare else ""))
    if f.get("absent"):
        where.append("popaf IS NULL")
        labels.append("Absent from gnomAD")
    if f.get("origin"):
        where.append("origin = ?")
        args.append(f["origin"])
        labels.append(
            "Mendelian error"
            if f["origin"] == "inconsistent"
            else f["origin"].capitalize()
        )
    # All constraints on effect, impact and source must hold on a single transcript.
    tests = []
    if f.get("annotation"):
        tests.append("json_extract_string(e,'$[0]')=?")
        labels.append(f["annotation"])
        args.append(f["annotation"])
    if f.get("impact"):
        tests.append("list_contains(?,json_extract_string(e,'$[1]'))")
        args.append(f["impact"])
        labels.append("Impact · " + " or ".join(f["impact"]))
    if f.get("has_impact"):
        tests.append("json_extract_string(e,'$[1]')<>''")
        labels.append("Impact present")
    if f.get("consequence"):
        tests.append("list_has_any(string_split(json_extract_string(e,'$[2]'),'&'),?)")
        args.append(CONSEQUENCES[f["consequence"]])
        labels.append(f["consequence"].capitalize())
    if tests:
        where.append(
            # A subquery here holds every annotation in memory at genome scale.
            "len(list_filter(json_extract(effects,'$[*]'), lambda e: "
            + " AND ".join(tests)
            + "))>0"
        )
