"""Constrained local routing. No model text, identifiers or SQL reach the database."""

import json
import re
import tempfile
import threading
from functools import lru_cache

import numpy as np
import onnxruntime as ort
from tokenizers import Tokenizer

from filters import (
    ANY_DEL,
    MEASURE_LABELS,
    SMALL_DEL,
    available,
    extra_terms,
    measure_terms,
    predicates,
)
from indexer import EXTRA, METRICS, PHASE, PRIMARY, database, intervals
from pairs import COMPOUND, candidates, pair_terms

lock = threading.Lock()


@lru_cache(maxsize=1)
def load_model():
    opts = ort.SessionOptions()
    opts.intra_op_num_threads = 4
    opts.inter_op_num_threads = 1
    tok = Tokenizer.from_file("model/tokenizer.json")
    llm = ort.InferenceSession(
        "model/model_int8.onnx", sess_options=opts, providers=["CPUExecutionProvider"]
    )
    return tok, llm


def route(q):
    # Constrained next-token decoding. Choose a results projection, never a predicate.
    prompt = (
        "<|im_start|>system\nClassify the requested output. A = group matches by gene symbol. "
        "B = show individual variant records with positions. Answer only A or B.<|im_end|>\n"
        "<|im_start|>user\n" + q + "<|im_end|>\n<|im_start|>assistant\n"
    )
    return choose(prompt, {"A": "genes", "B": "variants"})


def choose(prompt, options):
    with lock:
        tok, model = load_model()
        ids = np.array([tok.encode(prompt).ids], dtype=np.int64)
        if ids.size > 256:
            raise ValueError("Use a shorter lookup.")
        inputs = {
            i.name: np.empty((1, 2, 0, 64), dtype=np.float32)
            for i in model.get_inputs()[3:]
        }
        inputs.update(
            input_ids=ids,
            attention_mask=np.ones_like(ids),
            position_ids=np.arange(ids.size)[None, :],
        )
        logits = model.run(["logits"], inputs)[0][0, -1]
        scores = {label: logits[tok.encode(label).ids[0]] for label in options}
        return options[max(scores, key=scores.get)]


# Model proposes one predicate for a bounded descriptive clause. Every remaining
# word still goes through the strict parser and a contradictory answer fails closed.
TERMS = {
    " heterozygous": "het",
    " homozygous": "hom",
    " deletion": "del",
    " duplication": "dup",
    " insertion": "ins",
    " substitution": "snv",
}
PHRASE = r"\b(?:where |when )?(?:(?:a |one |an? extra |extra |the |both |single )?(?:stretch|piece|segment|region|letter|base|bases|nucleotide|copy|copies|allele|alleles)(?: of dna)?|dna) (?:is |are |was |were )?(?:missing|lost|duplicated|repeated|added|inserted|substituted|changed|carry the change|carries the change)\b"


def interpret(m):
    clause = m[0]
    prompt = (
        "Genetics terminology. Translate a description into the correct term.\n"
        "One allele carries a variant -> heterozygous\n"
        "A stretch of DNA is lost -> deletion\n"
        "A nucleotide is substituted -> substitution\n"
        "A DNA region is repeated -> duplication\n"
        "New DNA is inserted -> insertion\n"
        "Both alleles carry the variant -> homozygous\n" + clause + " ->"
    )
    label = choose(prompt, TERMS)
    anchors = {
        "het": r"one (copy|allele) (?:is changed|carries the change)",
        "hom": r"both (copies|alleles) (?:are changed|carry the change)",
        "del": r"(?:stretch|piece|segment|region|dna) (?:of dna )?(?:(?:is|was) )?(?:missing|lost)",
        "dup": r"(?:stretch|piece|segment|region|dna) (?:of dna )?(?:(?:is|was) )?(?:duplicated|repeated)",
        "ins": r"(?:bases|dna|segment) (?:of dna )?(?:(?:are|were|was|is) )?(?:added|inserted)",
        "snv": r"(?:base|letter|nucleotide) (?:is |was )?(?:substituted|changed)",
    }
    if not re.search(anchors[label], clause):
        raise ValueError(
            "Ambiguous wording. Specify HET, HOM, DEL, DUP, INS or SNV explicitly."
        )
    return label


KINDS = {
    "snv": "SNV",
    "snp": "SNV",
    "mnv": "MNV",
    "indel": "INDEL",
    "sv": "SV",
    "deletion": "Deletion",
    "smalldel": "Small deletion",
    "del": "DEL",
    "insertion": "INS",
    "ins": "INS",
    "duplication": "DUP",
    "dup": "DUP",
    "inversion": "INV",
    "inv": "INV",
    "cnv": "CNV",
    "breakend": "BND",
    "bnd": "BND",
    "translocation": "TRA",
}
WORDS = {
    "show",
    "an",
    "it",
    "finds",
    "identify",
    "list",
    "bring",
    "up",
    "get",
    "give",
    "me",
    "find",
    "pull",
    "look",
    "for",
    "tell",
    "display",
    "there",
    "are",
    "is",
    "what",
    "about",
    "which",
    "how",
    "many",
    "do",
    "we",
    "have",
    "has",
    "can",
    "could",
    "would",
    "you",
    "i",
    "want",
    "see",
    "please",
    "then",
    "showing",
    "where",
    "carry",
    "carrying",
    "reported",
    "as",
    "labelled",
    "labeled",
    "classified",
    "found",
    "marked",
    "a",
    "the",
    "any",
    "my",
    "all",
    "of",
    "with",
    "containing",
    "contain",
    "contains",
    "include",
    "includes",
    "including",
    "that",
    "having",
    "on",
    "chromosome",
    "in",
    "at",
    "from",
    "to",
    "affecting",
    "overlapping",
    "across",
    "this",
    "sample",
    "dataset",
    "data",
    "called",
    "matching",
    "returns",
    "return",
    "gene",
    "genes",
    "calls",
    "call",
    "variants",
    "variant",
    "records",
    "sites",
    "positions",
    "changes",
    "results",
    "ones",
    "those",
    "these",
    "them",
    "only",
    "just",
    "now",
    "keep",
    "narrow",
    "down",
    "filter",
    "by",
    "also",
    "annotated",
    "annotations",
    "annotation",
    "entries",
    "links",
    "linked",
    "both",
    "plus",
}
UNSUPPORTED = {
    "phase": "Phase evidence",
    "phased": "Phase evidence",
    "unphased": "Phase evidence",
    "rna": "RNA evidence",
    "population": "Population frequency without a threshold",
    "frequency": "Population frequency without a threshold",
    "gnomad": "Population frequency without a threshold",
    "coverage": "Read depth without a number",
    "depth": "Read depth without a number",
    "quality": "Quality other than GQ",
    "diagnosis": "Clinical interpretation",
    "explain": "Interpretation",
    "rank": "Ranking",
}
FOLLOW = r"^(?:what about|only|just|now|keep|narrow|filter|and|also|among|of those|of these|from those|within these)\b"
PAIR = "HET SNV + DEL in same gene"


@lru_cache(maxsize=2)
def vocabulary(build):
    return {r[2] for rows, _ in intervals(build).values() for r in rows}


def parse(text, prev, meta, known):
    s = " ".join(text.lower().strip(" ?.!").split())
    if not s:
        raise ValueError("Enter a lookup.")
    if re.search(COMPOUND, s) or (prev.get("compound") and re.match(FOLLOW, s)):
        s = s.replace("unresolved phase", "unresolved").replace(
            "unknown phase", "unknown"
        )
    s, measured = measure_terms(s)
    missing = sorted(
        {v for k, v in UNSUPPORTED.items() if re.search(r"\b" + k + r"\b", s)}
    )
    if missing:
        raise ValueError(
            "Unavailable filters: " + ", ".join(missing) + ". No search was run."
        )
    follow = bool(re.match(FOLLOW, s) or re.search(r"\b(those|these|them)\b", s))
    if re.search(
        r"\b(?:annotated|annotations?|entries|links?|linked)\b", s
    ) and not re.search(r"\b(?:clin ?var|ann|csq|pathogenic|benign|impact|vus)\b", s):
        raise ValueError(
            "Specify ClinVar links explicitly. Other annotation filters are unavailable."
        )
    s = re.sub(PHRASE, interpret, s)
    s = re.sub(r"\b(?:ones |variants )?that (?:are |have )?", " ", s)
    filters = prev.copy() if follow else {}

    def add(key, val):
        if key in filters and filters[key] != val:
            raise ValueError(
                "Conflicting " + key + " filters. Start a new search with “Show …”."
            )
        filters[key] = val

    for key, val in measured:
        add(key, val)
    s = pair_terms(s, filters, add)
    if filters.get("compound") and meta["sites"]:
        raise ValueError("Compound-het lookup requires diploid sample genotypes.")
    if filters.get("compound") and meta["schema"] < 3:
        raise ValueError(
            "Reimport the original VCFs to enable compound-het lookup with phase sets."
        )
    s = extra_terms(s, filters, add)
    s = re.sub(r"\bstructural variants?\b", "sv", s)
    s = re.sub(
        r"\bsingle[- ](?:nucleotide|base) (?:variants?|changes?|substitutions?)\b",
        "snv",
        s,
    )
    s = re.sub(r"\b(?:point mutations?|single[- ]base substitutions?)\b", "snv", s)
    s = re.sub(r"\bcopy number variants?\b", "cnv", s)
    s = re.sub(r"\bsmall (?:insertions and deletions|indels?)\b", "indel", s)
    s = re.sub(r"\bclin ?var\b", "clinvar", s)
    s = re.sub(r"\b(heterozygous|heterozygotes?)\b", "het", s)
    s = re.sub(r"\b(homozygous|homozygotes?)\b", "hom", s)
    s = re.sub(r"\b(?:in the |within the )?same gene\b", "", s)
    s = re.sub(
        r"\bstructural (deletions?|insertions?|duplications?|inversions?)\b", r"\1", s
    )
    pair = r"\bhet (?:snvs?|snps?) (?:and|plus|with|\+) (?:a )?(?:deletions?|del)\b"
    if re.search(pair, s):
        add("pair", True)
        s = re.sub(pair, " ", s)
    if re.search(r"\b(?:or|without|exclude|except|not|no|non|other|neither)\b", s):
        raise ValueError(
            "Exclusions and OR are unavailable. Use a single filter or a comma-separated gene list."
        )

    custom = {c.lower(): c for c in meta.get("names", {})}

    def chrom(m):
        name = custom.get(m[1]) or m[1].upper()
        if m[1] not in custom and not PRIMARY.fullmatch(name):
            return m[0]
        add("chrom", name)
        return " "

    s = re.sub(r"\b(?:chromosome|chr)\s*([a-z0-9][a-z0-9._-]*)", chrom, s)
    if re.search(r"[^a-z0-9 ,.-]", s):
        raise ValueError(
            "Unsupported syntax. Use a gene symbol, chromosome or variant filter."
        )
    genes = []
    unknown = []
    explicit = set(re.findall(r"\bgene ([a-z0-9.-]+)\b", s))
    for word in s.replace(",", " ").split():
        key = word if word in KINDS else word.removesuffix("s")
        if (
            word in explicit or (word == "ins" and re.search(r"\b(?:in|for) ins\b", s))
        ) and word.upper() in known:
            genes.append(word.upper())
        elif key in KINDS:
            add("type", KINDS[key])
        elif word in ("het", "hom", "haploid"):
            add("genotype", word.upper()[:3])
        elif word == "clinvar":
            add("clinvar", True)
        elif word in ("pass", "passing"):
            add("pass", True)
        elif word in ("and", "among", "within", "link") or word in WORDS:
            continue
        elif word.upper() in known:
            genes.append(word.upper())
        else:
            unknown.append(word)
    if unknown:
        raise ValueError(
            "Unavailable filter or unknown gene: "
            + ", ".join(unknown)
            + ". No search was run."
        )
    if genes:
        add("genes", sorted(set(genes)))
    if not filters and not re.search(r"\b(all|genes|variants|calls|records)\b", s):
        raise ValueError("Specify a gene, variant type or “all variants”.")
    if filters.get("pair") and ("genotype" in filters or "type" in filters):
        raise ValueError(
            "Use the paired query on its own or with gene, chromosome, PASS or ClinVar filters."
        )
    if meta["sites"] and ("genotype" in filters or "pair" in filters):
        raise ValueError("Genotypes unavailable for sites-only data.")
    if filters.get("clinvar") and not meta["clin"]:
        raise ValueError("ClinVar Variation IDs unavailable for this dataset.")
    if "pass" in filters and not meta.get("has_filter", True):
        raise ValueError("VCF FILTER status unavailable for this dataset.")
    if (
        prev.get("both_kinds")
        and follow
        and (
            filters.get("str")
            or filters.get("type")
            in {"SV", "DEL", "INS", "DUP", "CNV", "BND", "INV", "TRA"}
        )
    ):
        filters.pop("both_kinds", None)
    available(filters, meta)
    return filters, follow


def query(folder, meta, history, offset=0, view=None):
    with tempfile.TemporaryDirectory() as spill, database() as db:
        db.execute("SET temp_directory = ?", [spill])
        db.read_parquet(str(folder / f"calls-v{meta['schema']}.parquet")).create_view(
            "stored"
        )
        extra = (
            "".join(f",NULL::{typ} AS {name}" for name, typ in EXTRA.items())
            if meta["schema"] == 1
            else ""
        )
        if meta["schema"] < 3:
            extra += "".join(f",NULL::{typ} AS {name}" for name, typ in PHASE.items())
        if meta["schema"] < 4:
            extra += "".join(f",NULL::{typ} AS {name}" for name, typ in METRICS.items())
        db.execute("CREATE VIEW calls AS SELECT *" + extra + " FROM stored")
        build = meta.get("build", meta["assembly"])
        known = (vocabulary(build) if build else set()) | {
            x[0] for x in db.execute("SELECT DISTINCT gene FROM calls").fetchall()
        }
        f = {}
        for q in history:
            f, follow = parse(q, f, meta, known)
        predicted = route(history[-1])
        if not view:
            if re.search(r"\bgenes\b", history[-1], re.IGNORECASE) or f.get("pair"):
                view = "genes"
            elif any(
                k in f
                for k in (
                    "significance",
                    "classified",
                    "str",
                    "both_kinds",
                    "impact",
                    "consequence",
                    "annotation",
                    "type",
                    "absent",
                    *MEASURE_LABELS,
                    "origin",
                )
            ) or re.search(
                r"\b(variants|calls|records|positions|snvs|svs|indels|deletions|insertions)\b",
                history[-1],
                re.IGNORECASE,
            ):
                view = "variants"
            else:
                view = predicted
        where = ["true"]
        args = []
        labels = []
        predicates(f, where, args, labels)
        if "genes" in f:
            where.append("gene IN (SELECT unnest(?))")
            args.append(f["genes"])
            labels.append(", ".join(f["genes"]))
        for k, col in [("chrom", "chrom"), ("genotype", "zyg"), ("type", "kind")]:
            if k not in f:
                continue
            if k == "type" and f[k] in ("Deletion", "Small deletion"):
                where.append(ANY_DEL if f[k] == "Deletion" else SMALL_DEL)
            elif k == "type" and f[k] == "SV":
                where.append("kind NOT IN ('SNV','INDEL','MNV','STR')")
            else:
                where.append(col + " = ?")
                args.append(f[k])
            labels.append(("chr" if k == "chrom" else "") + f[k])
        if f.get("pass"):
            where.append("status='PASS'")
            labels.append("PASS")
        if f.get("clinvar"):
            where.append("clin IS NOT NULL")
            labels.append("ClinVar ID")
        sql = "SELECT * FROM calls WHERE " + " AND ".join(where)
        if f.get("compound"):
            return candidates(db, sql, args, labels, f, offset, follow, predicted)
        if f.get("pair"):
            labels.append(PAIR)
            sql = f"""WITH base AS ({sql}), eligible AS
                (SELECT gene FROM base WHERE gene IS NOT NULL GROUP BY gene
                 HAVING bool_or(kind='SNV' AND zyg='HET') AND bool_or(kind='DEL'))
                SELECT * FROM base SEMI JOIN eligible USING (gene)
                WHERE (kind='SNV' AND zyg='HET') OR kind='DEL'"""
        if args:
            db.execute(
                "CREATE TEMP TABLE hits AS SELECT call_id,chrom,pos,gene,mapping,kind,clin,clnsig,category,effects,repeat_data FROM ("
                + sql
                + ")",
                args,
            )
        else:
            db.execute("CREATE TEMP VIEW hits AS " + sql)
        total, ng, ns, nc, nr, nclassified = (
            db.execute("""SELECT count(distinct call_id),count(distinct gene),
           count(distinct call_id) filter(where kind not in ('SNV','INDEL','MNV','STR')),
           count(distinct call_id) filter(where clin is not null),count(distinct call_id) filter(where repeat_data IS NOT NULL),count(distinct call_id) filter(where clnsig IS NOT NULL) FROM hits""").fetchone()
        )
        distribution = db.execute(
            "SELECT chrom,count(distinct call_id),count(distinct call_id) filter(where kind not in ('SNV','INDEL','MNV','STR')) FROM hits GROUP BY chrom"
        ).fetchall()
        if view == "genes":
            select = """SELECT gene,count(*) AS n,count(*) filter(where kind not in ('SNV','INDEL','MNV','STR')) AS svs,
                    count(clin) AS linked,count(repeat_data) AS strs,
                    count(clnsig) AS classified,count(*) filter(where category in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')) as plp,string_agg(distinct kind, ', ' order by kind) AS kinds,
                    first(chrom order by call_id) AS chrom, first(pos order by call_id) AS pos,
                    string_agg(distinct mapping, ', ') AS mapping FROM hits WHERE gene IS NOT NULL
                    GROUP BY gene ORDER BY gene"""
        else:
            # Aggregate annotations only for the current page, not millions of wide rows.
            select = """WITH page AS (
                    SELECT distinct call_id,chrom,pos FROM hits
                    ORDER BY try_cast(chrom AS integer) NULLS LAST,chrom,pos,call_id LIMIT 50 OFFSET ?
                ), annotations AS (
                    SELECT call_id,string_agg(gene, ', ' order by gene) AS gene,
                           string_agg(distinct mapping, ', ') AS mapping,
                           list(struct_pack(symbol:=gene, annotations:=effects)) filter(where effects is not null) AS transcripts
                    FROM hits SEMI JOIN page USING(call_id) GROUP BY call_id
                )
                SELECT distinct c.* EXCLUDE(gene,mapping,effects),a.gene,a.mapping,a.transcripts
                FROM calls c JOIN annotations a USING(call_id)
                ORDER BY try_cast(c.chrom AS integer) NULLS LAST,c.chrom,c.pos,c.call_id"""
        if view == "genes":
            select += " LIMIT 50 OFFSET ?"
        result = db.execute(select, [offset])
        rows = [
            dict(zip([x[0] for x in result.description], r)) for r in result.fetchall()
        ]
        for r in rows:
            if r.get("kind") == "INDEL":
                ref, alt = r["ref"], r["alt"]
                if len(ref) > len(alt) and (ref.startswith(alt) or ref.endswith(alt)):
                    r["indel"] = "Small DEL"
                if len(alt) > len(ref) and (alt.startswith(ref) or alt.endswith(ref)):
                    r["indel"] = "Small INS"
            if view == "variants":
                r["effects"] = [
                    [item["symbol"], *ann]
                    for item in r.pop("transcripts") or []
                    for ann in json.loads(item["annotations"])
                ]
                if r.get("repeat_data"):
                    r["repeat_data"] = json.loads(r["repeat_data"])
            for k in ("ref", "alt"):
                if len(r.get(k, "")) > 80:
                    r[k] = r[k][:40] + "… (" + str(len(r[k])) + " bp)"
        return {
            "distribution": distribution,
            "rows": rows,
            "total": total,
            "genes": ng,
            "svs": ns,
            "strs": nr,
            "classified": nclassified,
            "criteria": f,
            "clin": nc,
            "labels": labels or ["All calls"],
            "view": view,
            "offset": offset,
            "follow": follow,
            "model_view": predicted,
        }
