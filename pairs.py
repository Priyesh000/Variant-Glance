"""Candidate pairs, with a conservative same-file PS policy and no interpretation."""

import json
import re

COMPOUND = r"\b(?:possible |potential |candidate )?(?:compound[- ]?het(?:s|erozygotes?|erozygous|erozygosity)?|comp[- ]?hets?)\b"
SV_KINDS = "('DEL','DUP','INS','INV','CNV','SV')"


def pair_terms(s, filters, add):
    if re.search(COMPOUND, s):
        add("compound", True)
        s = re.sub(COMPOUND, " ", s)
    if not filters.get("compound"):
        return s
    s = re.sub(r"\bstructural variants?\b", "sv", s)
    s = re.sub(r"\bsingle nucleotide variants?\b", "snv", s)
    s = re.sub(
        r"\b(?:possible|potential|candidates?|pairs?|combinations?|two|one|an)\b",
        " ",
        s,
    )
    s = " ".join(s.split())
    for phase, pattern in [
        ("trans", r"\b(?:in[- ]?)?trans\b"),
        ("unresolved", r"\b(?:unresolved|unknown)(?: phase)?\b"),
    ]:
        if re.search(pattern, s):
            add("phase_mode", phase)
            s = re.sub(pattern, " ", s)
    mixed = r"\b(?:snvs?\s*(?:\+|and|with|plus)\s*(?:a )?svs?|svs?\s*(?:\+|and|with|plus)\s*(?:an? )?snvs?|mixed)\b"
    if re.search(mixed, s):
        add("composition", "mixed")
        s = re.sub(mixed, " ", s)
    s = re.sub(r"\b(?:snvs?\s*(?:or|/)\s*svs?|svs?\s*(?:or|/)\s*snvs?)\b", " ", s)
    if re.search(r"\b(?:deletions?|del)\b", s):
        add("pair_del", True)
        s = re.sub(r"\b(?:deletions?|del)\b", " ", s)
    return " ".join(s.split())


def candidates(db, sql, args, labels, f, offset, follow, predicted):
    if f.get("genotype", "HET") != "HET" or any(
        k in f for k in ("str", "pair", "both_kinds", "gene_del")
    ):
        raise ValueError(
            "Compound-het candidates require two heterozygous SNV or SV calls."
        )
    if f.get("type") not in (None, "SV", "SNV") or (
        f.get("composition") and f.get("type")
    ):
        raise ValueError("Use SNV pairs, SV pairs, or mixed SNV + SV pairs.")
    if f.get("pair_del") and f.get("type") == "SNV":
        raise ValueError("An SNV-only pair cannot contain a deletion.")
    mode = f.get("composition") or f.get("type", "any")
    labels.insert(
        0,
        {"mixed": "SNV + SV", "SNV": "SNV + SNV", "SV": "SV + SV", "any": "SNV or SV"}[
            mode
        ]
        + " · HET pairs",
    )
    if len(labels) > 1:
        labels.append("Filters apply to both calls")
    extra = []
    if mode == "mixed":
        extra.append("(a.kind='SNV')<>(b.kind='SNV')")
    if f.get("pair_del"):
        labels.append("Includes DEL")
        extra.append("(a.kind='DEL' OR b.kind='DEL')")
    # Identical allele representations from multiple sources count once. Never
    # use duplicate representations as independent phase evidence.
    db.execute(
        f"""CREATE TEMP TABLE eligible AS
        SELECT call_id,chrom,pos,gene,kind,gt,allele,phase_set,file_no,origin,
               count(*) over w AS duplicates
        FROM ({sql})
        WHERE gene IS NOT NULL AND zyg='HET' AND regexp_full_match(gt,'[0-9]+[/|][0-9]+')
          AND (kind='SNV' OR kind IN {SV_KINDS}) AND repeat_data IS NULL
        WINDOW w AS (PARTITION BY chrom,gene,pos,stop,ref,alt)
        QUALIFY call_id=min(call_id) OVER w""",
        args,
    )
    limit = db.execute(
        """SELECT sum(n*(n-1)//2) FROM (SELECT count(*) n FROM eligible GROUP BY gene,chrom)"""
    ).fetchone()[0]
    if (limit or 0) > 3000000:
        raise ValueError(
            "Pair search too large. Narrow it by gene, chromosome or annotation."
        )
    # Calls at a single position, including multiple ALT alleles, do not count twice.
    db.execute(
        """CREATE TEMP TABLE pairs AS
        SELECT * EXCLUDE(ps,trio),
          CASE WHEN ps<>trio THEN 'unresolved' ELSE coalesce(ps,trio,'unresolved') END AS phase,
          CASE WHEN ps<>trio THEN 'conflict' WHEN trio IS NOT NULL THEN 'parents'
            WHEN ps IS NOT NULL THEN 'phase set' END AS evidence
        FROM (SELECT a.gene,a.chrom,a.pos AS pos1,b.pos AS pos2,a.call_id AS id1,b.call_id AS id2,
          CASE WHEN a.phase_set IS NOT NULL AND a.phase_set=b.phase_set AND a.file_no=b.file_no
                AND a.duplicates=1 AND b.duplicates=1
            THEN CASE WHEN (split_part(a.gt,'|',1)::int=a.allele)<>(split_part(b.gt,'|',1)::int=b.allele)
                  THEN 'trans' ELSE 'cis' END END AS ps,
          CASE WHEN a.duplicates=1 AND b.duplicates=1
                AND a.origin IN ('paternal','maternal') AND b.origin IN ('paternal','maternal')
            THEN CASE WHEN a.origin<>b.origin THEN 'trans' ELSE 'cis' END END AS trio
        FROM eligible a JOIN eligible b ON a.gene=b.gene AND a.chrom=b.chrom AND a.pos<b.pos
        WHERE """
        + (" AND ".join(extra) if extra else "true")
        + ")"
    )
    if f.get("phase_mode"):
        labels.append("In trans" if f["phase_mode"] == "trans" else "Phase unresolved")
        if (
            f["phase_mode"] == "trans"
            and not db.execute(
                "SELECT count(*) FROM pairs WHERE phase!='unresolved'"
            ).fetchone()[0]
        ):
            raise ValueError(
                "No phase evidence for these pairs. In-trans status requires both parents, or phased GT and a shared PS in the same file."
            )
        db.execute("DELETE FROM pairs WHERE phase<>?", [f["phase_mode"]])
    else:
        db.execute("DELETE FROM pairs WHERE phase='cis'")
    total, genes, trans = db.execute(
        "SELECT count(*),count(distinct gene),count(*) filter(where phase='trans') FROM pairs"
    ).fetchone()
    distribution = db.execute("""WITH members AS (SELECT id1 id FROM pairs UNION SELECT id2 id FROM pairs)
        SELECT chrom,count(distinct call_id),count(distinct call_id) filter(where kind<>'SNV') FROM eligible SEMI JOIN members ON call_id=id GROUP BY chrom""").fetchall()
    page = db.execute(
        """SELECT gene,id1,id2,phase,evidence FROM pairs ORDER BY gene,chrom,pos1,pos2,id1,id2 LIMIT 50 OFFSET ?""",
        [offset],
    ).fetchall()
    ids = list({i for row in page for i in row[1:3]})
    calls = {}
    if ids:
        result = db.execute(
            "SELECT * FROM calls WHERE call_id IN (SELECT unnest(?))", [ids]
        )
        for item in result.fetchall():
            r = dict(zip([col[0] for col in result.description], item))
            r["effects"] = [[r["gene"], *x] for x in json.loads(r["effects"] or "[]")]
            for k in ("ref", "alt"):
                if len(r[k]) > 80:
                    r[k] = r[k][:40] + f"… ({len(r[k])} bp)"
            calls[r["gene"], r["call_id"]] = r
    rows = [
        {
            "gene": gene,
            "first": calls[gene, a],
            "second": calls[gene, b],
            "phase": phase,
            "evidence": evidence,
        }
        for gene, a, b, phase, evidence in page
    ]
    return {
        "total": total,
        "genes": genes,
        "trans": trans,
        "labels": labels,
        "criteria": f,
        "view": "pairs",
        "rows": rows,
        "distribution": distribution,
        "offset": offset,
        "follow": follow,
        "model_view": predicted,
    }
