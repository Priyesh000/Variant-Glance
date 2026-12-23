"""Mount the full GIAB v4.2.1 GRCh37 VCF at /benchmark.gz."""

import json
import tempfile
from pathlib import Path
from time import perf_counter

from indexer import build_index
from lookup import query

with tempfile.TemporaryDirectory() as root:
    folder = Path(root)
    tick = perf_counter()
    build_index(
        folder,
        [(Path("/benchmark.gz"), "GIAB.vcf.gz")],
        "HG002 full",
        "GRCh37",
        "HG002",
    )
    meta = json.loads((folder / "meta.json").read_text())
    print(
        "Indexed",
        meta["records"],
        "records and",
        meta["calls"],
        "ALT calls in",
        perf_counter() - tick,
        "s",
        flush=True,
    )
    assert meta["records"] == 4033796 and meta["calls"] == 4080864
    assert meta["depths"] and meta["qualities"] and meta["fractions"]
    for q in [
        "Show SNVs in BRCA1",
        "Show all variants",
        "Show all genes",
        "Show SNVs with depth at least 20 and GQ over 50",
        "Show variants with allele fraction under 20%",
    ]:
        tick = perf_counter()
        response = query(folder, meta, [q])
        print(
            q,
            response["total"],
            response["genes"],
            perf_counter() - tick,
            "s",
            flush=True,
        )
        if "all" in q.split():
            assert response["total"] == meta["calls"]
        elif "BRCA1" in q:
            assert response["total"] == 17
        else:
            assert 0 < response["total"] < meta["calls"]
