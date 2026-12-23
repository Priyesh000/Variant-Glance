import json
import os
import re
import shutil
import tempfile
import uuid
import zlib
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Annotated, Literal

import duckdb
import pysam
from fastapi import FastAPI, File, Form, Header, HTTPException, UploadFile
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field, StringConstraints
from starlette.middleware.trustedhost import TrustedHostMiddleware

import references
from indexer import BUILDS, RESERVE, VERSION, build_index, phase_tags
from lookup import load_model, query

ROOT = Path(os.getenv("DATA_DIR", "/data"))
FILES = Path(os.getenv("FILES_DIR", "/files"))
SUFFIXES = {
    "vcf": (".vcf", ".vcf.gz", ".vcf.bgz"),
    "bam": (".bam",),
    "fasta": tuple(
        f".{s}{z}" for s in ("fa", "fasta", "fna") for z in ("", ".gz", ".bgz")
    ),
}
DEMO = "hg002-v3"
EXAMPLES = {
    DEMO: ("AnnotatedHG002.GRCh37.vcf", "Genome in a Bottle", "GRCh37", "HG002"),
    "clinvar-v3": (
        "ClinicalExamples.GRCh37.vcf",
        "ClinVar · reference sites",
        "GRCh37",
        "",
    ),
    "repeats-v3": ("Repeats.vcf", "Tandem repeats", "GRCh38", "HG002"),
}


Job = Annotated[str | None, Header(alias="X-Job", pattern="^[0-9a-f]{32}$")]
progress = {}


def reporter(job):
    def report(stage, fraction=None):
        if job:
            progress[job] = {"stage": stage, "fraction": fraction}

    return report


def folder(key):
    if (key not in EXAMPLES and not re.fullmatch(r"[0-9a-f]{32}", key)) or not (
        ROOT / key / "meta.json"
    ).is_file():
        raise HTTPException(404, "Unknown dataset.")
    return ROOT / key


def reference_folder(key):
    path = ROOT / "references" / key
    if not re.fullmatch(r"[0-9a-f]{32}", key) or not (path / "meta.json").is_file():
        raise HTTPException(404, "Unknown reference.")
    return path


def mounted(name, kind):
    """A file in the read-only data folder. Links that lead outside are refused."""
    try:
        path = (FILES / name).resolve()
        found = (
            path.is_relative_to(FILES.resolve())
            and path.is_file()
            and os.access(path, os.R_OK)
        )
    except (ValueError, OSError):
        found = False
    if not found or not name.lower().endswith(SUFFIXES[kind]):
        raise HTTPException(404, "File not found in the data folder.")
    return path


def metadata(path):
    return {**json.loads((path / "meta.json").read_text()), "id": path.name}


def add_tags(path):
    """Datasets imported before phase tags were recorded."""
    try:
        tags = phase_tags(path / "reads.bam")
    except (ValueError, OSError):
        return
    meta = json.loads((path / "meta.json").read_text())
    (path / "meta.tmp").write_text(json.dumps({**meta, "tags": tags}))
    (path / "meta.tmp").replace(path / "meta.json")


@asynccontextmanager
async def startup(app):
    ROOT.mkdir(exist_ok=True)
    (ROOT / "references").mkdir(exist_ok=True)
    # Partial copies of an import or delete that was interrupted.
    for stale in ROOT.glob(".stage-*"):
        shutil.rmtree(stale)
    for key, (filename, label, assembly, sample) in EXAMPLES.items():
        old = ROOT / key
        if old.exists() and metadata(old)["schema"] == VERSION:
            continue
        tmp = ROOT / (".stage-" + uuid.uuid4().hex)
        tmp.mkdir()
        if key == DEMO:
            for suffix in ["bam", "bam.bai"]:
                shutil.copyfile("demo/HG002." + suffix, tmp / ("reads." + suffix))
        build_index(tmp, [(Path("demo") / filename, filename)], label, assembly, sample)
        if old.exists():
            references.discard(old)
        tmp.rename(old)
    for d in datasets():
        if d["bam"] and "tags" not in d:
            add_tags(ROOT / d["id"])
    load_model()
    yield


app = FastAPI(lifespan=startup, docs_url=None, redoc_url=None, openapi_url=None)
app.add_middleware(
    TrustedHostMiddleware, allowed_hosts=["localhost", "127.0.0.1", "testserver"]
)


@app.middleware("http")
async def local(req, call_next):
    if req.method != "GET" and req.headers.get("x-variant-glance") != "local":
        return JSONResponse({"detail": "Use the local workspace."}, status_code=403)
    if "transfer-encoding" in req.headers:
        return JSONResponse({"detail": "Upload size required."}, status_code=411)
    # An upload is spooled to the temporary folder, then copied to the data folder.
    size = int(req.headers.get("content-length", 0))
    free = min(shutil.disk_usage(p).free for p in (ROOT, tempfile.gettempdir()))
    if size and free < 2 * size + RESERVE:
        return JSONResponse(
            {"detail": "Not enough free disk space for this upload."}, status_code=507
        )
    res = await call_next(req)
    res.headers["Content-Security-Policy"] = (
        "default-src 'self'; connect-src 'self' blob: data:; "
        "img-src 'self' blob: data:; style-src 'self' 'unsafe-inline'; worker-src 'self' blob:; "
        "font-src 'self' data:; object-src 'none'; form-action 'self'; frame-ancestors 'none'; base-uri 'none'"
    )
    res.headers["Referrer-Policy"] = "no-referrer"
    res.headers["X-Content-Type-Options"] = "nosniff"
    res.headers["Cache-Control"] = (
        "no-store" if req.url.path.startswith("/api") else "no-cache"
    )
    return res


@app.get("/")
def home():
    return FileResponse("static/index.html")


@app.get("/api/datasets")
def datasets():
    return [
        metadata(p.parent)
        for p in sorted(ROOT.glob("*/meta.json"))
        if not p.parent.name.startswith(".")
        and (p.parent.name in EXAMPLES or re.fullmatch("[a-f0-9]{32}", p.parent.name))
    ]


@app.get("/api/files")
def list_files():
    found = {kind: [] for kind in SUFFIXES}
    seen = 0
    for parent, dirs, names in os.walk(FILES):
        dirs[:] = sorted(d for d in dirs if not d.startswith("."))
        for name in sorted(names):
            seen += 1
            for kind, suffixes in SUFFIXES.items():
                if name.lower().endswith(suffixes) and not name.startswith("."):
                    path = Path(parent) / name
                    if path.is_file():
                        found[kind].append(
                            {
                                "path": str(path.relative_to(FILES)),
                                "size": path.stat().st_size,
                            }
                        )
        # Keep the form usable if someone mounts a whole archive.
        if seen > 50000 or sum(map(len, found.values())) > 2000:
            break
    return found


@app.get("/api/references")
def list_references():
    return [
        metadata(p.parent) for p in sorted((ROOT / "references").glob("*/meta.json"))
    ]


@app.get("/api/progress/{job}")
def job_progress(job: str):
    return progress.get(job, {})


@app.post("/api/references")
def add_reference(
    fasta: UploadFile | None = None,
    fasta_path: Annotated[str, Form(max_length=1000)] = "",
    name: Annotated[str, Form(max_length=100)] = "",
    job: Job = None,
):
    if not fasta and not fasta_path:
        raise HTTPException(422, "Choose a FASTA reference.")
    source = mounted(fasta_path, "fasta").open("rb") if fasta_path else fasta.file
    filename = Path(fasta_path or fasta.filename or "Custom").name
    key = uuid.uuid4().hex
    tmp = ROOT / (".stage-" + key)
    tmp.mkdir()
    try:
        references.add(
            tmp,
            source,
            name.strip() or filename,
            reporter(job),
        )
        tmp.rename(ROOT / "references" / key)
        return metadata(ROOT / "references" / key)
    except (ValueError, EOFError, OSError, zlib.error) as e:
        msg = str(e)[:300] if type(e) is ValueError else "Could not read this FASTA."
        raise HTTPException(422, msg) from None
    finally:
        source.close()
        progress.pop(job, None)
        if tmp.exists():
            shutil.rmtree(tmp)


@app.delete("/api/references/{key}")
def delete_reference(key: str):
    path = reference_folder(key)
    used = [d["name"] for d in datasets() if d.get("reference") == key]
    if used:
        raise HTTPException(409, "Delete its datasets first: " + ", ".join(used[:5]))
    references.discard(path)
    return {"deleted": key}


@app.get("/api/references/{key}/{track}")
def reference_track(key: str, track: Literal["genome.fa", "genome.fa.fai"]):
    return FileResponse(
        reference_folder(key) / track, media_type="application/octet-stream"
    )


@app.delete("/api/datasets/{key}")
def delete_dataset(key: str):
    path = folder(key)
    if key in EXAMPLES:
        raise HTTPException(409, "The bundled examples cannot be deleted.")
    references.discard(path)
    return {"deleted": key}


@app.post("/api/import")
def ingest(
    assembly: Annotated[str, Form(max_length=32)],
    vcf: Annotated[list[UploadFile] | None, File()] = None,
    vcf_path: Annotated[list[str] | None, Form()] = None,
    bam_path: Annotated[str, Form(max_length=1000)] = "",
    father: Annotated[str, Form(max_length=150)] = "",
    mother: Annotated[str, Form(max_length=150)] = "",
    name: Annotated[str, Form(max_length=100)] = "",
    sample: Annotated[str, Form(max_length=150)] = "",
    bam: UploadFile | None = None,
    bai: UploadFile | None = None,
    job: Job = None,
):
    custom = None if assembly in BUILDS else references.load(reference_folder(assembly))
    linked = mounted(bam_path, "bam") if bam_path else None
    opened = [(mounted(p, "vcf"), Path(p).name) for p in vcf_path or []]
    parents = [p.strip() for p in (father, mother) if p.strip()]
    if not vcf and not opened:
        raise HTTPException(422, "Choose at least one VCF.")
    if len(parents) == 1 or len(set(parents)) != len(parents):
        raise HTTPException(422, "Enter two different samples as father and mother.")
    key = uuid.uuid4().hex
    tmp = ROOT / (".stage-" + key)
    tmp.mkdir()

    def store(upload, path):
        with path.open("wb") as out:
            shutil.copyfileobj(upload.file, out, 4 * 1024 * 1024)

    report = reporter(job)
    try:
        report("Saving the uploaded files")
        files = []
        for i, upload in enumerate(vcf or []):
            path = tmp / f"file{i}"
            store(upload, path)
            files.append((path, Path(upload.filename).name))
        copies = [path for path, _ in files]
        files += opened
        if bam and linked:
            raise ValueError("Choose one BAM, uploaded or from the data folder.")
        if bai and not bam:
            raise ValueError("A BAI requires its matching BAM.")
        if bam:
            store(bam, tmp / "reads.bam")
        if bai:
            store(bai, tmp / "reads.bam.bai")
        build_index(
            tmp,
            files,
            name.strip() or files[0][1],
            assembly,
            sample.strip(),
            custom,
            report,
            parents,
            linked,
        )
        for path in copies:
            path.unlink()
        tmp.rename(ROOT / key)
        return metadata(ROOT / key)
    except duckdb.Error:
        raise HTTPException(422, "Could not index these calls.") from None
    except (
        ValueError,
        IndexError,
        EOFError,
        OSError,
        zlib.error,
        pysam.SamtoolsError,
    ) as e:
        msg = (
            str(e)[:300]
            if isinstance(e, ValueError) and not isinstance(e, UnicodeError)
            else "Check VCF encoding and coordinate-sorted BAM/BAI."
        )
        raise HTTPException(422, msg) from None
    finally:
        progress.pop(job, None)
        if tmp.exists():
            shutil.rmtree(tmp)


class Search(BaseModel):
    history: list[Annotated[str, StringConstraints(min_length=1, max_length=360)]] = (
        Field(min_length=1, max_length=16)
    )
    offset: int = Field(ge=0, le=1000000000, default=0)
    view: Literal["genes", "variants", "pairs"] | None = None


@app.post("/api/{key}/search")
def search(key: str, body: Search):
    path = folder(key)
    meta = metadata(path)
    if not 1 <= meta["schema"] <= VERSION:
        raise HTTPException(409, "Reimport this dataset to update the index.")
    try:
        return query(path, meta, body.history, body.offset, body.view)
    except ValueError as e:
        raise HTTPException(422, str(e)) from None
    except duckdb.OutOfMemoryException:
        raise HTTPException(
            422, "Too many matches to hold in memory. Add a gene or chromosome."
        ) from None


@app.get("/api/{key}/tracks/{track}")
def tracks(key: str, track: Literal["reads.bam", "reads.bam.bai", "ref.2bit"]):
    path = folder(key)
    if track == "ref.2bit":
        build = BUILDS.get(metadata(path)["assembly"])
        if not build:
            raise HTTPException(404, "Track unavailable.")
        data = Path("assets") / (build + ".2bit")
    else:
        data = path / track
        linked = metadata(path).get("linked")
        if linked:
            bam = Path(linked["bam"])
            if not bam.is_file():
                raise HTTPException(404, "BAM is no longer in the data folder.")
            stat = bam.stat()
            if (stat.st_size, int(stat.st_mtime)) != (linked["size"], linked["mtime"]):
                raise HTTPException(409, "BAM changed after import. Import it again.")
            if track == "reads.bam":
                data = bam
            elif linked["bai"]:
                data = Path(linked["bai"])
    if not data.is_file():
        raise HTTPException(404, "Track unavailable.")
    return FileResponse(data, media_type="application/octet-stream")


app.mount("/static", StaticFiles(directory="static"))
