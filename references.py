"""User-supplied reference genomes. Stored once, indexed, shared between datasets."""

import gzip
import json
import shutil

import pysam

from indexer import BUILDS, PRIMARY, chromosome, lengths, room, silent

CHUNK = 4 * 1024 * 1024


def contigs(folder):
    """Map each name without its chr prefix to the FASTA name and length."""
    found = {}
    for line in (folder / "genome.fa.fai").read_text().splitlines():
        name, size = line.split("\t")[:2]
        key = chromosome(name)
        if key in found:
            raise ValueError(f"Reference has two contigs for “{key}”.")
        found[key] = (name, int(size))
    if not found:
        raise ValueError("Reference FASTA has no sequences.")
    return found


def matching_build(found):
    """Reuse the RefSeq genes only when every primary contig length agrees."""
    sizes = {c: n for c, (_, n) in found.items() if PRIMARY.fullmatch(c)}
    for build in BUILDS:
        if sizes and all(lengths(build)[c] == n for c, n in sizes.items()):
            return build
    return None


def add(folder, upload, name, report=silent):
    # Stored uncompressed. Plain gzip has no random access, which IGV needs.
    zipped = upload.read(2) == b"\x1f\x8b"
    total = upload.seek(0, 2) or 1
    upload.seek(0)
    source = gzip.GzipFile(fileobj=upload, mode="rb") if zipped else upload
    fasta = folder / "genome.fa"
    with fasta.open("wb") as out:
        block = source.read(CHUNK)
        if not block.startswith(b">"):
            raise ValueError("Provide a FASTA reference (.fa, .fasta or .gz).")
        while block:
            room(folder, len(block))
            out.write(block)
            report("Unpacking the reference", upload.tell() / total)
            block = source.read(CHUNK)
    report("Indexing the reference")
    try:
        pysam.faidx(str(fasta))
    except pysam.SamtoolsError:
        raise ValueError(
            "Could not index this FASTA. Each sequence needs equal line lengths."
        ) from None
    found = contigs(folder)
    meta = {"name": name, "build": matching_build(found), "contigs": len(found)}
    (folder / "meta.json").write_text(json.dumps(meta))


def load(folder):
    found = contigs(folder)
    return {
        **json.loads((folder / "meta.json").read_text()),
        "id": folder.name,
        "names": {c: name for c, (name, _) in found.items()},
        "lengths": {c: n for c, (_, n) in found.items()},
    }


def discard(folder):
    # Rename first, so an interrupted delete is finished at the next startup.
    root = folder.parent.parent if folder.parent.name == "references" else folder.parent
    trash = root / (".stage-" + folder.name)
    folder.rename(trash)
    shutil.rmtree(trash)
