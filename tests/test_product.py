import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pysam
from fastapi.testclient import TestClient

import app
import indexer
from annotations import origin

HEADER = """##fileformat=VCFv4.2
##reference=GRCh37
##INFO=<ID=CLNVID,Number=A,Type=Integer,Description="ClinVar Variation ID">
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT A B
"""
ROWS = """17 41204797 202 A G,C 60 PASS GENE=BRCA1;CLNVID=101,102 GT 0/1 0/2
17 41204799 . C <DEL> 40 PASS GENE=BRCA1;SVTYPE=DEL;END=41205050 GT 0/0 1|1
17 41205500 . G T 10 low GENE=BRCA1;ALLELEID=12345;CLNSIG=Benign GT 1/1 ./.
17 41206600 . A AT 30 PASS . GT 0/1 0/0
"""


def multi():
    return gzip.compress((HEADER + ROWS).replace(" ", "\t").encode())


class Product(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        app.ROOT = Path(cls.tmp.name)
        cls.client = TestClient(app.app, headers={"X-Variant-Glance": "local"})
        cls.client.__enter__()

    @classmethod
    def tearDownClass(cls):
        cls.client.__exit__(None, None, None)
        cls.tmp.cleanup()

    def search(self, *q, key=app.DEMO, **params):
        r = self.client.post(f"/api/{key}/search", json={"history": q, **params})
        self.assertEqual(r.status_code, 200, r.text[:200])
        return r.json()

    def upload(self, sample="", data=None, build="GRCh37", reads=None):
        files = {"vcf": ("data.vcf.gz", data or multi())}
        if reads:
            files["bam"] = ("input.bam", reads)
        return self.client.post(
            "/api/import", files=files, data={"sample": sample, "assembly": build}
        )

    def test_public_data(self):
        d = self.search("All variants")
        self.assertEqual(
            (d["total"], d["genes"], d["svs"], d["clin"]), (268, 41, 13, 91)
        )
        self.assertEqual(d["rows"][0]["clin"], "36573")
        self.assertEqual(d["rows"][0]["mapping"], "ANN")
        self.assertIn(d["model_view"], ("genes", "variants"))
        self.assertEqual(
            len(
                {
                    x["call_id"]
                    for x in d["rows"] + self.search("All variants", offset=50)["rows"]
                }
            ),
            100,
        )
        self.assertEqual(self.search("Show all structural variants")["total"], 13)
        self.assertEqual(self.search("Show variants with ClinVar links")["total"], 91)
        self.assertEqual(
            self.search("Show SNVs in BRCA1", "Only on chromosome 2")["total"], 0
        )
        self.assertEqual(
            self.search("Show all genes containing a heterozygous SNV and a deletion")[
                "total"
            ],
            18,
        )
        self.assertEqual(
            self.search("All variants", "Only heterozygous SNVs", "Only in NF1")[
                "total"
            ],
            4,
        )

    def test_language(self):
        self.assertEqual(
            self.search("Show variants where a stretch of DNA is missing")["labels"],
            ["DEL"],
        )
        self.assertEqual(
            self.search("Show variants where both copies carry the change")["labels"],
            ["HOM"],
        )
        self.assertEqual(
            self.search("Show variants where extra bases were added")["labels"], ["INS"]
        )
        self.assertEqual(
            self.search("Show variants", "Only those on chr17")["total"], 42
        )

    def test_isolation(self):
        self.assertEqual(self.upload().status_code, 422)
        a, b = [self.upload(s).json()["id"] for s in "AB"]
        for key, vid in [(a, "101"), (b, "102")]:
            d = self.search("Show variants with ClinVar links", key=key)
            self.assertEqual(d["total"], 1)
            self.assertEqual(d["rows"][0]["clin"], vid)
        self.assertEqual(
            self.search("Genes with a heterozygous SNV and a deletion", key=a)["total"],
            0,
        )
        self.assertEqual(
            self.search("Genes with a heterozygous SNV and a deletion", key=b)["total"],
            2,
        )
        self.assertEqual(self.search("Show all variants", key=a)["total"], 3)
        self.assertEqual(self.search("Only PASS variants", key=a)["total"], 2)
        self.assertEqual(
            self.search("Show deletions", key=b)["rows"][0]["stop"], 41205050
        )
        self.assertEqual(self.search("Show SNVs", key=b)["total"], 1)
        self.assertEqual(self.client.get(f"/api/{a}/tracks/reads.bam").status_code, 404)

    def test_unavailable(self):
        for s in [
            "rare variants",
            "SNVs without ClinVar",
            "genes with an SNV and a deletion",
            "Show BRCA1 with RNA support and limited population frequency",
            "rank genes",
            "Show variants; SELECT * FROM calls",
            "unphased SNV",
            "variants in UNKNOWN_X",
        ]:
            r = self.client.post("/api/" + app.DEMO + "/search", json={"history": [s]})
            self.assertEqual(r.status_code, 422, s)

    def test_grch38_multiple_files(self):
        def vcf(row):
            return (
                "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S\n".replace(
                    " ", "\t"
                )
                + row.replace(" ", "\t")
                + "\n"
            ).encode()

        files = [
            ("vcf", ("snv.vcf", vcf("chr17 43071055 . T G 40 PASS . GT 1|0"))),
            (
                "vcf",
                ("sv.vcf", vcf("17 43071100 . C <DEL> 60 PASS END=43073000 GT 0/1")),
            ),
        ]
        res = self.client.post("/api/import", files=files, data={"assembly": "GRCh38"})
        self.assertEqual(res.status_code, 200, res.text[:200])
        key = res.json()["id"]
        hits = self.search("Genes with a heterozygous SNV and a deletion", key=key)
        self.assertIn("BRCA1", [r["gene"] for r in hits["rows"]])
        self.assertEqual(hits["total"], 2)
        r = self.client.get(
            f"/api/{key}/tracks/ref.2bit", headers={"Range": "bytes=0-39"}
        )
        self.assertEqual(r.status_code, 206)
        with open("assets/hg38.2bit", "rb") as seq:
            self.assertEqual(r.content, seq.read(40))

    def test_rejected_import(self):
        self.assertEqual(self.upload("A", reads=b"not a BAM").status_code, 422)
        self.assertEqual(self.upload("missing").status_code, 422)
        data = b"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n"
        self.assertEqual(self.upload("A", data=data).status_code, 422)
        self.assertFalse(list(app.ROOT.glob(".stage-*")))

    def custom_reference(self, text, name="Mini"):
        return self.client.post(
            "/api/references",
            files={"fasta": ("mini.fa.gz", gzip.compress(text))},
            data={"name": name},
        )

    def phased_bam(self, contigs):
        path = Path(self.tmp.name) / "phased.bam"
        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": n, "LN": s} for n, s in contigs],
        }
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            for i in range(40):
                r = pysam.AlignedSegment(out.header)
                r.query_name, r.query_sequence = f"r{i}", "ACGT" * 25
                r.reference_id, r.reference_start = 0, 10 + i
                r.cigarstring, r.mapping_quality = "100M", 60
                r.query_qualities = pysam.qualitystring_to_array("I" * 100)
                r.set_tag("HP", i % 2 + 1)
                r.set_tag("PS", 11)
                out.write(r)
        return path.read_bytes()

    def test_custom_reference(self):
        seq = b"\n".join([b"ACGT" * 15] * 20)
        text = b">scaffold_1 x\n" + seq + b"\n>chr2\n" + seq + b"\n"
        r = self.custom_reference(text)
        self.assertEqual(r.status_code, 200, r.text)
        ref = r.json()
        self.assertEqual((ref["build"], ref["contigs"]), (None, 2))
        listed = [x["id"] for x in self.client.get("/api/references").json()]
        self.assertIn(ref["id"], listed)
        url = "/api/references/" + ref["id"]
        fai = self.client.get(url + "/genome.fa.fai").text
        self.assertTrue(fai.startswith("scaffold_1\t1200\t"))
        part = self.client.get(url + "/genome.fa", headers={"Range": "bytes=14-17"})
        self.assertEqual((part.status_code, part.content), (206, b"ACGT"))
        vcf = (
            "##fileformat=VCFv4.2\n##reference=GRCh38\n"
            "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S\n"
            "scaffold_1 60 . T G . PASS GENE=ABC GT 0/1\n"
            "2 70 . C G . PASS . GT 0/1\n"
        ).replace(" ", "\t")
        bam = self.phased_bam([("scaffold_1", 1200), ("chr2", 1200)])
        r = self.upload(data=vcf.encode(), build=ref["id"], reads=bam)
        self.assertEqual(r.status_code, 200, r.text)
        d = r.json()
        self.assertEqual(d["tags"], ["HP", "PS"])
        self.assertEqual(d["names"], {"scaffold_1": "scaffold_1", "2": "chr2"})
        key = d["id"]
        for q, n in [
            ("Show all variants", 2),
            ("Show variants on chrscaffold_1", 1),
            ("Show variants on chromosome 2", 1),
            ("Show variants in ABC", 1),
        ]:
            self.assertEqual(self.search(q, key=key)["total"], n, q)
        self.assertEqual(
            self.client.get(f"/api/{key}/tracks/ref.2bit").status_code, 404
        )
        # Positions, contigs and BAM lengths must fit the reference.
        for sample, data, reads, reason in [
            ("", vcf.replace("\t60\t", "\t6000\t").encode(), None, "outside"),
            ("A", multi(), None, "no contigs"),
            ("", vcf.encode(), self.phased_bam([("scaffold_1", 1300)]), "disagrees"),
        ]:
            r = self.upload(sample, data=data, build=ref["id"], reads=reads)
            self.assertEqual(r.status_code, 422)
            self.assertIn(reason, r.json()["detail"])
        # A reference in use stays until its dataset is deleted.
        self.assertEqual(self.client.delete(url).status_code, 409)
        self.assertEqual(self.client.delete("/api/datasets/" + key).status_code, 200)
        self.assertFalse((app.ROOT / key).exists())
        self.assertEqual(self.client.delete(url).status_code, 200)
        self.assertEqual(self.client.get(url + "/genome.fa").status_code, 404)
        self.assertFalse(list(app.ROOT.glob(".stage-*")))

    def test_rejected_reference(self):
        for text in (
            b"not fasta",
            b"",
            b">a\nACGT\nAC\nACGT\n",
            b">1\nAC\n>chr1\nAC\n",
        ):
            self.assertEqual(self.custom_reference(text).status_code, 422, text)
        self.assertEqual(self.upload("A", build="0" * 32).status_code, 404)
        self.assertEqual(self.upload("A", build="../x").status_code, 404)

    def test_limits_and_deletion(self):
        with patch.object(indexer, "MAX_LINE", 60):
            self.assertIn("exceeds", self.upload("A").json()["detail"])
        with patch.object(indexer, "RESERVE", 1 << 60):
            r = self.custom_reference(b">a\nACGT\n")
            self.assertIn("disk", r.json()["detail"])
        with patch.object(app, "RESERVE", 1 << 60):
            self.assertEqual(self.upload("A").status_code, 507)
        for key, status in [(app.DEMO, 409), (".stage-x", 404)]:
            r = self.client.delete("/api/datasets/" + key)
            self.assertEqual(r.status_code, status)
        r = self.client.get("/")
        self.assertIn("form-action 'self'", r.headers["content-security-policy"])

    def test_progress(self):
        job, seen = "a" * 32, []
        lines = indexer.lines

        def watched(f):
            for i, line in enumerate(lines(f)):
                if i % 5000 == 1:
                    seen.append(self.client.get("/api/progress/" + job).json())
                yield line

        head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        rows = "".join(f"1\t{i}\t.\tA\tG\t.\tPASS\t.\n" for i in range(1, 30000))
        for data in (head + rows).encode(), gzip.compress((head + rows).encode()):
            seen.clear()
            with patch.object(indexer, "lines", watched):
                r = self.client.post(
                    "/api/import",
                    files={"vcf": ("big.vcf", data)},
                    data={"assembly": "GRCh37"},
                    headers={"X-Job": job},
                )
            self.assertEqual(r.status_code, 200, r.text)
            self.assertEqual({s["stage"] for s in seen}, {"Converting big.vcf"})
            fractions = [s["fraction"] for s in seen]
            self.assertEqual(fractions, sorted(fractions))
            self.assertTrue(0 < fractions[-1] <= 1)
            # Nothing is kept once the import ends.
            self.assertEqual(self.client.get("/api/progress/" + job).json(), {})

    TRIO = """1 1000 . A G . PASS GENE=TRIO GT:DP:GQ:AD 0/1:40:99:20,20 0/1:30:99:15,15 0/0:25:99:25,0
1 1100 . C T . PASS GENE=TRIO GT:DP:GQ:AD 0/1:30:50:24,6 0/0:30:99:30,0 0/1:28:99:14,14
1 1200 . G A . PASS GENE=TRIO GT:DP:GQ:AD 0/1:20:15:10,10 0/0:8:99:8,0 0/0:30:99:30,0
1 1300 . G C . PASS GENE=OTHER GT:DP:GQ:AD 1/1:20:60:0,20 0/1:30:99:15,15 0/0:30:99:30,0
1 1400 . T C . PASS GENE=OTHER GT:DP:GQ:AD 0/1:20:60:10,10 ./.:.:.:. 0/0:30:99:30,0
"""

    def trio(self, rows, **extra):
        head = "##fileformat=VCFv4.2\n#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT Kid Dad Mum\n"
        return self.client.post(
            "/api/import",
            files={"vcf": ("trio.vcf", (head + rows).replace(" ", "\t").encode())},
            data={
                "assembly": "GRCh37",
                "sample": "Kid",
                "father": "Dad",
                "mother": "Mum",
                **extra,
            },
        )

    def test_trio(self):
        r = self.trio(self.TRIO)
        self.assertEqual(r.status_code, 200, r.text)
        key = r.json()["id"]
        for q, positions in [
            ("Show de novo variants", [1200]),
            ("Show paternal variants", [1000]),
            ("Show variants inherited from the mother", [1100]),
            ("Show mendelian errors", [1300]),
            ("Show variants with parent depth at least 10", [1000, 1100, 1300]),
        ]:
            rows = self.search(q, key=key)["rows"]
            self.assertEqual([x["pos"] for x in rows], positions, q)
        self.assertEqual(
            self.search("Show de novo", "Only parent depth over 10", key=key)["total"],
            0,
        )
        # One call from each parent is in trans. A de novo call stays unresolved.
        pairs = self.search("Show compound het SNVs", key=key)
        self.assertEqual(
            [(p["phase"], p["evidence"]) for p in pairs["rows"]],
            [("trans", "parents"), ("unresolved", None), ("unresolved", None)],
        )
        same = self.TRIO.replace(
            "0/0:30:99:30,0 0/1:28:99:14,14", "0/1:30:99:15,15 0/0:28:99:28,0"
        )
        key = self.trio(same).json()["id"]
        self.assertEqual(self.search("Show compound het SNVs", key=key)["trans"], 0)
        self.assertEqual(self.search("Show compound het SNVs", key=key)["total"], 2)
        # Phase sets that contradict the parents are not trusted either way.
        clash = """1 1000 . A G . PASS GENE=TRIO GT:PS 0|1:5 0/1:. 0/0:.
1 1100 . C T . PASS GENE=TRIO GT:PS 0|1:5 0/0:. 0/1:.
"""
        key = self.trio(clash).json()["id"]
        row = self.search("Show compound het SNVs", key=key)["rows"][0]
        self.assertEqual((row["phase"], row["evidence"]), ("unresolved", "conflict"))
        for bad in (
            {"mother": ""},
            {"mother": "Dad"},
            {"father": "Kid"},
            {"father": "X"},
        ):
            self.assertEqual(self.trio(self.TRIO, **bad).status_code, 422, bad)

    def test_origin(self):
        for chrom, child, dad, mum, idx, expected in [
            ("1", "01", "01", "00", 1, "paternal"),
            ("1", "01", "00", "11", 1, "maternal"),
            ("1", "01", "01", "01", 1, "ambiguous"),
            ("1", "01", "11", "01", 1, "paternal"),
            ("1", "01", "11", "11", 1, "inconsistent"),
            ("1", "11", "01", "01", 1, "biparental"),
            ("1", "11", "01", "00", 1, "inconsistent"),
            ("1", "11", "00", "00", 1, "de novo"),
            ("1", "12", "01", "02", 1, "paternal"),
            ("1", "12", "01", "02", 2, "maternal"),
            ("1", "12", "01", "00", 1, "paternal"),
            ("1", "12", "01", "00", 2, "de novo"),
            ("1", "01", ".", "00", 1, "unknown"),
            ("X", "1", "0", "01", 1, "maternal"),
            ("X", "11", "0", "01", 1, "maternal"),
            ("X", "1", "1", "00", 1, "inconsistent"),
            ("X", "01", "1", "00", 1, "paternal"),
            ("Y", "1", "1", ".", 1, "paternal"),
            ("Y", "1", "0", ".", 1, "de novo"),
            ("MT", "1", ".", "1", 1, "maternal"),
        ]:
            args = (chrom, list(child), list(dad), list(mum), idx)
            self.assertEqual(origin(*args), expected, args)

    def test_measures(self):
        rows = """1 100 . A G,T . PASS gnomAD_AF=0.2,0.0001;AF=0.9,0.9 GT:DP:GQ:AD 1/2:50:80:0,40,10
1 200 . A G . PASS gnomADe_AF=0.001;gnomADg_AF=0.03;gnomAD_AFR_AF=0.9;DP=33 GT:VAF 0/1:0.12
1 300 . A G . PASS DP=12 GT:AD 0/1:6,.
1 400 . A <DEL> . PASS SVTYPE=DEL;END=900 GT:GQ:DR:DV 0/1:30:15:5
1 500 . A G . PASS CSQ=G|0.004&0.002|GENE1 GT:DP:GQ 0/1:5:5
"""
        key = self.load_rows(
            rows,
            '##INFO=<ID=gnomAD_AF,Number=A,Type=Float,Description="x">\n'
            '##INFO=<ID=AF,Number=A,Type=Float,Description="cohort">\n'
            '##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: Allele|gnomADe_AF|SYMBOL">\n',
        )
        rows = self.search("Show all variants", key=key, view="variants")["rows"]
        self.assertEqual(
            [(r["pos"], r["dp"], r["gq"], r["vaf"], r["popaf"]) for r in rows],
            [
                (100, 50, 80, 0.8, 0.2),
                (100, 50, 80, 0.2, 0.0001),
                (200, 33, None, 0.12, 0.03),
                (300, 12, None, None, None),
                (400, 20, 30, 0.25, None),
                (500, 5, 5, None, 0.004),
            ],
        )
        for q, n, label in [
            ("Show rare variants", 4, "gnomAD AF < 1% or absent"),
            ("Show variants with gnomAD under 0.1%", 3, "gnomAD AF < 0.1% or absent"),
            ("Show variants with gnomAD AF > 0.01", 2, "gnomAD AF > 1%"),
            ("Show variants absent from gnomAD", 2, "Absent from gnomAD"),
            ("Show variants with depth at least 20", 4, "Depth >= 20"),
            ("Show SNVs with over 30x coverage", 3, "Depth > 30"),
            ("Show variants with GQ >= 30", 3, "GQ >= 30"),
            (
                "Show variants with allele fraction under 20%",
                1,
                "Allele fraction < 20%",
            ),
            ("Show variants with VAF at least 0.25", 2, "Allele fraction >= 25%"),
        ]:
            d = self.search(q, key=key)
            self.assertEqual(d["total"], n, q)
            self.assertIn(label, d["labels"])
            self.assertEqual(d["view"], "variants", q)
        d = self.search("Show variants", "Only depth over 10", "Only rare", key=key)
        self.assertEqual(d["total"], 3)
        for q in (
            "Show depth",
            "VAF over 30",
            "depth over 20%",
            "gnomad 0.1",
            "Show de novo",
        ):
            r = self.client.post(f"/api/{key}/search", json={"history": [q]})
            self.assertEqual(r.status_code, 422, q)

    def test_data_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "files"
            (root / "run1").mkdir(parents=True)
            secret = Path(tmp) / "secret.vcf"
            secret.write_bytes(Path("demo/HG002.GRCh37.vcf").read_bytes())
            (root / "link.vcf").symlink_to(secret)
            (root / "run1" / "calls.vcf").write_bytes(secret.read_bytes())
            bam = root / "run1" / "reads.bam"
            bam.write_bytes(Path("demo/HG002.bam").read_bytes())
            (root / "mini.fa").write_text(">1\nACGTACGT\n")
            with patch.object(app, "FILES", root):
                found = self.client.get("/api/files").json()
                self.assertIn("run1/calls.vcf", [f["path"] for f in found["vcf"]])
                r = self.client.post("/api/references", data={"fasta_path": "mini.fa"})
                self.assertEqual((r.status_code, r.json()["name"]), (200, "mini.fa"))
                form = {"assembly": "GRCh37", "vcf_path": ["run1/calls.vcf"]}
                for bad in (
                    "../secret.vcf",
                    "link.vcf",
                    str(secret),
                    "run1/reads.bam",
                    "\0.vcf",
                ):
                    r = self.client.post(
                        "/api/import", data={**form, "vcf_path": [bad]}
                    )
                    self.assertEqual(r.status_code, 404, bad)
                r = self.client.post("/api/import", data={"assembly": "GRCh37"})
                self.assertEqual(r.status_code, 422)
                r = self.client.post(
                    "/api/import", data={**form, "bam_path": "run1/reads.bam"}
                )
                self.assertEqual(r.status_code, 200, r.text)
                key = r.json()["id"]
                self.assertEqual(
                    self.search("Show all variants", key=key)["total"], 268
                )
                self.assertFalse((app.ROOT / key / "reads.bam").exists())
                for track in ("reads.bam", "reads.bam.bai"):
                    r = self.client.get(
                        f"/api/{key}/tracks/{track}", headers={"Range": "bytes=0-99"}
                    )
                    self.assertEqual((r.status_code, len(r.content)), (206, 100))
                # Deleting the dataset leaves the original files alone.
                other = self.client.post(
                    "/api/import", data={**form, "bam_path": "run1/reads.bam"}
                ).json()["id"]
                self.client.delete("/api/datasets/" + other)
                self.assertTrue(bam.exists() and (root / "run1" / "calls.vcf").exists())
                with bam.open("ab") as f:
                    f.write(b"x")
                url = f"/api/{key}/tracks/reads.bam"
                self.assertEqual(self.client.get(url).status_code, 409)
                bam.rename(root / "moved.bam")
                self.assertEqual(self.client.get(url).status_code, 404)

    def test_restart(self):
        """Interrupted copies are cleared and older datasets gain phase tags."""
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(app, "ROOT", Path(tmp)),
        ):
            with TestClient(app.app):
                pass
            meta = app.ROOT / app.DEMO / "meta.json"
            old = json.loads(meta.read_text())
            self.assertEqual(old.pop("tags"), [])
            meta.write_text(json.dumps(old))
            stale = app.ROOT / ".stage-dead"
            stale.mkdir()
            (stale / "file0").write_text("private")
            with TestClient(app.app):
                pass
            self.assertFalse(stale.exists())
            self.assertEqual(json.loads(meta.read_text())["tags"], [])
            # A demo from an older index format is rebuilt in place.
            meta.write_text(json.dumps({**old, "schema": 3, "tags": []}))
            with TestClient(app.app):
                pass
            new = json.loads(meta.read_text())
            self.assertEqual(new["schema"], indexer.VERSION)
            self.assertEqual(new["calls"], 268)
            self.assertTrue((meta.parent / "reads.bam").exists())
            self.assertEqual(list(app.ROOT.glob(".stage-*")), [])

    def test_long_record(self):
        """A 12 Mb explicit deletion fits in one record."""
        head = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        row = b"1\t1000000\t.\t" + b"A" * 12_000_000 + b"\tA\t.\tPASS\tGENE=BIG\n"
        r = self.upload(data=gzip.compress(head + row, 1))
        self.assertEqual(r.status_code, 200, r.text)
        d = self.search("Show variants in BIG", key=r.json()["id"])
        self.assertEqual((d["total"], d["rows"][0]["size"]), (1, 11_999_999))

    def test_sites_only(self):
        sites = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t456\tC\tA\t.\t.\tALLELEID=789;CLNSIG=Benign\n"
        k = self.upload(data=sites).json()["id"]
        self.assertEqual(self.search("Show variants", key=k)["clin"], 0)
        for q in ["heterozygous SNVs", "only with ClinVar"]:
            self.assertEqual(
                self.client.post(f"/api/{k}/search", json={"history": [q]}).status_code,
                422,
            )
        k = self.upload(
            data=sites.replace(b"#CHROM", b"##source=ClinVar\n#CHROM")
        ).json()["id"]
        self.assertEqual(self.search("Show variants", key=k)["rows"][0]["clin"], "456")

    def test_real_reads_and_fresh_index(self):
        d = self.upload(
            data=Path("demo/HG002.GRCh37.vcf").read_bytes(),
            reads=Path("demo/HG002.bam").read_bytes(),
        )
        self.assertEqual(d.status_code, 200, d.text[:200])
        key = d.json()["id"]
        self.assertTrue(d.json()["bam"])
        for track in ("reads.bam", "reads.bam.bai", "ref.2bit"):
            r = self.client.get(
                f"/api/{key}/tracks/{track}", headers={"Range": "bytes=0-99"}
            )
            self.assertEqual((r.status_code, len(r.content)), (206, 100))
        self.assertEqual(self.upload("A", build="GRCh38").status_code, 422)
        self.assertEqual(
            self.client.get("/api/missing/tracks/ref.2bit").status_code, 404
        )

    def test_clinical_reference(self):
        key = "clinvar-v3"
        q = "Can you show me any pathogenic or likely pathogenic variants?"
        hits = self.search(q, key=key)
        self.assertEqual(hits["total"], 36)
        self.assertEqual(
            {r["category"] for r in hits["rows"]},
            {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"},
        )
        self.assertTrue(all(r["review"] and r["clin"] for r in hits["rows"]))
        hit = self.search(q, "And then any that have a deletion", key=key)
        self.assertEqual(hit["total"], 18)
        self.assertEqual(
            self.search("Show pathogenic gene variants", key=key)["total"], 12
        )
        self.assertEqual(
            self.search("Show likely pathogenic variants", key=key)["total"], 12
        )
        self.assertEqual(
            self.search("Show HIGH or MODERATE impact variants", key=key)["total"], 72
        )
        self.assertEqual(
            self.search("Show ANN HIGH impact variants", key=key)["total"], 39
        )
        self.assertEqual(self.search(q)["total"], 0)

    def test_safety(self):
        key = self.upload("B").json()["id"]
        for words in (
            "Pathogenic variants",
            "Likely pathogenic",
            "high impact variants",
            "show ANN",
            "Show STRs",
            "Show missense variants",
            "rank variants",
        ):
            r = self.client.post(f"/api/{key}/search", json={"history": [words]})
            self.assertEqual(r.status_code, 422, words)
        sites = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        rows = b"2\t100\t.\tA\tG,T\t.\tPASS\tCLNSIG=Pathogenic;ANN=T|stop_gained|HIGH|BRCA2\n2\t101\t.\tA\tG\t.\tPASS\tCLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic(1)\n"
        key = self.upload(data=sites + rows).json()["id"]
        self.assertEqual(self.search("Pathogenic variants", key=key)["total"], 0)
        self.assertEqual(self.search("Show conflicting variants", key=key)["total"], 1)
        self.assertEqual(
            self.search("Show HIGH impact variants", key=key)["rows"][0]["alt"], "T"
        )

    def load_rows(self, rows, defs=""):
        data = (
            "##fileformat=VCFv4.2\n"
            + defs
            + "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT Demo\n".replace(" ", "\t")
            + rows.replace(" ", "\t")
        )
        res = self.upload(data=data.encode())
        self.assertEqual(res.status_code, 200, res.text[:200])
        return res.json()["id"]

    def test_same_allele_gene_transcript(self):
        key = self.load_rows(
            """17 41198000 . A C,T . PASS CLNSIG=Likely_pathogenic,Benign;ANN=C|missense_variant|MODERATE|BRCA1|||TX1,C|stop_gained|HIGH|BRCA1|||TX2,C|splice_donor_variant|HIGH|BRCA2|||TX3,T|synonymous_variant|LOW|BRCA1|||TX4 GT 1/2
17 41198004 . CG C . PASS GENE=BRCA1;CLNSIG=Benign GT 0/1
""",
            '##INFO=<ID=CLNSIG,Number=A,Type=String,Description="Germline significance">\n',
        )
        self.assertEqual(
            self.search("Likely pathogenic variants", "Only low impact", key=key)[
                "total"
            ],
            0,
        )
        self.assertEqual(
            self.search("Show HIGH impact missense variants", key=key)["total"], 0
        )
        self.assertEqual(
            self.search("Show HIGH impact splice donor variants in BRCA1", key=key)[
                "total"
            ],
            0,
        )
        self.assertEqual(
            self.search("Show likely pathogenic variants", "Only deletions", key=key)[
                "total"
            ],
            0,
        )
        hit = self.search(
            "Show genes with likely pathogenic variants and a deletion", key=key
        )
        self.assertEqual([r["gene"] for r in hit["rows"]], ["BRCA1"])
        self.assertEqual(
            self.search("Show moderate impact missense variants in BRCA1", key=key)[
                "rows"
            ][0]["alt"],
            "C",
        )
        self.assertEqual(
            self.search("Show benign small deletions", key=key)["total"], 1
        )
        self.assertEqual(
            self.search("Show benign structural deletions", key=key)["total"], 0
        )

    def test_mixed_repeat_and_sv(self):
        key = self.load_rows(
            """1 2005 . C <STR2>,<STR10> . PASS END=2008;RU=CAG;REPID=example;GENE=HTT,HTT GT:REPCN 1/2:2/10
1 2121 . G <DEL> . PASS SVTYPE=DEL;END=2500;GENE=HTT GT 0/1
1 3412 . A ACCC,ACCCCC . PASS TRID=TR;MOTIFS=C GT:AL:MC 2|1:5,3:5,3
1 3530 . A ACACAC . PASS TRID=TR2;MOTIFS=CA,C GT:AL:MC 0/1:1,5:0_1,2_1
1 3600 . A AG . PASS . GT 0/1
""",
            '##INFO=<ID=GENE,Number=A,Type=String,Description="Gene symbol per ALT">\n',
        )
        self.assertEqual(self.search("Show SVs", key=key)["total"], 1)
        self.assertEqual(self.search("Show me STRs", key=key)["total"], 5)
        self.assertEqual(
            self.search("Show all short tandem repeats in HTT", key=key)["total"], 2
        )
        self.assertEqual(self.search("Show SVs and STRs", key=key)["total"], 6)
        r = self.search(
            "Show CAG repeats", "Only those with at least 10 repeats", key=key
        )
        self.assertEqual(
            [(row["alt"], row["copies"]) for row in r["rows"]], [("<STR10>", 10)]
        )
        self.assertEqual(r["rows"][0]["stop"], 2008)
        rows = self.search("Show STRs", key=key)["rows"]
        self.assertEqual([r["copies"] for r in rows], [2, 10, 3, 5, None])
        self.assertEqual(rows[-1]["repeat_data"]["MC"], "0_1,2_1")

    def test_csq_and_transcript_pairing(self):
        key = self.load_rows(
            """17 41204799 . C T,A . PASS CSQ=T|synonymous_variant|LOW|BRCA1|TX1|1,A|stop_gained|HIGH|BRCA1|TX2|2 GT 0/1
""",
            '##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Feature|ALLELE_NUM">\n',
        )
        self.assertEqual(
            self.search("Show CSQ low impact variants", key=key)["total"], 1
        )
        self.assertEqual(self.search("Show high impact variants", key=key)["total"], 0)
        r = self.client.post(
            f"/api/{key}/search", json={"history": ["Show ANN HIGH variants"]}
        )
        self.assertEqual(r.status_code, 422)

    def test_public_repeats(self):
        key = "repeats-v3"
        self.assertEqual(self.search("Show STRs", key=key)["total"], 24)
        self.assertEqual(
            self.search("Show STRs with more than 10 repeats", key=key)["total"], 16
        )
        hit = self.search("Show CAG repeats", key=key)
        self.assertEqual(hit["rows"][0]["copies"], 11.7)
        self.assertEqual(hit["rows"][0]["pos"], 45770204)

    def test_candidate_pairs(self):
        key = self.load_rows(
            """17 41200000 . G A . PASS GENE=BRCA1 GT:PS 0|1:10
17 41200100 . A T . PASS GENE=BRCA1 GT:PS 0|1:10
17 41200200 . G <DEL> . PASS GENE=BRCA1;END=41200280 GT:PS 1|0:10
17 41200300 . A <DUP> . PASS GENE=BRCA1;END=41200380 GT:PS 1|0:11
17 41200400 . G A . PASS GENE=BRCA1 GT 1/1
17 41200500 . G A . PASS GENE=BRCA2 GT 0/1
17 41200600 . G A,C . PASS . GT 1/2
17 41200700 . A G . PASS GENE=BRCA1 GT 0
""".replace("17 41200600", "2 200")
        )
        q = "Show me compound het SNV or SV pairs"
        out = self.search(q, key=key)
        self.assertEqual((out["total"], out["trans"]), (5, 2))
        self.assertEqual(
            self.search("Show compound heterozygous SNVs", key=key)["total"], 0
        )
        self.assertEqual(self.search("Show comp het SV pairs", key=key)["total"], 1)
        self.assertEqual(
            self.search("Show compound het SNV and SV pairs", key=key)["total"], 4
        )
        self.assertEqual(self.search(q, "Only in trans", key=key)["total"], 2)
        self.assertEqual(self.search(q, "Only unresolved phase", key=key)["total"], 3)
        # The DEL pairs with two SNVs and one DUP.
        matches = self.search(q, "Only those with a deletion", key=key)
        self.assertEqual(matches["total"], 3)
        self.assertEqual(
            sorted((r["first"]["kind"], r["second"]["kind"]) for r in matches["rows"]),
            [("DEL", "DUP"), ("SNV", "DEL"), ("SNV", "DEL")],
        )
        self.assertTrue(
            all(row["first"]["pos"] != row["second"]["pos"] for row in out["rows"])
        )

    def test_phase_set_source_isolation(self):
        prefix = (
            "##fileformat=VCFv4.2\n#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT X\n"
        )
        files = [
            ("vcf", ("same.vcf", (prefix + r).replace(" ", "\t").encode()))
            for r in [
                "1 100 . G A . PASS GENE=TEST GT:PS 0|1:42\n",
                "1 200 . T <DEL> . PASS GENE=TEST;END=300 GT:PS 1|0:42\n",
            ]
        ]
        key = self.client.post(
            "/api/import", files=files, data={"assembly": "GRCh37"}
        ).json()["id"]
        q = "compound het snv or sv"
        self.assertEqual(self.search(q, key=key)["rows"][0]["phase"], "unresolved")
        for k in (key, "clinvar-v3"):
            r = self.client.post(
                f"/api/{k}/search", json={"history": [q, "Only in trans"]}
            )
            self.assertEqual(r.status_code, 422)
        self.assertEqual(self.search(q)["trans"], 0)
