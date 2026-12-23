# VariantGlance

Explore local human VCF calls and inspect optional BAM reads. Lookup only. This tool has no clinical validation, diagnosis, interpretation, prioritization or report generation.

[![Watch VariantGlance load public HG002 data, find SNV and deletion matches, open IGV, and search candidate pairs, ClinVar and STRs](docs/VariantGlance-Demo.gif)](docs/VariantGlance-Demo.mp4)

[Watch the narrated 38-second demo in full HD](docs/VariantGlance-Demo.mp4) · [English captions](docs/VariantGlance-Demo.en.srt) · [Try the searches](#try-the-included-demo) · [Public data sources](PROVENANCE.md)

One Docker container runs the small Qwen2.5 0.5B model and searches your files locally. Queries and files stay on your machine. Setup downloads the model and references. Opening a ClinVar link sends the selected identifier to NCBI.

The video uses a public HG002 subset, separate ClinVar reference sites and a separate HG002 repeat set. The compound-het candidates shown have unresolved phase.

## Start

Run these commands in a terminal with Docker Engine or Docker Desktop, Compose v2, curl and sha256sum or shasum.

```sh
git clone https://github.com/Priyesh000/Variant-Glance.git
cd Variant-Glance
./start.sh
```

Open [VariantGlance](http://127.0.0.1:8731). The launcher checks the model and both references against SHA-256 digests, builds one CPU container and waits for it to become healthy. A fresh checkout downloads about 2.2 GB of reference and model assets plus Docker layers. The prepared local checkout already has the large files. Allow extra disk for input files, temporary copies, intermediate rows and Docker storage. The tested machine provided about 8 GB to Docker.

Use `docker compose stop` to stop and `docker compose start` to resume the existing install offline. Use `docker compose logs --tail 50` for startup errors. The service binds only to 127.0.0.1. The app has no account system or encrypted storage. Use on a trusted single-user workstation with public or appropriately authorized data. Keep it off shared networks. Anyone with access to the service can browse all imported datasets.

## Try the included demo

The public HG002 selection has 268 alternate calls, 41 mapped gene symbols, 13 SVs and 91 ClinVar links. This is a deliberately selected subset with short read windows. Absence in this demo says nothing about a whole genome.

1. Ask “Show variants in BRCA1”. Follow with “Only heterozygous” or “Only with ClinVar links”.
2. Ask “Genes with a heterozygous SNV and a deletion”. This returns BRAF, FANCA, MSH2 and NF1 in this subset. Switch to **Variants** for the 18 matching calls. The two predicates must match the same gene within one imported sample. They make no assertion about phase.
3. Ask “Show variants where a stretch of DNA is missing”. Check that the applied filter says **DEL**. Try “Show SVs on chromosome 17” or “Show PASS SNVs in BRCA1, BRCA2”.
4. Click a gene or the IGV button to center on the position. Grouped genes open their first matching call in input order. Click elsewhere on the row to see its details, including mapping source. ClinVar IDs open NCBI in a new tab and send that identifier to NCBI. No ClinVar request runs automatically.
5. Click a chromosome to narrow the current results. The bars count distinct matched calls on primary chromosomes. Hover for counts. Start a new search with “Show” or use the new-chat button.

## Clinical, transcript and repeat lookups

The three example datasets are independent. Use the dataset menu to switch. The quick filters run the same lookups as chat. A row opens its annotation details. A gene or coordinate button opens IGV at that position.

| Try this | Result |
|---|---|
| [ClinVar examples](http://127.0.0.1:8731/?demo=clinvar) → “Show pathogenic or likely pathogenic variants” | 36 of 79 selected reference sites. These records have no sample genotypes. |
| “And then any that have a deletion” | 18 matching deletion calls, including short sequence deletions. “Only structural deletions” restricts to DEL. |
| “Show genes with pathogenic variants and a deletion” | Genes with a pathogenic call and a deletion anywhere in that gene in this dataset. The calls can be different. The returned rows are the pathogenic matches. |
| “Show ANN HIGH or MODERATE impact variants” | Matches at least one reported transcript with either impact. Try “Only missense” to constrain the same transcript. |
| [STR examples](http://127.0.0.1:8731/?demo=str) → “Show CAG repeats” | One CAG motif in this HG002 subset. “Show STRs with more than 10 repeats” matches 16 alternate calls. |
| “Show SVs and STRs” | Union of both categories. An STR-annotated SV counts once in the returned calls. |

**ClinVar.** Pathogenic and likely pathogenic alone match separate aggregate labels. Their combined query includes both plus Pathogenic/Likely pathogenic. Also supported are benign, likely benign, VUS and conflicting. The app reads CLNSIG or CLINVAR_CLNSIG, never a substring of conflicting submissions or a guess from an impact. It displays the supplied review status and conditions when present. Condition names are record metadata. A reference match does not establish a diagnosis or clinical relevance for a sample.

**Transcript data.** Supported impacts are HIGH, MODERATE, LOW and MODIFIER. Smaller sequence changes are a separate concept. The index reads allele-matched SnpEff ANN and header-described VEP CSQ. Multiple transcripts and overlapping symbols may be present. Click a row for consequence, transcript ID and reported coding or protein HGVS. Combined impact and consequence filters must hold on one transcript of the matched allele and gene. Imports use only supplied annotations. There is no automatic annotation of unannotated user files.

**Repeat data.** Use a genotyped VCF with explicit STR alleles, RU/REPCN, TRGT MOTIFS/MC or TRF repeat fields. Each distinct carried alternate allele counts once. A 1/2 genotype can yield two rows. Reference-only and incomplete genotypes are skipped. Motifs are literal, without reverse complementation or rotation. REPCN and single-motif MC counts follow genotype order. Comparable numeric counts can also come from a symbolic STR count, RPA, or TRFcopies. TRFcopies describes the aligned repeat and may be fractional. Base-pair lengths and multi-motif MC values stay visible as caller data and are excluded from numeric copy comparisons. No expansion or disease thresholds are inferred. The app does not parse arbitrary repeat BED, JSON or TSV formats.

## Quality, frequency and inheritance

These filters appear when the imported VCF carries the values. Earlier imports need a new import. The bundled HG002 demo has genotypes only. The STR demo has depth and allele fraction.

| Try this | Meaning |
|---|---|
| “Show SNVs with depth at least 20 and GQ over 50” | Depth is FORMAT DP, else the AD or DR/DV total, else INFO DP in single-sample files. GQ is FORMAT GQ. |
| “Only allele fraction under 20%” | Fraction of reads carrying the ALT: FORMAT AF or VAF, else computed from AD or DR/DV. INFO AF is never used, because it is often a cohort frequency. |
| “Show rare missense variants” | gnomAD frequency under 1%, or no gnomAD value. “Show variants absent from gnomAD” selects calls with no value. |
| “Show de novo variants” | ALT absent from both complete parental genotypes. Also paternal, maternal, biparental and Mendelian errors. |

**gnomAD.** Frequencies come only from annotations already in the VCF, such as gnomAD_AF, gnomADe_AF, AF_gnomad or the VEP CSQ fields. The highest overall exome or genome value is used. Population-specific fields are ignored. Absent can also mean that the annotation step did not cover the site.

**Inheritance.** De novo calls are candidates only. Many are missed parental calls, so add “Only parent depth at least 10” and look at the reads. Calls where either parent carries the allele in a way that fits both are ambiguous, and missing parental genotypes are unknown. On X, a haploid or homozygous alternate child genotype is treated as maternal, so review homozygous X calls in daughters. Pseudoautosomal regions are not handled separately.

## Compound-heterozygous candidates

Open [HG002 candidate pairs](http://127.0.0.1:8731/?demo=pairs). Ask “Show compound het SNV or SV pairs”, then “Only mixed pairs”. The first lookup includes SNV + SNV, SNV + SV and SV + SV. “Show compound het SNV and SV pairs” selects mixed pairs directly. “Only those with a deletion” requires a structural deletion on at least one side. Gene, chromosome, PASS, significance and impact constraints apply to both calls. Both loci are clickable in the table. Details includes each genotype, phase set, file and gene source.

Pairs require two distinct positions on the same chromosome, gene and imported sample with diploid heterozygous GT. Candidate SVs include DEL, DUP, INV, INS, CNV and generic SV, excluding paired breakends, translocations and repeat annotations. Identical representations are collapsed. Different representations of one event are not normalized. Intronic overlaps can qualify. If the estimated search exceeds three million combinations, narrow it by gene, chromosome or annotation.

**Phase is conservative.** Opposite haplotypes require one call inherited from each parent in a trio, or two phased GTs in the same input file with the same explicit numeric PS. If the two disagree, the pair stays unresolved. Same-haplotype pairs are excluded. Cross-file, duplicated or insufficient phase evidence stays unresolved. “Only in trans” requires comparable phase evidence. This screen does not infer phase from reads. A candidate is neither a confirmed compound-heterozygous finding nor a statement of pathogenicity. See the [VCF phase-set specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf#page=6).

The bundled HG002 calls yield 171 candidate pairs across 31 symbols, including 27 mixed pairs in six genes. All are unresolved. Controlled test records exercise opposite haplotypes, same haplotypes and missing or mismatched phase sets.


## Import

The current index is Parquet v4. Earlier imports remain available for their existing searches. Reimport the original VCFs and optional BAM to enable fields absent from an older index. The bundled demos update automatically.

Select **Import data**, choose GRCh37 or GRCh38, and supply one or more VCF, gzip or BGZF VCF files from one sample. Separate small-variant, SV and STR VCF files can go together. Enter the exact sample name for multi-sample VCFs. Import other samples separately. Sites-only files go in their own dataset. A new import creates a new dataset, even for an identical sample name. The selector resets the chat and active filters.

Optionally provide the matching coordinate-sorted BAM with its BAI. Missing BAI files are generated locally. The importer checks primary chromosome lengths and available read-group sample names. For BAMs without sample metadata, confirm identity yourself. Check VCF assembly before import, especially when the header has no assembly declaration. No liftover is performed. With the built-in assemblies, IGV uses local UCSC 2bit data on chromosomes 1–22, X and Y. Other contigs may be listed but have no bundled viewer. Without BAM the reference is still available.

**Data folder.** Large files can be opened without uploading them. Put them in `files/` next to compose.yaml, or point to another folder when starting:

```sh
VG_FILES=/path/to/data ./start.sh
```

The folder is mounted read-only and its VCF, BAM and FASTA files appear in the import form. VCFs are indexed as usual. A BAM stays where it is, so keep it in place: reads become unavailable if it is moved, and need a new import if it changes. A BAI beside the BAM is used, otherwise one is built in the Docker volume. Links that lead outside the folder are refused. Use the same VG_FILES value at each `./start.sh`. On Linux the files must be readable by other users, because the container runs as user 10001.

**Trios.** Supply one joint VCF containing the child and both parents. Enter the child as the VCF sample, then the father and mother samples under **Trio**. See [quality, frequency and inheritance](#quality-frequency-and-inheritance).

**Custom references.** Choose “Add custom FASTA…” as the assembly and supply a FASTA, plain or gzip. It is stored uncompressed, indexed once and offered for later imports. Allow about 3 GB for a human genome, plus temporary space during the upload. Every contig opens in IGV. Contig names may differ from the VCF and BAM only by a chr prefix. If the primary chromosome lengths match GRCh37 or GRCh38, RefSeq gene spans for that build are used. Otherwise genes come only from VCF annotations. Delete a reference from the import form once no dataset uses it.

**Phased reads.** Import samples reads across the BAM for HP and PS tags. When present, IGV groups reads by HP and colors them by PS. Reads without the tags stay in their own gray group. Use the track menu in IGV to change this, or to enable it if the tags are too rare to be sampled.

**Progress.** The import form shows the upload, conversion and indexing steps with elapsed time. In a test on an Apple Silicon laptop, 4 million calls with ten transcript annotations each (8.3 GB uncompressed) converted and indexed in under 3 minutes.

**Limits.** There is no fixed file size limit. An import stops when free disk space falls below 1 GB, or when one VCF line exceeds 64 million characters. An upload needs twice its size free, because it is held temporarily and then copied. The container may use up to 6 GB of memory, set in compose.yaml.

Each import creates a versioned, Zstandard-compressed Parquet index, a JSON manifest with source names and checksums, and optional BAM/BAI files in the named Docker volume mounted at /data. The temporary VCF copy is removed after indexing. Keep your original VCFs. Queries use DuckDB against the index. The chat stays in the current browser page. There is no account isolation or automatic expiry. Use **Dataset details** to delete one imported dataset with its index and reads. Partial copies from an interrupted import are removed at the next start. Removing the Docker data volume permanently removes all imported datasets.

## Retrieval rules and limits

- Qwen2.5 0.5B Instruct runs through local ONNX Runtime with constrained next-token scoring. It selects a results view for ambiguous requests and recognizes bounded descriptive phrases. A validator checks each proposed predicate. Known symbols and explicit terms use exact parsing. SQL is assembled from predefined predicates and bound values. The model never writes SQL or answer prose.
- This is a limited English query language. Use gene symbols, a chromosome, PASS, ClinVar link presence or significance, transcript impact, STR, heterozygous, homozygous, haploid, SNV, MNV, INDEL, SV, DEL, INS, DUP, INV, CNV, BND or TRA. Follow-ups beginning with “Only”, “Filter” or “Now” intersect previous filters. Conflicting filters require a fresh lookup. Up to 16 consecutive turns are accepted. Unsupported filters clear results and leave the last successful context intact.
- Phase filters are confined to compound-het candidates. No RNA support, disease or evidence scoring filters. QUAL and mapping quality are not searchable. The paired search applies other filters to both sets of qualifying calls. No arbitrary Boolean expressions. The active filters are shown above the table. Use “gene INS” to disambiguate the gene from an insertion.
- Each carried ALT counts once per input record. Missing or partial GTs, reference-only genotypes, spanning stars and non-reference placeholders are skipped in sample data. A 1/2 genotype retains both alleles. Sites-only inputs include alternate alleles without genotype claims. Repeated records across files are not deduplicated. All FILTER values are included unless PASS is requested.
- DEL and INS mean structural classes as supplied by the caller, symbolic ALT, or sequence length change of at least 50 bp. Smaller sequence indels use INDEL. BND uses the local breakend. The viewer centers the start of a call. Giant sequence strings are abbreviated for display. This is a lookup index with no variant normalization, transcript consequence calculation or read-based confirmation.
- Recognized annotations include GENE, GENEINFO, SYMBOL, Gene.refGene, ANN and CSQ with a SYMBOL header. Fallback is overlap of the 1-based call span with the full RefSeq gene span, including introns. Overlaps can produce multiple genes. Unmapped calls remain in the Variants view. Ambiguous multi-ALT tags are skipped unless allele association can be established. ClinVar links require a Variation ID from CLNVID or CLINVAR_VARIATION_ID, a VCV accession, or a numeric single-ALT record ID from an explicit ClinVar source. ALLELEID, rsIDs and significance strings alone never create links.

## Verify the installation

The first command runs the application tests with external networking disabled. The browser check uses Python Playwright and installed Chrome on the host. Run from the repository root.

```sh
docker run --rm --network none variant-glance:local python -m unittest discover -s tests -v
python3 -m venv work/browser-env
work/browser-env/bin/python -m pip install playwright
work/browser-env/bin/python tests/browser.py
```

Set VG_IMPORT=1 to exercise VCF and BAM upload as well. This creates a persistent copy in the selected instance. For a temporary test instance run `docker run --rm -p 127.0.0.1:8732:8000 variant-glance:local` in another terminal, then run `VG_IMPORT=1 VG_URL=http://127.0.0.1:8732 work/browser-env/bin/python tests/browser.py`. Stop that temporary container with Ctrl+C. Browser screenshots are written under output/playwright. HTTP 422 is expected in the unsupported RNA test.

For the optional full-size public benchmark, run the following. The local source file is already present in the prepared checkout.

```sh
. scripts/sources.sh
mkdir -p work
test -f work/small.gz || curl -fL "$root/$vcf" -o work/small.gz
docker run --rm --network none -v "$PWD/work/small.gz:/benchmark.gz:ro" -e PYTHONPATH=/app variant-glance:local python tests/benchmark.py
```

See [data provenance and verification](PROVENANCE.md) for source URLs and the test record.

## License

VariantGlance is open source under the [MIT License](LICENSE).

Third-party components, the bundled model and public datasets keep their own terms. See [PROVENANCE.md](PROVENANCE.md) and the license files in [static/](static/).
