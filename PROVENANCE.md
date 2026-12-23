# Data provenance and verification

The local checkout was tested on 22 December 2026 on Apple Silicon running Docker Desktop. All live integration data came from public resources. Small artificial records in tests cover cases such as two samples carrying different alternate alleles. No patient files were used.

## Public inputs

- [NIST Genome in a Bottle](https://www.nist.gov/programs-projects/genome-bottle), sample HG002 / NA24385, GRCh37. Small variants are the [v4.2.1 autosomal benchmark VCF](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh37/HG002_GRCh37_1_22_v4.2.1_benchmark.vcf.gz). The second input is the [v0.6 Tier 1 SV VCF](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/NIST_SVs_Integration_v0.6/HG002_SVs_Tier1_v0.6.vcf.gz). This subset is for interface testing only. The selection was made by gene span and PASS status, without applying a benchmark confidence BED.
- Alignments come from [HG002.hs37d5.60x.1.bam and BAI](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/). The BAM has no SM tag. Identity here is based on the public source path and filename. Source platform is Illumina HiSeq with Novoalign. The demo BAM contains selected intervals only.
- [NCBI ClinVar GRCh37 VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/) with header date 2026-12-15. Only exact chromosome, POS, REF and ALT matches supply a Variation ID in the prepared demo. The [NCBI link format](https://www.ncbi.nlm.nih.gov/clinvar/docs/linking/) distinguishes Variation IDs from Allele IDs. Imports do not fetch ClinVar or automatically join a remote database.
- [UCSC hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/) and [UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/). For each, database/ncbiRefSeq.txt.gz is reduced to the minimum transcript start and maximum transcript end per gene symbol on each primary chromosome, without strand or exon filtering. The BED files are zero-based, half-open. The viewer uses bigZips/*.2bit and ingestion checks primary chromosome lengths from bigZips/*.chrom.sizes. GRCh37/hg19 and GRCh38/hg38 are paired for primary nuclear chromosomes only.
- Model from [ONNX Community Qwen2.5 0.5B Instruct](https://huggingface.co/onnx-community/Qwen2.5-0.5B-Instruct/tree/22942cb7d7ba4cc81bb4673549ca4d4614469b5e) using the INT8 ONNX file and tokenizer. Base model [Qwen2.5-0.5B-Instruct](https://huggingface.co/Qwen/Qwen2.5-0.5B-Instruct). No model service or API key. CPU execution only.
- Browser bundle includes [igv.js 3.8.10](https://www.npmjs.com/package/igv/v/3.8.10), [Lucide 0.468.0](https://www.npmjs.com/package/lucide/v/0.468.0) and [Inter variable Latin 5.2.8](https://www.npmjs.com/package/@fontsource-variable/inter/v/5.2.8). See the adjacent license files in static/.

## Reproducing the subset

The demo VCF and BAM/BAI are included. A normal startup does not need the GIAB servers. To rebuild them, run `sh scripts/prepare-demo.sh` from the repository root in an environment with Python and pysam 0.24.1 with HTTPS support. This overwrites the demo and gene tables. Use a fresh checkout for a new snapshot. Existing named Docker volumes retain their original indexed demo. The scripts retain downloaded inputs in work/. The NCBI and UCSC latest-file URLs change over time. See scripts/data.sha256 for the source and demo hashes used here and scripts/model.sha256 for startup assets.

The preparation script selects biallelic PASS calls within a short list of autosomal gene spans. It takes up to two records per genotype and group (ClinVar match, other SNV or other indel) plus up to two PASS SVs per gene. It preserves the original GT, alleles, position, record ID, QUAL and FILTER. It retains selected SV fields and adds CLNVID for exact matches. Overlapping selections are deduplicated by chromosome, position and alleles. It reads approximately 450 bases either side of each position and merges nearby windows before fetching BAM alignments by range.

## Verification record for the initial RefSeq-only demo

- 268 demo calls, 35 mapped symbols, 13 structural calls, 91 linked alleles. An independent pass over the source ClinVar index verified all 91 links. The checked link for chr2 position 47,630,550, C to G, is [Variation 36573](https://www.ncbi.nlm.nih.gov/clinvar/variation/36573/). This check used the VCF and generated href. The external record page showed a browser challenge during automated access.
- The subset has 127,096 mapped alignments in 136 windows. All 268 VCF positions had at least one overlapping alignment by pysam. This is an overlap count and makes no assertion about allele support.
- The offline application suite passed eight tests. These cover the public subset, paired predicates, local model phrases, sample separation, sites-only restrictions, GRCh38 multi-file import, rejected imports, automatic BAI generation, range serving and unsupported filters.
- Playwright with Chrome exercised chat, view switching, a ClinVar href, a BRCA1 follow-up and an unavailable RNA filter. Clicking MSH2 loaded the local reference and BAM with HTTP 206 range responses and rendered coverage and stacked reads. Browser checks asserted positive coverage and packed alignment groups. No external HTTP requests were observed during this run. A separate disposable container passed a UI import without a BAI, a model-assisted deletion lookup and a switch back to the demo.
- The full GIAB small-variant test uses a separate temporary index and does not add a dataset to the user's workspace. It exercises whole-file ingestion and first-page queries. It is not a whole-genome BAM upload or multi-user load test.

### Original offline benchmark

The local Docker release image indexed the HG002 GRCh37 v4.2.1 autosomal file containing 4,033,796 VCF records and 4,080,864 carried alternate alleles in 71.77 seconds. The cold BRCA1 SNV search returned 17 calls in 1.92 seconds including model initialization. First-page searches after warmup took 0.72 seconds for all variants and 0.76 seconds for all genes, with 23,845 distinct mapped symbols. Timings are from one local run, exclude file transfer and will vary with hardware and data.

## Annotation, STR and pair update

The v3 demos are prepared separately from the original 268-call base fixture. Source and output hashes are in scripts/annotations.sha256. Only prepared examples are bundled in the runtime. User imports never run SnpEff, download labels, or transmit queries.

- AnnotatedHG002.GRCh37.vcf adds CLNSIG, CLNREVSTAT and CLNDN only at the 91 exact ClinVar allele and identifier matches. The public small-variant calls have unphased GTs and no usable PS. The same 268 calls now map to 41 symbols using ANN with RefSeq fallback. The four-gene heterozygous SNV plus structural deletion example has 18 matching calls under this mapping. No pathogenic or likely pathogenic aggregate label is present.
- ClinicalExamples.GRCh37.vcf contains 79 selected GRCh37 reference sites from the same ClinVar snapshot, including BRCA1, BRCA2, CFTR, HBB, MSH2 and TP53. Selection used consequence, label, size and allele type for coverage of lookup examples. The sample is deliberately enriched for examples and is unsuitable for prevalence estimates. [ClinVar classification terms](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/) describe the source fields.
- SnpEff 5.4c with database GRCh37.75 (v5_0 archive) generated ANN for both fixtures. The script disables upstream, downstream and intergenic effects. [SnpEff annotation format](https://pcingola.github.io/SnpEff/snpeff/inputoutput/) describes the fields. Transcript annotations and gene-span overlap can produce different symbol sets.
- Repeats.vcf contains 24 selected, biallelic, PASS calls with short TRF motifs and nonzero copy differences from [GIAB HG002 GRCh38 TandemRepeats v1.0.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/TandemRepeats_v1.0/GRCh38/). TRFcopies is the reported consensus alignment copy count. The import tests also cover [ExpansionHunter-style REPCN](https://github.com/Illumina/ExpansionHunter/blob/master/example/output/repeats.vcf) and [TRGT-style MC](https://github.com/PacificBiosciences/trgt/blob/main/docs/vcf_files.md) using controlled multi-allelic fixtures.
- Sixteen offline API tests passed. Chrome verified an HG002 pair's second locus in IGV, the 36-site ClinVar P/LP query, narrowing to 18 deletions, HIGH impact, detail panels and STR count and motif lookups. Diploid phase behavior was tested using controlled calls, including two files with identical names and matching PS values that must remain unresolved. There were no external requests in the browser run.

### Optional fixture regeneration

Prepare the base inputs first as described above. The local checkout already includes the required cached data. With Java 21 and pysam, run the following from the repository root to regenerate all three annotated fixtures. The public latest-core URL can change. Verify the version and checksums before reproducing a historical run.

```sh
. scripts/sources.sh
curl -fL "$root/$tandem" -o work/tr.gz
curl -fL "$root/$tandem.tbi" -o work/tr.tbi
curl -fL https://snpeff-public.s3.amazonaws.com/versions/snpEff_latest_core.zip -o work/eff.zip
unzip -qo work/eff.zip -d work/eff
(cd work/eff/snpEff && java -jar snpEff.jar download -v GRCh37.75)
python3 scripts/annotations.py
shasum -a 256 -c scripts/annotations.sha256
```

## Demo videos

The videos use the public examples described above, captured from the local application. The edits reframe the original browser UI and animate the cursor, highlighting and titles. The helix is illustrative.

Music is an excerpt of [Make Funk by HoliznaCC0](https://freemusicarchive.org/music/holiznacc0/bassic/make-funk/) from Free Music Archive, [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). Tempo and levels were adjusted for the edit. The click, typing, impact and transition sounds are from the HyperFrames sound effects bundle, credited to Pixabay under the [Pixabay Content License](https://pixabay.com/service/license-summary/).

English narration was generated locally using Kokoro-82M via kokoro-onnx with the af_heart and af_bella voices. The MP4 includes the narration and background music. The SRT is a separate caption file.
