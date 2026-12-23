#!/bin/sh
# Optional maintainer tool. The image uses the already prepared public subset.
set -eu
. scripts/sources.sh
mkdir -p work demo assets
fetch() {
    [ -f "work/$2" ] || curl --retry 3 -fL "$1" -o "work/$2"
}
fetch "$root/$vcf" small.gz
fetch "$root/$vcf.tbi" small.tbi
fetch "$root/$sv" sv.gz
fetch "$clin" clin.gz
fetch "$clin.tbi" clin.tbi
fetch "$root/$bam.bai" reads.bai
for g in hg19 hg38; do
    fetch "https://hgdownload.soe.ucsc.edu/goldenPath/$g/database/ncbiRefSeq.txt.gz" "$g.gz"
    fetch "https://hgdownload.soe.ucsc.edu/goldenPath/$g/bigZips/$g.chrom.sizes" "$g.sizes"
done
python3 scripts/demo.py "$root/$bam"
