#!/bin/sh
# Bootstrap optional large files on a fresh checkout. Never sends local data.
set -eu
url=https://huggingface.co/onnx-community/Qwen2.5-0.5B-Instruct/resolve/22942cb7d7ba4cc81bb4673549ca4d4614469b5e
mkdir -p model assets
fetch() {
    if [ ! -f "$2" ]; then
        curl -fL --retry 3 "$1" -o "$2.part"
        mv "$2.part" "$2"
    fi
}
fetch "$url/tokenizer.json" model/tokenizer.json
fetch "$url/onnx/model_int8.onnx" model/model_int8.onnx
for g in hg19 hg38; do
    fetch "https://hgdownload.soe.ucsc.edu/goldenPath/$g/bigZips/$g.2bit" "assets/$g.2bit"
done
if command -v sha256sum >/dev/null; then
    sha256sum -c scripts/model.sha256
else
    shasum -a 256 -c scripts/model.sha256
fi
