#!/usr/bin/env bash
# Run from the adipo-slamseq repository root with bash pileups.sh
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=results/qc/igv_apa
mkdir -p "$out"
cp "$here/regions.bed" "$out/regions.bed"
printf 'chr1\t4772000\t4787000\nchr1\t51464000\t51480000\nchr1\t155774000\t155815000\n' > "$out/windows.bed"
awk '$1=="chr1" && $4<=155815000 && $5>=4772001 && (($4<=4787000 && $5>=4772001) || ($4<=51480000 && $5>=51464001) || ($4<=155815000 && $5>=155774001))' work/refs/gencode.vM25.annotation.gtf > "$out/M25.gtf"
test -s "$out/M25.gtf"
if ! command -v samtools >/dev/null; then
  for exe in work/upstream/.snakemake/conda/*/bin/samtools; do
    if [[ -x "$exe" ]] && "$exe" --version >/dev/null 2>&1; then
      export PATH="$PWD/$(dirname "$exe"):$PATH"
      break
    fi
  done
fi
command -v samtools >/dev/null || { echo 'Run with pixi exec --spec samtools bash pileups.sh' >&2; exit 1; }
for rep in A B C; do
  for day in 1 3; do
    sample=DMSO_d${day}_${rep}
    src=work/upstream/results/align/$sample.bam
    dest=$out/$sample.bam
    echo "Extracting $sample"
    # One sequential scan per genomic BAM. No source index required.
    samtools view -u -F 2308 -L "$out/windows.bed" "$src" |
      samtools sort -@ 2 -m 512M -o "$dest" -
    samtools quickcheck "$dest"
    samtools index "$dest"
    test "$(samtools view -c "$dest")" -gt 0
  done
done
tar -czf results/qc/igv_apa.tar.gz -C "$out" regions.bed M25.gtf DMSO_d[13]_[ABC].bam{,.bai}
echo 'Ready: results/qc/igv_apa.tar.gz'
