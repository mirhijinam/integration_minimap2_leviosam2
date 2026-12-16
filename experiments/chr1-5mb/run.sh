#!/usr/bin/env bash
# Каждый запуск работает в новом каталоге. Сохранённые входы и результаты не меняются.
set -euo pipefail
export LC_ALL=C

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
if (( $# > 1 )) || [[ $# == 1 && ${1:-} != --external ]]; then
    echo "Usage: bash $0 [--external]" >&2
    exit 2
fi
for tool in python3 samtools gzip make; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
if [[ ${1:-} == --external ]] && [[ $(leviosam2 --version 2>/dev/null) != 0.5.0 ]]; then
    echo '--external requires LevioSAM2 0.5.0 in PATH' >&2
    exit 1
fi

flags=(-j4 LEVIOSAM=1)
case "$(uname -m)" in arm64|aarch64) flags+=(aarch64=1) ;; esac
make -s -C "$root" "${flags[@]}" minimap2

work=$(mktemp -d "${TMPDIR:-/tmp}/mm2-chr1.XXXXXXXX")
cd "$work"
echo "work=$PWD"
trap 'echo "Experiment failed. Check the logs in $PWD" >&2' ERR
cp "$root/minimap2" .
gzip -dc "$here/input/ref.fa.gz" > ref.fa
gzip -dc "$here/input/reads.fq.gz" > reads.fq
samtools faidx ref.fa
python3 "$root/tools/fix-mapq/contig_generation.py" ref.fa "$here/input/variants.vcf" \
    ref_c.fa generated.chain ref.fa.fai > /dev/null
# Убираем пустую строку после последней записи, чтобы файл совпадал со снимком в Git.
sed '${/^$/d;}' generated.chain > lift.chain
./minimap2 -v 2 -x sr -d ref_c.mmi ref_c.fa 2> index.log

align=(./minimap2 -v 2 -ax sr -t 4)
"${align[@]}" ref_c.mmi reads.fq 2> mapped.log | samtools sort -o mapped.bam -
"${align[@]}" --lift-chain lift.chain --lift-gap 20 ref_c.mmi reads.fq 2> integrated.log |
    samtools sort -o integrated.bam -
"${align[@]}" ref.fa reads.fq 2> direct.log | samtools sort -o direct.bam -

if [[ ${1:-} == --external ]]; then
    echo 'Running LevioSAM2 0.5.0 on mapped.bam'
    leviosam2 index -c lift.chain -p lift -F ref.fa.fai 2>&1 |
        sed '/^\[I/d' > levio-index.log
    leviosam2 lift -C lift.clft -a mapped.bam -p external -O bam -t 4 -G 20 2>&1 |
        sed '/^\[I/d' > levio-lift.log
    samtools sort -o leviosam2.bam external.bam
else
    echo 'Using saved LevioSAM2 output'
    cp "$here/output/leviosam2.bam" .
fi
samtools quickcheck mapped.bam integrated.bam direct.bam leviosam2.bam
python3 "$here/report.py"
