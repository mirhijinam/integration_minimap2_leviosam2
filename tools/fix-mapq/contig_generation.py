#!/usr/bin/env python3

"""Генерация контигов с вариантами и UCSC chain для leviosam2.

python3 contig_generation.py \\
    <ref.fa> <variants.vcf> <out_ref_with_contigs.fa> <out_lift.chain> <ref.fa.fai>

1. Делеции. Правый фланг начинается после всего REF (pos + len(REF)), а не
   после первой базы. Иначе удаляемые базы остаются в контиге, и он совпадает
   с окном референса.
2. Chain. Координаты half-open 0-based, как требует UCSC / leviosam2:
   tEnd = длина контига, а не len-1. Размеры блоков считаются из реальных
   флангов, а не из захардкоженной «456». Для делеции пишется dq > 0, а не
   отрицательный dt.
3. Имена хромосом. В chain уходит имя из VCF, а не contig_header[1:5]
   (из-за которого chr10/chr11/... превращались в chr1).
"""

import subprocess
import sys
import textwrap
import time

LEFT = 455
RIGHT = 524


def die(msg):
    print(msg, file=sys.stderr)
    sys.exit(1)


def load_fai(path):
    lengths = {}
    with open(path) as fai:
        for line in fai:
            cols = line.strip().split()
            if len(cols) >= 2:
                lengths[cols[0]] = int(cols[1])
    return lengths


def faidx(ref_fa, chrom, start, end):
    """1-based inclusive slice. Пустой интервал → пустая строка."""
    if start > end or end < 1:
        return ""
    start = max(1, start)
    region = f"{chrom}:{start}-{end}"
    ps = subprocess.run(
        ["samtools", "faidx", ref_fa, region],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    if ps.returncode != 0:
        die(f"samtools faidx не смог вырезать {region}: {ps.stderr.strip()}")
    seq = []
    for line in ps.stdout.splitlines():
        if not line.startswith(">"):
            seq.append(line.strip())
    return "".join(seq)


def copy_fasta(src, dst):
    with open(src) as inf, open(dst, "w") as out:
        for line in inf:
            out.write(line)


def write_fasta_record(out, name, seq, width=70):
    out.write(f">{name}\n")
    for i in range(0, len(seq), width):
        out.write(seq[i:i + width] + "\n")


def chain_header(score, t_name, t_size, t_start, t_end,
                 q_name, q_size, q_start, q_end, chain_id):
    return (
        f"chain {score} {t_name} {t_size} + {t_start} {t_end} "
        f"{q_name} {q_size} + {q_start} {q_end} {chain_id}\n"
    )


def write_variant_chain(out, contig_name, contig_len, chrom, chrom_len,
                        q_start, q_end, left_len, ref, alt, chain_id):
    """Два блока вокруг якоря VCF (первая база REF/ALT общая).

    tName = контиг (source для leviosam2), qName = хромосома (target).
    """
    size1 = left_len + 1
    dt = max(0, len(alt) - len(ref))
    dq = max(0, len(ref) - len(alt))
    size2 = contig_len - size1 - dt
    if size1 < 1 or size2 < 0:
        die(f"некорректные блоки chain для {contig_name}: "
            f"size1={size1} size2={size2} dt={dt} dq={dq} contig_len={contig_len}")

    consumed_t = size1 + dt + size2
    consumed_q = size1 + dq + size2
    if consumed_t != contig_len:
        die(f"{contig_name}: блоки покрывают {consumed_t} баз контига из {contig_len}")
    if q_start + consumed_q != q_end:
        die(f"{contig_name}: блоки покрывают q[{q_start},{q_start + consumed_q}), "
            f"ожидалось qEnd={q_end}")

    out.write(chain_header(
        contig_len, contig_name, contig_len, 0, contig_len,
        chrom, chrom_len, q_start, q_end, chain_id,
    ))
    if dt == 0 and dq == 0:
        # SNP / MNP одинаковой длины: один непрерывный блок
        out.write(f"{contig_len}\n\n")
    else:
        out.write(f"{size1} {dt}\t{dq}\n{size2}\n\n")


def write_identity_chain(out, chrom, chrom_len, chain_id):
    out.write(chain_header(
        chrom_len, chrom, chrom_len, 0, chrom_len,
        chrom, chrom_len, 0, chrom_len, chain_id,
    ))
    out.write(f"{chrom_len}\n\n")


def main(argv):
    if len(argv) != 6:
        die(
            "usage: contig_generation.py "
            "<ref.fa> <variants.vcf> <out_ref_with_contigs.fa> "
            "<out_lift.chain> <ref.fa.fai>"
        )
    ref_fa, vcf_path, out_fa, out_chain, fai_path = argv[1:]
    fai = load_fai(fai_path)
    if not fai:
        die(f"пустой или нечитаемый .fai: {fai_path}")

    copy_fasta(ref_fa, out_fa)
    chain_id = 1
    n_contigs = 0
    seen_names = set()

    with open(vcf_path) as vcf, open(out_fa, "a") as fasta_out, open(out_chain, "w") as chain_out:
        for line in vcf:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split()
            if len(cols) < 5:
                die(f"битая строка VCF: {line.rstrip()}")
            chrom, pos_s, _vid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
            # Берём первый ALT, если запись мультиаллельная
            alt = alt.split(",")[0]
            if chrom not in fai:
                die(f"хромосома {chrom} из VCF отсутствует в {fai_path}")
            pos = int(pos_s)
            chrom_len = fai[chrom]
            if pos < 1 or pos > chrom_len:
                die(f"{chrom}:{pos} вне хромосомы длины {chrom_len}")

            left_start = max(1, pos - LEFT)
            left_end = pos - 1
            right_start = pos + len(ref)
            right_end = min(chrom_len, pos + len(ref) - 1 + RIGHT)

            left = faidx(ref_fa, chrom, left_start, left_end)
            right = faidx(ref_fa, chrom, right_start, right_end)
            contig_seq = left + alt + right
            contig_name = f"{chrom}_contig_{pos}"
            if contig_name in seen_names:
                n = 2
                while f"{contig_name}_{n}" in seen_names:
                    n += 1
                contig_name = f"{contig_name}_{n}"
            seen_names.add(contig_name)

            write_fasta_record(fasta_out, contig_name, contig_seq)

            q_start = left_start - 1          # 0-based
            q_end = right_end                 # 0-based exclusive == 1-based inclusive end
            write_variant_chain(
                chain_out, contig_name, len(contig_seq),
                chrom, chrom_len, q_start, q_end,
                len(left), ref, alt, chain_id,
            )
            chain_id += 1
            n_contigs += 1

        for chrom, chrom_len in fai.items():
            write_identity_chain(chain_out, chrom, chrom_len, chain_id)
            chain_id += 1

    print(f"контигов: {n_contigs}, chain-записей: {chain_id - 1}")


if __name__ == "__main__":
    t0 = time.time()
    main(sys.argv)
    print(f"Программа выполнялась {time.time() - t0:.2f} секунд")
