#!/usr/bin/env python3
"""Сгенерировать детерминированные smoke-наборы SE и PE."""

import argparse
import random
from pathlib import Path

# Все наборы используют один синтетический chr1, девять локусов и риды по 150 bp.
# SE даёт 9 * 5 смещений * 2 цепи = 90 ридов, каждый PE-набор — 9 * 5 = 45 пар.
CHROM = "chr1"
SEED = 20260911
READ_LENGTH = 150

# На сколько оснований раньше позиции варианта начинать окно рида.
# Если вариант у донора на позиции 1000, при смещении '20' рид вырезается с позиции '980'.
OFFSETS = (20, 50, 75, 100, 130)

# 400 и 800 — длина всего фрагмента ДНК. Из его начала берём R1 длиной
# 150 оснований, из конца — R2 такой же длины.
# При длине 400 оба рида целиком помещаются в контиге. При длине 800
# рид без варианта частично или целиком лежит за пределами контига.
# Суффикс r1 или r2 показывает, какой рид перекрывает позицию варианта.
PE_CASES = {
    "pe400-r1": (400, "R1"),
    "pe400-r2": (400, "R2"),
    "pe800-r1": (800, "R1"),
    "pe800-r2": (800, "R2"),
}

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    """Возвращает обратно-комплементарную последовательность для строки ACGT."""
    return s.translate(COMPLEMENT)[::-1]


def make_reference(length, seed):
    """Строит случайный референс из A, C, G и T, воспроизводимый при том же seed."""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def build_variants(ref, spacing, first_pos):
    """Задаёт аллели в девяти локусах в координатах VCF (1-based).

    contig_* задаёт записи для построения контигов, donor_* — варианты
    синтетического образца, из которого нарезаются риды. Совпадающие
    аллели и референсный донор служат контролями для MAPQ. Различия
    по длине, типу или позиции инделя проверяют перенос и правку CIGAR.
    """
    rng = random.Random(SEED)
    variants = []
    pos = first_pos

    def ref_base(p):
        """Возвращает основание референса в позиции p, считая с единицы."""
        return ref[p - 1]

    def other_base(b):
        """Для SNP случайно выбирает одно из трёх оснований, отличных от b."""
        return rng.choice([x for x in "ACGT" if x != b])

    # SNP, одинаковый в контиге и в риде — контроль
    b = ref_base(pos)
    variants.append(dict(
        id="v1_snp", pos=pos, kind="snp", mismatch=False,
        contig_ref=b, contig_alt=other_base(b),
        donor_ref=b, donor_alt=None,  # donor_alt заполним из contig_alt
    ))
    variants[-1]["donor_alt"] = variants[-1]["contig_alt"]
    pos += spacing

    # Вставка на 2 базы в контиге и на 4 базы у донора.
    b = ref_base(pos)
    variants.append(dict(
        id="v2_ins_mismatch", pos=pos, kind="ins", mismatch=True,
        contig_ref=b, contig_alt=b + "AA",
        donor_ref=b, donor_alt=b + "AAAA",
    ))
    pos += spacing

    # Делеция 3 базы, одинаковая — контроль
    r = ref[pos - 1:pos + 3]
    variants.append(dict(
        id="v3_del", pos=pos, kind="del", mismatch=False,
        contig_ref=r, contig_alt=r[0],
        donor_ref=r, donor_alt=r[0],
    ))
    pos += spacing

    # Вставка 3 базы, одинаковая — контроль
    b = ref_base(pos)
    variants.append(dict(
        id="v4_ins", pos=pos, kind="ins", mismatch=False,
        contig_ref=b, contig_alt=b + "TGC",
        donor_ref=b, donor_alt=b + "TGC",
    ))
    pos += spacing

    # Делеция на 2 базы в контиге и на 5 баз у донора.
    r6 = ref[pos - 1:pos + 5]
    variants.append(dict(
        id="v5_del_mismatch", pos=pos, kind="del", mismatch=True,
        contig_ref=r6[:3], contig_alt=r6[0],
        donor_ref=r6, donor_alt=r6[0],
    ))
    pos += spacing

    # SNP только в контиге. Донор несёт REF: проверяем основной хит
    #    на chr1 и его MAPQ в присутствии конкурирующего контига.
    b = ref_base(pos)
    variants.append(dict(
        id="v6_contig_only", pos=pos, kind="snp", mismatch=False,
        contig_ref=b, contig_alt=other_base(b),
        donor_ref=None, donor_alt=None,  # в донора не вносим
    ))
    pos += spacing

    # Дополнительные случаи для CIGAR: длина, знак или позиция инделя
    # у донора и контига различаются.

    # Вставка в контиге ДЛИННЕЕ, чем в риде: contig +4, рид +2.
    # Рид относительно контига получает делецию, а chain требует вставку.
    b = ref_base(pos)
    variants.append(dict(
        id="v7_ins_contig_longer", pos=pos, kind="ins", mismatch=True,
        contig_ref=b, contig_alt=b + "AAAA",
        donor_ref=b, donor_alt=b + "AA",
    ))
    pos += spacing

    # Разнонаправленный случай: в контиге вставка, в риде делеция.
    # Относительно контига рид теряет сразу и вставленные, и свои базы.
    b = ref_base(pos)
    r4 = ref[pos - 1:pos + 3]
    variants.append(dict(
        id="v8_ins_vs_del", pos=pos, kind="ins_vs_del", mismatch=True,
        contig_ref=b, contig_alt=b + "GGG",
        donor_ref=r4, donor_alt=r4[0],
    ))
    pos += spacing

    # Индель рида смещён относительно инделя контига на 10 баз.
    # Точка разрыва chain и точка инделя в CIGAR не совпадают.
    b = ref_base(pos)
    b2 = ref_base(pos + 10)
    variants.append(dict(
        id="v9_ins_shifted", pos=pos, kind="ins", mismatch=True,
        contig_ref=b, contig_alt=b + "CCC",
        donor_ref=b2, donor_alt=b2 + "CCC", donor_pos=pos + 10,
    ))

    for v in variants:
        v.setdefault("donor_pos", v["pos"])

    return variants


def write_vcf(path, length, records):
    """Записывает VCF для chr1 из записей (ID, POS, REF, ALT)."""
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID={CHROM},length={length}>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for vid, pos, ref, alt in records:
            out.write(f"{CHROM}\t{pos}\t{vid}\t{ref}\t{alt}\t100\tPASS\t.\n")


def build_donor(ref, variants):
    """Применяет к референсу варианты донора, чтобы получить последовательность для ридов.

    Возвращает последовательность донора и тройки с позицией варианта
    у донора, позицией на chr1 и накопленным сдвигом после варианта.
    Позиции 1-based. По сдвигам вычисляем координаты ридов для truth*.tsv.
    """

    pieces = []
    shifts = []  # (donor_pos_варианта, ref_pos_варианта, сдвиг_после)
    prev_ref_end = 0  # 0-based, сколько референса уже скопировано
    shift = 0

    for v in sorted(variants, key=lambda x: x["donor_pos"]):
        if v["donor_alt"] is None:
            continue
        p0 = v["donor_pos"] - 1  # 0-based начало REF
        pieces.append(ref[prev_ref_end:p0])
        pieces.append(v["donor_alt"])
        delta = len(v["donor_alt"]) - len(v["donor_ref"])
        donor_var_pos = v["donor_pos"] + shift
        shift += delta
        shifts.append((donor_var_pos, v["donor_pos"], shift))
        prev_ref_end = p0 + len(v["donor_ref"])

    pieces.append(ref[prev_ref_end:])
    return "".join(pieces), shifts


def donor_to_ref_pos(donor_pos, shifts):
    """По накопленным сдвигам пересчитывает начало рида с донора на chr1.
    Входная и выходная позиции считаются с единицы.
    """

    shift = 0
    for donor_var_pos, _ref_var_pos, cum_shift in shifts:
        if donor_pos > donor_var_pos:
            shift = cum_shift
    return donor_pos - shift


def ref_to_donor_pos(ref_pos, shifts):
    """По накопленным сдвигам пересчитывает позицию локуса с chr1 на донора.
    Входная и выходная позиции считаются с единицы.
    """

    shift = 0
    for _donor_var_pos, ref_var_pos, cum_shift in shifts:
        if ref_pos > ref_var_pos:
            shift = cum_shift
    return ref_pos + shift


def make_reads(donor, variants, shifts, read_len, offsets):
    """Нарезает одиночные риды из донорской последовательности.

    Для каждого локуса и смещения берёт рид с каждой цепи и записывает
    ожидаемую позицию начала выравнивания на chr1.
    """

    reads = []
    for v in variants:
        # Привязываем окно к позиции записи в contig.vcf, в том числе
        # когда у донора в этом локусе REF или индель смещён.
        donor_var_pos = ref_to_donor_pos(v["pos"], shifts)

        for off in offsets:
            start = donor_var_pos - off  # 1-based начало рида
            if start < 1 or start + read_len - 1 > len(donor):
                continue
            seq = donor[start - 1:start - 1 + read_len]
            ref_start = donor_to_ref_pos(start, shifts)
            for strand in ("+", "-"):
                name = f"{v['id']}_off{off}_{'fwd' if strand == '+' else 'rev'}"
                reads.append(dict(
                    name=name,
                    seq=seq if strand == "+" else revcomp(seq),
                    var_id=v["id"],
                    kind=v["kind"],
                    mismatch=v["mismatch"],
                    strand=strand,
                    expect_chrom=CHROM,
                    expect_pos=ref_start,
                ))
    return reads


def make_paired_reads(donor, variants, shifts, read_len, offsets, insert):
    """Возвращает два списка ридов, взятых с концов донорских фрагментов.

    insert задаёт полную длину фрагмента, а offsets — расстояния от начала
    R1 до позиции локуса. R2 записывается в обратно-комплементарном виде.
    У обоих ридов пары общее имя и своя ожидаемая позиция на chr1.
    """

    r1, r2 = [], []
    for v in variants:
        donor_var_pos = ref_to_donor_pos(v["pos"], shifts)
        for off in offsets:
            start1 = donor_var_pos - off
            frag_end = start1 + insert - 1
            start2 = frag_end - read_len + 1
            if start1 < 1 or frag_end > len(donor) or start2 < 1:
                continue
            seq1 = donor[start1 - 1:start1 - 1 + read_len]
            seq2 = donor[start2 - 1:start2 - 1 + read_len]
            name = f"{v['id']}_off{off}"
            rec = dict(
                name=name, var_id=v["id"], kind=v["kind"],
                mismatch=v["mismatch"], expect_chrom=CHROM,
                expect_pos=donor_to_ref_pos(start1, shifts),
            )
            r1.append(dict(rec, seq=seq1, mate="R1"))
            r2.append(dict(rec, seq=revcomp(seq2), mate="R2",
                           expect_pos=donor_to_ref_pos(start2, shifts)))
    return r1, r2


def write_fastq(path, reads):
    """Записывает риды в FASTQ с качеством Phred 40 для каждого основания."""
    with open(path, "w") as out:
        for r in reads:
            out.write(f"@{r['name']}\n{r['seq']}\n+\n{'I' * len(r['seq'])}\n")


def write_fasta(path, name, seq, width=70):
    """Записывает одну именованную последовательность в FASTA по width оснований на строку."""
    with open(path, "w") as out:
        out.write(f">{name}\n")
        for i in range(0, len(seq), width):
            out.write(seq[i:i + width] + "\n")


def write_se(outdir, donor, variants, shifts):
    """Сохраняет одиночные риды в reads.fq и ожидаемые координаты в truth.tsv."""
    reads = make_reads(donor, variants, shifts, READ_LENGTH, OFFSETS)
    write_fastq(outdir / "reads.fq", reads)
    with (outdir / "truth.tsv").open("w") as out:
        out.write("read\tvariant\tkind\tindel_mismatch\tstrand\t"
                  "expect_chrom\texpect_pos\n")
        for read in reads:
            out.write(f"{read['name']}\t{read['var_id']}\t{read['kind']}\t"
                      f"{int(read['mismatch'])}\t{read['strand']}\t"
                      f"{read['expect_chrom']}\t{read['expect_pos']}\n")


def write_pe(outdir, donor, variants, shifts, fragment_length, variant_mate):
    """Сохраняет парные FASTQ и truth_pe.tsv для заданной длины фрагмента.
    variant_mate выбирает, какой рид пары перекрывает позицию варианта.
    """

    # make_paired_reads отсчитывает смещение от начала R1. Чтобы локус
    # попал в окно R2, добавляем расстояние между началами двух окон.
    mate_offset = fragment_length - READ_LENGTH if variant_mate == "R2" else 0
    offsets = [offset + mate_offset for offset in OFFSETS]
    r1, r2 = make_paired_reads(donor, variants, shifts, READ_LENGTH, offsets, fragment_length)
    write_fastq(outdir / "reads_R1.fq", r1)
    write_fastq(outdir / "reads_R2.fq", r2)
    with (outdir / "truth_pe.tsv").open("w") as out:
        out.write("read\tmate\tvariant\tkind\tindel_mismatch\t"
                  "expect_chrom\texpect_pos\n")
        for read in r1 + r2:
            out.write(f"{read['name']}\t{read['mate']}\t{read['var_id']}\t{read['kind']}\t"
                      f"{int(read['mismatch'])}\t{read['expect_chrom']}\t{read['expect_pos']}\n")


def main():
    """Разбирает параметры запуска и создаёт общие входные файлы и наборы ридов.
    --case выбирает один набор. По умолчанию создаются все пять.
    """

    cases = ("smoke-se", *PE_CASES)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--case", choices=cases,
                        help="по умолчанию генерируются все smoke-наборы")
    args = parser.parse_args()

    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    ref = make_reference(200000, SEED)
    variants = build_variants(ref, spacing=5000, first_pos=20000)
    donor, shifts = build_donor(ref, variants)

    # contig_generation.py использует ref.fa и contig.vcf. FASTQ нарезаются
    # из donor.fa, а truth*.tsv хранит ожидаемые позиции на исходном chr1.
    write_fasta(outdir / "ref.fa", CHROM, ref)
    write_vcf(outdir / "contig.vcf", len(ref),
              [(v["id"], v["pos"], v["contig_ref"], v["contig_alt"]) for v in variants])
    write_vcf(outdir / "donor.vcf", len(ref),
              [(v["id"], v["donor_pos"], v["donor_ref"], v["donor_alt"])
               for v in variants if v["donor_alt"] is not None])
    write_fasta(outdir / "donor.fa", CHROM + "_donor", donor)
    with (outdir / "variants.tsv").open("w") as out:
        out.write("id\tpos\tkind\tindel_mismatch\tcontig_ref\tcontig_alt\t"
                  "donor_ref\tdonor_alt\n")
        for v in variants:
            out.write(f"{v['id']}\t{v['pos']}\t{v['kind']}\t{int(v['mismatch'])}\t"
                      f"{v['contig_ref']}\t{v['contig_alt']}\t{v['donor_ref']}\t{v['donor_alt']}\n")

    for case in (args.case,) if args.case else cases:
        case_dir = outdir / case
        case_dir.mkdir(exist_ok=True)
        if case == "smoke-se":
            write_se(case_dir, donor, variants, shifts)
        else:
            write_pe(case_dir, donor, variants, shifts, *PE_CASES[case])


if __name__ == "__main__":
    main()
