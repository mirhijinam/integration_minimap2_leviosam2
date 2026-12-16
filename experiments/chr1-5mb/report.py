"""Сверка основных выравниваний одного запуска chr1 по QNAME. Вызывается из run.sh."""

import csv
from pathlib import Path
from statistics import mean
import subprocess


def input_names():
    with open("reads.fq") as stream:
        headers = [line.split()[0] for i, line in enumerate(stream) if i % 4 == 0]
    names = {h[1:] for h in headers if h.startswith("@")}
    if len(headers) != 20000 or len(names) != len(headers):
        raise SystemExit("Expected 20000 unique read names in reads.fq")
    return names


def primary(mode, names):
    bam = mode + ".bam"
    sam = subprocess.check_output(["samtools", "view", "-F", "0x900", bam], text=True)
    records = {}
    for line in sam.splitlines():
        name, flag, chrom, pos, mapq, cigar, *_ = line.split("\t")
        if name in records or int(flag) & 4:
            raise SystemExit(f"{bam}: duplicate or unmapped primary record for {name}")
        records[name] = (chrom, int(pos), int(mapq), cigar)
    if records.keys() != names:
        raise SystemExit(f"{bam}: missing or unexpected read names")
    return records


def compare(names, stages):
    base, lift = stages["mapped"], stages["integrated"]
    external, direct = stages["leviosam2"], stages["direct"]
    contigs = {q for q in names if base[q][0] != "chr1"}
    differences = {q for q in names if lift[q] != direct[q] or lift[q] != external[q]
                   or lift[q][2] != base[q][2]}
    columns = [f"{mode}_{field}" for mode in stages for field in ("RNAME", "POS", "MAPQ", "CIGAR")]
    for path, keys in (("contigs.csv", contigs), ("differences.csv", differences)):
        with open(path, "w", newline="") as stream:
            table = csv.writer(stream, lineterminator="\n")
            table.writerow(["QNAME", *columns])
            for q in sorted(keys):
                table.writerow([q, *(value for records in stages.values() for value in records[q])])

    with open("summary.csv", "w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(["integrated_vs", "group", "reads", "same_RNAME_POS", "same_MAPQ",
                        "same_CIGAR", "same_all"])
        for other in ("mapped", "leviosam2", "direct"):
            ref = stages[other]
            for label, keys in (("all", names), ("contigs", contigs)):
                table.writerow([other, label, len(keys),
                                sum(lift[q][:2] == ref[q][:2] for q in keys),
                                sum(lift[q][2] == ref[q][2] for q in keys),
                                sum(lift[q][3] == ref[q][3] for q in keys),
                                sum(lift[q] == ref[q] for q in keys)])
    print(Path("summary.csv").read_text(), end="")
    print(f"Integrated MAPQ: mean {mean(r[2] for r in lift.values()):.4f}, "
          f"below 60: {sum(r[2] < 60 for r in lift.values())}")
    if len(contigs) != 80 or any(r[0] != "chr1" for r in lift.values()):
        raise SystemExit("Expected 80 primary alignments on contigs before lift and none after")
    if lift != external or any(lift[q][2] != base[q][2] for q in names):
        raise SystemExit("Mismatch with LevioSAM2 or original MAPQ. See differences.csv")


if __name__ == "__main__":
    names = input_names()
    modes = ("mapped", "integrated", "leviosam2", "direct")
    compare(names, {mode: primary(mode, names) for mode in modes})
