"""Общий сценарий проверки liftover. Запуск через test/integrate-liftover/check.sh."""
import argparse
import csv
import random
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

DATA = Path(__file__).resolve().parent / "integrate-liftover"
TOOLS = DATA.parents[1] / "tools" / "fix-mapq"
PE = ("pe400-r1", "pe400-r2", "pe800-r1", "pe800-r2")
LIFT = ("--lift-chain", DATA / "lift.chain", "--lift-gap", "10")


def check(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


def primary(sam, label, lifted=False):
    """У каждого QNAME свой ключ для R1 и R2. Порядок записей не важен."""
    records, sq = {}, []
    for line in sam.splitlines():
        fields = line.split("\t")
        if fields[0] == "@SQ":
            sq.append(fields[1:])
        if line.startswith("@"):
            continue
        check(len(fields) >= 11, f"{label}: invalid SAM record {line}")
        flag = int(fields[1])
        if flag & 0x900:
            continue
        mate = {0: "", 64: "R1", 128: "R2"}.get(flag & 0xc0)
        key = fields[0], mate
        check(mate is not None and key not in records, f"{label}: invalid or duplicate {key}")
        if lifted:
            check(not flag & 4 and "LO:Z:L" in fields[11:], f"{label}: lift failed for {key}")
        records[key] = fields
    if lifted:
        check(len(sq) == 1 and "SN:chr1" in sq[0] and "LN:200000" in sq[0], f"{label}: @SQ {sq}")
    return records


def same_keys(records, expected, label):
    check(records.keys() == expected.keys(),
          f"{label}: missing {list(expected.keys() - records.keys())[:2]}, "
          f"extra {list(records.keys() - expected.keys())[:2]}")


def expect(actual, wanted, label):
    check(actual == wanted, f"{label}: expected {wanted}, got {actual}")


def baseline(name):
    """Читаем сохранённый контроль отдельно от известных координат truth."""
    if name == "smoke-se":
        with (DATA / name / "leviosam2.tsv").open() as stream:
            rows = [((q, ""), values) for q, *values in csv.reader(stream, delimiter="\t")]
    else:
        with (DATA / "pe-baseline.tsv").open() as stream:
            rows = [((r["read"], r["mate"]), r) for r in csv.DictReader(stream, delimiter="\t")
                    if r["dataset"] == name]
    saved = dict(rows)
    check(len(rows) == len(saved) == 90, f"{name}: expected 90 unique baseline records")
    return saved


def check_records(name, lifted, truth, saved):
    same_keys(saved, truth, name + " baseline")
    same_keys(lifted, truth, name)
    for key, rec in lifted.items():
        qname, mate = key
        label = f"{name} {qname} {mate}".strip()
        expect(rec[2:4], truth[key], label + " RNAME POS")
        if name == "smoke-se":
            expect(rec[2:6], saved[key], label + " vs LevioSAM2 (RNAME POS MAPQ CIGAR)")
            expect(rec[4], "60", label + " MAPQ")
            continue
        other = qname, "R2" if mate == "R1" else "R1"
        flag = int(rec[1])
        check((flag & 0xf) == 3 and other in truth, label + " invalid pair")
        expect(rec[4], saved[key]["mapq_lift"], label + " MAPQ")
        expect(rec[6], "=", label + " RNEXT")
        expect(rec[7], truth[other][1], label + " PNEXT")
        expect(rec[8], saved[key]["tlen"], label + " TLEN")
    if name in PE:
        print(f"{name}: 45/45 proper pairs, 90/90 coordinates, MAPQ and mate fields")
    else:
        print("smoke-se: 90/90 vs truth and saved LevioSAM2 output, MAPQ 60")


class LiftChecks:
    def __init__(self, work, mm, driver=None):
        self.work = Path(work)
        self.mm = mm.resolve()
        self.driver = driver.resolve() if driver else self.mm.parent / "lift_sam"
        self.align = (self.mm, "-ax", "sr", "-t", "4")

    def run(self, *command, output=None, error=None):
        """При отказе сверяем и код выхода, и причину, включая номер строки chain."""
        result = subprocess.run(command, cwd=self.work, capture_output=True, text=True)
        if error:
            check(result.returncode == 1 and error in result.stderr.splitlines(),
                  f"{' '.join(map(str, command))}\nexpected exit 1 and {error!r}, "
                  f"got {result.returncode}: {result.stderr}")
        else:
            check(result.returncode == 0, f"{' '.join(map(str, command))}\n{result.stderr}")
            if "--lift-chain" in command:
                check("[lift] using LevioSAM2 0.5.0 ChainMap" in result.stderr, "ls2 disabled")
        if output:
            (self.work / output).write_text(result.stdout)
        return result.stdout

    def prepare_index(self):
        self.run(self.mm, "-x", "sr", "-d", "ref_c.mmi", DATA / "ref_c.fa")

    def check_chain(self):
        # Исходный интервал покрывает всю chr1. Меняем только длину последнего блока.
        inputs = ("ref_c.mmi", DATA / "smoke-se/reads.fq")
        header = "chain 1 chr1 200000 + 0 200000 chr1 200000 + 0 200000 1"
        reason = "[lift] LevioSAM2: invalid or unsupported chain at line "
        for filename, content, error in (
            ("valid.chain", f"{header}\n200000\n", None),
            ("short-block.chain", f"{header}\n199999\n", reason + "2"),
            ("wrong-length.chain", "chain 1 chr1 10 + 0 10 chr1 200000 + 0 10 1\n10\n", reason + "1"),
        ):
            (self.work / filename).write_text(content)
            self.run(*self.align, "--lift-chain", filename, *inputs, error=error)
        self.run(self.mm, "-ax", "splice", *LIFT, *inputs,
                 error="[ERROR] --lift-chain requires short DNA reads (-ax sr)")
        print("chain: valid, short block (line 2), wrong length (line 1), splice rejected")

    def check_case(self, name, full):
        paired = name in PE
        folder = DATA / name
        reads = [folder / "reads_R1.fq", folder / "reads_R2.fq"] if paired else [folder / "reads.fq"]
        inputs = ("ref_c.mmi", *reads)
        with (folder / ("truth_pe.tsv" if paired else "truth.tsv")).open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        truth = {(r["read"], r.get("mate", "")): [r["expect_chrom"], r["expect_pos"]] for r in rows}
        check(len(rows) == len(truth) == 90, f"{name}: expected 90 unique truth records")
        saved = baseline(name)
        lifted = primary(self.run(*self.align, *LIFT, *inputs), name, lifted=True)
        check_records(name, lifted, truth, saved)
        if not full:
            return
        sam = self.run(*self.align, *inputs, output=None if paired else "mapped.sam")
        mapped = primary(sam, name + " mapped")
        direct = primary(self.run(*self.align, "ref.fa", *reads), name + " direct")
        same_keys(mapped, truth, name + " mapped")
        same_keys(direct, truth, name + " direct")
        if not paired:
            self.check_se(inputs, mapped, direct, lifted)
            return
        for key, rec in lifted.items():
            expect(mapped[key][4], saved[key]["mapq_base"], f"{name} {key} MAPQ without lift")
            expect(rec[6:9], direct[key][6:9], f"{name} {key} RNEXT PNEXT TLEN vs direct")
        self.check_weak(name, inputs, saved)
        if name == "pe400-r1":
            sam = self.run(*self.align, "--secondary=yes", "-N", "10", *inputs, output="secondary.sam")
            check(any(int(r.split("\t")[1]) & 256 for r in sam.splitlines()
                      if not r.startswith("@")), "no secondary alignments")
            self.check_adapter("secondary.sam", all_records=True)

    def check_weak(self, name, inputs, saved):
        for options in ((), LIFT):
            label = name + (" weak with lift" if options else " weak without lift")
            sam = self.run(*self.align, "--pairing=weak", *options, *inputs)
            weak = primary(sam, label, lifted=bool(options))
            same_keys(weak, saved, label)
            for key, rec in weak.items():
                check(not int(rec[1]) & 2, f"{label}: unexpected proper pair {key}")
                expect(rec[4], saved[key]["mapq_weak"], f"{label} {key} MAPQ")

    def check_adapter(self, source, all_records=False):
        # Сохраняем кратность повторов, порядок вывода может отличаться.
        options = ["--all"] if all_records else []
        actual = self.run(self.driver, *options, "ref_c.mmi", DATA / "lift.chain", source, "10")
        if all_records:
            expected = (DATA / "pe400-r1/leviosam2-all.tsv").read_text().splitlines()
            expect(len(expected), 180, "saved primary and secondary records")
        else:
            expected = ["\t".join([q, chrom, pos, cigar])
                        for (q, _), (chrom, pos, _, cigar) in baseline("smoke-se").items()]
        check(Counter(actual.splitlines()) == Counter(expected),
              f"{source}: lift_sam differs from saved LevioSAM2 output")

    def check_gap0(self, sam, label):
        records = primary(sam, label)
        same_keys(records, baseline("smoke-se"), label)
        failed = {q for (q, _), rec in records.items() if int(rec[1]) & 4}
        expected = set((DATA / "smoke-se/gap0-unmapped.txt").read_text().splitlines())
        expect(len(expected), 49, "saved gap 0 failures")
        check(failed == expected, f"{label}: different rejected reads {sorted(failed ^ expected)}")

    def check_se(self, inputs, mapped, direct, lifted):
        self.check_adapter("mapped.sam")
        for key, rec in lifted.items():
            expect(rec[4], mapped[key][4], f"{key} MAPQ without lift")
        sam = self.run(*self.align, "--lift-chain", DATA / "lift.chain", "--lift-gap", "0", *inputs)
        self.check_gap0(sam, "gap0")
        expect(sum("contig" in r[2] for r in mapped.values()), 59, "reads from contigs")
        diffs = Counter(k[0].split("_")[0] for k in lifted if lifted[k][5] != direct[k][5])
        expect(diffs, {"v5": 6, "v7": 10, "v8": 3}, "CIGAR differences vs direct")
        print("SE: 59 from contigs, 49 rejected at gap 0, CIGAR vs direct 71/90")

    def generate_reads(self):
        """Генератор ридов использует только стандартную библиотеку Python."""
        self.run(sys.executable, TOOLS / "smoke_generation.py", "--outdir", ".")
        for path in [*DATA.glob("*/*.fq"), *DATA.glob("*/truth*.tsv")]:
            generated = self.work / path.relative_to(DATA)
            check(path.read_bytes() == generated.read_bytes(), f"fixture changed: {path}")

    def check_external(self):
        """Заново строим контиги и сверяем эталоны с установленным LevioSAM2."""
        self.run("samtools", "faidx", "ref.fa")
        self.run(sys.executable, TOOLS / "contig_generation.py", "ref.fa", "contig.vcf",
                 "ref_c.fa", "lift.chain", "ref.fa.fai")
        for name in ("ref_c.fa", "lift.chain"):
            saved, generated = (DATA / name).read_bytes(), (self.work / name).read_bytes()
            if name == "lift.chain":
                saved, generated = saved.rstrip(), generated.rstrip()
            check(saved == generated, f"fixture changed: {name}")
        self.run("leviosam2", "index", "-c", DATA / "lift.chain", "-p", "lift", "-F", "ref.fa.fai")
        self.run("samtools", "sort", "-o", "mapped.bam", "mapped.sam")
        self.check_adapter("mapped.bam")
        for source, gap, prefix in (("mapped.bam", 10, "se"), ("mapped.bam", 0, "gap0"),
                                    ("secondary.sam", 10, "secondary")):
            self.run("leviosam2", "lift", "-C", "lift.clft", "-a", source, "-p", prefix,
                     "-O", "bam", "-t", "4", "-G", str(gap))
            sam = self.run("samtools", "view", prefix + ".bam")
            if prefix == "gap0":
                self.check_gap0(sam, "external gap0")
            elif prefix == "secondary":
                rows = (line.split("\t") for line in sam.splitlines())
                actual = Counter("\t".join([r[0], r[2], r[3], r[5]]) for r in rows)
                saved = (DATA / "pe400-r1/leviosam2-all.tsv").read_text().splitlines()
                check(actual == Counter(saved), "external secondary alignments differ from baseline")
            else:
                records = primary(sam, "external SE")
                saved = baseline("smoke-se")
                same_keys(records, saved, "external SE")
                for key, rec in records.items():
                    expect(rec[2:6], saved[key], f"{key} external SE")

    def check_paralog(self):
        rng = random.Random(231)
        source = "".join(rng.choices("ACGT", k=600))

        def substitute(positions):
            seq = list(source)
            for i in positions:
                seq[i] = "CGTA"["ACGT".index(seq[i])]
            return "".join(seq)

        target = substitute(range(205, 400, 11))
        paralog = substitute(rng.sample(range(205, 395), 3))
        (self.work / "mapq.fa").write_text(f">source0\n{source}\n>target0\n{target}\n>paralog0_0\n{paralog}\n")
        (self.work / "read.fa").write_text(f">read0\n{source[200:400]}\n")
        (self.work / "mapq.chain").write_text("chain 0 source0 600 + 0 600 target0 600 + 0 600 1\n600\n")
        for name, options in (("source0", []), ("target0", ["--lift-chain", "mapq.chain"])):
            sam = self.run(*self.align, "-p", "0.97", *options, "mapq.fa", "read.fa")
            records = primary(sam, name)
            expect(set(records), {("read0", "")}, name)
            rec = records["read0", ""]
            expect(rec[2:6], [name, "201", "46", "200M"], "paralog")
            check("s2:i:154" in rec[11:] and (not options or "LO:Z:L" in rec[11:]), "paralog tags")

    def check_generated(self):
        """Два варианта в одной позиции и отдельная хромосома с длинным именем."""
        (self.work / "tiny.fa").write_text(">chr1\n" + "ACGT" * 750 + "\n>chr10\n" + "TGCA" * 1000 + "\n")
        (self.work / "tiny.vcf").write_text(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t1500\tins\tT\tTAA\t100\tPASS\t.\n"
            "chr1\t1500\tsnp\tT\tG\t100\tPASS\t.\n"
            "chr10\t2000\tdel\tATGC\tA\t100\tPASS\t.\n")
        self.run("samtools", "faidx", "tiny.fa")
        self.run(sys.executable, TOOLS / "contig_generation.py", "tiny.fa", "tiny.vcf",
                 "tiny_c.fa", "tiny.chain", "tiny.fa.fai")
        self.run(self.mm, "-x", "sr", "-d", "tiny.mmi", "tiny_c.fa")
        self.run("samtools", "faidx", "tiny_c.fa")
        with (self.work / "tiny.sam").open("w") as out:
            for row in (self.work / "tiny_c.fa.fai").read_text().splitlines():
                name, size = row.split("\t")[:2]
                print(f"@SQ\tSN:{name}\tLN:{size}", file=out)
            for name, source, pos in (("snp", "chr1_contig_1500_2", 381), ("ins", "chr1_contig_1500", 381),
                                      ("del", "chr10_contig_2000", 381), ("identity", "chr10", 1925)):
                print(name, 0, source, pos, 60, "150M", "*", 0, 0, "*", "*", sep="\t", file=out)
        actual = self.run(self.driver, "tiny.mmi", "tiny.chain", "tiny.sam", "3")
        expect(actual.splitlines(), ["snp\tchr1\t1425\t150M", "ins\tchr1\t1425\t76M2I72M",
                                     "del\tchr10\t1925\t76M3D74M", "identity\tchr10\t1925\t150M"],
               "generated contigs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_true")
    mode.add_argument("--full", action="store_true")
    mode.add_argument("--external", action="store_true")
    parser.add_argument("--build", type=Path, default=DATA.parents[1])
    parser.add_argument("--minimap2", type=Path)
    args = parser.parse_args()
    full = args.full or args.external
    if args.external:
        for tool in ("samtools", "leviosam2"):
            check(shutil.which(tool), f"--external requires {tool} in PATH")
    with tempfile.TemporaryDirectory(prefix="mm2-lift-") as tmp:
        tests = LiftChecks(tmp, args.minimap2 or args.build / "minimap2")
        check(tests.mm.is_file(), f"missing {tests.mm}")
        tests.prepare_index()
        tests.check_chain()
        if full:
            unit = tests.mm.parent / "test_lift"
            for tool in (tests.driver, unit):
                check(tool.is_file(), f"missing {tool}, build with make LEVIOSAM=1 test_lift lift_sam")
            print(tests.run(unit).strip())
            tests.check_paralog()
            tests.generate_reads()
        for dataset in ("smoke-se", *PE):
            tests.check_case(dataset, full)
        if full:
            print("lift_sam, saved secondary alignments, PE vs direct and weak pairing: OK")
        if args.external:
            tests.check_generated()
            tests.check_external()
            print("generated contigs and live LevioSAM2 comparison: OK")
        print("PASS")


if __name__ == "__main__":
    main()
