"""--flank-junctions* widen each locus's window, and the flank rule from an annotation."""
import csv
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from fixtures import ordered_inputs, write_fixture


ROOT = Path(__file__).resolve().parents[1]
CORE = Path(os.environ.get("ALTANN_CORE", ROOT / "build" / "altann-core")).resolve()
PAD = 3000  # noncoding bases added on both sides so flanks are not clipped by the sequence ends


def padded_fixture(directory):
    """The two-gene fixture with PAD noncoding bases before and after it."""
    paths = write_fixture(directory / "base")
    sequence = paths["fasta"].read_text().splitlines()[1]
    padded = {}
    padded["fasta"] = directory / "padded.fa"
    padded["fasta"].write_text(">fixture\n" + "C" * PAD + sequence + "C" * PAD + "\n")
    noncoding = "\t2\t-8\t-8\t-8\t-8\n"
    rows = paths["emissions"].read_text().splitlines()
    padded["emissions"] = directory / "emissions.txt"
    padded["emissions"].write_text(
        "".join(f"{p}{noncoding}" for p in range(PAD)) +
        "".join(f"{int(r.split(chr(9), 1)[0]) + PAD}\t{r.split(chr(9), 1)[1]}\n" for r in rows) +
        "".join(f"{p}{noncoding}" for p in range(PAD + len(sequence), 2 * PAD + len(sequence))))
    for key in ("gt", "ag", "atg", "stop"):
        padded[key] = directory / f"{key}.txt"
        padded[key].write_text("".join(f"{int(r.split()[0]) + PAD}\t{r.split()[1]}\n"
                                       for r in paths[key].read_text().splitlines()))
    return padded


@unittest.skipUnless(CORE.is_file(), "Build altann-core before running integration tests")
class FlankOptionTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory(prefix="altann-flank-")
        self.addCleanup(directory.cleanup)
        self.work = Path(directory.name)
        self.inputs = padded_fixture(self.work)

    def run_core(self, name, *options, check=True):
        output, report = self.work / f"{name}.gff3", self.work / f"{name}.tsv"
        result = subprocess.run([str(CORE), *ordered_inputs(self.inputs), "--k", "2", "--threads", "1",
                                 "--output", str(output), "--report", str(report), *map(str, options)],
                                capture_output=True, text=True, check=check)
        return result, output, report

    def windows(self, *options):
        """Per locus: reference start/end, window start/end (1-based) and reference CDS intervals."""
        _, output, report = self.run_core("run", *options)
        loci = {}
        with report.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                loci[int(row["reference_gene_index"])] = tuple(int(row[key]) for key in (
                    "reference_start_1based", "reference_end_1based", "window_start_1based", "window_end_1based"))
        cds = {}
        for line in Path(str(output) + ".reference.gff").read_text().splitlines():
            fields = line.split("\t")
            if len(fields) == 9 and fields[2] == "CDS":
                cds.setdefault(fields[8].split("Parent=")[1].split(";")[0], []).append((int(fields[3]), int(fields[4])))
        intervals = [sorted(v) for _, v in sorted(cds.items(), key=lambda item: min(item[1]))]
        return [loci[index] for index in sorted(loci)], intervals

    def test_junction_leaving_the_reference_widens_that_side(self):
        start, end, _, _ = self.windows("--flank", 100)[0][-1]
        junction_end = end + 1500  # zero-based exclusive end of [GT, AG + 2)
        table = self.work / "junctions.tsv"
        table.write_text(f"{start + 50}\t{junction_end}\n")
        widened, _ = self.windows("--flank", 100, "--flank-junctions", table, "--flank-junction-pad", 200)
        self.assertEqual(widened[-1][3], junction_end + 200 + 1)
        capped, _ = self.windows("--flank", 100, "--flank-junctions", table, "--flank-junction-pad", 200,
                                 "--flank-junction-cap", 500)
        self.assertEqual(capped[-1][3], end + 500)
        self.assertEqual(widened[0], capped[0])

    def test_read_fraction_drops_weak_junctions(self):
        loci, cds = self.windows("--flank", 100)
        start, end = loci[-1][:2]
        own = (cds[-1][0][1], cds[-1][1][0] - 1)  # the reference's own intron, [GT, AG + 2)
        table = self.work / "junctions.tsv"
        table.write_text(f"{own[0]}\t{own[1]}\t100\n{start + 50}\t{end + 1500}\t10\n")
        strict, _ = self.windows("--flank", 100, "--flank-junctions", table, "--flank-junction-min-fraction", 0.5)
        loose, _ = self.windows("--flank", 100, "--flank-junctions", table, "--flank-junction-min-fraction", 0.05)
        self.assertEqual(strict[-1][3], end + 100)
        self.assertEqual(loose[-1][3], end + 1500 + 1000 + 1)

    def test_invalid_settings_are_rejected(self):
        table = self.work / "plain_junctions.txt"
        table.write_text("10\t100\n")
        mixed = self.work / "mixed_counts.txt"
        mixed.write_text("10\t100\t5\n20\t200\n")
        for name, options, message in (
                ("negative", ["--flank", -1], "Flank must be a nonnegative"),
                ("counts", ["--flank", 100, "--flank-junctions", table, "--flank-junction-min-fraction", 0.5],
                 "needs read counts"),
                ("mixed", ["--flank", 100, "--flank-junctions", mixed], "every row or none")):
            with self.subTest(name=name):
                result, output, _ = self.run_core(name, *options, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse(output.exists())


class FlankRuleTests(unittest.TestCase):
    def test_rule_from_annotation_and_oriented_junctions(self):
        from altann.flank import flank_rule, write_junctions
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            gff = directory / "species.gff3"
            rows = []
            # Ten two-exon genes: introns 100..109 bp, terminal CDS exons 50..59 bp.
            for i in range(10):
                start = 1000 * i + 1
                exons = [(start, start + 49 + i), (start + 50 + i + 100 + i, start + 50 + i + 100 + i + 49 + i)]
                for kind in ("exon", "CDS"):
                    rows += [f"c\tE\t{kind}\t{a}\t{b}\t.\t+\t.\tParent=t{i}" for a, b in exons]
            gff.write_text("\n".join(rows) + "\n")
            self.assertEqual(flank_rule(gff), dict(flank=109 + 59, pad=59, cap=109 + 59))
            bed = directory / "junctions.bed"
            bed.write_text("c\t120\t300\tJUNC\t7\t+\nc\t120\t300\tJUNC\t3\t-\nd\t1\t50\tJUNC\t1\t+\n")
            out = directory / "plus.tsv"
            write_junctions(bed, out, chromosome="c", offset=100, length=1000, minus=False)
            self.assertEqual(out.read_text(), "20\t200\t7\n")
            write_junctions(bed, out, chromosome="c", offset=100, length=1000, minus=True)
            self.assertEqual(out.read_text(), "800\t980\t3\n")


if __name__ == "__main__":
    unittest.main()
