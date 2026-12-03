"""Offline integration tests for the installed command-line tools."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import sysconfig
import tempfile
import unittest

from digger.motif import Motif


ROOT = Path(__file__).resolve().parent
VERIFY = ROOT / "human" / "IGH" / "verify"
IMGT = ROOT / "human" / "IGH" / "IMGT000035" / "imgt000035.txt"
FEATURES = ROOT / "utr_motifs" / "IGH" / "test_seqs" / "IMGT000035_genes.csv"


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.env = os.environ.copy()
        self.env["PATH"] = sysconfig.get_path("scripts") + os.pathsep + self.env["PATH"]
        self.env["MPLBACKEND"] = "Agg"

    def run_tool(self, module, *args):
        result = subprocess.run(
            [sys.executable, "-m", "digger." + module, *map(str, args)],
            cwd=self.work,
            env=self.env,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + "\n" + result.stderr)
        return result

    def make_references(self):
        row = next(r for r in read_csv(VERIFY / "model_IMGT000035.csv")
                   if r["imgt_match"] == "IGHV4-59*01")
        ungapped = self.work / "v.fasta"
        gapped = self.work / "v_gapped.fasta"
        ungapped.write_text(f">{row['imgt_match']}\n{row['seq']}\n")
        gapped.write_text(f">{row['imgt_match']}\n{row['seq_gapped']}\n")
        return row, ungapped, gapped

    def test_digger_and_find_alignments(self):
        expected, ungapped, gapped = self.make_references()
        output = self.work / "result.csv"
        self.run_tool(
            "digger", VERIFY / "IMGT000035_248000_270000.fasta",
            "-v_ref", ungapped, "-v_ref_gapped", gapped,
            "-species", "human", "-sense", "forward", output,
        )
        rows = read_csv(output)
        matches = [r for r in rows if r["start"] == expected["start"] and r["end"] == expected["end"]]
        self.assertEqual(len(matches), 1)
        self.assertEqual(matches[0]["gene_type"], "IGHV")
        self.assertEqual(matches[0]["seq"], expected["seq"])
        self.assertEqual(matches[0]["functional"].lower(), "functional")

    def test_dig_sequence_fasta(self):
        expected, ungapped, gapped = self.make_references()
        assembly = "".join((VERIFY / "IMGT000035_248000_270000.fasta").read_text().splitlines()[1:])
        query = self.work / "query.fasta"
        query.write_text(">query\n" + assembly[3900:4700] + "\n")
        output = self.work / "target.csv"
        self.run_tool(
            "dig_sequence", "fasta", expected["imgt_match"], ungapped, query,
            "-align", gapped, "-species", "human", "-out_file", output,
        )
        rows = read_csv(output)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["seq"], expected["seq"])
        self.assertEqual(rows[0]["functional"].lower(), "functional")

    def test_blast_conversion_and_append(self):
        blast = self.work / "blast.out"
        blast.write_text(
            "# Query: query1\n"
            "query1\tIGHV1\t100.00\t4\t0\t0\t1\t4\t1\t4\t0.0\t8\n"
            "# Query: query2\n"
            "query2\tIGHV2\t75.00\t4\t1\t0\t1\t4\t2\t5\t0.1\t6\n"
        )
        self.run_tool("blastresults_to_csv", blast, "hits_")
        first = read_csv(self.work / "hits_query1.csv")
        second = read_csv(self.work / "hits_query2.csv")
        self.assertEqual((first[0]["subject"], first[0]["identity"]), ("IGHV1", "100.00"))
        self.assertEqual((second[0]["subject"], second[0]["s start"]), ("IGHV2", "2"))
        self.run_tool("blastresults_to_csv", blast, "hits_", "-a")
        self.assertEqual(read_csv(self.work / "hits_query1.csv"), first * 2)

    def test_parse_imgt_annotations(self):
        output = self.work / "features.csv"
        sequence = self.work / "assembly.fasta"
        self.run_tool("parse_imgt_annotations", IMGT, output, "IGH", "--save_sequence", sequence)
        rows = read_csv(output)
        expected = next(r for r in read_csv(FEATURES) if r["allele"] == "IGHV4-59*01")
        actual = next(r for r in rows if r["allele"] == expected["allele"])
        self.assertEqual(actual["v-region"], expected["v-region"])
        self.assertEqual((actual["start"], actual["end"]), (expected["start"], expected["end"]))
        self.assertTrue(sequence.read_text().startswith(">BK063799"))

    def test_calc_motifs(self):
        self.run_tool("calc_motifs", "IGH", FEATURES)
        self.assertTrue((self.work / "motif_params.json").is_file())
        motif = self.work / "V-HEPTAMER_prob.csv"
        with motif.open() as stream:
            self.assertEqual(Motif("V-HEPTAMER", stream=stream).consensus, "CACAGTG")

    def test_compare_annotations(self):
        output = self.work / "comparison"
        self.run_tool("compare_annotations", VERIFY / "model_IMGT000035.csv",
                      FEATURES, "forward", output)
        rows = read_csv(output.with_suffix(".csv"))
        self.assertTrue(any(r["digger_start"] == "4305" for r in rows))
        self.assertGreater(output.with_suffix(".jpg").stat().st_size, 0)
        self.assertIn("type: V", output.with_suffix(".txt").read_text())


if __name__ == "__main__":
    unittest.main()
