"""merge_split_search.py merges the files of one search as msfragger_pep_split.py does.

msfragger_pep_split.py sums the chunk histograms of each file (:157-163), generates the expect functions
of all files in ONE MSFragger call with their histograms in input-file order (:114, :639-640), and then
merges each file (:488-496). A joint search (--msfragger_search joint) gives the script all files of a
params set; a per-file search gives it one.

Mutation: main() ran one --generate_expect_functions call for each sample; test_one_expect_call_for_all_samples
failed; the revert made it pass.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "modules/local/mergesplitsearch/resources/usr/bin"))
import merge_split_search as mss  # noqa: E402


class TestMergeSamples(unittest.TestCase):
    def run_main(self, samples):
        with TemporaryDirectory() as d:
            root = Path(d)
            jar = root / "MSFragger-4.4.1.jar"
            jar.write_text("")
            fasta = root / "db.fasta"
            fasta.write_text(">p\nPEPTIDEK\n")
            chunks = []
            for i in range(2):
                chunk = root / f"chunk_{i + 1}"
                chunk.mkdir()
                for n, sample in enumerate(samples):
                    (chunk / f"{sample}_scores_histogram.tsv").write_text(f"{i + n}\t1\n")
                chunks.append(chunk)
            outdir = root / "out"
            calls = []

            def fake_run(cmd, cwd, check):
                calls.append(list(cmd))
                for sample in samples:
                    (Path(cwd) / f"{sample}_expectscore.tsv").write_text("0 0 0\n")

            merged = []
            argv = ["merge_split_search.py", "--sample_name", *samples, "--chunk_dirs", ",".join(map(str, chunks)),
                    "--num_chunks", "2", "--msfragger_cmd", f"java -jar {jar} --license l", "--outdir", str(outdir),
                    "--fasta_path", str(fasta)]
            with mock.patch.object(sys, "argv", argv), \
                    mock.patch.object(mss.subprocess, "run", side_effect=fake_run), \
                    mock.patch.object(mss, "combine_results", side_effect=lambda **kw: merged.append(kw["sample_name"])):
                mss.main()
            histos = {s: (outdir / f"{s}_scores_histogram.tsv").read_text().split() for s in samples}
            return calls, merged, histos

    def test_one_expect_call_for_all_samples(self):
        calls, _merged, _histos = self.run_main(["s_10", "s_1"])
        self.assertEqual(len(calls), 1, calls)
        self.assertEqual(calls[0][calls[0].index("--generate_expect_functions") + 1:],
                         ["s_10_scores_histogram.tsv", "s_1_scores_histogram.tsv"])

    def test_each_sample_merged_with_its_own_histogram(self):
        _calls, merged, histos = self.run_main(["s_10", "s_1"])
        self.assertEqual(merged, ["s_10", "s_1"])
        # chunk sums: s_10 (n=0) 0+1, s_1 (n=1) 1+2
        self.assertEqual(histos, {"s_10": ["1", "2"], "s_1": ["3", "2"]})

    def test_one_sample_keeps_the_per_file_command(self):
        calls, merged, _histos = self.run_main(["sample_A"])
        self.assertEqual(calls[0][-2:], ["--generate_expect_functions", "sample_A_scores_histogram.tsv"])
        self.assertEqual(merged, ["sample_A"])


if __name__ == "__main__":
    unittest.main()
