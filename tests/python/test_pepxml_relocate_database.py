"""bin/pepxml_relocate_database.py points pepXMLs at the staged FASTA where the FASTA path they name is gone."""

import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin/pepxml_relocate_database.py"
spec = importlib.util.spec_from_file_location("pepxml_relocate_database", SCRIPT)
relocate_db = importlib.util.module_from_spec(spec)
spec.loader.exec_module(relocate_db)

FASTA = "human_canonical_2026_03_decoys_contam.fasta"


def pepxml(searches, refresh=None, base="/w"):
    """A pepXML as PeptideProphet (with `refresh`) or Percolator (without) writes it: one run summary per
    MSFragger search path in `searches`, each followed by the database refresh when `refresh` is given."""
    lines = ['<?xml version="1.0" encoding="UTF-8"?>',
             f'<msms_pipeline_analysis date="2026-12-08T19:13:22" summary_xml="{base}/g1/interact.pep.xml">',
             '<analysis_summary analysis="database_refresh" time="2026-12-08T19:13:18"/>']
    for i, search in enumerate(searches):
        lines += [f'<msms_run_summary base_name="{base}/run{i}" raw_data_type="mzML" raw_data="mzML">',
                  f'<search_summary base_name="{base}/g1/run{i}" precursor_mass_type="monoisotopic" search_engine="X! Tandem" search_id="1">',
                  f'<search_database local_path="{search}" type="AA"/>',
                  '</search_summary>']
        if refresh is not None:
            lines += ['<analysis_timestamp analysis="peptideprophet" time="2026-12-08T19:13:22" id="1"/>',
                      '<analysis_timestamp analysis="database_refresh" time="2026-12-08T19:13:18" id="1">',
                      f'<database_refresh_timestamp database="{refresh}" min_num_enz_term="0"/>',
                      '</analysis_timestamp>']
        lines += [f'<spectrum_query spectrum="run{i}.00001.00001.2" start_scan="1" end_scan="1" assumed_charge="2" index="{i + 1}">',
                  '<search_result><search_hit hit_rank="1" peptide="PEPTIDEK" protein="sp|P1|X_HUMAN"/></search_result>',
                  '</spectrum_query>', '</msms_run_summary>']
    lines.append('</msms_pipeline_analysis>')
    return "\n".join(lines) + "\n"


class TestRelocateDatabase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.gone = self.root / "gone"  # scratch dirs of finished tasks: never created
        self.upstream = self.root / "upstream"
        self.upstream.mkdir()
        (self.upstream / FASTA).write_text(">sp|P1|X_HUMAN\nPEPTIDEK\n")
        self.task = self.root / "task"
        (self.task / "database").mkdir(parents=True)
        os.symlink(self.upstream / FASTA, self.task / "database" / FASTA)
        self.fasta = str(self.task / "database" / FASTA)

    def tearDown(self):
        self._tmp.cleanup()

    def move_task(self, name):
        """Move the task dir to `name` (before anything is staged)."""
        os.rename(self.task, self.root / name)
        self.task = self.root / name
        self.fasta = str(self.task / "database" / FASTA)

    def stage(self, rel, text):
        """`text` (str or bytes) as an upstream task's pepXML, staged in the task and linked from FragPipe
        location `rel`."""
        n = len(list((self.task / "pepxml_inputs").glob("*"))) + 1 if (self.task / "pepxml_inputs").exists() else 1
        out = self.upstream / str(n) / Path(rel).name
        out.parent.mkdir()
        if isinstance(text, bytes):
            out.write_bytes(text)
        else:
            out.write_text(text)
        staged = self.task / "pepxml_inputs" / str(n) / Path(rel).name
        staged.parent.mkdir(parents=True)
        os.symlink(out, staged)
        location = self.task / rel
        location.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(staged, location)
        return out, location

    def run_script(self, *rels, check=True):
        return subprocess.run([sys.executable, "-I", str(SCRIPT), self.fasta, *rels], cwd=self.task,
                              capture_output=True, text=True, check=check)

    def test_dead_paths_in_every_run_summary_name_the_staged_fasta(self):
        # interact.pep.xml of a group with three LC-MS files, each searched in its own scratch dir
        searches = [str(self.gone / f"nxf.search{i}" / FASTA) for i in range(3)]
        refresh = str(self.gone / "nxf.peptideprophet" / FASTA)
        text = pepxml(searches, refresh, base=str(self.gone / "nxf.peptideprophet"))
        out, location = self.stage("g1/interact.pep.xml", text)
        p = self.run_script("g1/interact.pep.xml")
        self.assertEqual(location.read_text(), pepxml([self.fasta] * 3, self.fasta, base=str(self.gone / "nxf.peptideprophet")))
        self.assertFalse(location.is_symlink())
        self.assertEqual(out.read_text(), text, "the staged input is not written through")
        self.assertFalse(Path(str(location) + ".relocated").exists())
        self.assertIn("g1/interact.pep.xml: 6 FASTA paths", p.stderr)

    def test_percolator_pepxml_without_refresh(self):
        searches = [str(self.gone / "nxf.search" / FASTA)]
        self.stage("interact-run.pep.xml", pepxml(searches))
        self.run_script("interact-run.pep.xml")
        self.assertEqual((self.task / "interact-run.pep.xml").read_text(), pepxml([self.fasta]))

    def test_existing_paths_keep_the_link(self):
        live = str(self.upstream / FASTA)
        _, location = self.stage("g1/interact.pep.xml", pepxml([live, live], live))
        p = self.run_script("g1/interact.pep.xml")
        self.assertTrue(location.is_symlink())
        self.assertEqual(p.stderr, "")

    def test_only_dead_values_change(self):
        live, dead = str(self.upstream / FASTA), str(self.gone / "nxf.peptideprophet" / FASTA)
        _, location = self.stage("g1/interact.pep.xml", pepxml([live], dead))
        self.run_script("g1/interact.pep.xml")
        self.assertEqual(location.read_text(), pepxml([live], self.fasta))

    def test_other_file_names_and_relative_paths_are_kept(self):
        _, location = self.stage("g1/interact.pep.xml",
                                 pepxml([str(self.gone / "nxf.search" / "other.fasta"), FASTA], "database/" + FASTA))
        p = self.run_script("g1/interact.pep.xml")
        self.assertTrue(location.is_symlink())
        self.assertEqual(p.stderr, "")

    def test_no_fasta_elements_keep_the_link(self):
        _, location = self.stage("interact.pep.xml", '<?xml version="1.0"?>\n<msms_pipeline_analysis/>\n')
        self.run_script("interact.pep.xml")
        self.assertTrue(location.is_symlink())

    def test_each_location_is_decided_alone(self):
        live, dead = str(self.upstream / FASTA), str(self.gone / "nxf.search" / FASTA)
        _, kept = self.stage("g1/interact.pep.xml", pepxml([live], live))
        _, copied = self.stage("g2/interact.pep.xml", pepxml([dead], dead))
        self.run_script("g1/interact.pep.xml", "g2/interact.pep.xml")
        self.assertTrue(kept.is_symlink())
        self.assertEqual(copied.read_text(), pepxml([self.fasta], self.fasta))

    def test_attributes_need_not_come_first(self):
        dead = str(self.gone / "nxf.search" / FASTA)
        doc = ('<msms_run_summary base_name="/w/run0">\n'
               '<search_summary base_name="/w/g1/run0"><search_database type="AA" local_path="{}"/></search_summary>\n'
               '<database_refresh_timestamp min_num_enz_term="0" database="{}"/>\n'
               '</msms_run_summary>\n')
        _, location = self.stage("g1/interact.pep.xml", doc.format(dead, dead))
        self.run_script("g1/interact.pep.xml")
        self.assertEqual(location.read_text(), doc.format(self.fasta, self.fasta))

    def test_every_element_on_one_line(self):
        searches = [str(self.gone / f"nxf.search{i}" / FASTA) for i in range(3)]
        refresh = str(self.gone / "nxf.peptideprophet" / FASTA)
        _, location = self.stage("g1/interact.pep.xml", pepxml(searches, refresh).replace("\n", ""))
        p = self.run_script("g1/interact.pep.xml")
        self.assertEqual(location.read_text(), pepxml([self.fasta] * 3, self.fasta).replace("\n", ""))
        self.assertIn("6 FASTA paths", p.stderr)

    def test_other_bytes_are_kept(self):
        # CRLF line ends and bytes that are not UTF-8 are copied as they are
        def doc(path):
            return pepxml([path], path).replace("\n", "\r\n").encode().replace(b"X_HUMAN", b"X_\xff")
        dead = str(self.gone / "nxf.search" / FASTA)
        _, location = self.stage("g1/interact.pep.xml", doc(dead))
        self.run_script("g1/interact.pep.xml")
        self.assertEqual(location.read_bytes(), doc(self.fasta))

    def test_values_are_raw_bytes(self):
        # TPP reads and writes these values as they are: the staged FASTA is written without entities
        self.move_task("task&1")
        dead = str(self.gone / "a&amp;b" / FASTA)
        _, location = self.stage("interact.pep.xml", pepxml([dead], dead))
        self.run_script("interact.pep.xml")
        self.assertIn("/task&1/database/", self.fasta)
        self.assertEqual(location.read_text(), pepxml([self.fasta], self.fasta))

    def test_an_entity_in_a_value_is_not_decoded(self):
        # .../a&amp;b/<FASTA> is gone although .../a&b/<FASTA> exists; .../c&amp;d/<FASTA> exists as named
        for d in ("a&b", "c&amp;d"):
            (self.root / d).mkdir()
            (self.root / d / FASTA).write_text(">sp|P1|X_HUMAN\nPEPTIDEK\n")
        gone, live = str(self.root / "a&amp;b" / FASTA), str(self.root / "c&amp;d" / FASTA)
        _, copied = self.stage("g1/interact.pep.xml", pepxml([gone], gone))
        _, kept = self.stage("g2/interact.pep.xml", pepxml([live], live))
        self.run_script("g1/interact.pep.xml", "g2/interact.pep.xml")
        self.assertEqual(copied.read_text(), pepxml([self.fasta], self.fasta))
        self.assertTrue(kept.is_symlink())

    def test_a_quote_in_the_staged_path_is_refused(self):
        self.move_task('task"1')
        dead, live = str(self.gone / "nxf.search" / FASTA), str(self.upstream / FASTA)
        _, location = self.stage("g1/interact.pep.xml", pepxml([dead], dead))
        self.stage("g2/interact.pep.xml", pepxml([live], live))
        self.assertEqual(self.run_script("g2/interact.pep.xml", check=False).returncode, 0, "nothing to replace")
        p = self.run_script("g1/interact.pep.xml", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("which would end the attribute value", p.stderr)
        self.assertTrue(location.is_symlink())

    def test_a_taken_copy_name_stops_the_script(self):
        # <location>.relocated already exists (a file, a link out of the task, a dangling link): the script
        # exits non-zero, the location stays a link, and nothing is written through
        dead = str(self.gone / "nxf.search" / FASTA)
        outside, never = self.root / "outside.txt", self.root / "never_created"
        outside.write_text("outside\n")
        takers = {"file": lambda p: p.write_text("taken\n"),
                  "link": lambda p: os.symlink(outside, p),
                  "dangling": lambda p: os.symlink(never, p)}
        for kind, take in takers.items():
            with self.subTest(kind):
                src, location = self.stage(f"{kind}/interact.pep.xml", pepxml([dead], dead))
                take(Path(str(location) + ".relocated"))
                p = self.run_script(f"{kind}/interact.pep.xml", check=False)
                self.assertNotEqual(p.returncode, 0)
                self.assertIn("File exists", p.stderr)
                self.assertTrue(location.is_symlink())
                self.assertEqual(src.read_text(), pepxml([dead], dead))
        self.assertEqual((self.task / "file/interact.pep.xml.relocated").read_text(), "taken\n")
        self.assertEqual(outside.read_text(), "outside\n")
        self.assertFalse(never.exists())

    def test_the_fasta_must_be_a_readable_absolute_file(self):
        for fasta in ("database/" + FASTA, str(self.gone / FASTA)):
            p = subprocess.run([sys.executable, "-I", str(SCRIPT), fasta, "interact.pep.xml"], cwd=self.task,
                               capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("is not an absolute path to a readable file", p.stderr)

    @unittest.skipIf(hasattr(os, "geteuid") and os.geteuid() == 0, "root reads files without read permission")
    def test_an_unreadable_fasta_is_refused(self):
        (self.upstream / FASTA).chmod(0)
        p = self.run_script("interact.pep.xml", check=False)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("is not an absolute path to a readable file", p.stderr)

    def test_is_dead(self):
        self.assertTrue(relocate_db.is_dead(str(self.gone / FASTA).encode(), FASTA))
        self.assertFalse(relocate_db.is_dead(str(self.upstream / FASTA).encode(), FASTA))
        self.assertFalse(relocate_db.is_dead(FASTA.encode(), FASTA))
        self.assertFalse(relocate_db.is_dead(str(self.gone / "other.fasta").encode(), FASTA))


if __name__ == "__main__":
    unittest.main()
