"""Tests for electron crystallography (EC) method detection and import."""

import tempfile
import unittest
from pathlib import Path

import gemmi

import import_metadata as im


def _ec_cif(*, with_ec_extras: bool = True) -> str:
    extras = ""
    if with_ec_extras:
        extras = """
_pdbx_exptl_subtype.exptl_method 'ELECTRON CRYSTALLOGRAPHY'
_pdbx_exptl_crystal_process.id 1
_pdbx_exptl_crystal_process.crystal_id 1
_pdbx_exptl_crystal_cryo_treatment.crystal_id 1
_pdbx_diffrn_ed.id 1
_pdbx_diffrn_ed.diffrn_id 1
"""
    return f"""data_ec
_exptl.method 'ELECTRON CRYSTALLOGRAPHY'
_diffrn.id 1
_diffrn_detector.diffrn_id 1
_diffrn_radiation.diffrn_id 1
_diffrn_source.diffrn_id 1
_software.name 'test-soft'
_pdbx_initial_refinement_model.id 1
{extras}#
"""


def _ec_target_cif() -> str:
    return """data_tgt
_exptl.method 'ELECTRON CRYSTALLOGRAPHY'
_atom_site.group_PDB ATOM
_atom_site.id 1
#
"""


class EcMethodDetectionTest(unittest.TestCase):
    def test_detect_ec(self):
        doc = gemmi.cif.read_string(_ec_cif(with_ec_extras=False))
        self.assertEqual(im.detect_method_from_input(doc), "EC")

    def test_authors_default_for_ec(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ec.cif"
            path.write_text(_ec_cif(with_ec_extras=False), encoding="utf-8")
            chosen = im.resolve_authors_spec_path(str(path))
            self.assertEqual(chosen.name, "AUTHORS_DEFAULT.csv")


class EcImportTest(unittest.TestCase):
    def test_merge_copies_xray_and_ec_categories(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            ref = tmp_path / "ref.cif"
            tgt = tmp_path / "tgt.cif"
            out = tmp_path / "merged.cif"
            log = tmp_path / "import.log"
            ref.write_text(_ec_cif(with_ec_extras=True), encoding="utf-8")
            tgt.write_text(_ec_target_cif(), encoding="utf-8")
            ec_spec = str(im.resolve_spec_path("specs/EC.csv"))
            outcome = im.import_metadata(
                str(ref),
                [ec_spec],
                None,
                merge_to_file=str(tgt),
                merge_output_file=str(out),
                log_file=str(log),
            )
            self.assertTrue(outcome.ok)
            self.assertEqual(outcome.exit_status, 0)
            merged = out.read_text(encoding="utf-8")
            self.assertIn("_diffrn.id", merged)
            self.assertIn("_software.name", merged)
            self.assertIn("_pdbx_exptl_subtype.exptl_method", merged)
            self.assertIn("_pdbx_exptl_crystal_process.id", merged)
            self.assertIn("_pdbx_exptl_crystal_cryo_treatment.crystal_id", merged)
            self.assertIn("_pdbx_diffrn_ed.id", merged)

    def test_merge_succeeds_when_ec_extras_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            ref = tmp_path / "ref.cif"
            tgt = tmp_path / "tgt.cif"
            out = tmp_path / "merged.cif"
            log = tmp_path / "import.log"
            ref.write_text(_ec_cif(with_ec_extras=False), encoding="utf-8")
            tgt.write_text(_ec_target_cif(), encoding="utf-8")
            ec_spec = str(im.resolve_spec_path("specs/EC.csv"))
            outcome = im.import_metadata(
                str(ref),
                [ec_spec],
                None,
                merge_to_file=str(tgt),
                merge_output_file=str(out),
                log_file=str(log),
            )
            self.assertTrue(outcome.ok)
            self.assertEqual(outcome.exit_status, 0)
            merged = out.read_text(encoding="utf-8")
            self.assertIn("_diffrn.id", merged)
            self.assertIn("_software.name", merged)
            self.assertNotIn("_pdbx_exptl_subtype", merged)
            self.assertNotIn("_pdbx_diffrn_ed", merged)
            log_text = log.read_text(encoding="utf-8")
            self.assertIn("_pdbx_exptl_subtype", log_text)
            self.assertRegex(log_text, r"(?i)not found")


if __name__ == "__main__":
    unittest.main()
