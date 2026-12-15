"""Tests for default-merge fill-missing union (never overwrite target values)."""

import tempfile
import unittest
from pathlib import Path

import gemmi

import import_metadata as im


class MergeFillMissingTest(unittest.TestCase):
    def test_fills_missing_pairs_keeps_target_values(self):
        """Add absent tags; keep target id/details (do not take import id=2)."""
        target = """data_target
_em_ctf_correction.details ?
_em_ctf_correction.id 1
#
loop_
_atom_site.group_PDB
_atom_site.id
ATOM 1
"""
        incoming = """data_in
_em_ctf_correction.amplitude_correction 0.5
_em_ctf_correction.id 2
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block, str(target_file), str(out_file)
            )
            self.assertTrue(result.success)
            merged = out_file.read_text(encoding="utf-8")
            self.assertIn("amplitude_correction", merged)
            self.assertIn("0.5", merged)
            self.assertIn("_em_ctf_correction.details", merged)
            self.assertIn("_em_ctf_correction.id 1", merged)
            self.assertNotIn("_em_ctf_correction.id 2", merged)
            self.assertIn("_em_ctf_correction.id", result.skipped_items)
            self.assertNotIn("_em_ctf_correction", result.skipped_categories)

    def test_fills_missing_into_single_row_loop(self):
        """BUSTER-style one-row _diffrn loop gains ambient_temp; details kept."""
        target = """data_target
loop_
_diffrn.id
_diffrn.crystal_id
_diffrn.details
1 1
;   data as used in refinement
;
#
"""
        incoming = """data_in
_diffrn.ambient_temp 100
_diffrn.id 1
_diffrn.crystal_id 1
_diffrn.details ?
_diffrn.pdbx_serial_crystal_experiment N
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block, str(target_file), str(out_file)
            )
            self.assertTrue(result.success)
            block = gemmi.cif.read(str(out_file))[0]
            self.assertEqual(block.find_value("_diffrn.ambient_temp"), "100")
            self.assertEqual(block.find_value("_diffrn.pdbx_serial_crystal_experiment"), "N")
            self.assertEqual(block.find_value("_diffrn.id"), "1")
            details = block.find_value("_diffrn.details")
            self.assertIsNotNone(details)
            self.assertIn("data as used in refinement", details)
            self.assertNotEqual(details.strip(), "?")

    def test_skips_unsafe_multi_row_loop_fill(self):
        """Multi-row target loop + pair import with no name match → leave unchanged."""
        target = """data_target
loop_
_software.pdbx_ordinal
_software.name
1 BUSTER
2 REFMAC
#
"""
        incoming = """data_in
_software.version 2.11.8
_software.name autoPROC
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block, str(target_file), str(out_file)
            )
            self.assertTrue(result.success)
            merged = out_file.read_text(encoding="utf-8")
            self.assertIn("BUSTER", merged)
            self.assertIn("REFMAC", merged)
            self.assertNotIn("autoPROC", merged)
            self.assertNotIn("2.11.8", merged)
            self.assertIn("_software", result.skipped_categories)

    def test_software_stub_unions_with_reference_loop_by_name(self):
        """BUSTER pair stub + multi-row software loop: keep date, add other programs."""
        target = """data_target
_software.pdbx_ordinal 1
_software.classification refinement
_software.name BUSTER
_software.version 2.11.8
_software.date 2024-07-10
_software.description ?
#
"""
        incoming = """data_in
loop_
_software.classification
_software.date
_software.name
_software.version
_software.pdbx_ordinal
refinement ? BUSTER 2.11.8 1
'data reduction' ? autoPROC . 2
'data scaling' ? STARANISO . 3
phasing ? autoBUSTER . 4
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block, str(target_file), str(out_file)
            )
            self.assertTrue(result.success)
            block = gemmi.cif.read(str(out_file))[0]
            names = list(block.find_loop("_software.name"))
            self.assertEqual(names, ["BUSTER", "autoPROC", "STARANISO", "autoBUSTER"])
            dates = list(block.find_loop("_software.date"))
            self.assertEqual(dates[0], "2024-07-10")
            self.assertNotIn("_software", result.skipped_categories)

    def test_new_category_still_appended(self):
        target = """data_target
_entry.id target1
#
"""
        incoming = """data_in
_citation.id primary
_citation.title 'Hello'
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block, str(target_file), str(out_file)
            )
            self.assertTrue(result.success)
            merged = out_file.read_text(encoding="utf-8")
            self.assertIn("_citation.title", merged)
            self.assertIn("Hello", merged)
            self.assertEqual(result.skipped_categories, set())

    def test_keep_target_preserves_all_pairs_in_category(self):
        """When import adds nothing new, every existing pair must be kept."""
        target = """data_target
_diffrn_radiation_wavelength.id 1
_diffrn_radiation_wavelength.wavelength 0.87313
_diffrn_radiation_wavelength.wt 1.0
#
"""
        incoming = """data_in
_diffrn_radiation_wavelength.id 1
_diffrn_radiation_wavelength.wt 1.0
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block, str(target_file), str(out_file)
            )
            self.assertTrue(result.success)
            block = gemmi.cif.read(str(out_file))[0]
            self.assertEqual(
                block.find_value("_diffrn_radiation_wavelength.wavelength"),
                "0.87313",
            )
            self.assertEqual(block.find_value("_diffrn_radiation_wavelength.id"), "1")
            self.assertEqual(block.find_value("_diffrn_radiation_wavelength.wt"), "1.0")


if __name__ == "__main__":
    unittest.main()
