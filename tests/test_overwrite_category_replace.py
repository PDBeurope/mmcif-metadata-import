"""Tests for --overwrite-existing item-level union within a category."""

import tempfile
import unittest
from pathlib import Path

import gemmi

import import_metadata as im


class OverwriteCategoryMergeTest(unittest.TestCase):
    def test_overwrite_keeps_non_imported_pairs_contiguously(self):
        """Keep entry_id from target; replace/add imported keyword items in one cluster."""
        target = """data_target
_struct_keywords.entry_id target1
_struct_keywords.pdbx_keywords CrystalDirect
#
loop_
_atom_site.group_PDB
_atom_site.id
ATOM 1
"""
        incoming = """data_in
_struct_keywords.text 'TOXIN, fragment'
_struct_keywords.pdbx_keywords TOXIN
_struct_keywords.pdbx_details ?
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block,
                str(target_file),
                str(out_file),
                overwrite_existing=True,
            )
            self.assertTrue(result.success)
            self.assertIn("_struct_keywords", result.overwritten_categories)
            self.assertIn("_struct_keywords.pdbx_keywords", result.overwritten_items)
            self.assertNotIn("_struct_keywords.entry_id", result.overwritten_items)

            merged = out_file.read_text(encoding="utf-8")
            self.assertIn("_struct_keywords.entry_id", merged)
            self.assertIn("target1", merged)
            self.assertIn("_struct_keywords.text", merged)
            self.assertIn("TOXIN", merged)
            self.assertNotIn("CrystalDirect", merged)
            self.assertEqual(merged.count("_struct_keywords"), 4)

            # Contiguous: all keyword tags before atom_site, no second cluster later
            lines = merged.splitlines()
            kw_lines = [i for i, line in enumerate(lines) if "_struct_keywords" in line]
            atom_line = next(i for i, line in enumerate(lines) if "_atom_site" in line)
            self.assertEqual(kw_lines, list(range(kw_lines[0], kw_lines[0] + 4)))
            self.assertLess(kw_lines[-1], atom_line)

    def test_overwrite_removes_loop_when_category_imported_as_pairs(self):
        target = """data_target
loop_
_software.name
_software.version
BUSTER 2.11.8
#
"""
        incoming = """data_in
_software.name autoPROC
_software.version .
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_file = tmp_path / "target.cif"
            target_file.write_text(target, encoding="utf-8")
            meta_block = gemmi.cif.read_string(incoming)[0]
            out_file = tmp_path / "merged.cif"
            result = im.merge_metadata_to_file(
                meta_block,
                str(target_file),
                str(out_file),
                overwrite_existing=True,
            )
            self.assertTrue(result.success)
            merged = out_file.read_text(encoding="utf-8")
            self.assertNotIn("BUSTER", merged)
            self.assertIn("autoPROC", merged)


if __name__ == "__main__":
    unittest.main()
