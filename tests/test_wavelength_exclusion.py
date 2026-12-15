"""Tests for wavelength item exclusions (X-ray/EC vs X-ray serial)."""

import tempfile
import unittest
from pathlib import Path

import gemmi

import import_metadata as im

WAVELENGTH_EXCLUSIONS = {
    "_diffrn_radiation_wavelength.wavelength",
    "_diffrn_radiation.wavelength_id",
    "_diffrn_radiation.pdbx_wavelength",
    "_diffrn_radiation.pdbx_wavelength_list",
    "_diffrn_source.pdbx_wavelength",
    "_diffrn_source.pdbx_wavelength_list",
}


class WavelengthExclusionTest(unittest.TestCase):
    def test_xray_and_ec_exclude_wavelength_items(self):
        for spec in ("specs/XRAY.csv", "specs/EC.csv"):
            _, _, _, excluded_items = im.parse_specification_file(spec)
            self.assertEqual(
                WAVELENGTH_EXCLUSIONS,
                excluded_items & WAVELENGTH_EXCLUSIONS,
                msg=spec,
            )

    def test_xray_serial_keeps_wavelength_items(self):
        _, _, _, excluded_items = im.parse_specification_file("specs/XRAY_SERIAL.csv")
        self.assertFalse(excluded_items & WAVELENGTH_EXCLUSIONS)

    def test_import_skips_wavelength_pairs(self):
        cif = """data_ref
_exptl.method 'X-RAY DIFFRACTION'
_diffrn_radiation_wavelength.id 1
_diffrn_radiation_wavelength.wavelength 0.967697
_diffrn_radiation_wavelength.wt 1.0
_diffrn_source.pdbx_wavelength ?
_diffrn_source.pdbx_wavelength_list 0.967697
_diffrn_radiation.wavelength_id 1
_diffrn_radiation.pdbx_wavelength ?
_diffrn_radiation.pdbx_wavelength_list ?
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            inp = tmp_path / "ref.cif"
            out = tmp_path / "out.cif"
            inp.write_text(cif, encoding="utf-8")
            outcome = im.import_metadata(
                str(inp),
                [str(im.resolve_spec_path("specs/XRAY.csv"))],
                str(out),
            )
            self.assertTrue(outcome.ok)
            text = out.read_text(encoding="utf-8")
            self.assertIn("_diffrn_radiation_wavelength.id", text)
            self.assertIn("_diffrn_radiation_wavelength.wt", text)
            for tag in WAVELENGTH_EXCLUSIONS:
                self.assertNotIn(tag, text)

    def test_import_filters_wavelength_loop_column(self):
        cif = """data_ref
_exptl.method 'X-RAY DIFFRACTION'
loop_
_diffrn_radiation_wavelength.id
_diffrn_radiation_wavelength.wavelength
_diffrn_radiation_wavelength.wt
1 0.967697 1.0
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            inp = tmp_path / "ref.cif"
            out = tmp_path / "out.cif"
            inp.write_text(cif, encoding="utf-8")
            outcome = im.import_metadata(
                str(inp),
                [str(im.resolve_spec_path("specs/XRAY.csv"))],
                str(out),
            )
            self.assertTrue(outcome.ok)
            # Metadata-only output strips the data_ header; wrap for gemmi.
            wrapped = "data_out\n" + out.read_text(encoding="utf-8")
            block = gemmi.cif.read_string(wrapped)[0]
            tags = []
            for item in block:
                if item.loop is not None:
                    tags.extend(item.loop.tags)
                elif item.pair is not None:
                    tags.append(item.pair[0])
            self.assertIn("_diffrn_radiation_wavelength.id", tags)
            self.assertIn("_diffrn_radiation_wavelength.wt", tags)
            self.assertNotIn("_diffrn_radiation_wavelength.wavelength", tags)
            self.assertNotIn("0.967697", out.read_text(encoding="utf-8"))

    def test_xray_serial_imports_wavelength(self):
        cif = """data_ref
_exptl.method 'X-RAY DIFFRACTION'
_diffrn_radiation_wavelength.id 1
_diffrn_radiation_wavelength.wavelength 0.967697
_diffrn_radiation_wavelength.wt 1.0
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            inp = tmp_path / "ref.cif"
            out = tmp_path / "out.cif"
            inp.write_text(cif, encoding="utf-8")
            outcome = im.import_metadata(
                str(inp),
                [str(im.resolve_spec_path("specs/XRAY_SERIAL.csv"))],
                str(out),
            )
            self.assertTrue(outcome.ok)
            text = out.read_text(encoding="utf-8")
            self.assertIn("_diffrn_radiation_wavelength.wavelength", text)
            self.assertIn("0.967697", text)


if __name__ == "__main__":
    unittest.main()
