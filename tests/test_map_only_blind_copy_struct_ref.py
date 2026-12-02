"""EM map-only blind copy must not import _struct_ref*."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import gemmi

from import_metadata import import_metadata
from polymer_safeguards import (
    MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES,
    strip_map_only_blind_copy_excluded_categories,
)

SPEC = Path(__file__).resolve().parent.parent / "specs" / "MACROMOLECULES.csv"
EM_SPEC = Path(__file__).resolve().parent.parent / "specs" / "MACROMOLECULES_EM.csv"


def _write(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8")


def _map_only_header() -> str:
    return """_exptl.method 'ELECTRON MICROSCOPY'
#
loop_
_database_2.database_id
WWPDB
EMDB
"""


def _block_categories(path: Path) -> set[str]:
    block = gemmi.cif.read(str(path))[0]
    cats: set[str] = set()
    for item in block:
        if item.pair is not None:
            cats.add(item.pair[0].split(".", 1)[0])
        elif item.loop is not None and item.loop.tags:
            cats.add(item.loop.tags[0].split(".", 1)[0])
    return cats


class MapOnlyBlindCopyStructRefTest(unittest.TestCase):
    def test_strip_helper_drops_struct_ref_family(self):
        cif = """data_test
_entity.id 1
_struct_ref.id 1
_struct_ref.entity_id 1
_struct_ref.db_name UNP
_struct_ref.db_code P00001
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
1 1 1 2
#
loop_
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.seq_num
_struct_ref_seq_dif.db_mon_id
_struct_ref_seq_dif.mon_id
1 1 A ALA
#
_software.name foo
"""
        out = strip_map_only_blind_copy_excluded_categories(gemmi.cif.read_string(cif)[0])
        cats = set()
        for item in out:
            if item.pair is not None:
                cats.add(item.pair[0].split(".", 1)[0])
            elif item.loop is not None and item.loop.tags:
                cats.add(item.loop.tags[0].split(".", 1)[0])
        self.assertIn("_entity", cats)
        self.assertIn("_software", cats)
        for cat in MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES:
            self.assertNotIn(cat, cats)

    def test_blind_copy_omits_struct_ref_and_clears_target_orphans(self):
        reference = f"""data_ref
{_map_only_header()}
#
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polypeptide(L) Protein-from-ref
#
loop_
_entity_poly.entity_id
_entity_poly.pdbx_seq_one_letter_code
1 AG
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
1 2 GLY
#
loop_
_struct_ref.id
_struct_ref.entity_id
_struct_ref.db_name
_struct_ref.db_code
1 1 UNP P00001
#
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
1 1 1 2
#
loop_
_em_entity_assembly.id
_em_entity_assembly.entity_id_list
_em_entity_assembly.name
1 1 Sample-from-ref
"""
        target = f"""data_tgt
{_map_only_header()}
#
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polypeptide(L) Old-name
#
loop_
_struct_ref.id
_struct_ref.entity_id
_struct_ref.db_name
_struct_ref.db_code
9 1 UNP OLDORPHAN
#
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
9 9 1 1
"""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref_path = root / "ref.cif"
            tgt_path = root / "tgt.cif"
            out_path = root / "merged.cif"
            log_path = root / "merged.log"
            _write(ref_path, reference)
            _write(tgt_path, target)
            outcome = import_metadata(
                str(ref_path),
                [str(SPEC), str(EM_SPEC)],
                str(root / "unused.cif"),
                merge_to_file=str(tgt_path),
                merge_output_file=str(out_path),
                log_file=str(log_path),
            )
            self.assertTrue(outcome.ok)
            self.assertEqual(outcome.exit_status, 0)
            self.assertIsNotNone(outcome.safeguard_result)
            self.assertEqual(outcome.safeguard_result.mode, "blind_copy_em_map_only")

            cats = _block_categories(out_path)
            self.assertIn("_entity", cats)
            self.assertIn("_entity_poly", cats)
            self.assertIn("_entity_poly_seq", cats)
            self.assertIn("_em_entity_assembly", cats)
            for cat in MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES:
                self.assertNotIn(cat, cats)

            desc = [
                str(v).strip().strip("'\"")
                for v in gemmi.cif.read(str(out_path))[0].find_values(
                    "_entity.pdbx_description"
                )
            ]
            self.assertEqual(desc, ["Protein-from-ref"])

            log_text = log_path.read_text(encoding="utf-8")
            self.assertIn("blind_copy_em_map_only", log_text)
            self.assertIn("_struct_ref* omitted for dictionary validity", log_text)
            imported_section = log_text.split("IMPORTED CATEGORIES AND ITEMS", 1)[1].split(
                "CATEGORIES NOT FOUND", 1
            )[0]
            self.assertNotIn("_struct_ref", imported_section)


if __name__ == "__main__":
    unittest.main()
