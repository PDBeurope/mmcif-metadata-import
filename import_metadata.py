#!/usr/bin/env python3
"""
mmCIF Metadata Importer: import specific categories and items from mmCIF files using gemmi.
Creates metadata-only files or merges metadata into existing models based on CSV specifications.

Author: Deborah Harrus, Protein Data Bank in Europe (PDBe)
       https://www.ebi.ac.uk/pdbe
"""

import sys
import os
import re
import json
import argparse
import csv
from pathlib import Path
from typing import List, NamedTuple, Optional

import gemmi

from polymer_safeguards import (
    MACROMOLECULE_CATEGORIES,
    MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES,
    validate_macromolecule_merge,
    strip_macromolecule_categories,
    strip_map_only_blind_copy_excluded_categories,
    macromolecule_spec_in_use,
    block_has_items,
    SafeguardResult,
    needs_content_id_remap,
    needs_polymer_metadata_id_remap,
    remap_macromolecule_metadata_for_target,
    reconcile_polymer_struct_asym_in_mmcif_file,
    restrict_macromolecule_metadata_to_entities,
    merge_partial_macromolecule_rows,
    categories_in_block,
)

PROJECT_ROOT = Path(__file__).resolve().parent


def get_spec_dir() -> Optional[Path]:
    """
    Directory containing bundled specification CSV files.

    Repository checkouts place them next to ``import_metadata.py``; pip installs
    place them under ``<sys.prefix>/specs/`` via setuptools ``data-files``.
    """
    for candidate in (PROJECT_ROOT / "specs", Path(sys.prefix) / "specs"):
        if candidate.is_dir():
            return candidate
    return None


def _default_spec_dir() -> Path:
    return get_spec_dir() or PROJECT_ROOT / "specs"


class ImportMetadataOutcome(NamedTuple):
    """Result of import_metadata(): ok=False means hard failure; exit_status 2 = macromolecules omitted."""

    ok: bool
    exit_status: int  # 0 success (including partial macromolecule import), 1 failure, 2 macromolecule categories omitted
    safeguard_result: Optional[SafeguardResult]


class MergeMetadataResult(NamedTuple):
    """Result of merge_metadata_to_file()."""

    success: bool
    skipped_categories: set
    skipped_items: set
    overwritten_categories: set
    overwritten_items: set


def resolve_spec_path(spec_path):
    """
    Resolve a specification file path from either:
    - current working directory (override / custom specs),
    - repository layout (``<project>/specs/`` next to this module), or
    - pip install layout (``<sys.prefix>/specs/``).
    """
    candidate = Path(spec_path)
    if candidate.exists():
        return candidate

    spec_dir = get_spec_dir()
    if spec_dir is not None:
        bundled = spec_dir / candidate.name
        if bundled.exists():
            return bundled

    package_candidate = PROJECT_ROOT / candidate
    if package_candidate.exists():
        return package_candidate

    prefix_candidate = Path(sys.prefix) / candidate
    if prefix_candidate.exists():
        return prefix_candidate

    return candidate


def parse_specification_file(spec_file_path):
    """
    Parse the CSV specification file to determine which categories and items to include/exclude.
    
    Returns:
        tuple: (included_categories, included_items, excluded_categories, excluded_items)
    """
    included_categories = set()
    included_items = set()
    excluded_categories = set()
    excluded_items = set()
    
    spec_file_path = resolve_spec_path(spec_file_path)
    with open(spec_file_path, 'r', newline='') as f:
        reader = csv.DictReader(f)
        for row in reader:
            category = row['category']
            item = row['item']
            should_import = row['should_import'].upper() == 'Y'
            item_type = row['type']
            
            if item_type == 'category':
                if should_import:
                    included_categories.add(category)
                else:
                    excluded_categories.add(category)
            elif item_type == 'item':
                if item:  # Only process if item is not empty
                    full_item_name = f"{category}.{item}"
                    if should_import:
                        included_items.add(full_item_name)
                    else:
                        excluded_items.add(full_item_name)
    
    return included_categories, included_items, excluded_categories, excluded_items


def parse_multiple_specification_files(spec_files):
    """
    Parse multiple CSV specification files and merge their specifications.
    
    Args:
        spec_files (list): List of CSV file paths to parse
    
    Returns:
        tuple: (included_categories, included_items, excluded_categories, excluded_items)
    """
    all_included_categories = set()
    all_included_items = set()
    all_excluded_categories = set()
    all_excluded_items = set()
    
    for spec_file in spec_files:
        included_categories, included_items, excluded_categories, excluded_items = parse_specification_file(spec_file)
        
        all_included_categories.update(included_categories)
        all_included_items.update(included_items)
        all_excluded_categories.update(excluded_categories)
        all_excluded_items.update(excluded_items)
    
    return all_included_categories, all_included_items, all_excluded_categories, all_excluded_items


def should_include_block(block_name, included_categories, excluded_categories):
    """Determine if a block should be included based on category rules."""
    # For mmCIF files, we typically have one data block, so we need to check
    # if any items in the block should be included
    if block_name in excluded_categories:
        return False
    if block_name in included_categories:
        return True
    # If not explicitly included or excluded, we need to check individual items
    return None  # Special value to indicate we need to check items


def get_category_from_item(item_name):
    """Extract category name from item name (e.g., '_pdbx_contact_author.id' -> '_pdbx_contact_author')"""
    if '.' in item_name:
        return item_name.split('.')[0]
    return item_name


def detect_method_from_input(doc):
    """
    Detect the method FROM the input mmCIF file based on exptl.method and database_2.database_id.
    
    Returns:
        str: The detected method (EM_MAP_MODEL, EM_MAP_ONLY, EM_MODEL_ONLY, NMR, XRAY, EC)
    """
    if len(doc) == 0:
        raise ValueError("No data blocks found in input file")
    
    block = doc[0]  # Get the first data block
    
    # Get exptl.method value
    exptl_method = None
    for item in block:
        if item.pair is not None and item.pair[0] == "_exptl.method":
            exptl_method = item.pair[1]
            break
    
    if exptl_method is None:
        raise ValueError("Could not find _exptl.method in input file")
    
    # Remove quotes if present (both single and double quotes)
    exptl_method = exptl_method.strip('"').strip("'")
    
    # Check for XRAY
    if exptl_method == "X-RAY DIFFRACTION":
        return "XRAY"

    # Check for electron crystallography (X-ray-like diffraction categories + EC-specific)
    if exptl_method == "ELECTRON CRYSTALLOGRAPHY":
        return "EC"
    
    # Check for NMR
    if exptl_method == "SOLUTION NMR":
        return "NMR"
    
    # Check for EM methods
    if exptl_method == "ELECTRON MICROSCOPY":
        # Get database_2.database_id values
        database_ids = []
        for item in block:
            if item.loop is not None:
                loop = item.loop
                if "_database_2.database_id" in [tag for tag in loop.tags]:
                    # Find the index of database_id in the loop
                    db_id_index = None
                    for i, tag in enumerate(loop.tags):
                        if tag == "_database_2.database_id":
                            db_id_index = i
                            break
                    
                    if db_id_index is not None:
                        # Extract database_id values
                        num_tags = len(loop.tags)
                        for i in range(db_id_index, len(loop.values), num_tags):
                            if i < len(loop.values):
                                database_ids.append(loop.values[i])
        
        # Determine EM method based on database_ids
        if "WWPDB" in database_ids and "EMDB" in database_ids and "PDB" in database_ids:
            return "EM_MAP_MODEL"
        elif "WWPDB" in database_ids and "EMDB" in database_ids:
            return "EM_MAP_ONLY"
        elif "WWPDB" in database_ids and "PDB" in database_ids:
            return "EM_MODEL_ONLY"
        else:
            raise ValueError(f"Unexpected database_2.database_id values for EM method: {database_ids}")
    
    raise ValueError(f"Unknown exptl.method: {exptl_method}")


# Subset of detect_method_from_input() return values that denote electron microscopy.
EM_METHOD_CODES = frozenset({"EM_MAP_MODEL", "EM_MAP_ONLY", "EM_MODEL_ONLY"})

# PDBx deposition vocabulary for _em_experiment.reconstruction_method
EM_RECONSTRUCTION_METHOD_VOCAB = frozenset({
    "CRYSTALLOGRAPHY",
    "HELICAL",
    "SINGLE PARTICLE",
    "SUBTOMOGRAM AVERAGING",
    "TOMOGRAPHY",
})


def normalize_em_reconstruction_method(value: Optional[str]) -> Optional[str]:
    """Normalize a reconstruction_method value to PDBx deposition vocabulary, or None."""
    if value is None:
        return None
    cleaned = value.strip().strip('"').strip("'")
    if not cleaned or cleaned in ("?", "."):
        return None
    normalized = " ".join(cleaned.upper().split())
    if normalized in EM_RECONSTRUCTION_METHOD_VOCAB:
        return normalized
    return None


def detect_em_reconstruction_method_from_block(block: gemmi.cif.Block) -> Optional[str]:
    """Read ``_em_experiment.reconstruction_method`` from a mmCIF block."""
    for item in block:
        if item.pair is not None and item.pair[0] == "_em_experiment.reconstruction_method":
            return normalize_em_reconstruction_method(item.pair[1])
    return None


def detect_em_reconstruction_method_from_mmcif_path(mmcif_path: str) -> Optional[str]:
    """Return normalized ``_em_experiment.reconstruction_method`` from a mmCIF file, or None."""
    try:
        doc = gemmi.cif.read(mmcif_path)
    except Exception:
        return None
    if len(doc) == 0:
        return None
    return detect_em_reconstruction_method_from_block(doc[0])


def resolve_em_reconstruction_method_for_merge_side(
    mmcif_path: Optional[str],
    profile_hint: Optional[str] = None,
) -> Optional[str]:
    """
    Resolve EM reconstruction method for one merge side.

    Uses mmCIF ``_em_experiment.reconstruction_method`` when present; otherwise ``profile_hint``
    (normalized PDBx vocabulary string from the caller, e.g. depUI brain page).
    """
    if mmcif_path:
        from_mmcif = detect_em_reconstruction_method_from_mmcif_path(mmcif_path)
        if from_mmcif is not None:
            return from_mmcif
    if profile_hint:
        return normalize_em_reconstruction_method(profile_hint)
    return None


def em_reconstruction_methods_compatible(
    reference_method: Optional[str],
    target_method: Optional[str],
) -> bool:
    """True only when both sides resolved to the same reconstruction method."""
    if reference_method is None or target_method is None:
        return False
    return reference_method == target_method


def _spec_path_is_em_csv(spec_path) -> bool:
    return Path(str(spec_path)).name.upper() == "EM.CSV"


def gate_em_csv_for_merge_submethod(
    spec_files: List[str],
    *,
    input_file: str,
    merge_to_file: Optional[str],
    reference_em_reconstruction_method: Optional[str] = None,
    merge_target_em_reconstruction_method: Optional[str] = None,
    ignore_em_submethod_mismatch: bool = False,
    skipped_specs: Optional[List] = None,
) -> List[str]:
    """
    In merge mode, drop ``EM.csv`` when reconstruction methods differ or are unresolved.

    Returns the filtered spec list. Appends ``(spec, reason)`` to ``skipped_specs`` when skipped.
    """
    if not merge_to_file or ignore_em_submethod_mismatch:
        return list(spec_files)
    if not any(_spec_path_is_em_csv(s) for s in spec_files):
        return list(spec_files)

    ref = resolve_em_reconstruction_method_for_merge_side(
        input_file, reference_em_reconstruction_method
    )
    tgt = resolve_em_reconstruction_method_for_merge_side(
        merge_to_file, merge_target_em_reconstruction_method
    )

    if em_reconstruction_methods_compatible(ref, tgt):
        return list(spec_files)

    if ref is None or tgt is None:
        reason = (
            "EM reconstruction method could not be resolved on "
            f"{'reference' if ref is None else 'target'} side "
            f"(reference: {ref or 'unknown'}, target: {tgt or 'unknown'})"
        )
    else:
        reason = (
            "EM reconstruction methods do not match "
            f"(reference: {ref}, target: {tgt})"
        )

    if skipped_specs is not None:
        skipped_specs.append(("specs/EM.csv", reason))
    print(f"Warning: Skipping electron microscopy specification - {reason}")
    return [s for s in spec_files if not _spec_path_is_em_csv(s)]


def block_has_atom_site(block: gemmi.cif.Block) -> bool:
    """True if the block defines any _atom_site loop column (atomic coordinates present)."""
    for item in block:
        if item.loop is None:
            continue
        if any(tag.startswith("_atom_site.") for tag in item.loop.tags):
            return True
    return False


def _detect_method_from_mmcif_path(mmcif_path: str) -> Optional[str]:
    """Return detect_method_from_input() code, or None if the file cannot be classified."""
    try:
        doc = gemmi.cif.read(mmcif_path)
    except Exception:
        return None
    if len(doc) == 0:
        return None
    try:
        return detect_method_from_input(doc)
    except ValueError:
        return None


def target_is_em_map_only(merge_path: str) -> bool:
    """True when profile mmCIF is EM_MAP_ONLY (detect_method_from_input)."""
    return _detect_method_from_mmcif_path(merge_path) == "EM_MAP_ONLY"


def reference_is_em_map_only(input_path: str) -> bool:
    """True when reference mmCIF is EM_MAP_ONLY."""
    return _detect_method_from_mmcif_path(input_path) == "EM_MAP_ONLY"


def merge_target_has_atom_site(merge_path: str) -> bool:
    """True when merge target block has _atom_site loop (any method)."""
    try:
        doc = gemmi.cif.read(merge_path)
    except Exception:
        return False
    if len(doc) == 0:
        return False
    return block_has_atom_site(doc[0])


def resolve_authors_spec_path(profile_mmCIF_path: str, spec_dir: Optional[Path] = None) -> Path:
    """
    Choose specs/AUTHORS_*.csv using the profile mmCIF (merge target when merging, else input).

    - EM and no _atom_site -> AUTHORS_EM_MAP_ONLY.csv
    - EM with _atom_site -> AUTHORS_EM_WITH_ATOM_SITE.csv
    - Otherwise -> AUTHORS_DEFAULT.csv

    If the method cannot be inferred (e.g. missing _exptl.method), returns AUTHORS.csv
    (union of all author categories) as a safe default.
    """
    spec_dir = Path(spec_dir) if spec_dir is not None else _default_spec_dir()
    fallback = spec_dir / "AUTHORS.csv"
    try:
        profile_doc = gemmi.cif.read(profile_mmCIF_path)
    except Exception:
        return fallback
    if len(profile_doc) == 0:
        return fallback
    try:
        method = detect_method_from_input(profile_doc)
    except ValueError:
        return fallback
    block = profile_doc[0]
    if method in EM_METHOD_CODES:
        if block_has_atom_site(block):
            chosen = spec_dir / "AUTHORS_EM_WITH_ATOM_SITE.csv"
        else:
            chosen = spec_dir / "AUTHORS_EM_MAP_ONLY.csv"
    else:
        chosen = spec_dir / "AUTHORS_DEFAULT.csv"
    return chosen if chosen.exists() else fallback


def profile_indicates_em_method(profile_mmCIF_path: str, spec_dir: Optional[Path] = None) -> bool:
    """True when the profile mmCIF is electron microscopy (``detect_method_from_input``)."""
    try:
        profile_doc = gemmi.cif.read(profile_mmCIF_path)
    except Exception:
        return False
    if len(profile_doc) == 0:
        return False
    try:
        method = detect_method_from_input(profile_doc)
    except ValueError:
        return False
    return method in EM_METHOD_CODES


def resolve_macromolecules_em_supplement_spec_path(
    profile_mmCIF_path: str,
    spec_dir: Optional[Path] = None,
) -> Optional[Path]:
    """Return specs/MACROMOLECULES_EM.csv when the profile deposition is EM, else None."""
    if not profile_indicates_em_method(profile_mmCIF_path, spec_dir):
        return None
    chosen = (Path(spec_dir) if spec_dir is not None else _default_spec_dir()) / "MACROMOLECULES_EM.csv"
    return chosen if chosen.exists() else None


def _resolve_macromolecules_specs_for_import(
    spec_files,
    input_file,
    merge_to_file,
):
    """Append specs/MACROMOLECULES_EM.csv when MACROMOLECULES.csv is requested and the profile is EM."""
    has_base = any(Path(str(s)).name.upper() == "MACROMOLECULES.CSV" for s in spec_files)
    if not has_base:
        return spec_files
    if any(Path(str(s)).name.upper() == "MACROMOLECULES_EM.CSV" for s in spec_files):
        return spec_files
    profile_path = merge_to_file if merge_to_file else input_file
    supplement = resolve_macromolecules_em_supplement_spec_path(profile_path, _default_spec_dir())
    if supplement is None:
        return spec_files
    return list(spec_files) + [str(supplement)]


def get_spec_file_path(from_method, to_method):
    """
    Get the path to the specification CSV file based on FROM and TO methods.
    
    Args:
        from_method (str): The source method
        to_method (str): The target method
    
    Returns:
        str: Path to the specification CSV file
    """
    spec_filename = f"FROM_{from_method}_TO_{to_method}.csv"
    return spec_filename


def should_include_item(item_name, included_items, excluded_items):
    """Determine if an item should be included based on item rules."""
    if item_name in excluded_items:
        return False
    if item_name in included_items:
        return True
    # If not explicitly included or excluded, exclude by default
    return False


def add_filtered_loop(dest_block, loop, included_tags):
    """
    Copy a gemmi loop into ``dest_block``, keeping only columns in ``included_tags``
    (order preserved from the source loop).
    """
    included_set = set(included_tags)
    tags = [tag for tag in loop.tags if tag in included_set]
    if not tags:
        return
    new_loop = dest_block.init_loop('', tags)
    tag_index = {tag: i for i, tag in enumerate(loop.tags)}
    for row in range(loop.length()):
        new_loop.add_row([loop[row, tag_index[tag]] for tag in tags])


def collect_tags_from_metadata_block(metadata_block):
    """All mmCIF item tags (pair names and loop column names) present in a block."""
    tags = set()
    for item in metadata_block:
        if item.pair is not None:
            tags.add(item.pair[0])
        elif item.loop is not None:
            for tag in item.loop.tags:
                tags.add(tag)
    return tags


def _import_categories_from_tags(import_tags):
    """Category names implied by a set of mmCIF item tags."""
    return {get_category_from_item(tag) for tag in import_tags}


def _item_category(item):
    """Category for a gemmi block item, or None if it has no tags."""
    if item.pair is not None:
        return get_category_from_item(item.pair[0])
    if item.loop is not None and item.loop.tags:
        return get_category_from_item(item.loop.tags[0])
    return None


def _loop_as_rows(loop):
    """Return (tags, rows) for a gemmi loop."""
    tags = list(loop.tags)
    rows = []
    for r in range(loop.length()):
        rows.append([loop[r, c] for c in range(len(tags))])
    return tags, rows


def _category_target_state(target_block, category):
    """
    Snapshot one category on the target.

    Returns dict with:
      form: 'absent' | 'pairs' | 'loop'
      values: tag -> value (pairs, or first loop row when length == 1)
      loop_tags / loop_rows: set when form == 'loop'
      multi_row: True when form == 'loop' and len(rows) > 1
    """
    values = {}
    loop_tags = None
    loop_rows = None
    for item in target_block:
        if item.pair is not None:
            tag, val = item.pair
            if get_category_from_item(tag) == category:
                values[tag] = val
        elif item.loop is not None and item.loop.tags:
            tags = list(item.loop.tags)
            if get_category_from_item(tags[0]) == category:
                loop_tags, loop_rows = _loop_as_rows(item.loop)
    if loop_tags is not None:
        multi_row = len(loop_rows) > 1
        if not multi_row and loop_rows:
            values = {tag: loop_rows[0][i] for i, tag in enumerate(loop_tags)}
        return {
            "form": "loop",
            "values": values,
            "loop_tags": loop_tags,
            "loop_rows": loop_rows,
            "multi_row": multi_row,
        }
    if values:
        return {
            "form": "pairs",
            "values": values,
            "loop_tags": None,
            "loop_rows": None,
            "multi_row": False,
        }
    return {
        "form": "absent",
        "values": {},
        "loop_tags": None,
        "loop_rows": None,
        "multi_row": False,
    }


def _category_import_state(metadata_block, category):
    """Snapshot one category in the import metadata block (same shape as target state)."""
    values = {}
    loop_tags = None
    loop_rows = None
    items = []
    for item in metadata_block:
        cat = _item_category(item)
        if cat != category:
            continue
        items.append(item)
        if item.pair is not None:
            values[item.pair[0]] = item.pair[1]
        elif item.loop is not None and item.loop.tags:
            loop_tags, loop_rows = _loop_as_rows(item.loop)
    if loop_tags is not None:
        multi_row = len(loop_rows) > 1
        if not multi_row and loop_rows:
            values = {tag: loop_rows[0][i] for i, tag in enumerate(loop_tags)}
        return {
            "form": "loop",
            "values": values,
            "loop_tags": loop_tags,
            "loop_rows": loop_rows,
            "multi_row": multi_row,
            "items": items,
        }
    if values:
        return {
            "form": "pairs",
            "values": values,
            "loop_tags": None,
            "loop_rows": None,
            "multi_row": False,
            "items": items,
        }
    return {
        "form": "absent",
        "values": {},
        "loop_tags": None,
        "loop_rows": None,
        "multi_row": False,
        "items": [],
    }


def _cif_token_key(value):
    """Normalize a CIF token for equality checks (strip quotes/whitespace)."""
    if value is None:
        return ""
    text = str(value).replace("\r\n", "\n").strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in "'\"":
        text = text[1:-1].strip()
    return text


def _row_match_key_tag(category, target_tags, import_tags):
    """Prefer name / id / pdbx_ordinal when present on both sides."""
    for suffix in ("name", "id", "pdbx_ordinal"):
        tag = f"{category}.{suffix}"
        if tag in target_tags and tag in import_tags:
            return tag
    return None


def _union_loop_by_row_key(tgt_rows_as_dicts, imp_tags, imp_rows, category, skipped_items):
    """
    Union a multi-row import loop with target row dicts matched by name/id/ordinal.

    Target values win on conflicts. Unmatched import rows are appended. Returns
    (tags, rows) or None if no safe match key / no target row matches.
    """
    if not tgt_rows_as_dicts or not imp_tags or not imp_rows:
        return None
    target_tag_set = set()
    for row in tgt_rows_as_dicts:
        target_tag_set.update(row)
    match_tag = _row_match_key_tag(category, target_tag_set, set(imp_tags))
    if match_tag is None:
        return None

    imp_idx = {tag: i for i, tag in enumerate(imp_tags)}
    tags = list(imp_tags)
    for row in tgt_rows_as_dicts:
        for tag in row:
            if tag not in tags:
                tags.append(tag)

    # Index import rows by match key (first wins if duplicates)
    imp_by_key = {}
    for r, row in enumerate(imp_rows):
        key = _cif_token_key(row[imp_idx[match_tag]])
        if key and key not in {"?", "."} and key not in imp_by_key:
            imp_by_key[key] = r

    matched_import = set()
    out_rows = []
    any_match = False
    for tgt_row in tgt_rows_as_dicts:
        key = _cif_token_key(tgt_row.get(match_tag))
        if key not in imp_by_key:
            # Keep target-only row aligned to union tags
            out_rows.append([tgt_row.get(tag, "?") for tag in tags])
            continue
        any_match = True
        ri = imp_by_key[key]
        matched_import.add(ri)
        merged = {tag: imp_rows[ri][imp_idx[tag]] for tag in imp_tags}
        for tag, value in tgt_row.items():
            if tag in merged:
                skipped_items.add(tag)
            merged[tag] = value  # target wins
        out_rows.append([merged.get(tag, "?") for tag in tags])

    if not any_match:
        return None

    for r, row in enumerate(imp_rows):
        if r in matched_import:
            continue
        out_rows.append([row[imp_idx[tag]] if tag in imp_idx else "?" for tag in tags])

    return tags, out_rows


def build_fill_missing_merged_block(target_block, metadata_block):
    """
    Build a merged block for default (fill-missing) merge mode.

    Within each imported category:
    - Existing target values are **kept** (never overwritten)
    - Missing tags from the import are **added**
    - The category is rewritten as **one contiguous group** (no second EOF cluster)
    - When both sides are loops with the **same row count**, columns are unioned and
      target cells win for shared tags
    - When the import is a **multi-row loop** and the target has pairs / fewer rows,
      rows are matched by ``.name`` / ``.id`` / ``.pdbx_ordinal`` when possible:
      matched rows are column-unioned (target wins), unmatched import rows are appended
    - Otherwise multi-row mismatches are left unchanged (import skipped)
    """
    import_tags = collect_tags_from_metadata_block(metadata_block)
    import_categories = sorted(_import_categories_from_tags(import_tags))

    # Plan per category: 'copy_import' | 'pairs' | 'loop_union' | 'keep_target'
    plans = {}
    pair_payloads = {}  # cat -> ordered [(tag, value)]
    loop_payloads = {}  # cat -> (tags, rows)
    skipped_categories = set()
    skipped_items = set()

    for cat in import_categories:
        tgt = _category_target_state(target_block, cat)
        imp = _category_import_state(metadata_block, cat)

        if tgt["form"] == "absent":
            plans[cat] = "copy_import"
            continue

        # Multi-row loop union when row counts match
        if (
            tgt["form"] == "loop"
            and tgt["multi_row"]
            and imp["form"] == "loop"
            and imp["multi_row"]
            and len(tgt["loop_rows"]) == len(imp["loop_rows"])
        ):
            tags = list(tgt["loop_tags"])
            for tag in imp["loop_tags"]:
                if tag not in tags:
                    tags.append(tag)
            tgt_idx = {t: i for i, t in enumerate(tgt["loop_tags"])}
            imp_idx = {t: i for i, t in enumerate(imp["loop_tags"])}
            rows = []
            for r in range(len(tgt["loop_rows"])):
                row = []
                for tag in tags:
                    if tag in tgt_idx:
                        row.append(tgt["loop_rows"][r][tgt_idx[tag]])
                        if tag in imp_idx:
                            skipped_items.add(tag)
                    else:
                        row.append(imp["loop_rows"][r][imp_idx[tag]])
                rows.append(row)
            # If nothing new, keep target as-is
            if set(tags) == set(tgt["loop_tags"]):
                plans[cat] = "keep_target"
                skipped_categories.add(cat)
                for tag in imp["loop_tags"]:
                    skipped_items.add(tag)
            else:
                plans[cat] = "loop_union"
                loop_payloads[cat] = (tags, rows)
                for tag in tgt["loop_tags"]:
                    if tag in imp_idx:
                        skipped_items.add(tag)
            continue

        # Target pairs / one-row (or multi-row with different length): try key-matched
        # union against a multi-row import loop (e.g. BUSTER stub + full software table).
        if imp["form"] == "loop" and imp["multi_row"]:
            if tgt["form"] == "loop" and tgt["multi_row"]:
                tgt_dicts = [
                    {tag: row[i] for i, tag in enumerate(tgt["loop_tags"])}
                    for row in tgt["loop_rows"]
                ]
            elif tgt["values"]:
                tgt_dicts = [dict(tgt["values"])]
            else:
                tgt_dicts = []
            keyed = _union_loop_by_row_key(
                tgt_dicts, imp["loop_tags"], imp["loop_rows"], cat, skipped_items
            )
            if keyed is not None:
                plans[cat] = "loop_union"
                loop_payloads[cat] = keyed
                continue
            plans[cat] = "keep_target"
            skipped_categories.add(cat)
            for tag in imp["loop_tags"] or []:
                skipped_items.add(tag)
            continue

        if tgt["multi_row"]:
            # Cannot safely fill a multi-row loop from pairs / mismatched loops
            plans[cat] = "keep_target"
            skipped_categories.add(cat)
            for tag in imp["values"]:
                skipped_items.add(tag)
            if imp["loop_tags"]:
                for tag in imp["loop_tags"]:
                    skipped_items.add(tag)
            continue

        # Target is pairs or a single-row loop; import is pairs / one-row
        merged = dict(imp["values"])
        merged.update(tgt["values"])  # target wins
        added = [tag for tag in imp["values"] if tag not in tgt["values"]]
        for tag in imp["values"]:
            if tag in tgt["values"]:
                skipped_items.add(tag)

        if not added:
            plans[cat] = "keep_target"
            skipped_categories.add(cat)
            continue

        ordered_tags = list(tgt["values"].keys())
        for tag in imp["values"]:
            if tag not in ordered_tags:
                ordered_tags.append(tag)
        pair_payloads[cat] = [(tag, merged[tag]) for tag in ordered_tags]
        plans[cat] = "pairs"

    merged = gemmi.cif.Block(target_block.name)
    emitted = set()

    def emit_category(cat):
        if cat in emitted:
            return
        emitted.add(cat)
        plan = plans.get(cat)
        if plan == "pairs":
            for tag, value in pair_payloads[cat]:
                merged.set_pair(tag, value)
        elif plan == "loop_union":
            tags, rows = loop_payloads[cat]
            new_loop = merged.init_loop("", tags)
            for row in rows:
                new_loop.add_row(row)
        elif plan == "copy_import":
            for item in _category_import_state(metadata_block, cat)["items"]:
                merged.add_item(item)
        # keep_target: emitted by copying original target item below

    for item in target_block:
        cat = _item_category(item)
        if cat is not None and cat in plans:
            plan = plans[cat]
            if plan == "keep_target":
                # Copy every target pair/loop for this category (not just the first).
                if item.pair is not None:
                    merged.set_pair(item.pair[0], item.pair[1])
                elif item.loop is not None:
                    merged.add_item(item)
                emitted.add(cat)
                continue
            if plan in {"pairs", "loop_union", "copy_import"}:
                emit_category(cat)
                continue
        if item.pair is not None:
            merged.set_pair(item.pair[0], item.pair[1])
        elif item.loop is not None:
            merged.add_item(item)

    for cat in import_categories:
        if cat not in emitted:
            emit_category(cat)

    return merged, skipped_categories, skipped_items


def build_overwrite_merged_block(target_block, metadata_block):
    """
    Build a merged block for ``overwrite_existing`` mode.

    Within each imported category:
    - Target **pairs** whose tags are not in the import are **kept**
    - Target pairs/loop columns that match import tags are **replaced**
    - Target **loops** in an imported category are removed (replaced by the import)
    - Kept pairs and imported items are written as **one contiguous category**
      (at the first occurrence of that category on the target, or appended if new)
    """
    import_tags = collect_tags_from_metadata_block(metadata_block)
    import_categories = _import_categories_from_tags(import_tags)

    import_items_by_cat = {}
    for item in metadata_block:
        cat = _item_category(item)
        if cat is None:
            continue
        import_items_by_cat.setdefault(cat, []).append(item)

    preserved_pairs = {}
    overwritten_items = set()

    for item in target_block:
        if item.pair is not None:
            tag, value = item.pair
            cat = get_category_from_item(tag)
            if cat not in import_categories:
                continue
            if tag in import_tags:
                overwritten_items.add(tag)
            else:
                preserved_pairs.setdefault(cat, []).append((tag, value))
        elif item.loop is not None:
            tags = list(item.loop.tags)
            cat = get_category_from_item(tags[0]) if tags else None
            if cat in import_categories or any(tag in import_tags for tag in tags):
                for tag in tags:
                    overwritten_items.add(tag)

    merged = gemmi.cif.Block(target_block.name)
    emitted_import_cats = set()

    def emit_merged_category(cat):
        if cat in emitted_import_cats:
            return
        emitted_import_cats.add(cat)
        for tag, value in preserved_pairs.get(cat, []):
            merged.set_pair(tag, value)
        for item in import_items_by_cat.get(cat, []):
            merged.add_item(item)

    for item in target_block:
        cat = _item_category(item)
        if item.pair is not None:
            if cat in import_categories:
                emit_merged_category(cat)
                continue
            merged.set_pair(item.pair[0], item.pair[1])
        elif item.loop is not None:
            if cat in import_categories or any(tag in import_tags for tag in item.loop.tags):
                if cat is not None:
                    emit_merged_category(cat)
                continue
            merged.add_item(item)

    for cat in import_items_by_cat:
        if cat not in emitted_import_cats:
            emit_merged_category(cat)

    overwritten_categories = {get_category_from_item(t) for t in overwritten_items}
    for cat in preserved_pairs:
        if cat in import_items_by_cat:
            overwritten_categories.add(cat)
    return merged, overwritten_categories, overwritten_items


def remove_conflicting_items_from_target(target_block, import_tags):
    """
    Copy target_block, omitting pairs/loops that conflict with imported tags.

    Pair conflict is tag-level (exact tag in ``import_tags``). Loop conflict is
    category-level when the loop's category is imported, or when any loop column
    is in ``import_tags``. Prefer ``build_overwrite_merged_block`` for overwrite
    merges so preserved pairs stay contiguous with imported items.
    """
    import_categories = _import_categories_from_tags(import_tags)
    out = gemmi.cif.Block(target_block.name)
    for item in target_block:
        if item.pair is not None:
            if item.pair[0] in import_tags:
                continue
            out.set_pair(item.pair[0], item.pair[1])
        elif item.loop is not None:
            cat = _item_category(item)
            if cat in import_categories or any(tag in import_tags for tag in item.loop.tags):
                continue
            out.add_item(item)
    return out


def remove_categories_from_target(target_block, categories):
    """Copy target_block, omitting entire categories (pairs and loops)."""
    out = gemmi.cif.Block(target_block.name)
    for item in target_block:
        if item.pair is not None:
            if get_category_from_item(item.pair[0]) in categories:
                continue
            out.set_pair(item.pair[0], item.pair[1])
        elif item.loop is not None:
            if item.loop.tags and get_category_from_item(item.loop.tags[0]) in categories:
                continue
            out.add_item(item)
    return out


def overwritten_categories_from_target(target_block, categories):
    """Categories (and item tags) present in the target that belong to ``categories``."""
    overwritten_items = set()
    for item in target_block:
        if item.pair is not None:
            if get_category_from_item(item.pair[0]) in categories:
                overwritten_items.add(item.pair[0])
        elif item.loop is not None:
            if item.loop.tags and get_category_from_item(item.loop.tags[0]) in categories:
                for tag in item.loop.tags:
                    overwritten_items.add(tag)
    overwritten_categories = {get_category_from_item(t) for t in overwritten_items}
    return overwritten_categories, overwritten_items


def overwritten_tags_from_target(target_block, import_tags):
    """
    Tags (and derived categories) in the target that are replaced on overwrite.

    Pair tags are listed only when the exact tag is imported (other pairs in the
    same category are preserved). Loops in an imported category are listed in full.
    """
    import_categories = _import_categories_from_tags(import_tags)
    overwritten_items = set()
    for item in target_block:
        if item.pair is not None:
            if item.pair[0] in import_tags:
                overwritten_items.add(item.pair[0])
        elif item.loop is not None:
            loop_category = _item_category(item)
            if (loop_category in import_categories) or any(
                tag in import_tags for tag in item.loop.tags
            ):
                for tag in item.loop.tags:
                    overwritten_items.add(tag)
    overwritten_categories = {get_category_from_item(t) for t in overwritten_items}
    return overwritten_categories, overwritten_items


def filter_metadata_block_by_categories(block, *, include=None, exclude=None):
    """Return a new block with only items whose category is in include and/or not in exclude."""
    include_set = set(include) if include is not None else None
    exclude_set = set(exclude) if exclude is not None else None
    out = gemmi.cif.Block(block.name)

    def item_categories(item):
        if item.pair is not None:
            return {get_category_from_item(item.pair[0])}
        if item.loop is not None:
            return {get_category_from_item(tag) for tag in item.loop.tags}
        return set()

    for item in block:
        cats = item_categories(item)
        if include_set is not None and not (cats & include_set):
            continue
        if exclude_set is not None and (cats & exclude_set):
            continue
        if item.pair is not None:
            out.set_pair(item.pair[0], item.pair[1])
        elif item.loop is not None:
            out.add_item(item)
    return out


def _write_merged_document(target_doc, merged_block, output_file):
    out_doc = gemmi.cif.Document()
    out_doc.add_copied_block(merged_block)
    for bi in range(1, len(target_doc)):
        out_doc.add_copied_block(target_doc[bi])
    out_doc.write_file(output_file)


def _merge_partial_macromolecule_metadata(
    metadata_block,
    merge_to_file,
    output_file,
    overwrite_existing,
    eligible_target_entity_ids,
):
    """
    Splice non-macromolecule categories with the usual merge rules, then replace only
    macromolecule rows whose entity id is eligible. Unmatched polymer rows and
    non-polymer rows on the target are kept.
    """
    non_macromolecule_block = filter_metadata_block_by_categories(
        metadata_block, exclude=MACROMOLECULE_CATEGORIES
    )
    macromolecule_only_block = filter_metadata_block_by_categories(
        metadata_block, include=MACROMOLECULE_CATEGORIES
    )
    merge_target = merge_to_file
    skipped_categories = set()
    skipped_items = set()
    overwritten_categories = set()
    overwritten_items = set()

    if block_has_items(non_macromolecule_block):
        splice_result = merge_metadata_to_file(
            non_macromolecule_block,
            merge_to_file,
            output_file,
            overwrite_existing=overwrite_existing,
            overwrite_macromolecule_categories=False,
            partial_macromolecule_entity_ids=None,
        )
        if not splice_result.success:
            return splice_result
        skipped_categories |= splice_result.skipped_categories
        skipped_items |= splice_result.skipped_items
        overwritten_categories |= splice_result.overwritten_categories
        overwritten_items |= splice_result.overwritten_items
        merge_target = output_file

    if not block_has_items(macromolecule_only_block):
        if merge_target != output_file:
            target_doc = gemmi.cif.read(merge_to_file)
            if len(target_doc) == 0:
                print("Error: No data blocks found in merge target file")
                return MergeMetadataResult(False, set(), set(), set(), set())
            _write_merged_document(target_doc, target_doc[0], output_file)
        return MergeMetadataResult(
            True, skipped_categories, skipped_items, overwritten_categories, overwritten_items
        )

    target_doc = gemmi.cif.read(merge_target)
    if len(target_doc) == 0:
        print("Error: No data blocks found in merge target file")
        return MergeMetadataResult(False, set(), set(), set(), set())
    target_block = target_doc[0]
    macro_categories = categories_in_block(macromolecule_only_block) & MACROMOLECULE_CATEGORIES
    present_categories = categories_in_block(target_block)
    replaced_categories = macro_categories & present_categories
    if replaced_categories:
        mac_overwritten_categories, mac_overwritten_items = overwritten_categories_from_target(
            target_block, replaced_categories
        )
        overwritten_categories |= mac_overwritten_categories
        overwritten_items |= mac_overwritten_items
    merged_block = merge_partial_macromolecule_rows(
        target_block, macromolecule_only_block, eligible_target_entity_ids
    )
    _write_merged_document(target_doc, merged_block, output_file)
    print(
        f"Successfully merged metadata into: {output_file} "
        f"(partial macromolecule entity rows)"
    )
    return MergeMetadataResult(
        True,
        skipped_categories,
        skipped_items,
        overwritten_categories,
        overwritten_items,
    )


def merge_metadata_to_file(
    metadata_block,
    merge_to_file,
    output_file,
    overwrite_existing=False,
    overwrite_macromolecule_categories=False,
    partial_macromolecule_entity_ids=None,
):
    """
    Merge imported metadata into the first data block of a target file.

    By default (**fill-missing union**): add imported tags that are absent on the
    target; never overwrite existing target values; rewrite touched categories
    contiguously. Multi-row loops are left unchanged when a safe column-union is
    not possible (logged as skipped).

    If overwrite_existing is True, matching tags (and loops in imported categories)
    are replaced, other target pairs in those categories are kept, and each affected
    category is written contiguously.

    If overwrite_macromolecule_categories is True (and overwrite_existing is False), removes
    only MACROMOLECULE_CATEGORIES from the target before a gemmi merge (used after content-aligned
    chain remapping so bare target polymer rows are replaced without a global overwrite).
    If partial_macromolecule_entity_ids is a set, macromolecule categories are merged by entity
    id: eligible polymer rows are replaced and every other row in those categories is kept.

    Args:
        metadata_block (gemmi.cif.Block): Block containing imported metadata
        merge_to_file (str): Path to target file to merge metadata into
        output_file (str): Path to output file where merged result will be written
        overwrite_existing (bool): If True, replace tags already present in the merge target
        overwrite_macromolecule_categories (bool): Replace macromolecule categories only
        partial_macromolecule_entity_ids: Target entity ids whose macromolecule rows are replaced
    
    Returns:
        MergeMetadataResult
    """
    try:
        if partial_macromolecule_entity_ids is not None:
            return _merge_partial_macromolecule_metadata(
                metadata_block,
                merge_to_file,
                output_file,
                overwrite_existing,
                partial_macromolecule_entity_ids,
            )

        # Read the target file to check what already exists
        target_doc = gemmi.cif.read(merge_to_file)
        if len(target_doc) == 0:
            print("Error: No data blocks found in merge target file")
            return MergeMetadataResult(False, set(), set(), set(), set())
        
        target_block = target_doc[0]

        if overwrite_macromolecule_categories and not overwrite_existing:
            non_macromolecule_block = filter_metadata_block_by_categories(
                metadata_block, exclude=MACROMOLECULE_CATEGORIES
            )
            macromolecule_only_block = filter_metadata_block_by_categories(
                metadata_block, include=MACROMOLECULE_CATEGORIES
            )
            merge_target = merge_to_file
            skipped_categories = set()
            skipped_items = set()
            overwritten_categories = set()
            overwritten_items = set()

            if block_has_items(non_macromolecule_block):
                splice_result = merge_metadata_to_file(
                    non_macromolecule_block,
                    merge_to_file,
                    output_file,
                    overwrite_existing=False,
                    overwrite_macromolecule_categories=False,
                )
                if not splice_result.success:
                    return splice_result
                skipped_categories |= splice_result.skipped_categories
                skipped_items |= splice_result.skipped_items
                overwritten_categories |= splice_result.overwritten_categories
                overwritten_items |= splice_result.overwritten_items
                merge_target = output_file

            target_doc = gemmi.cif.read(merge_target)
            if len(target_doc) == 0:
                print("Error: No data blocks found in merge target file")
                return MergeMetadataResult(False, set(), set(), set(), set())
            target_block = target_doc[0]
            mac_overwritten_categories, mac_overwritten_items = overwritten_categories_from_target(
                target_block, MACROMOLECULE_CATEGORIES
            )
            overwritten_categories |= mac_overwritten_categories
            overwritten_items |= mac_overwritten_items
            stripped = remove_categories_from_target(target_block, MACROMOLECULE_CATEGORIES)
            merged_block = gemmi.cif.Block(target_block.name)
            for item in stripped:
                merged_block.add_item(item)
            for item in macromolecule_only_block:
                merged_block.add_item(item)
            out_doc = gemmi.cif.Document()
            out_doc.add_copied_block(merged_block)
            for bi in range(1, len(target_doc)):
                out_doc.add_copied_block(target_doc[bi])
            out_doc.write_file(output_file)
            print(
                f"Successfully merged metadata into: {output_file} "
                f"(overwrite macromolecule categories only)"
            )
            return MergeMetadataResult(
                True,
                skipped_categories,
                skipped_items,
                overwritten_categories,
                overwritten_items,
            )

        if overwrite_existing:
            merged_block, overwritten_categories, overwritten_items = build_overwrite_merged_block(
                target_block, metadata_block
            )
            out_doc = gemmi.cif.Document()
            out_doc.add_copied_block(merged_block)
            for bi in range(1, len(target_doc)):
                out_doc.add_copied_block(target_doc[bi])
            out_doc.write_file(output_file)
            print(f"Successfully merged metadata into: {output_file} (overwrite existing)")
            return MergeMetadataResult(True, set(), set(), overwritten_categories, overwritten_items)

        # Default: fill-missing union (never overwrite target values)
        merged_block, skipped_categories, skipped_items = build_fill_missing_merged_block(
            target_block, metadata_block
        )
        out_doc = gemmi.cif.Document()
        out_doc.add_copied_block(merged_block)
        for bi in range(1, len(target_doc)):
            out_doc.add_copied_block(target_doc[bi])
        out_doc.write_file(output_file)
        print(f"Successfully merged metadata into: {output_file} (fill-missing union)")
        return MergeMetadataResult(True, skipped_categories, skipped_items, set(), set())
    except Exception as e:
        print(f"Error reading files: {e}")
        return MergeMetadataResult(False, set(), set(), set(), set())


def write_log_file(log_file, input_file, spec_files, requested_categories, requested_items, 
                   imported_categories, imported_items, skipped_specs, not_found_items, not_found_categories,
                   not_imported_categories=None, not_imported_items=None,
                   overwritten_categories=None, overwritten_items=None,
                   macromolecule_safeguard_report: Optional[str] = None):
    """
    Write a log file with detailed information about the import process.
    
    Args:
        log_file (str): Path to log file
        input_file (str): Path to input file
        spec_files (list): List of specification files used
        requested_categories (set): Categories requested to be imported
        requested_items (set): Items requested to be imported
        imported_categories (set): Categories actually imported
        imported_items (set): Items actually imported
        skipped_specs (list): List of tuples (spec_file, reason) for skipped specifications
        not_found_items (set): Items requested but not found in input file
        not_found_categories (set): Categories requested but not found in input file
        not_imported_categories (set, optional): Categories not imported because already present in target file
        not_imported_items (set, optional): Items not imported because already present in target file
        overwritten_categories (set, optional): Categories replaced in merge target (overwrite mode)
        overwritten_items (set, optional): Items replaced in merge target (overwrite mode)
    """
    try:
        with open(log_file, 'w', encoding='utf-8') as f:
            f.write("=" * 80 + "\n")
            f.write("Metadata Import Log\n")
            f.write("=" * 80 + "\n\n")
            
            f.write(f"Input file: {input_file}\n")
            f.write(f"Specification files used: {', '.join(spec_files)}\n\n")
            
            f.write("-" * 80 + "\n")
            f.write("REQUESTED CATEGORIES AND ITEMS\n")
            f.write("-" * 80 + "\n\n")
            
            if requested_categories:
                f.write("Categories requested to be imported:\n")
                for cat in sorted(requested_categories):
                    f.write(f"  - {cat}\n")
                f.write("\n")
            else:
                f.write("No categories requested.\n\n")
            
            if requested_items:
                f.write("Items requested to be imported:\n")
                for item in sorted(requested_items):
                    f.write(f"  - {item}\n")
                f.write("\n")
            else:
                f.write("No specific items requested.\n\n")
            
            if skipped_specs:
                f.write("-" * 80 + "\n")
                f.write("SKIPPED SPECIFICATIONS\n")
                f.write("-" * 80 + "\n\n")
                for spec_file, reason in skipped_specs:
                    f.write(f"Specification file: {spec_file}\n")
                    f.write(f"Reason: {reason}\n\n")
            
            f.write("-" * 80 + "\n")
            f.write("IMPORTED CATEGORIES AND ITEMS\n")
            f.write("-" * 80 + "\n\n")
            
            if imported_categories:
                f.write("Categories successfully imported:\n")
                for cat in sorted(imported_categories):
                    f.write(f"  - {cat}\n")
                f.write("\n")
            else:
                f.write("No categories imported.\n\n")
            
            if imported_items:
                f.write("Items successfully imported:\n")
                for item in sorted(imported_items):
                    f.write(f"  - {item}\n")
                f.write("\n")
            else:
                f.write("No items imported.\n\n")
            
            if not_found_categories:
                f.write("-" * 80 + "\n")
                f.write("CATEGORIES NOT FOUND IN INPUT FILE\n")
                f.write("-" * 80 + "\n\n")
                f.write("The following categories were requested but not found in the input file:\n")
                for category in sorted(not_found_categories):
                    f.write(f"  - {category}\n")
                f.write("\n")
            
            if not_found_items:
                f.write("-" * 80 + "\n")
                f.write("ITEMS NOT FOUND IN INPUT FILE\n")
                f.write("-" * 80 + "\n\n")
                f.write("The following items were requested but not found in the input file:\n")
                for item in sorted(not_found_items):
                    f.write(f"  - {item}\n")
                f.write("\n")
            
            if not_imported_categories:
                f.write("-" * 80 + "\n")
                f.write("CATEGORIES NOT IMPORTED\n")
                f.write("-" * 80 + "\n\n")
                f.write(
                    "The following categories were not imported (already complete on the "
                    "target, or unsafe to fill-missing — e.g. multi-row loop):\n"
                )
                for category in sorted(not_imported_categories):
                    f.write(f"  - {category}\n")
                f.write("\n")
            
            if not_imported_items:
                f.write("-" * 80 + "\n")
                f.write("ITEMS NOT IMPORTED\n")
                f.write("-" * 80 + "\n\n")
                f.write(
                    "The following items were not imported because they already exist on "
                    "the target (fill-missing keeps the target value):\n"
                )
                for item in sorted(not_imported_items):
                    f.write(f"  - {item}\n")
                f.write("\n")

            if overwritten_categories:
                f.write("-" * 80 + "\n")
                f.write("CATEGORIES OVERWRITTEN IN MERGE TARGET\n")
                f.write("-" * 80 + "\n\n")
                f.write("The following categories had existing data removed and replaced by imported metadata:\n")
                for category in sorted(overwritten_categories):
                    f.write(f"  - {category}\n")
                f.write("\n")

            if overwritten_items:
                f.write("-" * 80 + "\n")
                f.write("ITEMS OVERWRITTEN IN MERGE TARGET\n")
                f.write("-" * 80 + "\n\n")
                f.write("The following items had existing values or loops removed and replaced:\n")
                for item in sorted(overwritten_items):
                    f.write(f"  - {item}\n")
                f.write("\n")
            
            # Summary
            f.write("-" * 80 + "\n")
            f.write("SUMMARY\n")
            f.write("-" * 80 + "\n\n")
            f.write(f"Categories requested: {len(requested_categories)}\n")
            f.write(f"Categories imported: {len(imported_categories)}\n")
            f.write(f"Categories not found: {len(not_found_categories)}\n")
            if not_imported_categories:
                f.write(f"Categories not imported (already present): {len(not_imported_categories)}\n")
            f.write(f"Items requested: {len(requested_items)}\n")
            f.write(f"Items imported: {len(imported_items)}\n")
            f.write(f"Items not found: {len(not_found_items)}\n")
            if not_imported_items:
                f.write(f"Items not imported (already present): {len(not_imported_items)}\n")
            if overwritten_categories:
                f.write(f"Categories overwritten in merge target: {len(overwritten_categories)}\n")
            if overwritten_items:
                f.write(f"Items overwritten in merge target: {len(overwritten_items)}\n")
            f.write(f"Specifications skipped: {len(skipped_specs)}\n")

            if macromolecule_safeguard_report:
                f.write("\n" + "-" * 80 + "\n")
                f.write("MACROMOLECULE SAFEGUARDS\n")
                f.write("-" * 80 + "\n\n")
                f.write(macromolecule_safeguard_report)
                f.write("\n")
        
        print(f"Log file written to: {log_file}")
        return True
    except Exception as e:
        print(f"Error writing log file {log_file}: {e}")
        return False


def import_metadata(input_file, spec_files, output_file, merge_to_file=None, merge_output_file=None, 
                   log_file=None, skipped_specs=None, disable_macromolecule_safeguards: bool = False,
                   overwrite_existing: bool = False,
                   reference_em_reconstruction_method: Optional[str] = None,
                   merge_target_em_reconstruction_method: Optional[str] = None,
                   ignore_em_submethod_mismatch: bool = False):
    """
    Import metadata from input mmCIF file based on specification.
    
    Args:
        input_file (str): Path to input mmCIF file
        spec_files (str or list): Path to specification file(s)
        output_file (str): Path to output metadata file (used if merge_to_file is None)
        merge_to_file (str, optional): Path to target file to merge metadata into
        merge_output_file (str, optional): Path to output file for merged result
        log_file (str, optional): Path to log file to write
        skipped_specs (list, optional): List of tuples (spec_file, reason) for skipped specifications
        disable_macromolecule_safeguards (bool): If True, do not run reference-vs-target macromolecule checks.
        overwrite_existing (bool): If True and merge_to_file is set, replace tags already present in the merge target.
        reference_em_reconstruction_method (str, optional): PDBx vocabulary hint when reference mmCIF lacks
            ``_em_experiment.reconstruction_method``.
        merge_target_em_reconstruction_method (str, optional): PDBx vocabulary hint when merge target mmCIF lacks
            ``_em_experiment.reconstruction_method`` (e.g. unsubmitted receiving entry).
        ignore_em_submethod_mismatch (bool): When True, include EM.csv even when submethods differ or are unresolved.
    
    Returns:
        ImportMetadataOutcome: ok, exit_status (0 / 1 / 2), optional safeguard_result
    """
    # Handle both single file and multiple files
    if isinstance(spec_files, str):
        spec_files = [spec_files]
    if skipped_specs is None:
        skipped_specs = []
    spec_files = gate_em_csv_for_merge_submethod(
        spec_files,
        input_file=input_file,
        merge_to_file=merge_to_file,
        reference_em_reconstruction_method=reference_em_reconstruction_method,
        merge_target_em_reconstruction_method=merge_target_em_reconstruction_method,
        ignore_em_submethod_mismatch=ignore_em_submethod_mismatch,
        skipped_specs=skipped_specs,
    )
    spec_files = _resolve_macromolecules_specs_for_import(spec_files, input_file, merge_to_file)

    # Parse specification(s)
    if len(spec_files) == 1:
        included_categories, included_items, excluded_categories, excluded_items = parse_specification_file(spec_files[0])
    else:
        included_categories, included_items, excluded_categories, excluded_items = parse_multiple_specification_files(spec_files)
    
    # Read input file
    try:
        doc = gemmi.cif.read(input_file)
    except Exception as e:
        print(f"Error reading input file {input_file}: {e}")
        return ImportMetadataOutcome(False, 1, None)
    
    # Create new document for output
    output_doc = gemmi.cif.Document()
    
    # Process only the first data block
    if len(doc) == 0:
        print("No data blocks found in input file")
        return ImportMetadataOutcome(False, 1, None)
    
    block = doc[0]  # Get the first data block
    block_name = block.name
    print(f"Processing data block: {block_name}")
    
    # Create new block for output
    new_block = gemmi.cif.Block(block_name)
    has_items = False
    
    # Track what was imported for logging
    imported_categories = set()
    imported_items = set()
    all_items_in_file = set()  # Track all items found in the file
    all_categories_in_file = set()  # Track all categories found in the file
    
    # Process each item in the data block
    for item in block:
        if item.pair is not None:
            # Single item
            item_name = item.pair[0]  # The item name already includes the category prefix
            category = get_category_from_item(item_name)
            all_items_in_file.add(item_name)
            all_categories_in_file.add(category)
            
            # Check if this category should be included/excluded
            if category in excluded_categories:
                continue  # Skip this item
            elif item_name in excluded_items:
                continue  # Explicit item exclusion (even if category is included)
            elif category in included_categories:
                # Include entire category (minus excluded items above)
                new_block.set_pair(item.pair[0], item.pair[1])
                imported_categories.add(category)
                imported_items.add(item_name)
                has_items = True
            else:
                # Check if this specific item should be included
                if should_include_item(item_name, included_items, excluded_items):
                    new_block.set_pair(item.pair[0], item.pair[1])
                    imported_items.add(item_name)
                    has_items = True
                    
        elif item.loop is not None:
            # Loop items - check if any tags in this loop should be included
            loop = item.loop
            loop_tags = [tag for tag in loop.tags]
            
            # Track all items in loops
            for tag in loop_tags:
                all_items_in_file.add(tag)
                tag_category = get_category_from_item(tag)
                all_categories_in_file.add(tag_category)
            
            # Check if any tags in this loop should be included
            included_tags = []
            for tag in loop_tags:
                category = get_category_from_item(tag)
                
                # Check if this category should be included/excluded
                if category in excluded_categories:
                    continue  # Skip this tag
                elif tag in excluded_items:
                    continue  # Explicit item exclusion (even if category is included)
                elif category in included_categories:
                    included_tags.append(tag)
                    imported_categories.add(category)
                    imported_items.add(tag)
                else:
                    # Check if this specific item should be included
                    if should_include_item(tag, included_items, excluded_items):
                        included_tags.append(tag)
                        imported_items.add(tag)
            
            # Copy only the included columns (full loop if none were excluded)
            if included_tags:
                if len(included_tags) == len(loop_tags):
                    new_block.add_item(item)
                else:
                    add_filtered_loop(new_block, loop, included_tags)
                has_items = True
    
    if not has_items:
        print("No items to include in output")
        # Still write log if requested
        if log_file:
            requested_categories = included_categories.copy()
            requested_items = included_items.copy()
            not_found_items = requested_items - all_items_in_file
            not_found_categories = requested_categories - all_categories_in_file
            write_log_file(log_file, input_file, spec_files, requested_categories, requested_items,
                          imported_categories, imported_items, skipped_specs or [], not_found_items, not_found_categories,
                          None, None, None, None, None)
        return ImportMetadataOutcome(False, 1, None)

    safeguard_result: Optional[SafeguardResult] = None
    macromolecule_skipped = False
    macromolecule_partial = False
    macromolecule_blind_copy = False
    macromolecule_blocked = False

    if (
        merge_to_file
        and macromolecule_spec_in_use(spec_files)
        and not disable_macromolecule_safeguards
    ):
        try:
            tgt_doc = gemmi.cif.read(merge_to_file)
            if len(tgt_doc) == 0:
                print("Error: merge target has no data blocks")
                return ImportMetadataOutcome(False, 1, None)
            tgt_block = tgt_doc[0]
            ref_method = _detect_method_from_mmcif_path(input_file)
            tgt_method = _detect_method_from_mmcif_path(merge_to_file)

            if reference_is_em_map_only(input_file) and merge_target_has_atom_site(merge_to_file):
                new_block = strip_macromolecule_categories(new_block)
                macromolecule_blocked = True
                imported_categories -= MACROMOLECULE_CATEGORIES
                imported_items = {
                    i
                    for i in imported_items
                    if get_category_from_item(i) not in MACROMOLECULE_CATEGORIES
                }
                safeguard_result = SafeguardResult(
                    False,
                    "blocked_map_only_reference_to_model_target",
                    [],
                    [],
                    {},
                    False,
                )
                print(
                    "Macromolecule import from an EM map-only previous entry is not permitted "
                    "when the current deposition includes a model (_atom_site)."
                )
                print(safeguard_result.to_json_fragment())
            elif target_is_em_map_only(merge_to_file):
                macromolecule_blind_copy = True
                # Avoid dictionary parent-category errors: struct_ref_seq needs
                # entity_poly_seq / pdbx_poly_seq_scheme, which map-only files often lack.
                new_block = strip_map_only_blind_copy_excluded_categories(new_block)
                imported_categories -= MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES
                imported_items = {
                    i
                    for i in imported_items
                    if get_category_from_item(i)
                    not in MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES
                }
                safeguard_result = SafeguardResult(
                    True,
                    "blind_copy_em_map_only",
                    [],
                    [],
                    {},
                    False,
                )
                print(
                    "Macromolecule merge: blind copy for EM map-only target "
                    "(polymer safeguards skipped; no _atom_site on target; "
                    "_struct_ref* omitted for dictionary validity)."
                )
                print(
                    json.dumps(
                        {
                            "ok": True,
                            "mode": "blind_copy_em_map_only",
                            "target_method": tgt_method or "unknown",
                            "reference_method": ref_method or "unknown",
                            "failures": [],
                            "excluded_categories": sorted(
                                MAP_ONLY_BLIND_COPY_EXCLUDED_CATEGORIES
                            ),
                            "note": (
                                "Polymer safeguards skipped: merge target has no "
                                "_atom_site. _struct_ref / _struct_ref_seq / "
                                "_struct_ref_seq_dif omitted (map-only dictionary parents)."
                            ),
                        },
                        indent=2,
                    )
                )
            else:
                safeguard_result = validate_macromolecule_merge(block, tgt_block)
                if not safeguard_result.ok:
                    new_block = strip_macromolecule_categories(new_block)
                    macromolecule_skipped = True
                    imported_categories -= MACROMOLECULE_CATEGORIES
                    imported_items = {
                        i
                        for i in imported_items
                        if get_category_from_item(i) not in MACROMOLECULE_CATEGORIES
                    }
                    print(
                        "Macromolecule categories were not merged (safeguards). Details:\n",
                        safeguard_result.to_json_fragment(),
                    )
                elif safeguard_result.partial:
                    before_categories = categories_in_block(new_block)
                    new_block = restrict_macromolecule_metadata_to_entities(
                        new_block,
                        safeguard_result.eligible_ref_entity_ids,
                        safeguard_result.imported_asym_ids,
                        safeguard_result.ref_polymer_entity_ids,
                    )
                    omitted = sorted(
                        (before_categories & MACROMOLECULE_CATEGORIES)
                        - categories_in_block(new_block)
                    )
                    if omitted:
                        safeguard_result.omitted_categories = omitted
                        imported_categories -= set(omitted)
                        imported_items = {
                            item
                            for item in imported_items
                            if get_category_from_item(item) not in set(omitted)
                        }
                    macromolecule_partial = True
                    print(
                        "Macromolecule merge is partial: matching polymer entities will be "
                        "imported; mismatched polymers will be left unchanged.\n",
                        safeguard_result.to_json_fragment(),
                    )
        except Exception as e:
            print(f"Error during macromolecule safeguard validation: {e}")
            return ImportMetadataOutcome(False, 1, None)

    if (
        merge_to_file
        and safeguard_result
        and safeguard_result.chain_pairing
        and not macromolecule_blind_copy
        and (safeguard_result.content_aligned or safeguard_result.partial)
    ):
        try:
            tgt_doc = gemmi.cif.read(merge_to_file)
            if tgt_doc and needs_polymer_metadata_id_remap(
                safeguard_result.chain_pairing, block, tgt_doc[0]
            ):
                new_block = remap_macromolecule_metadata_for_target(
                    new_block,
                    block,
                    tgt_doc[0],
                    safeguard_result.chain_pairing,
                )
        except Exception as e:
            print(f"Error remapping macromolecule metadata to target chain ids: {e}")
            return ImportMetadataOutcome(False, 1, safeguard_result)

    if not block_has_items(new_block):
        if not merge_to_file:
            print("No items to include in output after safeguards")
            if log_file:
                requested_categories = included_categories.copy()
                requested_items = included_items.copy()
                not_found_items = requested_items - all_items_in_file
                not_found_categories = requested_categories - all_categories_in_file
                rep = safeguard_result.to_json_fragment() if safeguard_result else None
                write_log_file(
                    log_file,
                    input_file,
                    spec_files,
                    requested_categories,
                    requested_items,
                    imported_categories,
                    imported_items,
                    skipped_specs or [],
                    not_found_items,
                    not_found_categories,
                    None,
                    None,
                    None,
                    None,
                    rep,
                )
            return ImportMetadataOutcome(False, 1, safeguard_result)
        print("Note: merge proceeds with no new metadata rows (empty import block).")
    
    # If merge_to_file is provided, merge into that file
    not_imported_categories = set()
    not_imported_items = set()
    overwritten_categories = set()
    overwritten_items = set()
    if merge_to_file:
        force_macromolecule_overwrite = macromolecule_blind_copy
        if (
            not macromolecule_blind_copy
            and not macromolecule_partial
            and safeguard_result
            and safeguard_result.content_aligned
            and merge_to_file
        ):
            try:
                _tgt_doc = gemmi.cif.read(merge_to_file)
                if _tgt_doc:
                    force_macromolecule_overwrite = needs_polymer_metadata_id_remap(
                        safeguard_result.chain_pairing, block, _tgt_doc[0]
                    )
            except Exception:
                force_macromolecule_overwrite = needs_content_id_remap(
                    safeguard_result.chain_pairing
                )
        partial_entity_ids = None
        if macromolecule_partial and safeguard_result is not None:
            partial_entity_ids = set(safeguard_result.imported_entity_ids)
        merge_result = merge_metadata_to_file(
            new_block,
            merge_to_file,
            merge_output_file,
            overwrite_existing=overwrite_existing,
            overwrite_macromolecule_categories=force_macromolecule_overwrite,
            partial_macromolecule_entity_ids=partial_entity_ids,
        )
        if macromolecule_partial:
            print(
                "Note: macromolecule metadata was merged for matching polymer entities only; "
                "mismatched polymers were left unchanged."
            )
        elif force_macromolecule_overwrite and not overwrite_existing:
            if macromolecule_blind_copy:
                print(
                    "Note: existing macromolecule categories in the merge target were replaced "
                    "(blind copy for EM map-only target)."
                )
            else:
                print(
                    "Note: existing macromolecule categories in the merge target were replaced "
                    "because content-aligned chain remapping was applied."
                )
        result = merge_result.success
        not_imported_categories = merge_result.skipped_categories
        not_imported_items = merge_result.skipped_items
        overwritten_categories = merge_result.overwritten_categories
        overwritten_items = merge_result.overwritten_items
        if (
            result
            and safeguard_result
            and safeguard_result.content_aligned
            and force_macromolecule_overwrite
            and not macromolecule_blind_copy
        ):
            try:
                reconcile_polymer_struct_asym_in_mmcif_file(merge_output_file)
            except Exception as e:
                print(f"Warning: polymer _struct_asym reconciliation failed: {e}")
    else:
        # Otherwise, create a new metadata file
        output_doc.add_copied_block(new_block)
        print(f"Added items to output")
        
        # Write output file
        try:
            output_doc.write_file(output_file)
            
            # Remove the first "data_" line from the output file
            with open(output_file, 'r', encoding='utf-8') as f:
                lines = f.readlines()
            
            # Find and remove the first line that starts with "data_"
            filtered_lines = []
            data_line_removed = False
            for line in lines:
                if not data_line_removed and line.strip().startswith('data_'):
                    data_line_removed = True
                    continue  # Skip this line
                filtered_lines.append(line)
            
            # Write the file back without the data_ line
            with open(output_file, 'w', encoding='utf-8') as f:
                f.writelines(filtered_lines)
            
            print(f"Successfully created metadata file: {output_file}")
            result = True
        except Exception as e:
            print(f"Error writing output file {output_file}: {e}")
            result = False
    
    safeguard_log: Optional[str] = None
    if safeguard_result is not None:
        if macromolecule_blocked:
            safeguard_log = (
                "Macromolecule categories were not merged: EM map-only reference with "
                "model target (_atom_site).\n" + safeguard_result.to_json_fragment()
            )
        elif macromolecule_skipped:
            safeguard_log = (
                "Macromolecule categories were omitted because reference/target "
                "polymer alignment checks failed.\n" + safeguard_result.to_json_fragment()
            )
        elif macromolecule_blind_copy:
            safeguard_log = (
                "Macromolecule blind copy for EM map-only target "
                "(_struct_ref* omitted for dictionary validity).\n"
                + safeguard_result.to_json_fragment()
            )
        elif macromolecule_partial:
            safeguard_log = (
                "Macromolecule categories were imported for polymer entities that passed "
                "alignment. Entities that failed alignment were left unchanged.\n"
                + safeguard_result.to_json_fragment()
            )
        else:
            safeguard_log = "Macromolecule safeguards passed.\n" + safeguard_result.to_json_fragment()

    # Write log file if requested
    if log_file and result:
        requested_categories = included_categories.copy()
        requested_items = included_items.copy()
        not_found_items = requested_items - all_items_in_file
        not_found_categories = requested_categories - all_categories_in_file
        
        # Adjust imported counts for merge mode: exclude what was not imported (already present)
        if merge_to_file:
            if overwrite_existing:
                actually_imported_categories = imported_categories
                actually_imported_items = imported_items
            elif macromolecule_partial:
                macro_items = {
                    item
                    for item in imported_items
                    if get_category_from_item(item) in MACROMOLECULE_CATEGORIES
                }
                actually_imported_categories = (imported_categories - not_imported_categories) | (
                    imported_categories & MACROMOLECULE_CATEGORIES
                )
                actually_imported_items = (imported_items - not_imported_items) | macro_items
            else:
                # Only count what was actually merged (not skipped)
                actually_imported_categories = imported_categories - not_imported_categories
                actually_imported_items = imported_items - not_imported_items
        else:
            # For non-merge mode, use the original counts
            actually_imported_categories = imported_categories
            actually_imported_items = imported_items
        
        write_log_file(
            log_file,
            input_file,
            spec_files,
            requested_categories,
            requested_items,
            actually_imported_categories,
            actually_imported_items,
            skipped_specs or [],
            not_found_items,
            not_found_categories,
            not_imported_categories if merge_to_file and not overwrite_existing else None,
            not_imported_items if merge_to_file and not overwrite_existing else None,
            overwritten_categories if merge_to_file and (overwrite_existing or macromolecule_partial or force_macromolecule_overwrite) else None,
            overwritten_items if merge_to_file and (overwrite_existing or macromolecule_partial or force_macromolecule_overwrite) else None,
            safeguard_log,
        )

    if not result:
        return ImportMetadataOutcome(False, 1, safeguard_result)
    if macromolecule_blocked:
        return ImportMetadataOutcome(False, 1, safeguard_result)
    if macromolecule_skipped:
        return ImportMetadataOutcome(True, 2, safeguard_result)
    return ImportMetadataOutcome(True, 0, safeguard_result)


def main():
    parser = argparse.ArgumentParser(description="mmCIF Metadata Importer: import metadata from mmCIF files using gemmi")
    parser.add_argument("input_file", help="Input mmCIF file (.cif or .cif.V[ordinal])")
    parser.add_argument("--xray", action="store_true", 
                       help="Include X-ray specific categories from XRAY.csv")
    parser.add_argument("--xray_serial", action="store_true", 
                       help="Include X-ray serial specific categories from XRAY_SERIAL.csv")
    parser.add_argument("--ec", action="store_true",
                       help="Include electron crystallography specific categories from EC.csv")
    parser.add_argument("--em", action="store_true", 
                       help="Include electron microscopy specific categories from EM.csv")
    parser.add_argument("--nmr", action="store_true", 
                       help="Include NMR specific categories from NMR.csv")
    parser.add_argument("--macromolecules", action="store_true", 
                       help="Include macromolecules categories from MACROMOLECULES.csv")
    parser.add_argument("--citation", action="store_true", 
                       help="Include citation categories from CITATION.csv")
    parser.add_argument("--authors", action="store_true", 
                       help="Include author categories (CSV chosen from merge target or input; see specs/AUTHORS*.csv)")
    parser.add_argument("--funding", action="store_true", 
                       help="Include funding categories from FUNDING.csv")
    parser.add_argument("--keywords", action="store_true", 
                       help="Include keyword categories from KEYWORDS.csv")
    parser.add_argument("-o", "--output", help="Output file name (default: [input_name]_metadata.cif)")
    parser.add_argument("--merge_to_file", help="File to merge imported metadata into (instead of creating a new file)")
    parser.add_argument(
        "--overwrite-existing",
        action="store_true",
        help="When merging, replace matching tags in the merge target and keep other pairs in those categories (default: fill-missing union, never overwrite)",
    )
    parser.add_argument("--log", action="store_true", help="Generate a log file with detailed import information (automatically named based on output file)")
    parser.add_argument(
        "--no-macromolecule-safeguards",
        action="store_true",
        help="Disable reference-vs-target macromolecule checks when merging with MACROMOLECULES.csv",
    )
    parser.add_argument(
        "--ignore-em-submethod-mismatch",
        action="store_true",
        help="When merging with --em, include EM.csv even when reconstruction methods differ or are unresolved",
    )
    parser.add_argument(
        "--reference-em-reconstruction-method",
        help="PDBx vocabulary hint for reference mmCIF when _em_experiment.reconstruction_method is absent",
    )
    parser.add_argument(
        "--merge-target-em-reconstruction-method",
        help="PDBx vocabulary hint for merge target mmCIF when _em_experiment.reconstruction_method is absent",
    )
    
    args = parser.parse_args()
    
    # Validate input file
    input_path = Path(args.input_file)
    if not input_path.exists():
        print(f"Error: Input file {args.input_file} does not exist")
        sys.exit(1)
    
    if args.overwrite_existing and not args.merge_to_file:
        print("Error: --overwrite-existing requires --merge_to_file")
        sys.exit(1)

    # Validate merge_to_file if provided
    merge_output_file = None
    if args.merge_to_file:
        merge_path = Path(args.merge_to_file)
        if not merge_path.exists():
            print(f"Error: Merge target file {args.merge_to_file} does not exist")
            sys.exit(1)
        
        # Generate output filename: <originalname>_merged_with_<inputfilename>
        merge_dir = merge_path.parent
        merge_name = merge_path.name
        
        # Extract stem and extension from merge_to_file
        # Handle .cif.V[ordinal] extension
        if '.cif.V' in merge_name:
            parts = merge_name.split('.cif.V')
            merge_stem = parts[0]
            merge_suffix = '.cif.V' + parts[-1]
        elif merge_name.endswith('.cif'):
            merge_stem = merge_name[:-4]  # Remove .cif
            merge_suffix = '.cif'
        else:
            # Fallback: use Path methods
            merge_stem = merge_path.stem
            merge_suffix = merge_path.suffix
        
        # Extract stem from input_file
        input_name = input_path.name
        if '.cif.V' in input_name:
            parts = input_name.split('.cif.V')
            input_stem = parts[0]
        elif input_name.endswith('.cif'):
            input_stem = input_name[:-4]  # Remove .cif
        else:
            input_stem = input_path.stem
        
        merge_output_file = str(merge_dir / f"{merge_stem}_merged_with_{input_stem}{merge_suffix}")
    
    # Determine output file name (only used if merge_to_file is not provided)
    if args.merge_to_file:
        output_file = None  # Not used when merging
    elif args.output:
        output_file = args.output
    else:
        # Remove .cif.V[ordinal] or .cif extension and add _metadata.cif
        stem = input_path.stem
        # If the stem ends with .cif, remove it
        if stem.endswith('.cif'):
            stem = stem[:-4]  # Remove .cif
        output_file = f"{stem}_metadata.cif"
    
    # Generate log file name if requested
    log_file = None
    if args.log:
        # Determine which output file to base the log name on
        if args.merge_to_file and merge_output_file:
            # Use merge output file
            log_base = Path(merge_output_file)
        elif output_file:
            # Use regular output file
            log_base = Path(output_file)
        else:
            # Fallback: use input file name
            log_base = input_path
        
        # Generate log file name: same directory, same stem, .log extension
        log_file = str(log_base.parent / f"{log_base.stem}.log")
    
    # Prepare list of specification files
    spec_files = []
    skipped_specs = []  # Track skipped specifications for logging
    
    # Detect input file method for validation
    detected_method = None
    if any([args.xray, args.xray_serial, args.ec, args.em, args.nmr]):
        # Only read the file if method-specific flags are used
        try:
            doc = gemmi.cif.read(args.input_file)
            detected_method = detect_method_from_input(doc)
            print(f"Detected input file method: {detected_method}")
        except Exception as e:
            print(f"Error reading input file {args.input_file}: {e}")
            sys.exit(1)
    
    # Handle method-specific specification files with validation
    method_specs = [
        (args.xray, "specs/XRAY.csv", "X-ray", "XRAY"),
        (args.xray_serial, "specs/XRAY_SERIAL.csv", "X-ray serial", "XRAY"),
        (args.ec, "specs/EC.csv", "electron crystallography", "EC"),
        (args.em, "specs/EM.csv", "electron microscopy", ["EM_MAP_MODEL", "EM_MAP_ONLY", "EM_MODEL_ONLY"]),
        (args.nmr, "specs/NMR.csv", "NMR", "NMR")
    ]
    
    for flag, filename, description, expected_methods in method_specs:
        if flag:
            # Validate method compatibility
            if detected_method is not None:
                if isinstance(expected_methods, str):
                    expected_methods = [expected_methods]
                
                if detected_method not in expected_methods:
                    reason = f"Input file method ({detected_method}) doesn't match {description} method"
                    print(f"Warning: Skipping {description} specification - {reason}")
                    skipped_specs.append((filename, reason))
                    continue
            
            spec_path = resolve_spec_path(filename)
            if not spec_path.exists():
                print(f"Error: {description} specification file {filename} does not exist")
                sys.exit(1)
            spec_files.append(str(spec_path))
            print(f"Using {description} specification file: {filename}")
    
    # Check if at least one specification file is provided
    if not spec_files and not any([args.macromolecules, args.citation, args.authors, args.funding, args.keywords]):
        print("Error: At least one specification file must be provided")
        print("Use --xray, --xray_serial, --ec, --em, --nmr for method-specific files, or --macromolecules, --citation, --authors, --funding, --keywords for optional files")
        sys.exit(1)
    
    # Add additional specification files if requested
    additional_specs = [
        (args.macromolecules, "specs/MACROMOLECULES.csv", "macromolecules"),
        (args.citation, "specs/CITATION.csv", "citation"),
        (args.funding, "specs/FUNDING.csv", "funding"),
        (args.keywords, "specs/KEYWORDS.csv", "keywords")
    ]
    
    for flag, filename, description in additional_specs:
        if flag:
            spec_path = resolve_spec_path(filename)
            if not spec_path.exists():
                print(f"Error: {description.title()} specification file {filename} does not exist")
                sys.exit(1)
            spec_files.append(str(spec_path))
            print(f"Also using {description} specification file: {filename}")

    if args.macromolecules:
        profile_path = args.merge_to_file if args.merge_to_file else args.input_file
        em_mac = resolve_macromolecules_em_supplement_spec_path(profile_path, _default_spec_dir())
        if em_mac is not None:
            spec_files.append(str(em_mac))
            try:
                rel = em_mac.relative_to(PROJECT_ROOT)
            except ValueError:
                rel = em_mac
            print(f"Also using macromolecules EM sample specification file: {rel}")

    if args.authors:
        profile_path = args.merge_to_file if args.merge_to_file else args.input_file
        authors_path = resolve_authors_spec_path(profile_path, _default_spec_dir())
        if not authors_path.exists():
            authors_path = resolve_spec_path("specs/AUTHORS.csv")
        if not authors_path.exists():
            print("Error: Authors specification file could not be resolved")
            sys.exit(1)
        spec_files.append(str(authors_path))
        try:
            rel = authors_path.relative_to(PROJECT_ROOT)
        except ValueError:
            rel = authors_path
        print(f"Also using authors specification file: {rel}")
    
    if args.merge_to_file and args.em:
        spec_files = gate_em_csv_for_merge_submethod(
            spec_files,
            input_file=args.input_file,
            merge_to_file=args.merge_to_file,
            reference_em_reconstruction_method=args.reference_em_reconstruction_method,
            merge_target_em_reconstruction_method=args.merge_target_em_reconstruction_method,
            ignore_em_submethod_mismatch=args.ignore_em_submethod_mismatch,
            skipped_specs=skipped_specs,
        )

    # Run metadata import
    outcome = import_metadata(
        args.input_file,
        spec_files,
        output_file,
        args.merge_to_file,
        merge_output_file,
        log_file,
        skipped_specs,
        disable_macromolecule_safeguards=args.no_macromolecule_safeguards,
        overwrite_existing=args.overwrite_existing,
        reference_em_reconstruction_method=args.reference_em_reconstruction_method,
        merge_target_em_reconstruction_method=args.merge_target_em_reconstruction_method,
        ignore_em_submethod_mismatch=args.ignore_em_submethod_mismatch,
    )

    if (
        outcome.exit_status == 0
        and outcome.safeguard_result is not None
        and outcome.safeguard_result.partial
    ):
        print(
            "Macromolecule merge was partial: matching polymer entities were imported; "
            "mismatched polymers were left unchanged."
        )
    if outcome.exit_status == 2:
        print("Exit status 2: merge completed but macromolecule categories were skipped (safeguards).")
        sys.exit(2)
    if not outcome.ok:
        if (
            outcome.safeguard_result
            and outcome.safeguard_result.mode == "blocked_map_only_reference_to_model_target"
        ):
            print(
                "Exit status 1: macromolecule import blocked (EM map-only reference, "
                "target has a model)."
            )
        sys.exit(1)


if __name__ == "__main__":
    main() 