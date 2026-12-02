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


def remove_conflicting_items_from_target(target_block, import_tags):
    """
    Copy target_block, omitting any pair or loop that would conflict with imported tags.
    A loop is omitted if any of its columns appear in import_tags.
    """
    out = gemmi.cif.Block(target_block.name)
    for item in target_block:
        if item.pair is not None:
            if item.pair[0] in import_tags:
                continue
            out.set_pair(item.pair[0], item.pair[1])
        elif item.loop is not None:
            if any(tag in import_tags for tag in item.loop.tags):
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
    """Tags (and derived categories) in the target that are replaced when import_tags are merged."""
    overwritten_items = set()
    for item in target_block:
        if item.pair is not None:
            if item.pair[0] in import_tags:
                overwritten_items.add(item.pair[0])
        elif item.loop is not None:
            if any(tag in import_tags for tag in item.loop.tags):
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
    By default, skips categories/items that already exist in the target file (text splice).
    If overwrite_existing is True, removes conflicting pairs/loops from the target first,
    then appends all imported metadata and writes the full document via gemmi.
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
            import_tags = collect_tags_from_metadata_block(metadata_block)
            overwritten_categories, overwritten_items = overwritten_tags_from_target(target_block, import_tags)
            stripped = remove_conflicting_items_from_target(target_block, import_tags)
            merged_block = gemmi.cif.Block(target_block.name)
            for item in stripped:
                merged_block.add_item(item)
            for item in metadata_block:
                merged_block.add_item(item)
            out_doc = gemmi.cif.Document()
            out_doc.add_copied_block(merged_block)
            for bi in range(1, len(target_doc)):
                out_doc.add_copied_block(target_doc[bi])
            out_doc.write_file(output_file)
            print(f"Successfully merged metadata into: {output_file} (overwrite existing)")
            return MergeMetadataResult(True, set(), set(), overwritten_categories, overwritten_items)
        
        # Track what categories and items already exist in target file
        existing_categories = set()
        existing_items = set()
        
        for item in target_block:
            if item.pair is not None:
                item_name = item.pair[0]
                category = get_category_from_item(item_name)
                existing_items.add(item_name)
                existing_categories.add(category)
            elif item.loop is not None:
                for tag in item.loop.tags:
                    category = get_category_from_item(tag)
                    existing_items.add(tag)
                    existing_categories.add(category)
        
        # Filter metadata_block to exclude items/categories that already exist
        filtered_metadata_block = gemmi.cif.Block(metadata_block.name)
        already_present_categories = set()
        already_present_items = set()
        
        for item in metadata_block:
            if item.pair is not None:
                item_name = item.pair[0]
                category = get_category_from_item(item_name)

                # Default merge: if the category exists on the target (pairs or loop),
                # skip all incoming items in that category — do not append missing pairs.
                if category in existing_categories or item_name in existing_items:
                    already_present_items.add(item_name)
                    already_present_categories.add(category)
                    continue

                filtered_metadata_block.set_pair(item.pair[0], item.pair[1])

            elif item.loop is not None:
                loop = item.loop
                loop_tags = [tag for tag in loop.tags]
                loop_category = get_category_from_item(loop_tags[0])
                if loop_category in existing_categories or any(
                    tag in existing_items for tag in loop_tags
                ):
                    # Category present in any form (loop or frame pairs), or loop tags
                    # overlap — skip the whole loop (no partial column splice).
                    for tag in loop_tags:
                        already_present_items.add(tag)
                        already_present_categories.add(get_category_from_item(tag))
                    continue
                filtered_metadata_block.add_item(item)
        
        # Write the filtered metadata block to a temporary string
        metadata_doc = gemmi.cif.Document()
        metadata_doc.add_copied_block(filtered_metadata_block)
        metadata_text = metadata_doc.as_string()
        
        # Read the target file as text
        with open(merge_to_file, 'r', encoding='utf-8') as f:
            target_lines = f.readlines()
    except Exception as e:
        print(f"Error reading files: {e}")
        return MergeMetadataResult(False, set(), set(), set(), set())
    
    # Find where the first data block ends (before the second "data_" line)
    first_data_block_end = None
    data_block_count = 0
    
    for i, line in enumerate(target_lines):
        if line.strip().startswith('data_'):
            data_block_count += 1
            if data_block_count == 2:
                # Found the second data block - insert before this line
                first_data_block_end = i
                break
    
    # If no second data block found, insert at the end of the file
    if first_data_block_end is None:
        first_data_block_end = len(target_lines)
    
    # Extract metadata content (skip the first "data_" line and any leading whitespace)
    metadata_lines = metadata_text.split('\n')
    # Find the first "data_" line in metadata
    metadata_start = 0
    for i, line in enumerate(metadata_lines):
        if line.strip().startswith('data_'):
            metadata_start = i + 1
            break
    
    # Get the actual metadata content (everything after the data_ line)
    metadata_content = '\n'.join(metadata_lines[metadata_start:])
    # Remove trailing newlines but keep the content
    metadata_content = metadata_content.rstrip()
    
    # Build the merged content
    # Take everything up to (but not including) the second data block
    merged_lines = target_lines[:first_data_block_end]
    
    # Add a newline if the last line doesn't end with one
    if merged_lines and not merged_lines[-1].endswith('\n'):
        merged_lines[-1] = merged_lines[-1] + '\n'
    
    # Add the metadata content
    if metadata_content:
        merged_lines.append(metadata_content)
        merged_lines.append('\n')
    
    # Add the rest of the file (second data block and beyond)
    merged_lines.extend(target_lines[first_data_block_end:])
    
    # Write the merged content to the output file
    try:
        with open(output_file, 'w', encoding='utf-8') as f:
            f.writelines(merged_lines)
        print(f"Successfully merged metadata into: {output_file}")
        return MergeMetadataResult(True, already_present_categories, already_present_items, set(), set())
    except Exception as e:
        print(f"Error writing merged file {output_file}: {e}")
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
                f.write("The following categories were not imported because they already exist in the target file:\n")
                for category in sorted(not_imported_categories):
                    f.write(f"  - {category}\n")
                f.write("\n")
            
            if not_imported_items:
                f.write("-" * 80 + "\n")
                f.write("ITEMS NOT IMPORTED\n")
                f.write("-" * 80 + "\n\n")
                f.write("The following items were not imported because they already exist in the target file:\n")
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
            elif category in included_categories:
                # Include entire category, so include this item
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
                elif category in included_categories:
                    # Include entire category, so include this tag
                    included_tags.append(tag)
                    imported_categories.add(category)
                    imported_items.add(tag)
                else:
                    # Check if this specific item should be included
                    if should_include_item(tag, included_items, excluded_items):
                        included_tags.append(tag)
                        imported_items.add(tag)
            
            # If we have included tags, copy the entire loop (simpler approach)
            if included_tags:
                # For now, include the entire loop if any tag should be included
                # This is a simplified approach - in a more sophisticated version,
                # we would filter the loop data
                new_block.add_item(item)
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
        help="When merging, replace pairs/loops in the merge target that conflict with imported tags (default: skip existing)",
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