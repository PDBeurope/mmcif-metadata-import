# mmCIF Metadata Importer

This tool imports metadata from mmCIF files into new metadata-only files or into existing models. It uses the gemmi library, with automatic method detection and method-specific CSV specification files.

**Current version:** 0.5.15 — see [CHANGELOG](CHANGELOG.md) for release notes.

**Protein Data Bank in Europe (PDBe)** · [pdbe.org](https://www.ebi.ac.uk/pdbe)

## User guide

[**User tutorial**](https://pdbeurope.github.io/mmcif-metadata-import/user-tutorial.html)

The same content lives in the repository as [`docs/user-tutorial.html`](docs/user-tutorial.html). The site root ([`docs/index.html`](docs/index.html)) redirects there so [https://pdbeurope.github.io/mmcif-metadata-import/](https://pdbeurope.github.io/mmcif-metadata-import/) serves the tutorial.

## Installation

**From PyPI** (recommended): installs the `mmcif-metadata-import` command-line tool.

```bash
pip install mmcif-metadata-import
```

Specification CSV files are installed with the package; you do not need a local `specs/` directory when using the PyPI install.

**From source** (clone the repository): install dependencies, then run with `python import_metadata.py` using the same arguments as below.

```bash
pip install -r requirements.txt
```

### Jupyter notebook (interactive UI)

A **Jupyter notebook** provides an interactive form (file upload, checkboxes, run button)—no command line or web hosting needed.

**Run in browser (no install):**  
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/PDBeurope/mmcif-metadata-import/HEAD?labpath=metadata_import.ipynb)  
Click the badge to open the notebook on [mybinder.org](https://mybinder.org) ([repo](https://github.com/PDBeurope/mmcif-metadata-import)). The first launch may take a few minutes while the environment builds (gemmi install). **Download any output files** from the notebook links before closing the tab—Binder sessions are temporary.  

**Run locally:**  
1. Install notebook dependencies:
```bash
pip install -r requirements-notebook.txt
```
2. Start Jupyter (`jupyter notebook` or `jupyter lab`), open `metadata_import.ipynb`, and run all cells. Use the widgets to upload mmCIF files, select specifications, and run import. Outputs are saved in `notebook_output/`.

## Usage

```bash
mmcif-metadata-import <input_file> [--xray] [--xray_serial] [--ec] [--em] [--nmr] [--macromolecules] [--citation] [--authors] [--funding] [--keywords] [-o output_file] [--merge_to_file target_file] [--overwrite-existing] [--log] [--no-macromolecule-safeguards] [--ignore-em-submethod-mismatch] [--reference-em-reconstruction-method METHOD] [--merge-target-em-reconstruction-method METHOD]
```

### Arguments

- `input_file`: Input mmCIF file (supports `.cif` and `.cif.V[ordinal]` extensions)
- `--xray`: Optional flag to include X-ray specific categories from specs/XRAY.csv
- `--xray_serial`: Optional flag to include X-ray serial specific categories from specs/XRAY_SERIAL.csv
- `--ec`: Optional flag to include electron crystallography specific categories from specs/EC.csv (X-ray set plus EC-only categories)
- `--em`: Optional flag to include electron microscopy specific categories from specs/EM.csv
- `--nmr`: Optional flag to include NMR specific categories from specs/NMR.csv
- `--macromolecules`: Optional flag to include macromolecules categories from specs/MACROMOLECULES.csv. When used **together with** `--merge_to_file`, the tool runs **reference-vs-target safeguards** so macromolecule metadata is only merged if polymer chains align (see [Macromolecule merge safeguards](#macromolecule-merge-safeguards)).
- `--no-macromolecule-safeguards`: When merging with `--macromolecules`, skip reference-vs-target polymer checks (use only if you accept inconsistent macromolecule metadata).
- `--ignore-em-submethod-mismatch`: When merging with `--em`, include `EM.csv` even when `_em_experiment.reconstruction_method` differs between reference and target, or cannot be resolved. Intended for manual QA — not used by depUI based-on-previous.
- `--reference-em-reconstruction-method`: PDBx vocabulary hint (e.g. `TOMOGRAPHY`, `SINGLE PARTICLE`) for the reference mmCIF when `_em_experiment.reconstruction_method` is absent.
- `--merge-target-em-reconstruction-method`: Same as above for the merge target (e.g. an unsubmitted deposition whose profile mmCIF has not yet been populated).
- `--citation`: Optional flag to include citation categories from specs/CITATION.csv
- `--authors`: Optional flag to include author categories; the tool selects **`specs/AUTHORS*.csv`** from the merge target (if `--merge_to_file`) or the input file (details under **`--authors`** in [Optional specification files](#optional-specification-files)). Falls back to **`specs/AUTHORS.csv`** if the method cannot be inferred.
- `--funding`: Optional flag to include funding categories from specs/FUNDING.csv
- `--keywords`: Optional flag to include keyword categories from specs/KEYWORDS.csv
- `-o, --output`: Optional output file name (default: `[input_name]_metadata.cif`)
- `--merge_to_file`: Optional file path to merge imported metadata into (instead of creating a new file). Metadata will be added to the first data block of the target file. The output file will be named `<originalname>_merged_with_<inputfilename>` in the same directory as the target file.
- `--overwrite-existing`: Optional; only valid with `--merge_to_file`. Replace matching tags in the merge target; keep other target pairs in the same category; write each affected category contiguously (default without this flag: fill-missing union — add absent tags only, never overwrite).
- `--log`: Optional flag to generate a log file with detailed information about the import process. The log file is automatically named based on the output file (same name with `.log` extension) and placed in the same directory as the output file.

**Note**: At least one specification file must be provided.

**Exit codes** (CLI):

- **0** — Success; all requested categories that passed other rules were merged (including macromolecules when applicable).
- **1** — Failure (e.g. unreadable file, no items to import, merge write error).
- **2** — Merge **succeeded** for non-macromolecule categories, but **macromolecule categories from `MACROMOLECULES.csv` were omitted** because safeguards failed. Use `--log` to see details.

**Python API**: `import_metadata()` returns an **`ImportMetadataOutcome`** named tuple: `ok`, `exit_status` (same semantics as above), and optional `safeguard_result`. Do not rely on a plain boolean return value. Use optional keyword **`overwrite_existing`** (default `False`) to match `--overwrite-existing`. For EM merge mode, optional **`reference_em_reconstruction_method`**, **`merge_target_em_reconstruction_method`**, and **`ignore_em_submethod_mismatch`** match the CLI flags above. **`merge_metadata_to_file()`** returns **`MergeMetadataResult`** (`success`, skipped and overwritten category/item sets).

**Merge Mode**: When `--merge_to_file` is provided, the imported metadata will be merged into the first data block of the specified file. A new file will be created with the name pattern `<originalname>_merged_with_<inputfilename>` (e.g., if merging `target.cif` with metadata from `input.cif`, the output will be `target_merged_with_input.cif`). The original target file is not modified.

- **Default (fill-missing union)**: Imported tags that are **absent** on the target are added; existing target values are **never** overwritten. Touched categories are rewritten as one contiguous group (no second cluster at EOF). One-row loops (e.g. a BUSTER `_diffrn` stub) are filled as pairs with the target winning on shared tags. Multi-row import loops can be keyed onto a target stub/partial table by `.name` / `.id` / `.pdbx_ordinal` (e.g. keep BUSTER `date` from the target and append autoPROC/STARANISO rows from the reference). When no safe key match exists, multi-row categories are left unchanged and listed under **Categories not imported**. Overlapping tags that already exist are listed under **Items not imported**.
- **With `--overwrite-existing`**: Matching tags are replaced; other target pairs in those categories are kept; loops in an imported category are replaced by the import; each affected category is written as one contiguous group. The merged file is written with gemmi (first block rebuilt; further `data_` blocks are copied). The log lists **CATEGORIES OVERWRITTEN** / **ITEMS OVERWRITTEN** for tags that were replaced.

If `--merge_to_file` is not provided, a new metadata file will be created as specified by `-o/--output`.

**Method Validation**: The script automatically detects the input file's method and validates method-specific flags. If you try to use `--xray` on an EM file, the script will warn you and skip the X-ray specification to prevent importing incompatible metadata.

### Examples

```bash
# Basic usage with method-specific files
mmcif-metadata-import input.cif --xray
mmcif-metadata-import input.cif --xray_serial
mmcif-metadata-import input.cif --ec
mmcif-metadata-import input.cif --em
mmcif-metadata-import input.cif --nmr

# With custom output name
mmcif-metadata-import input.cif --xray -o custom_output.cif

# Using only optional specification files
mmcif-metadata-import input.cif --macromolecules
mmcif-metadata-import input.cif --citation --authors
mmcif-metadata-import input.cif --funding --keywords

# Combine method-specific with optional files
mmcif-metadata-import input.cif --em --macromolecules
mmcif-metadata-import input.cif --xray --citation --authors
mmcif-metadata-import input.cif --nmr --funding --keywords

# Multiple method-specific files
mmcif-metadata-import input.cif --xray --xray_serial --ec --em --nmr

# All optional categories
mmcif-metadata-import input.cif --macromolecules --citation --authors --funding --keywords

# Everything together
mmcif-metadata-import input.cif --xray --em --nmr --macromolecules --citation --authors --funding --keywords

# Method validation example (EM file with X-ray flag - X-ray will be skipped)
mmcif-metadata-import em_file.cif --em --xray --macromolecules
# Output: "Warning: Skipping X-ray specification - input file method (EM_MAP_ONLY) doesn't match X-ray method"

# Merge metadata into an existing file (single data block)
mmcif-metadata-import input.cif --xray --merge_to_file target.cif

# Merge metadata into an existing file with multiple data blocks
mmcif-metadata-import input.cif --xray --merge_to_file target_multiple_datablocks.cif
# Metadata will be added to the first data block, before the second data block

# Generate a log file with detailed import information (automatically named input.log)
mmcif-metadata-import input.cif --xray --log

# Combine merge with log file (log file automatically named based on merge output)
mmcif-metadata-import input.cif --xray --merge_to_file target.cif --log
# Log file will be: target_merged_with_input.log (same directory as target)

# Merge and replace metadata that already exists in the target (overwrite mode)
mmcif-metadata-import input.cif --xray --merge_to_file target.cif --overwrite-existing --log

# Macromolecules + merge: safeguards may skip only macromolecule categories (exit code 2)
mmcif-metadata-import reference.cif --macromolecules --merge_to_file target.cif --log

# Disable macromolecule safeguards when merging (not recommended for production)
mmcif-metadata-import reference.cif --macromolecules --merge_to_file target.cif --no-macromolecule-safeguards

# EM merge: skip EM.csv when reconstruction submethods differ (default)
mmcif-metadata-import reference_em.cif --em --merge_to_file target_em.cif --log
# If target lacks reconstruction_method, pass a hint (e.g. unsubmitted deposition)
mmcif-metadata-import reference_em.cif --em --merge_to_file target_stub.cif \
  --merge-target-em-reconstruction-method "SINGLE PARTICLE" --log
```

## EM merge submethod gate

When **`--em`** and **`--merge_to_file`** are both set, the tool compares **`_em_experiment.reconstruction_method`** on the reference (`input_file`) and merge target. If the values differ, or either side cannot be resolved, **`specs/EM.csv` is skipped** and the reason is recorded under **Skipped Specifications** in the log (other requested specs still merge).

Resolution order per side:

1. Value in the mmCIF file (PDBx deposition vocabulary: `SINGLE PARTICLE`, `TOMOGRAPHY`, `HELICAL`, `SUBTOMOGRAM AVERAGING`, `CRYSTALLOGRAPHY`).
2. Optional profile hint from **`--reference-em-reconstruction-method`** (reference) or **`--merge-target-em-reconstruction-method`** (target).

Use **`--ignore-em-submethod-mismatch`** to force `EM.csv` inclusion when submethods differ or are unresolved. Metadata-only imports (no `--merge_to_file`) are not gated.

## Macromolecule merge safeguards

When **`--macromolecules`** and **`--merge_to_file`** are both set, the **reference** file is the positional `input_file` and the **target** is `--merge_to_file`. Before copying categories from `specs/MACROMOLECULES.csv`, the tool checks polymer chains in the two files (same `label_asym_id`, or a unique content match when names differ; compatible residue counts and sequences per aligned pair). **Matching entities are imported even if other polymers do not match.** An entity is imported only when every polymer chain of that entity matches. Mismatched entities stay as they are on the target, and the CLI still exits **0** (`partial: true` in the log). If **no** polymer entity matches, those macromolecule categories are left out of the merge, **other** requested categories are still merged, and the CLI exits with **code 2**.

- **Rule codes in logs** (`ALIGN-0-NO-POLYMER-CHAINS`, `ALIGN-1-CONTENT-MISMATCH`, etc.) and what each check does: [`docs/macromolecule-safeguards.md`](docs/macromolecule-safeguards.md).

**EM map-only merge target:** when the merge target is detected as **`EM_MAP_ONLY`**, macromolecule categories are copied without coordinate safeguards (`blind_copy_em_map_only`, exit **0**), except **`_struct_ref` / `_struct_ref_seq` / `_struct_ref_seq_dif`**, which are omitted to avoid dictionary parent-category errors on map-only files. **EM map-only reference** into a target that has **`_atom_site`** is blocked (exit **1**). See the matrix in [`docs/macromolecule-safeguards.md`](docs/macromolecule-safeguards.md).

## Method Detection

The script automatically detects the source method (FROM) from the input mmCIF file based on:

- **XRAY**: `exptl.method = "X-RAY DIFFRACTION"`
- **EC**: `exptl.method = "ELECTRON CRYSTALLOGRAPHY"`
- **NMR**: `exptl.method = "SOLUTION NMR"`
- **EM_MAP_ONLY**: `exptl.method = "ELECTRON MICROSCOPY"` + `database_2.database_id` contains "WWPDB" and "EMDB"
- **EM_MODEL_ONLY**: `exptl.method = "ELECTRON MICROSCOPY"` + `database_2.database_id` contains "WWPDB" and "PDB"
- **EM_MAP_MODEL**: `exptl.method = "ELECTRON MICROSCOPY"` + `database_2.database_id` contains "WWPDB", "PDB", and "EMDB"

## Specification Files

All specification CSV files live in the `specs/` subdirectory of the repository, or under `<install-prefix>/specs/` when installed from PyPI. The tool resolves them automatically; a `specs/` folder in your working directory overrides the bundled files if present.

The script uses simplified method-specific CSV files:

### Method-Specific Files:
- `specs/XRAY.csv` - X-ray crystallography specific categories. Wavelength-related items are excluded (`_diffrn_radiation_wavelength.wavelength`; `_diffrn_radiation.wavelength_id` / `pdbx_wavelength` / `pdbx_wavelength_list`; `_diffrn_source.pdbx_wavelength` / `pdbx_wavelength_list`) so merge does not overwrite crystal-specific wavelength from the target.
- `specs/XRAY_SERIAL.csv` - X-ray serial specific categories (still imports the wavelength items above)
- `specs/EC.csv` - Electron crystallography (same categories and wavelength exclusions as XRAY.csv, plus `_pdbx_exptl_subtype`, `_pdbx_exptl_crystal_process`, `_pdbx_exptl_crystal_cryo_treatment`, `_pdbx_diffrn_ed`; missing categories on the reference are logged as not found, not errors)
- `specs/EM.csv` - Electron microscopy specific categories  
- `specs/NMR.csv` - Nuclear magnetic resonance specific categories

## Optional Specification Files

The script supports several optional flags that add additional categories from separate CSV files. These are merged with the method-specific specification file to provide comprehensive metadata import.

### Available Optional Files:

#### `--macromolecules` (specs/MACROMOLECULES.csv)
Contains macromolecule-related categories:
- `_entity`, `_entity_name_com`, `_entity_poly`, `_entity_poly_seq`
- `_entity_src_nat`, `_entity_src_gen`, `_pdbx_entity_src_syn`
- `_struct_ref`, `_struct_ref_seq`, `_struct_ref_seq_dif`

With **`--merge_to_file`**, see [Macromolecule merge safeguards](#macromolecule-merge-safeguards). Use **`--log`** to record a **MACROMOLECULE SAFEGUARDS** section when checks run.

#### `--citation` (specs/CITATION.csv)
Contains citation-related categories:
- `_citation`, `_citation_author`

#### `--authors` (specs/AUTHORS*.csv)
Author categories are chosen from a **profile** mmCIF: the merge target when **`--merge_to_file`** is set, otherwise the **input** file. The profile must allow method detection via `_exptl.method` (and for EM, `_database_2` as in `detect_method_from_input`). If that fails, the tool falls back to **`specs/AUTHORS.csv`** (all categories below).

| Profile | Author categories imported |
|--------|----------------------------|
| Electron Microscopy, no `_atom_site` loop | `_pdbx_contact_author`, `_em_author_list` (`AUTHORS_EM_MAP_ONLY.csv`) |
| Electron Microscopy, with `_atom_site` | `_audit_author`, `_pdbx_contact_author`, `_em_author_list` (`AUTHORS_EM_WITH_ATOM_SITE.csv`) |
| All other methods (X-ray, NMR, etc.) | `_audit_author`, `_pdbx_contact_author` (`AUTHORS_DEFAULT.csv`) |

**Python API**: `resolve_authors_spec_path(profile_mmCIF_path, spec_dir=None)` returns the chosen `Path` to an authors CSV (same rules as the CLI). **`block_has_atom_site(block)`** and **`EM_METHOD_CODES`** are also defined in `import_metadata.py` for reuse.

**Trying it locally**: `python dev/temp_test/author_demo/run_author_demos.py` runs sample imports (including merge) and writes logs under `dev/temp_test/author_demo/output/`.

#### `--funding` (specs/FUNDING.csv)
Contains funding-related categories:
- `_pdbx_audit_support`

#### `--keywords` (specs/KEYWORDS.csv)
Contains keyword-related items:
- `_struct_keywords.text`, `_struct_keywords.pdbx_keywords`, `_struct_keywords.pdbx_details`

All optional categories are merged with the method-specific specification file to provide comprehensive metadata information in the output.

## CSV Specification File Format

Each CSV specification file should contain the following columns:

- `category`: The mmCIF category name (e.g., `_pdbx_contact_author`)
- `item`: The specific item name within the category (e.g., `id`, `name_first`). Leave empty for category-level specifications.
- `should_import`: Whether to include this category/item (`Y` for yes, `N` for no)
- `type`: Either `category` (for entire category) or `item` (for specific items)

### Example CSV structure:

```csv
category,item,should_import,type
_pdbx_contact_author,,Y,category
_citation,,Y,category
_struct_keywords,text,Y,item
_struct_keywords,pdbx_keywords,Y,item
_database_2,,N,category
_struct_keywords,entry_id,N,item
```

### Annotated Example:

```csv
# Header row
category,item,should_import,type

# Include entire _pdbx_contact_author category (all items)
_pdbx_contact_author,,Y,category

# Include entire _citation category (all items)
_citation,,Y,category

# Include only specific items from _struct_keywords category
_struct_keywords,text,Y,item                    # Include _struct_keywords.text
_struct_keywords,pdbx_keywords,Y,item           # Include _struct_keywords.pdbx_keywords
_struct_keywords,entry_id,N,item                # Exclude _struct_keywords.entry_id

# Exclude entire _database_2 category (no items)
_database_2,,N,category
```

**Key Points:**
- **Empty `item` column** = entire category (use `type=category`)
- **Filled `item` column** = specific item (use `type=item`)
- **`Y`** = include this category/item
- **`N`** = exclude this category/item

## Output

The script creates a new mmCIF file containing only the specified categories and items from the input file. The output filename follows the pattern `[input_name]_metadata.cif`.

**Output Format**: The output file does not include a `data_` block declaration line at the beginning. This allows the metadata content to be easily appended to the first data block of an existing mmCIF file. The file starts directly with the metadata categories and items.

## Log File

When using the `--log` flag, a detailed log file is automatically generated with the same name as the output file but with a `.log` extension, placed in the same directory as the output file. For example:
- If output file is `input_metadata.cif`, the log file will be `input_metadata.log`
- If merge output is `target_merged_with_input.cif`, the log file will be `target_merged_with_input.log` (same directory as the merge output)

The log file contains:

- **Requested Categories and Items**: Lists all categories and items that were requested to be imported based on the specification files
- **Skipped Specifications**: Lists any specification files that were skipped (e.g., due to method mismatch) with the reason
- **Imported Categories and Items**: Lists all categories and items that were successfully imported
- **Categories Not Found**: Lists categories that were requested but not found in the input file
- **Items Not Found**: Lists items that were requested but not found in the input file
- **Categories Not Imported** (merge mode only, default behavior): Categories left unchanged (already complete on the target, or unsafe to fill-missing such as a multi-row loop)
- **Items Not Imported** (merge mode only, default behavior): Items skipped for the same reason
- **Categories Overwritten** / **Items Overwritten** (merge mode with `--overwrite-existing`): Tags removed from the target and replaced by the import
- **Summary**: Provides counts of requested vs imported categories/items, skipped specifications, categories/items not found, and (for merge mode) categories/items not imported or overwritten
- **MACROMOLECULE SAFEGUARDS** (when macromolecule checks ran): Pass/fail summary and structured failure details if macromolecule categories were skipped

This log file is useful for debugging and understanding what metadata was imported and what was skipped.

## Features

- Optional **`--overwrite-existing`** merge mode to replace conflicting metadata in the target file
- **EM merge submethod gate** when merging with `--em`: `EM.csv` is included only when `_em_experiment.reconstruction_method` matches on reference and target (profile hints and bypass flag available)
- **`--authors`** picks **`AUTHORS_EM_MAP_ONLY`**, **`AUTHORS_EM_WITH_ATOM_SITE`**, **`AUTHORS_DEFAULT`**, or **`AUTHORS`** (fallback) from the profile mmCIF’s method and `_atom_site` presence
- Macromolecule merge safeguards when merging with `--macromolecules` (including **content-based** chain alignment when `label_asym_id` names differ); CLI exit code **2** when only macromolecule categories are skipped; `import_metadata()` returns **`ImportMetadataOutcome`**
- Supports both `.cif` and `.cif.V[ordinal]` input file extensions
- Processes only the first data block in multi-block mmCIF files
- Handles both single items and loop structures in mmCIF files
- Uses CSV format for easy specification management
- Provides detailed error messages for file reading/writing issues
- Optional log file generation for detailed import tracking

## Author & Affiliation

**Deborah Harrus** — [Protein Data Bank in Europe (PDBe)](https://www.ebi.ac.uk/pdbe)

## License

This project is licensed under the **Apache License 2.0**. See [LICENSE](LICENSE) for the full text.
