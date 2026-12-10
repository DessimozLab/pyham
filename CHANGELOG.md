# Changelog

All notable changes to pyHam are listed here, newest first. Release notes for 2.0.0 and later are also
published on the [GitHub releases page](https://github.com/DessimozLab/pyham/releases).

## 2.1.0 (2026-12-10)

This release makes pyHam stricter and more accurate when a HOG's lineages pass through the same
taxonomic level. pyHam now reports a missing duplication instead of resolving it silently, so some files
that loaded with 2.0.x will now raise a `TaxonomicConflictError`. It also fixes how pyHam inserts the
levels an OrthoXML file skips around duplications. As a result, the HOGs, duplications and backfilled
`hog_id`s it builds for such files can differ from 2.0.x.

### Changes

- **New conflict kind: `missing_duplication`.** A HOG is one gene. Where two or more of its lineages
  pass through the same taxonomic level and at least one of them is a real gene or group at that level,
  the file is missing a duplication or has a group nested in the wrong place. pyHam used to resolve this
  silently. It now records a `TaxonomicConflict` of kind `missing_duplication` that names the HOG, the
  level where the lineages meet and each lineage with its species. As with the other conflicts, they are
  collected across the file and raised together in one `TaxonomicConflictError`, or at the first one with
  `Ham(..., fail_fast=True)`, and `validate_input()` lists them. Files that loaded before may now raise
  this error. Lineages that only share levels pyHam inserts itself are not affected. (#39, #41)

### Fixes

- **Missing levels around duplications.** When a HOG's duplications or lineages pass through a level
  the OrthoXML skips, pyHam inserted too many HOGs in some cases, adding duplications that are not in the
  file (e.g. `HOG:0004242_34` appearing twice at one level in a FastOMA run). In another case it inserted
  too few, hiding a real duplication. (#38)
  - Duplications under one HOG that share an MRCA now get a single inserted HOG at that level.
  - A plain lineage and a duplication passing through the same level now share one inserted HOG there.
  - Duplications at nested MRCAs no longer produce two HOGs at the shared level.
  - Each copy of a duplication now gets its own chain of inserted HOGs, so a duplication between two
    levels the file skips is no longer merged into one HOG.
  - HOGs that come from the OrthoXML are never merged.
- Genes that are direct copies of a duplication and have no id of their own used to get only the
  dot-chain as their backfilled `hog_id` (e.g. `.20390d`). They now get the full id, e.g.
  `HOG:0004242.20390d`, like real `LOFT` attributes on geneRefs. (#38)

## 2.0.1 (2026-11-17)

This maintenance release makes the HTML pages pyHam generates for iHam more reliable, and updates the
supported Python versions.

### Fixes

- iHam pages no longer depend on iHam's development branch. HTML exported with `IHAM` (and
  `Ham.create_iHam()`) used to load the iHam viewer from iHam@master, so a change to iHam's master could
  break pages that already worked. They now load the fixed iHam v1.0.7 release, using its minified build.
  (#36)

### Python versions

- Python 3.10 or newer. Python 3.9 is no longer supported. On Python 3.9, pip will keep installing pyHam
  2.0.0. (#37)
- Python 3.15 is now tested and listed as supported. (#37)

## 2.0.0 (2026-10-20)

pyHam 2.0 moves from ete3 to [ete4](https://github.com/etetoolkit/ete), which breaks compatibility. It
also fixes many problems with OrthoXML files from OMA and FastOMA, and adds a checker for tree and
OrthoXML input. The same changes were first published as the release candidate 2.0.0rc1 (2026-10-15).

### Breaking changes

- **ete4 instead of ete3.** `Taxonomy.tree`, the `taxon` of each genome and the trees pyHam returns are
  now `ete4.Tree` objects. Code that works on these trees directly may need updating for ete4's API, for
  example:
  - `add_feature(...)` → `add_prop(...)`, and `node.x` → `node.props['x']`
  - `get_tree_root()` → `root`
  - `write(format=1)` → `write(parser=1)`
- **Python 3.9 or newer.** Python 2.7 and 3.8 are no longer supported. The dependencies `six` and
  `future` are gone.
- **Removed functions:** `pyham.utils.previsualize_taxonomy()` and `Taxonomy.set_taxon_name()`.
- **Constructing `Taxonomy` directly.** Calling `Taxonomy(...)` with a file or newick string still works
  but is deprecated. Use `Taxonomy.from_newick`, `Taxonomy.from_phyloxml` or `Taxonomy.from_ete_tree`
  instead.
- **Different error types when the tree and the HOGs disagree:**
  - A HOG level that conflicts with the species tree now raises `TaxonomicConflictError`, which used to
    be `EvolutionaryConceptError`. pyHam keeps parsing and raises a single error listing every conflict
    in the file once parsing finishes. Pass `Ham(..., fail_fast=True)` to stop at the first one instead.
  - Groups whose nesting contradicts the species tree (#19), and duplications that would be older than
    the root of the tree (#25), now raise `EvolutionaryConceptError` with an explanation. These used to
    be an opaque `ValueError` or `AssertionError`.
  - Species missing from the tree raise `InputValidationError`, which lists every missing species at
    once. It is a subclass of `KeyError`, so existing `except KeyError` code still works.

### New

- **Input checks:** `pyham.validate_input(tree_file, hog_file, ...)` and the `pyham-validate` command
  check a species tree and OrthoXML file before you load them. The report lists every problem at once,
  with the affected species, levels or families and, where possible, how to fix it. It covers:
  - unnamed or duplicate tree nodes, and support values used as node names (#26)
  - the wrong phyloXML name field (#25)
  - duplicate or undefined gene ids, and genes used in more than one group
  - species and HOG levels that aren't in the tree, with likely name matches
  - a trial build of every family, reporting each one that fails
- **Species tree from the OrthoXML file:** with `Ham(hog_file=...)` and no `tree_file`, pyHam builds
  the species tree from the file's own `<taxonomy>` section.
- **HOG id schemes:** `Ham(..., id_schema='auto')`, the default, detects whether HOG ids follow the LOFT
  or LOFT-with-taxid scheme or are opaque. pyHam uses this to give HOGs it adds for missing taxonomic
  levels proper, unique ids.
- **Sub-HOG lookup:** `Ham.get_hog_by_id()` finds sub-HOGs by id, e.g. `HOG:0000001.2a_9606`, through
  the new `HOG.find_by_id()`.
- **`HOG.to_ete_tree()`** exports a HOG as an ete4 gene tree. Each duplication event gets a
  `duplication_id`, so all copies from one duplication can be grouped.
- **`HOG.get_number_losses()`** counts the gene losses a HOG implies, using the same rule as tree
  profiles (Dollo parsimony).

### Fixes

- Species trees that resolve the taxonomy more finely than the HOGs no longer cause errors. Where
  several child groups skip the same taxonomic level, pyHam now creates one shared HOG at that level for
  them instead of failing.
- HOGs added for missing levels no longer copy a neighbouring HOG's id, which produced duplicate ids.
- Duplication copies without an id of their own now get unique LOFT ids instead of all sharing their
  parent's.
- `get_hog_by_id("<family>_<taxid>")` no longer ignores the taxid and returns the wrong HOG. Querying a
  sub-HOG id without a taxid no longer crashes.
- Loading data from the OMA browser (`use_data_from='oma'`) works again.
- Progress bars are closed when parsing fails.
- Per-species and per-500-HOG parser messages are now logged at DEBUG instead of INFO.

### Packaging and documentation

- Packaging uses `pyproject.toml` only, and the version comes from git tags.
- Tested on Python 3.9 to 3.14.
- The documentation builds on Read the Docs: https://pyham-dessimozlab.readthedocs.io
- The README has a new quick start and a section on common input problems.

## 1.2.0 (2024-03-19)

### Fixes

- Remove unnecessary files from git repo
- replace outdated nosetests -> pytest as test running

### Improvements

- Improve handling of HOG IDs in pyham. HOG objects use "hog_id" or "og" attribute from orthoxml to show objects, and also include the taxonomic range.
- LOFT attribute will be loaded for gene elements if assigned in orthoxml.

## 1.1.12

### Fixes

- Fix issue of OrthoXML_manager.get_orthoxml_str not creating orthologous group if only content paralogous groups inside.

### Improvements

- Update iHam libraries to latest

## 1.1.7 (2019-06-19)

### Fixes

- Fix issue with retrieving the correct species tree for a ham analysis if run from remote datasource (oma server). (Fixes github issue #2)

## 1.1.6 (2018-11-16)

### Fixes

- Fix duplicated items in duplicationNode children for complex paralogous cases.

## 1.1.5 (2018-11-02)

### Fixes

- Fix iHam (keep use the d3.v3 instead of d3.v5).

## 1.1.4

### Fixes

- Remote js library not loaded when opening iham or tree profile html output file.

### Improvements

- Add possibility to load one hog for remote database by single gene query (only oma for now)
- TreeProfile: Make visualisation clearer.

## 1.1.3 (2018-09-04)

### Fixes

- Fix Bytes Error for phyloxml in python 3.

### Improvements

- Add few option to improve selection of xml tag in phyloxml for extant and ancestral species names.

## 1.1.2

### Fixes

- Bug ancestral name were not set correctly using phyloxml taxonomy scientific name tag

## 1.1.1 (2018-08-31)

### Improvements

- Tree Profile: Add help modal.
- iHam: Update settings.

## 1.1.0 (2018-08-29)

### Improvements

- Tree Profile: add option to switch between number of genes resulting of each types of phylogenetic events or number of phylogenetic events (NEW)
- Tree Profile: add few customisation options (Hide/Show elements, switch between fixed size of stacks or based on genome sizes)
- Add UnitTest for iHam
- Add number of duplication events in VerticalMapper.
- Add phyloXML as input format for phylogeny.

## 1.0.9

### Improvements

- Tree profile: add scale bar, remove level annotations for taxonomic range without ancestral genes.
- For clarity purposes, genes that don't duplicate or get lost between two taxon are now denoted as 'retained' instead of 'identical'.

## 1.0.8 (2018-06-01)

### Fixes

- fix secure duplication handling fix.

## 1.0.6

### Fixes

- secure duplication handling.

## 1.0.5 (2018-05-15)

### Fixes

- Fix single HOG orthoXMLformating for iHam.

## 1.0.4 (2018-05-15)

### Fixes

- iHam compatible for p2 and p3.

## 1.0.2 (2018-05-15)

### Fixes

- UnitTesting module compatible for p2 and p3.

## 1.0.1

### Fixes

- OrthoXML parser raise useless 'ValueError: Minimum 2 genomes are required, only 1 provided.' for highly duplicated HOGs.

## 1.0.0 (2018-05-11) - Official release

