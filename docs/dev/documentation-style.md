# Documentation style

Write for someone who wants to run a predictor or interpret its output. Start
with the task, show the smallest complete example, and explain what the result
means. Put exhaustive option lists, model metadata, and internal mechanics in
Reference or Advanced pages rather than front-page guides.

## Site organization

Keep top-level navigation focused on using mhctools:

- **Home**: brief library overview, quickstart, and task map.
- **Getting started**: installation, first prediction, model selection,
  downloads, and troubleshooting.
- **Guides**: practical predictor guides and core workflows (results, recipes,
  CLI, alleles).
- **Advanced**: specialized APIs (peptidase cleavage, vaccine/exposure
  modeling), isolated backend setups, benchmarks, one-off sanity checks or
  experiments, technical reports, and literature reviews.
- **Reference**: API reference, predictor matrix, kinds/units, environment
  variables, licensing, known limits, and migration notes.
- **Development**: testing, style guide, and maintainer notes.

Do not place one-off experiments, single-protein sanity checks, or PR changelog
notes in `README.md`, **Getting started**, or **Guides**. Put them under
**Advanced** (or the living Technical Report) and link to them only where
directly relevant.

## Prose and formatting

- Lead each page and section with how to use the tool. Move version history,
  edge cases, and internal validation details below the usage example or into
  Reference.
- Keep paragraphs short (3-5 lines) and use bullet lists or concise tables
  instead of run-on prose.
- Avoid promotional phrasing, em-dash filler, and duplicate tables repeated
  across multiple pages.
- Keep scientific qualifications close to the claim they constrain. Preserve
  units, input limits, assay context, and source links, and distinguish
  author-reported metrics from independent validation.
- Use admonitions (`!!! note`, `!!! warning`) sparingly for caveats a reader
  must see before acting, and collapsible blocks (`??? note`) for large raw
  JSON or diagnostic dumps.

## Inline code and links

Use inline code for literal syntax (`predict()`, `alleles=`, `result.affinity`,
`mhctools fetch mhcflurry`, `None`, `"pMHC_affinity"`). Use ordinary text for
model names (MHCflurry, NetMHCpan, Calis), concepts, and units.

Link model names to their guide on first mention in a comparison table or cross-
reference, but **never link a heading to itself** inside its own section (for
example, do not link "NetMHCpan" back to `#netmhcpan` inside `## NetMHCpan`),
and avoid turning entire sentences into solid rows of links.

## Examples

Prefer complete, copyable examples with imports and realistic inputs. Separate
code from explanation rather than turning comments into paragraphs.

## Checks

Before opening a documentation PR, run:

```sh
python scripts/predictor_matrix.py --check
python scripts/check_docs_links.py
mkdocs build --strict
./lint.sh
./test.sh
```

Edit the predictor matrix in
[scripts/predictor_matrix.py](https://github.com/openvax/mhctools/blob/master/scripts/predictor_matrix.py)
and regenerate `docs/predictor-matrix.md`. Preserve existing page URLs and
linked heading anchors whenever practical.
