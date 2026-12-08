# H5N1 Pathogen Recipe Directory (`cfg/nextstrain/h5n1/`)

This folder is the multi-file landing zone for Avian Influenza A (H5N1) Stage 04 phylodynamic builds.

## Two Supported Modes

1. **Out-of-the-box standalone Augur (`backend: generic_augur`, default):**
   - Works for either a single segment (e.g. HA ~1,700 nt) or a concatenated 8-segment genome (~13,600 nt) painted by `phylogas paint`.
   - Automatically synthesizes `references_sequences.fasta`, `references_metadata.tsv`, and `reference_id.txt` from `genetic_painter.reference_fasta` and `genetic_painter.reference_location` unless you drop custom `references_sequences.fasta` + `references_metadata.tsv` files into this folder.

2. **Prepared `nextstrain/avian-flu` workflow bundle (`backend: workflow_repo`):**
   - Land any multi-file pathogen assets (`base.yaml`, `auspice_config.json`, `clades.tsv`, `reference.gb`, `colors.tsv`, optional multi-strain `references_sequences.fasta` + `references_metadata.tsv`) either here or in a separate project directory pointed to by `nextstrain.recipe_dir`.
   - Set `nextstrain.backend: "workflow_repo"` in your project `config.yaml` (or in `recipe.yaml`). Every file in the recipe directory (except `recipe.yaml`, `base.yaml`, and `README.md`) is automatically staged into `<nextstrain.dir>/<stage_subdir>/_shared/` and referenced via `data/phylogas/_shared/<filename>`.
