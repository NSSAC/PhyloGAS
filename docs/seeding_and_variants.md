# Seed Acquisition, Chain Pairing, and Variant Attribution

PhyloGAS separates **how founder genomes are placed onto transmission chains** from **how chains are labelled for prevalence benchmarking**, while allowing one to drive the other cleanly so sequence genotypes and ground-truth labels never drift apart.

---

## 1. Two Complementary Seeding Routes

When supplying founder sequences to `phylogas paint`, outbreaks generally fall into one of two regimes. Both routes are configured under `seeds:` (and `genetic_painter:`), and each is optional depending on the pathogen and dataset:

### Route A — Multi-Variant / Co-Circulating Sublineage Waves
*Typical use case: SARS-CoV-2 waves with competing Pango sublineages (e.g., Delta `AY.44`, `AY.103`, `B.1.617.2`), or multi-clade seasonal outbreaks driven by an importation schedule.*

In a multi-lineage wave, surveillance benchmarks score how accurately a sampling strategy recovers **co-circulating sublineage proportions over time** (`stride_variant_prevalence_error`, `AUC_truth_rankings.csv`). Two properties matter most:
1. Transmission chains that take off in the simulation should receive founder sequences in proportion to the importation schedule's `(tick, variant, sample_count)` profile.
2. Each chain's `variant_benchmark` truth label should match the actual genotype painted onto that chain's root.

PhyloGAS supports this through **bipartite seed-to-chain matching** paired with **`benchmark.variant_source: "seed"`**:
- **With UCSC ClusterTracker (`seeds.mode: "clustertracker"`):** `prep-seeds` fetches real imported founder genomes and writes `<prefix>_seed_manifest.csv` (`strain, sublineage, sample_count, tick, ...`). Setting `genetic_painter.seed_pairing: "bipartite"` matches ABM root chains `(first_tick, chain_size)` against manifest seeds `(tick, sample_count)` via linear sum assignment and emits `<output_prefix>.seed_assignments.csv`.
- **With pathogen-agnostic local FASTAs (`seeds.mode: "local_fasta"`):** Setting `seeds.variant_schedule` (and `seeds.donor_lineages` or per-lineage donor pools) bipartite-matches ABM root chains to the schedule up front and draws a donor sequence carrying that matched lineage for each chain.
- **Concordant ground-truth labels (`benchmark.variant_source: "seed"`):** `phylogas assign-variants` reads `<output_prefix>.seed_assignments.csv` directly so every transmission component inherits the exact sublineage of the sequence that founded it—eliminating any mismatch between painted sequences and prevalence truth labels.

> **Note on avoiding double-bipartite matching:** You do *not* need bipartite matching turned on in both `paint` (`seed_pairing: "bipartite"` / `seeds.variant_schedule`) and `assign-variants` (`benchmark.variant_source: "schedule"`, `variant_mode: "bipartite"`). Running independent bipartite passes at both stages can assign slightly different labels on near-tied chains unless they read the exact same schedule. When seeds are already paired by schedule, set `benchmark.variant_source: "seed"` (or keep `variant_source: "schedule"` only when deliberately overlaying an alternative counterfactual schedule onto already-painted genomes). `phylogas validate-config` prints a `[note]` reminder if both are active simultaneously.

---

### Route B — Single-Clade / Zoonotic Reservoir Spillovers (`donor_date_mode: "sliding"`)
*Typical use case: H5N1 cattle-outbreak simulations (`genoflu: B3.13`) in ESCAPE, or any outbreak seeded repeatedly from an evolving reservoir where all donor genomes share a single clade label across multiple years.*

When 100% of candidate donor sequences share one clade designation (e.g., `B3.13` across `2024–2025`, stratified only by introduction mechanism such as `spill` vs. `conf`), lineage-based bipartite matching does not constrain standing genetic diversity. Drawing uniformly across a 2-year alignment to seed a 5–6 month epidemic injects multi-year evolutionary divergence (`9..80` SNPs from root) onto contemporaneous simulated introductions, inflating `mu_between_chains` and distorting root-to-tip molecular clock inference.

At the same time, trimming the **training** alignment (`genetic_painter.align_fasta`) to a narrow date window would throw away valuable site-specific mutational signal needed by `phylogas train`.

PhyloGAS resolves both concerns by keeping the **full multi-year alignment** in `genetic_painter.align_fasta` while applying **sliding donor collection-date filtering** (`seeds.donor_date_mode: "sliding"`) + **shuffled least-used sampling** (`seeds.sampling: "shuffle"`) strictly to the founder seed pools:

1. **Start-date-only configuration (`donor_date_min` or `"auto"`):**
   - You only need to specify a reservoir start date (`donor_date_min: "2024-03-01"`, or `"auto"`). `donor_date_max` is optional and can be left empty (`""`).
   - Each ABM root introduction at `tick` targets reservoir date:
     $$\text{target\_date} = \text{donor\_date\_min} + (\text{tick} - \text{start\_tick})\text{ days}$$
     advancing automatically across the exact span of the simulation (`num_ticks`).
   - When `donor_date_min` is `"auto"` (or omitted in `sliding` mode), PhyloGAS uses `genetic_painter.start_date` if the ABM calendar overlaps the donor metadata dates, or anchors at the **5th percentile** of donor collection dates when the ABM uses a synthetic/future calendar (e.g. ESCAPE `2027-*`).

2. **How `sampling: "shuffle"` handles dense bursts without crossing seasonal gaps:**
   If a simulation produces a sudden burst of introductions (e.g., `63` simultaneous conference introductions on a single tick) that outpaces the number of real sequences collected inside `±donor_window_days`, PhyloGAS tracks per-donor `used_count` across the run and steps through three tiers:
   - **Tier 1 — Primary window (`±donor_window_days`, default `±21` days):** Draws uniformly among **unused** (`used_count == 0`) donors inside `±21d`. Tracking `used_count` across ticks also prevents introductions on adjacent ticks (whose `±21d` windows overlap) from colliding when unused contemporaneous genomes are available.
   - **Tier 2 — On-demand bounded shoulder (`±donor_max_window_days`, default `2 × donor_window_days = ±42` days):** *Only* when `±21d` has zero unused donors left, draws unused donors from the immediate `21–42d` shoulder. Because this outer radius is **hard-capped**, a burst never sets off a borrowing cascade across a multi-month seasonal surveillance lull.
   - **Tier 3 — Contemporaneous wrap-around:** Once every donor within `±42d` has been used once, starts a second shuffled pass (`used_count == 1 -> 2`) inside the core `±21d` window—preferring a contemporaneous basal polytomy (`0` clock error) over leaping months across a seasonal gap. Only if `0` dated donors exist anywhere within `±42d` does it fall back to the nearest-dated donors and emit an explicit `[warn]` with the gap in days.

---

### How the Two Routes Compose

Donor date filtering (`donor_date_mode: "off"` by default) and lineage/schedule pool selection are **orthogonal** and compose in two steps inside `phylogas prep-seeds` (`src/phylogas/seqprep/local_seeds.py`):
1. **Pool selection:** Select the candidate donor pool for the introduction—by schedule-matched lineage (`seeds.variant_schedule` + `seeds.donor_lineages`), by ABM `root_source` (`seeds.source_fasta_by_root_source`, e.g., `spill` vs. `conf`), or from `seeds.source_fasta`.
2. **Temporal slicing & draw:** If `donor_date_mode` is `"off"`, draw directly from that pool; if `donor_date_mode` is `"sliding"` or `"window"`, slice *within* that chosen pool by donor collection date and draw via `seeds.sampling` (`"shuffle"` | `"cycle"` | `"random"`).

---

## 2. Quick-Reference Decision Matrix

| Scenario | `seeds.mode` | Pairing / Pool Strategy | `seeds.donor_date_mode` | `benchmark.variant_source` |
| :--- | :--- | :--- | :--- | :--- |
| **SARS-CoV-2 state wave** (UCSC ClusterTracker) | `"clustertracker"` | `genetic_painter.seed_pairing: "bipartite"` (or `"day"`) | `"off"` *(implicit via cluster dates)* | `"seed"` *(exact sequence-to-label concordance)* or `"schedule"` |
| **Non-SC2 multi-lineage wave** (custom importation schedule + local FASTA) | `"local_fasta"` | `seeds.variant_schedule` + `seeds.donor_lineages` | `"off"` *(or `"sliding"` within each lineage)* | `"seed"` |
| **Single-clade reservoir / spillover** (e.g., ESCAPE H5N1 `B3.13` `spill` vs. `conf`) | `"local_fasta"` | `seeds.source_fasta_by_root_source` (`spill`, `conf`) | `"sliding"` + `sampling: "shuffle"` | `"simulation"` *(scores `spill` vs. `conf`)* |

---

## 3. Worked YAML Examples

### Example A: Single-Clade Zoonotic Reservoir (ESCAPE H5N1, `configs/va_escape.yaml`)

First, reconstruct the full aligned training MSA, root reference, host-stratified donor FASTAs, and `<prefix>_donor_metadata.tsv` from a Nextstrain Auspice v2 JSON:

```bash
phylogas extract-auspice-msa \
  --auspice-json avian-flu_h5n1-cattle-outbreak_genome.json.gz \
  --outdir data/h5n1_concat \
  --prefix h5n1_concat
```

Then configure `seeds:`, `genetic_painter:`, and `benchmark:`:

```yaml
seeds:
  mode: "local_fasta"
  source_fasta: "{data_dir}/h5n1_concat/h5n1_concat_all_donors.fasta"
  source_fasta_by_root_source:
    spill: "{data_dir}/h5n1_concat/h5n1_concat_zoonotic_spill_donors.fasta"
    conf: "{data_dir}/h5n1_concat/h5n1_concat_human_mammal_conf_donors.fasta"
  donor_metadata: "{data_dir}/h5n1_concat/h5n1_concat_donor_metadata.tsv"
  donor_date_mode: "sliding"
  donor_date_min: "2024-03-01"   # only start date (or "auto") required
  donor_date_max: ""             # optional ceiling
  donor_window_days: 21
  donor_max_window_days: 42
  sampling: "shuffle"

genetic_painter:
  # Full 2024-2025 MSA retained for site-entropy training
  align_fasta: "{data_dir}/h5n1_concat/h5n1_concat_training_msa.fasta.xz"
  seed_fasta: "{results_dir}/00_seeds/{project_name}_seed_sequences.fasta"
  reference_fasta: "{data_dir}/h5n1_concat/h5n1_concat_reference.fasta"

benchmark:
  variant_source: "simulation"   # `spill` vs `conf` from <log>.chains.csv
```

### Example B: Multi-Lineage Schedule Matching with Sequence-Driven Truth Labels

```yaml
seeds:
  mode: "local_fasta"
  source_fasta: "{data_dir}/pathogen/donor_genomes.fasta"
  donor_lineages: "{data_dir}/pathogen/donor_lineages.tsv"          # strain, sublineage
  variant_schedule: "{data_dir}/pathogen/importation_schedule.csv"  # tick,date,variant,clusters,sample_count
  donor_date_mode: "off"
  sampling: "shuffle"

genetic_painter:
  seed_fasta: "{results_dir}/00_seeds/{project_name}_seed_sequences.fasta"
  seed_pairing: "positional"   # prep-seeds already paired 1:1 in exact root-introduction order

benchmark:
  variant_source: "seed"       # derives variant_benchmark directly from <output_prefix>.seed_assignments.csv
```
