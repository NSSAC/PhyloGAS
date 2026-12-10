# Simulation platforms

PhyloGAS was written against EpiHiper. This page is how another simulator gets
in, what it has to supply, and what it costs when it supplies less.

---

## The contract

Exactly two stages read the ABM's output: the genetic painter
(`phylogas paint`) and TwinSampler (`rule simulate_linelist`). Both read the
same thing, a long CSV of state transitions:

```
tick,pid,exit_state,contact_pid
39,361337089,E2_o,-1
41,362222380,E2_a,361337089
```

| column | meaning |
|---|---|
| `tick` | integer simulation day |
| `pid` | the person, in the synthetic population's id space |
| `exit_state` | `{prefix}{variant}_{age code}` — the state entered |
| `contact_pid` | the infector on an exposure row, `-1` for an introduction |

Everything after the line list — sampling, tree building, every benchmark —
never sees the ABM. So a new platform needs one adapter and nothing else: no
change to the painter, to TwinSampler or to BeyondBaseline.

`abm.type` picks the adapter. `epihiper` means the simulation's output already
*is* the log. Anything else is ingested first, by `phylogas ingest-abm`
(`rule ingest_abm`), into `abm.transmission_log`.

### What `exit_state` has to encode

Two facts, which TwinSampler destructures again:

* **Severity**, from the prefix, because ascertainment probability is keyed on
  it (`data/ascertainment_parameters.yaml`). `A`/`P` → asymptomatic, `I` →
  mild, `H`/`hM`/`D`/`dM`/`Vent` → severe. A prefix outside that set has no
  severity and is never ascertained.
* **Age band**, from the suffix: `p` 0–4, `s` 5–17, `a` 18–49, `o` 50–64,
  `g` 65+. An unknown code is an error, not a default — silently treating `g`
  as adult once swapped the two largest multipliers in the model.

The variant digit between them exists because EpiHiper's runs carried two
waves in one output. A single-pathogen simulation has nothing to put there,
but `genetic_painter.painted_prefix`, `ascertainment.prefix_override` and
TwinSampler's `--target_variant` all key on it, so adapters synthesise `2` by
default (`escape.variant_token`) and every one of those settings keeps working
untouched.

---

## ESCAPE

ESCAPE writes one run per directory. Only `tree.parquet` is read; the rest is
aggregates, or the raw source it was distilled from.

```yaml
abm:
  type: "escape"
  config: ""            # not read: ESCAPE dates its own output
  seed_schedule: ""     # not read: it has no importation schedule
  transmission_log: ""  # derived; default is results/<project>/00_abm/...

escape:
  run_dir: "/.../VA/ens-v2/sw2c87acecaf-status_quo-r12"
  sim_detections: "ignore"
  variant_token: 2
```

`configs/va_escape.yaml` is a worked example. It is a copy of `configs/va.yaml`
with only the platform-forced differences, so `diff` between them is exactly
the cost of changing simulator.

```bash
phylogas ingest-abm --config configs/va_escape.yaml   # or just `phylogas run`
```

### Why it is translated rather than read directly

ESCAPE's output is the *more* distilled of the two. EpiHiper emits an event
log that the painter and TwinSampler each reduce to a tree independently;
ESCAPE hands over the reduction — one row per infection, with the infector,
the chain root, the generation and the clinical course as columns. Expanding
it back to the long form looks backwards, and is: it is a deliberate trade for
leaving three packages untouched, two of which are installed separately and
pinned by version. It is also cheap here — one run is ~265k infections and
~760k transition rows, against ~91M rows for an EpiHiper state.

The longer-term shape is a canonical infection table that both platforms adapt
*into*, with ESCAPE already in it. That is a bigger change than this one.

### What lines up for free

Verified on `VA/ens-v2/sw2c87acecaf-status_quo-r12`:

* **The same synthetic population.** `pid = node + 361190001`, and that base is
  the first pid in `va_2_4_0_demographics.csv`. All 265,084 rows join to it,
  and `age` agrees exactly. So `population.*`, TwinSampler's `--people` and
  `--households`, and the painter's `--add_metadata` all work unchanged — and
  **county reaches TwinSampler the usual way**, from that join, not from the
  tree.
* **The calendar.** `date_infected − tick_infected` is one constant date
  (2026-12-06 for this run), so tick 0 is recovered from the run itself.
  Nothing has to be copied into the config, so nothing can drift from the
  simulation's own calendar — the failure `resolve_calendar` exists to prevent.
* **`start_tick: "auto"`** resolves to the first tick carrying an infection
  (39) instead of to an importation schedule.
* **The tree is closed.** `node` and `pid` are unique, `infector_node` has no
  dangling references, and `generation == 0` is exactly the introductions.
  ESCAPE models no reinfection, so `pid` alone would identify an infection;
  `alias_pid` stays `{pid}.{tick}` regardless, and remains unique.

### What is deliberately dropped

**ESCAPE's `region` / `region_id`.** These are its five VDH health regions.
Nextstrain also has a `region`, which has to stay `North America` for ncov to
place the sequences, so letting ESCAPE's through would overwrite a field the
tree build depends on — silently, and only visible as a wrong tree. County is
unaffected.

### Two things ESCAPE knows that EpiHiper cannot say

Neither fits in the four columns, so both are written beside the log as
sidecars. Both are written always; whether anything *uses* them is configured
separately.

| sidecar | contents | used by |
|---|---|---|
| `<log>.chains.csv` | `alias_pid`, `root_pid`, `root_source`, `generation` | `benchmark.variant_source: simulation` |
| `<log>.sim_detections.csv` | `alias_pid`, `tick_identified` | comparison against TwinSampler's lens |

#### ESCAPE's own case detection

ESCAPE models detection itself, from its `p_detect_*` parameters
(`tick_identified`: 43,670 of 265,084 infections in this run, 16.5%).
TwinSampler is this pipeline's ascertainment model, so **ESCAPE's detections
are left out of the log by default** — including them stacks two lenses and
makes the line list incomparable with an EpiHiper run's, which is the whole
point of running both.

`escape.sim_detections: emit` writes them in as `Q<token>` states. Note that
TwinSampler only ascertains states named in `ascertainment.prefix_override`,
so taking this further also means adding `Q2` there. ESCAPE's `p_detect_*`
values are calibrated against its own targets, so a line list built that way
answers a different question — it is ESCAPE's surveillance system, not a
configurable one.

#### Chain labels

`benchmark.variant_source` chooses what a transmission chain's benchmark label
means (see **[`docs/seeding_and_variants.md`](seeding_and_variants.md)** for how
this pairs with founder sequence selection):

* `seed` — take the sublineage / clade label directly from the founder genome
  that `phylogas paint` placed onto that chain
  (`<output_prefix>.seed_assignments.csv`), guaranteeing exact concordance
  between painted genotypes and `variant_benchmark` truth labels.
* `schedule` (default) — match each component against a real importation
  schedule (`tick,date,variant,clusters,sample_count`). The truth is **external
  to the simulation**, which is what makes prevalence recovery a benchmark (and
  allows overlaying counterfactual schedules without re-painting).
* `simulation` — take the label from `root_source` (`spill` | `conf`) instead.

`simulation` is the weaker benchmark, because the truth then comes from the
thing being scored, and **not every ESCAPE model emits `root_source` at all**,
so a config relying on it is less portable. Prefer it only when the question
really is "can surveillance recover the mix of introduction types this run
produced". Components are labelled by majority vote over their members, and a
component spanning more than one value is reported rather than resolved
quietly.

---

## Adapting to a different disease model

**Not every simulation emits the same clinical columns**, and this is the main
thing to get right when pointing PhyloGAS at a new disease. The ESCAPE adapter
maps columns to states like this:

| ESCAPE column | state | severity | if absent |
|---|---|---|---|
| `tick_asymptomatic` | `A<token>` | asymptomatic | those infections are never ascertained as asymptomatic |
| `tick_onset` | `I<token>` | mild | **the mild tier disappears** — the bulk of ascertainment |
| `tick_hospitalized` | `hM<token>` | severe | no severe tier; ascertainment loses its near-certain cases |
| `tick_died` | `dM<token>` | severe | deaths are not separately ascertainable |
| `tick_recovered` | `R<token>` | — | nothing: filtered out anyway |
| `tick_identified` | `Q<token>` | — | nothing: excluded by default |

A missing column is **skipped with a note, not an error**, because a disease
model without hospitalisation is legitimate. But the consequence is real and
silent downstream: ascertainment can only see the tiers the log contains, so a
model emitting only `tick_onset` produces a line list drawn entirely from the
`mild` probability (0.30), with no severe cases to anchor the high end. Read
the `states emitted` / `not present` banner that `ingest-abm` prints — it is
the only place this is visible.

If a model's states do not map onto asymptomatic / mild / severe at all, the
honest fix is a disease-specific severity mapping, not a forced fit: adjust
`CLINICAL_STATES` in `src/phylogas/abm/escape.py` and the probabilities in
`data/ascertainment_parameters.yaml` together, since the prefixes there are
only meaningful as a pair.

Two further assumptions worth checking for a new disease:

* **Age bands.** The five codes above come from the SARS-CoV-2 disease model.
  A model whose risk structure breaks at different ages needs both `AGE_CODES`
  (in the adapter) and the `age` modifiers in the ascertainment parameters
  changed together.
* **The sequence side is separate.** Nothing on this page concerns genomes. A
  new pathogen needs its own entropy map, seed sequences and reference, and
  the introduction count differs sharply — 124–145 ESCAPE introductions against
  3,308 for VA Delta. For pathogen-agnostic local FASTA seeding, Auspice v2 MSA
  extraction (`phylogas extract-auspice-msa`), and choosing between bipartite
  variant matching vs. sliding reservoir date filtering
  (`seeds.donor_date_mode: "sliding"`), see
  **[`docs/seeding_and_variants.md`](seeding_and_variants.md)**.

---

## Adding a platform

1. Write `src/phylogas/abm/<name>.py` exposing what `escape.py` exposes:
   `ingest`, `ingest_from_config`, `tick_zero`, `first_tick`, and
   `sidecar_paths` if it has extra truth to carry.
2. Add the name to `PLATFORMS` and `_adapter()` in
   `src/phylogas/abm/__init__.py`.
3. Document its config block in `config.template.yaml`.

The Snakefile and the CLI both resolve the log through `phylogas.abm`, so
neither needs touching — and neither can disagree with the other about which
file the pipeline reads.
