import sys
from .base import _MutationalModel
import random
import numpy as np
import math

class RateLimitedMutationalModel(_MutationalModel):
    name = 'rate_limited'

    # --- Rate Limiting constants ---
    # Per-site, per-replication-cycle polymerase substitution rate.
    # 3.40e-6 reflects ExoN-proofread coronavirus replication (SARS-CoV-2);
    # override via `genetic_painter.mutation_rate_per_cycle` for non-proofreading
    # RNA viruses (e.g. Influenza A RdRp ~2e-5 to 1e-4) or dsDNA viruses (~1e-7).
    mutation_rate_per_cycle = 3.40e-6
    # Peak within-host virion count. The class default is the original
    # placeholder; pass peak_viral_load to override it from config.
    #
    # This parameter sets the emergent clock rate. The early-growth target is
    # rt_early_population_threshold * peak_viral_load, and the number of
    # replication cycles to reach it is ceil(log_burst(target / initial)),
    # with burst drawn U{10,1000} per transmission. Averaged over that draw,
    # with initial=10 and the 1% threshold:
    #
    #   peak    E[cycles]   lambda    emergent subs/genome/yr
    #   1e6        2.02      0.206      ~10   (measured in the delta-wave twins)
    #   1e9        3.12      0.317      ~15
    #   1e11       3.60      0.366      ~18
    #   1e12       4.26      0.433      ~21
    #
    # Real SARS-CoV-2 is ~24 (8e-4/site/yr x 29903). Note the ceiling and the
    # burst-size distribution: evaluating the cycle count at a single "typical"
    # burst size overestimates E[cycles] substantially, and ignoring the 1%
    # threshold overestimates it by two more orders of magnitude of target.
    peak_viral_load = 1e6
    # Fraction of peak viral load to define "early" phase, for calculating replication cycles
    rt_early_population_threshold = 0.01 
    # Probability a mutation occurring in "early" phase (defined by cycles) becomes major
    rt_early_mutation_probability = 1.0
    # Min/max burst size for sampling
    # Burst size: virions produced per infected cell per replication cycle.
    #
    # "uniform" is the historical draw, random.randint(min, max). It is kept as
    # the default so an unset config reproduces earlier runs bit for bit,
    # including the RNG stream.
    #
    # "exponential" draws from an exponential with mean mean_burst_size,
    # floored at min_burst_size and capped at max_burst_size. Real burst-size
    # distributions are right-skewed; a uniform draw represents them poorly at
    # either end. Note which bound matters: at mean 100 only ~0.004% of draws
    # exceed the 1000 cap, while ~9.5% fall under the floor of 10, so the floor
    # sets the heavy tail of E[cycles], not the cap.
    #
    # E[cycles] is far more sensitive to this than to peak_viral_load, because
    # burst size sits in the BASE of ceil(log_w(target/initial)). With
    # initial=2, peak=1e11 and the 1% threshold:
    #
    #   draw                         E[w]  median   E[cycles]   emergent subs/yr
    #   uniform 10-1000               505     505       4.01        ~20
    #   exponential mean 100          101      70       5.72        ~28
    #   exponential mean 250          245     173       4.83        ~24
    #
    # Real SARS-CoV-2 is ~24. Choosing the mean to land on that number would be
    # fitting a free parameter to the target; 100 is the biologically motivated
    # value and the emergent rate is left to come out where it comes out. The
    # subs/yr column also assumes the measured 0.54 observable/raw saturation
    # fraction holds at higher rates, which it will not -- expect the realised
    # figure to sit below the projection.
    # "lognormal" is the literature-grounded option. Bar-On et al. (eLife
    # 2020, SARS-CoV-2 by the numbers) put coronavirus burst size at ~10^3
    # virions per cell, as an ORDER OF MAGNITUDE -- their underlying figure is
    # 6-7x10^2 PFU/cell measured for MHV, a murine coronavirus, not for
    # SARS-CoV-2 directly. So 10^3 is a point estimate with a 10^2-10^4 band.
    #
    # Two things follow for how this is parameterised:
    #
    #  * median_burst_size = 1000 puts the CITED value at the median, which is
    #    what "~10^3" means. The exponential branch cannot do that: an
    #    exponential with mean 1000 has median 693, so half its draws fall
    #    below the literature estimate and E[cycles] rises accordingly.
    #  * burst_sigma is NOT from the literature. It is a modelling choice,
    #    constrained only by staying inside the order-of-magnitude band:
    #    sigma 0.7 puts ~90% of draws in [320, 3200] and gives E[w] ~1280;
    #    sigma 1.0 gives E[w] ~1600, arguably past the cited central value;
    #    sigma 0.5 is tighter than the stated uncertainty warrants. Report it
    #    as a choice with a range, never as a cited quantity.
    #
    # min/max_burst_size should bracket the cited band rather than sit inside
    # it -- a floor of 10 is an order of magnitude BELOW Bar-On's lower bound
    # and cannot be justified while citing him.
    #
    #   distribution                  E[w]   med    E[cycles]  lambda
    #   uniform 10-1000                505    505     4.01      0.408
    #   exponential mean 100           101     69     5.72      0.582
    #   exponential mean 1000         1007    696     3.69      0.375
    #   lognormal med 1000 s=0.7      1279   1002     3.37      0.343
    #
    # lambda is substitutions placed per transmission, and it is also the
    # per-transmission divergence a benchmark will measure (within-transmission
    # collisions are ~1e-5 at these rates). Real transmission pairs differ by
    # ~0.3 substitutions, so lambda is the term to match for tree-topology
    # realism; the molecular clock is lambda/GI and needs the generation
    # interval too. See docs/abm_contribution.md.
    burst_distribution = "uniform"      # "uniform" | "exponential" | "lognormal"
    mean_burst_size = 100.0             # exponential only
    median_burst_size = 1000.0          # lognormal only (the cited ~10^3)
    burst_sigma = 0.7                   # lognormal only; a choice, not a citation
    min_burst_size = 10
    max_burst_size = 1000

    def __init__(self, initial_viral_load, thresholds, prob_matrix, letters_to_use,
                 peak_viral_load=None, rt_early_population_threshold=None,
                 burst_distribution=None, mean_burst_size=None,
                 min_burst_size=None, max_burst_size=None,
                 median_burst_size=None, burst_sigma=None,
                 mutation_rate_per_cycle=None):
        self.initial_viral_load = initial_viral_load
        # Instance attributes shadow the class defaults when supplied, so an
        # unset config keeps the historical behaviour exactly.
        if mutation_rate_per_cycle is not None:
            mu_c = float(mutation_rate_per_cycle)
            if mu_c <= 0 or not math.isfinite(mu_c):
                raise ValueError(
                    f"mutation_rate_per_cycle must be finite and positive, got {mutation_rate_per_cycle!r}"
                )
            self.mutation_rate_per_cycle = mu_c
        if peak_viral_load is not None:
            self.peak_viral_load = float(peak_viral_load)
        if rt_early_population_threshold is not None:
            self.rt_early_population_threshold = float(rt_early_population_threshold)
        if burst_distribution is not None:
            d = str(burst_distribution).strip().lower()
            if d not in ("uniform", "exponential", "lognormal"):
                raise ValueError(
                    "burst_distribution must be 'uniform', 'exponential' or "
                    f"'lognormal', got {d!r}")
            self.burst_distribution = d
        if mean_burst_size is not None:
            self.mean_burst_size = float(mean_burst_size)
        if median_burst_size is not None:
            self.median_burst_size = float(median_burst_size)
        if burst_sigma is not None:
            self.burst_sigma = float(burst_sigma)
        if min_burst_size is not None:
            self.min_burst_size = int(min_burst_size)
        if max_burst_size is not None:
            self.max_burst_size = int(max_burst_size)
        if self.min_burst_size > self.max_burst_size:
            raise ValueError("min_burst_size exceeds max_burst_size")
        if self.min_burst_size <= 1:
            # calculate_replication_cycles returns 1 for burst <= 1, which
            # silently collapses the cycle count rather than erroring.
            raise ValueError("min_burst_size must be greater than 1")
        if self.burst_distribution == "lognormal":
            if self.median_burst_size <= 1:
                raise ValueError("median_burst_size must be greater than 1")
            if self.burst_sigma <= 0:
                raise ValueError("burst_sigma must be positive")
            # mean_burst_size does not enter the lognormal draw. Say so rather
            # than letting a config that sets both imply it does.
            if mean_burst_size is not None:
                print("  NOTE: mean_burst_size is ignored for "
                      "burst_distribution='lognormal'; the draw is set by "
                      "median_burst_size and burst_sigma.", file=sys.stderr)
            self._log_median = math.log(self.median_burst_size)
        self.thresholds = np.asarray(thresholds, dtype=np.float64)
        self.prob_matrix = prob_matrix
        self.letters_to_use = np.asarray(letters_to_use)
        self.allowed_to_mutate = 0

        N = self.thresholds.shape[0]

        # ---- Precomputed site-selection table -------------------------------
        # The thresholds are fixed for the whole run, so the per-site weights,
        # their normalised CDF and the list of mutable sites can all be built
        # once instead of being rebuilt on every transmission.
        #
        # The previous implementation called
        #     random.choices(population=range(N), weights=site_weights, k=n)
        # which rebuilds a 29,903-entry cumulative-weight list on *every* call
        # (~5.2 ms). Sampling from a precomputed CDF with np.searchsorted is
        # ~3.7 us, a ~1400x speedup on the site-selection step alone.
        site_weights = np.maximum(0.0, 1.0 - (self.thresholds / 100.0))
        total_weight = site_weights.sum()
        if total_weight <= 0:
            print("\nFATAL ERROR: All site weights are zero. No mutations possible.", file=sys.stderr)
            print("This is likely because the threshold file contains all 100s due to a conserved MSA.", file=sys.stderr)
            sys.exit(1)

        self.site_weights = site_weights
        self._site_cdf = np.cumsum(site_weights)
        self._site_cdf /= self._site_cdf[-1]

        # ---- Precomputed substitution table ---------------------------------
        # For each site, the ACGT probabilities are fixed. Precompute them so
        # weighted_change does a couple of array lookups rather than slicing
        # and renormalising the probability matrix per mutated site.
        canonical = np.array(['A', 'C', 'G', 'T'])
        self._canonical = canonical
        self._canonical_bytes = canonical.astype('S1')
        canonical_indices = np.array(
            [np.where(self.letters_to_use == char)[0][0] for char in canonical]
        )
        # acgt_probs[site, base] -> probability of `base` at `site`
        self._acgt_probs = np.ascontiguousarray(
            np.asarray(prob_matrix)[canonical_indices, :].T
        )
        # Map a base character to its canonical column index, via a 256-entry
        # byte lookup table so we can vectorise over the mutated sites.
        self._byte_to_canonical = np.full(256, -1, dtype=np.int8)
        for i, ch in enumerate(canonical):
            self._byte_to_canonical[ord(ch)] = i
            self._byte_to_canonical[ord(ch.lower())] = i

        # Derive this model's Generator from the already-seeded legacy global
        # RNG so that --random_number_seed still makes runs reproducible.
        self._rng = np.random.default_rng(np.random.randint(0, 2**32 - 1))
        # Poisson rate is constant apart from the burst-size-dependent cycle
        # count, so cache the per-cycle term.
        self._lambda_per_cycle = self.mutation_rate_per_cycle * N

    def mutate(self, sequence):
        # --- Rate Limiting Logic ---
        burst_size = self._draw_burst()
        effective_initial_load = self.initial_viral_load

        replication_cycles_for_early_phase = self.calculate_replication_cycles(
            effective_initial_load,
            self.rt_early_population_threshold * self.peak_viral_load,
            burst_size
        )
        replication_cycles_for_early_phase = max(1, replication_cycles_for_early_phase)
        N = len(sequence)
        num_potential_mutations = self._rng.poisson(
            self._lambda_per_cycle * replication_cycles_for_early_phase
        )
        num_potential_mutations = min(num_potential_mutations, N)

        # Fast path: with the default parameters ~82% of transmissions draw
        # zero mutations. Return the parent array by reference so the child
        # shares its memory (see weighted_change for the same optimisation).
        if num_potential_mutations == 0:
            return sequence

        self.allowed_to_mutate += 1

        # --- Weighted Site Selection (precomputed CDF) ---
        # Apply the fixation probability up front: instead of drawing k sites
        # and rejecting each with probability (1 - p), draw a Binomial number
        # of survivors and sample only those. Statistically identical, but
        # avoids the per-candidate Python loop.
        num_fixed = self._rng.binomial(
            num_potential_mutations, self.rt_early_mutation_probability
        )
        if num_fixed == 0:
            return sequence

        picks = np.searchsorted(self._site_cdf, self._rng.random(num_fixed))
        np.clip(picks, 0, N - 1, out=picks)
        change_indices = np.unique(picks)

        return self.weighted_change(sequence, change_indices)

    def burst_summary(self, n=50_000):
        """Report the burst draw and the lambda it implies, before painting.

        lambda -- substitutions placed per transmission -- is what sets both
        the emergent molecular clock (lambda / generation interval) and the
        per-transmission divergence a tree has to work from. Until this was
        printed, the only way to learn it was to finish a full paint and run
        `phylogas benchmark sequence`, which is how a 2.8x change in lambda
        went unnoticed through a complete five-state run.

        E[cycles] is a mean over ceil(log_burst(target/initial)), so it is
        QUANTISED: every burst above target^(1/3) needs 3 cycles, above
        target^(1/4) needs 4, and so on. That makes lambda insensitive to the
        burst distribution over wide ranges and very sensitive at the integer
        boundaries, which is why it is worth reporting rather than estimating
        from the distribution's mean.

        Uses its own fixed Generator, NOT self._rng: drawing from the model's
        stream here would shift every subsequent mutation draw and change the
        painting.
        """
        rng = np.random.default_rng(0)
        if self.burst_distribution == "lognormal":
            w = rng.lognormal(self._log_median, self.burst_sigma, n)
        elif self.burst_distribution == "exponential":
            w = rng.exponential(self.mean_burst_size, n)
        else:
            w = rng.integers(self.min_burst_size, self.max_burst_size + 1, n)
        w = np.clip(w, self.min_burst_size, self.max_burst_size)
        target = self.rt_early_population_threshold * self.peak_viral_load
        cycles = np.array(
            [self.calculate_replication_cycles(self.initial_viral_load, target, b)
             for b in w], dtype=np.float64)
        ec = float(cycles.mean())
        return {
            "distribution": self.burst_distribution,
            "mutation_rate_per_cycle": float(self.mutation_rate_per_cycle),
            "mean_w": float(w.mean()),
            "median_w": float(np.median(w)),
            "expected_cycles": ec,
            "lambda_per_transmission": self._lambda_per_cycle * ec,
        }

    def _draw_burst(self):
        """One burst size for this transmission.

        The uniform branch keeps random.randint so that an unset config draws
        from the same RNG stream as before and reproduces earlier runs; the
        exponential and lognormal branches use this model's own seeded
        Generator.
        """
        if self.burst_distribution == "lognormal":
            w = self._rng.lognormal(self._log_median, self.burst_sigma)
            return int(min(max(w, self.min_burst_size), self.max_burst_size))
        if self.burst_distribution == "exponential":
            w = self._rng.exponential(self.mean_burst_size)
            return int(min(max(w, self.min_burst_size), self.max_burst_size))
        return random.randint(self.min_burst_size, self.max_burst_size)

    def weighted_change(self, sequence_array, change_indices):
        """
        Forces divergence to canonical ACGT bases using the raw probability matrix.

        `change_indices` is an array of site indices to mutate. A boolean mask
        of length N is also accepted for backwards compatibility.
        """
        change_indices = np.asarray(change_indices)
        if change_indices.dtype == bool:
            change_indices = np.where(change_indices)[0]

        if change_indices.size == 0:
            # MEMORY FIX: Return the original array reference! Do not copy.
            # This allows millions of identical infections to share the same RAM.
            return sequence_array

        # Gaps are never mutated. Sites are drawn from the entropy-derived CDF
        # which is independent of the sequence, so filter them here.
        originals = sequence_array[change_indices]
        if sequence_array.dtype.kind == 'S':
            keep = originals != b'-'
            original_codes = self._byte_to_canonical[
                np.frombuffer(originals.tobytes(), dtype=np.uint8)
            ]
        else:
            keep = originals != '-'
            original_codes = self._byte_to_canonical[
                originals.astype('S1').view(np.uint8)
            ]

        if not keep.all():
            change_indices = change_indices[keep]
            original_codes = original_codes[keep]
            if change_indices.size == 0:
                return sequence_array

        # Probabilities of the four canonical bases at each mutated site.
        probs = self._acgt_probs[change_indices].copy()

        # Zero out the current base so a mutation always changes the sequence,
        # then renormalise.
        rows = np.arange(probs.shape[0])
        valid = original_codes >= 0
        probs[rows[valid], original_codes[valid]] = 0.0

        totals = probs.sum(axis=1)
        usable = totals > 0
        if not usable.any():
            return sequence_array

        # Vectorised categorical sampling: one uniform draw per site compared
        # against the row-wise CDF.
        cdf = np.cumsum(probs[usable], axis=1)
        cdf /= cdf[:, -1:]
        draws = self._rng.random((cdf.shape[0], 1))
        choice = (draws > cdf).sum(axis=1)

        # Only allocate a copy once we know a real change is happening.
        output_sequence_array = sequence_array.copy()
        target_indices = change_indices[usable]
        if sequence_array.dtype.kind == 'S':
            output_sequence_array[target_indices] = self._canonical_bytes[choice]
        else:
            output_sequence_array[target_indices] = self._canonical[choice]
        return output_sequence_array

    def calculate_replication_cycles(self, initial_virions, target_early_population, burst_size):
        """Calculates the number of replication cycles to reach target_early_population."""
        if initial_virions <= 0 or target_early_population <= 0 or burst_size <= 1:
            return 1 # Avoid math errors, assume at least 1 cycle if inputs are problematic
        if initial_virions >= target_early_population:
            return 1 # Already at or above target, assume 1 cycle for potential mutations
        
        # Formula: target = initial * (burst_size ^ cycles)
        # cycles = log_burst_size(target / initial)
        try:
            cycles = math.log(target_early_population / initial_virions, burst_size)
            return math.ceil(cycles)
        except ValueError: # e.g. log of zero or negative
            return 1

    def sample_power_law(self, min_frequency, max_frequency, alpha=2.0):
        """Samples a frequency from a power-law distribution P(x) ~ x^-alpha."""
        # Using inverse transform sampling: F(x) = (x^(1-alpha) - min^(1-alpha)) / (max^(1-alpha) - min^(1-alpha))
        # Solve for x: x = [(F(x) * (max^(1-alpha) - min^(1-alpha))) + min^(1-alpha)] ^ (1/(1-alpha))
        # F(x) is u (random number from 0 to 1)
        u = random.random()
        # Handle alpha = 1 case separately if needed, but typical iSNV alpha is ~2
        if alpha == 1.0: # Avoid division by zero if 1-alpha is zero
            # P(x) ~ 1/x. CDF is (ln(x) - ln(min)) / (ln(max) - ln(min))
            # x = exp(u * (ln(max) - ln(min)) + ln(min))
            # x = exp(u*ln(max/min) + ln(min)) = min * (max/min)^u
            return min_frequency * ((max_frequency / min_frequency) ** u)

        # Normal case for alpha != 1
        # Numerator for the exponent term
        term_min = min_frequency**(1.0 - alpha)
        term_max = max_frequency**(1.0 - alpha)
        sampled_value = (u * (term_max - term_min) + term_min)**(1.0 / (1.0 - alpha))
        return max(min_frequency, min(max_frequency, sampled_value)) # Ensure bounds
