# From two points to a memory threshold

The first eleven milestones build a common language for source statistics, quantum decisions and a cut in time. The remaining nineteen follow the optical reduction, gate design and converse through the finite guarantee and a separate test with one flagged erasure. Each phase ends with a synthesis. Detailed estimates live in the linked proofs. Section numbers refer to [Watrous](WATROUS_BRIDGE.md).

## Background and preliminaries

### M01 · Where is the light?

Define the intensity centroid from the two source probabilities. The geometric midpoint moves away from it when the brighter source changes sides.

Starting point. See Watrous §2.1.1 and [experiment](../science/experiment.md).

### M02 · Which width is being measured?

Separate the Gaussian response variance from the variance of the random source location. Their sum is all a width measurement returns.

Builds on M01. See Watrous §1.2.2 and [experiment](../science/experiment.md).

### M03 · What does a spatial ket describe?

Read Hermite–Gaussian index as a mode label within a single photon. Overlaps follow from a power series in the two displacements.

Builds on M02. See Watrous §1.1.1 and [experiment](../science/experiment.md).

### M04 · Why use density matrices?

Mix projectors with brightness weights. Coherently adding the two source amplitudes would introduce an interference term absent from this experiment.

Builds on M01, M03. See Watrous §2.1.2 and [experiment](../science/experiment.md).

### M05 · When is a nuisance shared?

Form conditional tensor powers before averaging over a persistent sign. One-photon marginals leave cross-photon correlations unspecified.

Builds on M04. See Watrous §2.1.1–2 and [experiment](../science/experiment.md).

### M06 · How can two columns purify a mixture?

Represent the source draw in an orthonormal function basis. A rotation of the two auxiliary coordinates changes the columns without changing the photon state.

Builds on M04. See Watrous §2.1.3 and [reduction](../science/reduction.md).

### M07 · How does an approximation affect a decision?

Use trace distance to control any outcome probability and pure-state fidelity to bound tensor errors. This sets a per-copy accuracy requirement.

Builds on M05, M06. See Watrous §3.2 and [reduction](../science/reduction.md).

### M08 · Which operators form a measurement?

Describe positive effects summing to identity and a Kraus map for each outcome. The retained state affects later choices.

Builds on M04. See Watrous §2.2.2, 2.3.1 and [receiver](../science/receiver.md).

### M09 · What is optimal for a binary label?

Derive the gain over guessing from the positive part of a difference of states. Equality fixes the action on both strict sign spaces.

Builds on M07, M08. See Watrous §3.1.1 and [reduction](../science/reduction.md).

### M10 · Which messages count as memory?

Cut an exposure in two. Distinguish a retained coherent system from an unrestricted classical list of earlier outcomes.

Builds on M05, M08. See Watrous §2.1.1, 2.3 and [converse](../science/converse.md).

### M11 · What comparison would establish a memory threshold?

Combine the prior, a worst-case translation, a shared sign, uniform error bounds and a resource cap into a decision problem. An optimal joint score alone cannot establish the cap.

Builds on M02, M05, M07, M09, M10. See Watrous §3.1.1 and [experiment](../science/experiment.md).

## Narrative and innovation

### M12 · How can a wider pair have identical width?

Compute the moments of the three rows. The bright source moves inward while the dimmer source moves out, keeping variance fixed.

Builds on M11. See Watrous §1.2.2 and [experiment](../science/experiment.md).

### M13 · What remains after matching variance?

Use the quadratic obeyed by both offsets to express separation in terms of variance and signed skew. The unknown sign affects the measurement despite dropping out of the distance.

Builds on M12. See Watrous §1.2.2 and [experiment](../science/experiment.md).

### M14 · Why does direct imaging fail here?

Expand the Gaussian likelihood overlap. The first unmatched term costs six powers of the offset in squared distance, which defeats position counting at this scale.

Builds on M07, M13. See Watrous §3.2 and [interpretation](../science/interpretation.md).

### M15 · Which mode can be removed safely?

Locate the common bright ray, including its second-mode contribution. Dropping that component throughout the record could leave a nonvanishing error.

Builds on M06, M13. See Watrous §2.1.3 and [reduction](../science/reduction.md).

### M16 · How accurate is the rare-mode approximation?

Match purifications through quadratic order by a rotation on the label. The residual cubic error vanishes after the square-root photon factor.

Builds on M07, M15. See Watrous §3.2 and [reduction](../science/reduction.md).

### M17 · Where does a finite signal come from?

Balance a growing number of hits against a shrinking rotation on every hit. Their product overlaps converge to nonzero constants.

Builds on M13, M16. See Watrous §1.2.2 and [reduction](../science/reduction.md).

### M18 · Why may the temporal cut survive a limit?

Represent each half separately by square roots of three-by-three Gram matrices. This maintains the allowed direction of communication.

Builds on M10, M17. See Watrous §1.1.3 and [reduction](../science/reduction.md).

### M19 · What is the benchmark score?

Split the side alternatives into even and odd vectors, diagonalize the even plane and extract the unique positive eigenvalue.

Builds on M09, M18. See Watrous §3.1.1 and [reduction](../science/reduction.md).

### M20 · Can the center be learned cheaply enough?

Allocate pilot photons, then bound the residual displacement from a sample mean. The pilot has to preserve the rare-mode signal.

Builds on M02, M17. See Watrous §1.2.2 and [receiver](../science/receiver.md).

### M21 · How is the hit plane selected?

Project without distinguishing its two modes. The offset identity makes the two possible emissions collinear inside the plane at exact centering.

Builds on M13, M15, M20. See Watrous §2.3.1 and [receiver](../science/receiver.md).

### M22 · When should the receiver stop collecting hits?

Choose a deterministic target below the expected count. Account for shortages and noisy centering on all trials before invoking the pure test.

Builds on M07, M20, M21. See Watrous §3.2 and [receiver](../science/receiver.md).

### M23 · Which information must the gate preserve?

Use the positive versus negative subspaces of the ideal hit test. Only their cross inner products must stay zero in each branch. Explain why an overlap on one record cannot be repaired by an improvement on another. The same equality will constrain the [record left after loss](../science/flagged-erasure.md).

Builds on M09, M19, M22. See Watrous §3.1.1 and [receiver](../science/receiver.md).

### M24 · How can a qubit carry this decision?

Compress the three conditional columns into two dimensions per outcome using a trace-free perturbation. A fourth direction completes the physical gate.

Builds on M08, M23. See Watrous §2.2.2 and [receiver](../science/receiver.md).

### M25 · How is feedback computed online?

Contract the untouched suffix by scalar overlaps. Update all three columns at one common scale to retain the likelihoods.

Builds on M17, M24. See Watrous §2.3.2 and [receiver](../science/receiver.md).

### M26 · What would a lossless classical cut require?

Refine the first measurement and impose equality in the Helstrom bound on every surviving branch. Derive the conditional Gram constraints.

Builds on M10, M18, M23. See Watrous §2.3, 3.1.1 and [converse](../science/converse.md).

### M27 · Why do compatible branches fail collectively?

Compare the variance required by odd-sensitive outcomes to the variance budget forced by completeness. Compactness turns nonattainment into a gap.

Builds on M26. See Watrous §1.2.1, 2.3 and [converse](../science/converse.md).

### M28 · How large is the guaranteed gap?

Bound the second observer’s gain by a quadratic paid for by the first observer’s measurement moments. Verify its sign on a continuum using exact coefficients. Then use M23 and M26 to impose ideal survival. In the [fallback certificate](../science/fallback-certificate.md), identify the moments fixed by completeness and check why the contact effects attain the bound.

Builds on M19, M27. See Watrous §1.1.3 and [certificate](../science/certificate.md).

### M29 · Which costs survive at finite count?

Charge the pilot, shortages, state replacement and Gram errors separately. Read the sufficient count as a conservative guarantee and identify the open crossover.

Builds on M16, M22, M25, M28. See Watrous §3.2 and [finite](../science/finite.md).

### M30 · What makes the qubit necessary?

Contrast fixed, revealed and redrawn orientation at the same width. Combine the gate, converse and finite bounds to state exactly which imaging decision needs coherent storage.

Now allow joint access within each half and [one erasure between halves](../science/flagged-erasure.md). Use M18, M23 and M28 to compare the four records with both endpoint strategies at 90% survival. Explain why a small rotation can improve the total even arbitrarily close to full survival. Which symmetry of the [uniformly oriented comparison](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout/blob/5293cd2f4f1e76121cae36c11fc9367bccd06ac4/science/telescope.md) is missing here?

Builds on M14, M25, M27, M28, M29. See Watrous §3.1–2 and [interpretation](../science/interpretation.md).
