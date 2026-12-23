# From a binary quantum test to an imaging receiver

Use John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf), the author-hosted 2018 pre-publication draft. Section numbers and printed pages below follow that copy. This is the one background text for the [30 milestones](MILESTONES.md). It teaches how to calculate a decision limit and recognize equality, the two tools used on both sides of the memory theorem.

## Read selectively

| In Watrous | Bring to this project | Try here |
| --- | --- | --- |
| Sections 1.1.3 and 1.2.2, pp. 24 and 47 onward | Singular values, norms and random variables | [Separate scene width from response width](../science/experiment.md) |
| Section 2.1, especially 2.1.3, p. 67 | Mixtures, reductions and purifications | [Rotate the two auxiliary columns](../science/reduction.md#a-comparison-that-survives-tensor-powers) |
| Sections 2.2.2 and 2.3, pp. 77 and 100 onward | Kraus operators and positive measurement effects | [Follow one measurement branch](../science/receiver.md#a-binary-instrument-for-each-nonfinal-hit) |
| Section 3.1.1, Theorem 3.4, p. 128 | Binary discrimination and equality | [Recover the even and odd sectors](../science/reduction.md#the-collective-decision) |
| Section 3.2, especially Theorem 3.33, p. 161 | Fidelity and trace distance | [Convert a hit error to an all-trial bound](../science/finite.md) |

## Translate the notation

Watrous describes a register by a Hilbert space. Our register is one detected photon's transverse spatial mode. The Gaussian has infinitely many mode coefficients, but each finite collection of candidate kets has a finite-dimensional span. At a fixed centroid the three conditional products after filtering fit in three dimensions, no matter how many photons were measured. A change of basis in one half need not send anything to the other half.

The equal-prior difference in Theorem 3.4 includes the factor one half. We use an unweighted difference $`\Delta`$. Because its trace is zero, the sum of its positive eigenvalues is half the trace norm. The success probability is

```math
P=\tfrac12+\tfrac14\|\Delta\|_1.
```

A quick normalization check is to use orthogonal hypotheses. Their difference has trace norm two, so this expression gives one. For an identical pair it gives one half.

Watrous uses root fidelity. With a pure target the squared fidelity is its projector probability. This is why the hit argument multiplies projector probabilities over copies before taking a square root to bound trace distance.

## Work through the missing inference

Imagine that the first observer writes a classical record and discards every quantum system. An optimal effect must accept a positive eigenvector of the difference with certainty and reject every negative eigenvector. If any message leaves nonorthogonal versions of those vectors, no later measurement can do both things perfectly. This gives a separate condition for each message.

Now try to reverse that argument. Finding one message that preserves the required orthogonality says nothing about the other messages. The [classical converse](../science/converse.md#the-obstruction-is-completeness) adds their squared amplitudes and obtains a contradiction. With a qubit available the [gate construction](../science/receiver.md) instead makes both outcomes valid, and the gate's four orthonormal rows ensure completeness.

For a concrete check, inspect the first two rows of the gate. Squaring and adding them on the three-dimensional signal frame gives eigenvalues $`1,a,0`$. The other pair supplies $`0,1-a,1`$. Their sum is identity, and the surviving two amplitudes explain exactly where the qubit goes. The optical filter, the temporal cut and this constructive use of equality are the project-specific steps.

## What does a record say after erasure?

Use Watrous §§2.2–2.3 and Theorem 3.4 again for the [four records](../science/flagged-erasure.md). On record 23 the two retained amplitudes are approximately $`(0.300547,0)`$ for $`z`$ and $`(0.377389,\pm0.454758)`$ for $`p,m`$. The squared lengths give likelihoods 0.090329 and 0.349228 for the two hypotheses. Multiply by the priors before applying the binary test to the second input.

With the qubit, this record contributes about 0.028609 above always guessing wide. After erasure it contributes 0.009163. Measuring the two rows separately gives the receiver an extra classical label and removes their coherence even when the qubit survives. Check that this different measurement scores 0.862522 overall.

To preserve the ideal survival score, enforce the two sign orthogonalities on each record. They limit the likelihoods left on loss. The [affine bound](../science/fallback-certificate.md) adds these constraints over an entire measurement and gives four effects attaining the best fallback. Those effects differ from the four records in the numerical exercise.

Continue to [the implementation and its tests](../verification/README.md) or [the three orientation models](../science/interpretation.md).
