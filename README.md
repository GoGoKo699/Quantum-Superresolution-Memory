# Quantum Superresolution Memory

**Can a telescope decide how far apart two sources are if it measures each photon and keeps only a classical record?** In the binary experiment here, the best possible accuracy requires exactly **one qubit between photons**, alongside classical feedback.

Consider two equally bright points, then move them **25% farther apart** and make one four times as bright as the other. Choose their positions to keep the intensity centroid fixed. Both scenes now have the same image width. The brighter end of the wider pair stays fixed during the exposure, but the receiver does not know which end it is.

## What changes with memory

The table gives limiting success probabilities for the [4:1 example](science/experiment.md#a-pair-that-hides-in-the-width). Both spacings shrink as the inverse fourth root of the detected photon count. The point-spread function is a known real Gaussian. The receiver must learn any centering it needs from the same photons.

| Receiver | Probability of deciding correctly |
| --- | ---: |
| Direct position measurements | 50% |
| A simple spatial-mode counter | 83.7674% |
| Any receiver that keeps only classical records | At most 87.1140% |
| One qubit with classical feedforward | 87.5485% |
| Unrestricted joint measurement | 87.5485% |

The [certified advantage](science/certificate.md) exceeds **0.4346 percentage points**. The classical upper bound holds even if the observer knows the centroid and measures each half of the exposure jointly, passing only classical information between halves. Its exact optimum remains open.

The [finite-count guarantee](science/finite.md) is conservative. It proves an advantage above 0.13 percentage points for every $`N\ge10^{18}`$ in the ideal model. It does not establish a practical photon threshold.

## If the qubit can disappear

Suppose each half of the limiting exposure can be processed jointly. A single qubit travels between halves alongside a classical record. Only after encoding does the receiver learn whether the qubit survived. How much should it try to learn before sending that qubit?

At **90% survival**, preserving the full ideal score whenever the qubit arrives limits overall success to **0.872250925…**. A [four-record receiver](science/flagged-erasure.md) gives up a little accuracy on survival and reaches **0.872905696…** overall. It beats every random mixture of classical readout and survival-optimal receivers. The [fallback proof](science/fallback-certificate.md) includes every way of writing the record and gives an attaining receiver for the constrained bound.

[Erasure-Hedged Quantum Readout](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout) studies the same memory rule with uniformly oriented inputs. Its [comparison of the two tests](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout/blob/5293cd2f4f1e76121cae36c11fc9367bccd06ac4/science/telescope.md) explains why even a small erasure risk changes the best telescope strategy. Here the erasure happens once at the cut. The photon-by-photon guarantee above assumes an ideal memory.

## How the receiver works

Estimate the center with a fraction of the photons. Filter the rest into a two-mode space where the unknown orientation appears as a small signed rotation. For each accepted photon, couple its two modes to the memory qubit, read a bit and adjust the next gate. At the last hit, measure the pair to decide the separation. Every trial gets an answer.

The three candidate signals span three dimensions. The gate only has to preserve the distinction between the two answers. If the bright side is instead redrawn for every photon, [the need for coherent storage disappears](science/interpretation.md#redraw-the-bright-side-for-every-photon).

## Read the argument

| Question | Source |
| --- | --- |
| What is supplied and what is counted? | [Experiment and memory theorem](science/experiment.md) |
| How can mixed photons yield three pure signals? | [Optical reduction and joint limit](science/reduction.md) |
| How are the gates chosen? | [One-qubit receiver](science/receiver.md) |
| Why does every classical message lose information? | [Converse](science/converse.md) and [exact gap](science/certificate.md) |
| How does a single flagged loss affect the decision? | [Two-half test](science/flagged-erasure.md) and [sharp fallback bound](science/fallback-certificate.md) |
| What happens at finite counts? | [Error bounds and budget examples](science/finite.md) |
| Why does the hidden orientation matter? | [Direct imaging and control experiments](science/interpretation.md) |
| Which ingredients are established? | [Related work](references/RELATED_WORK.md) and [bibliography](references/references.bib) |

For self-study, start with [the Watrous bridge](learning/WATROUS_BRIDGE.md) and [30 milestones](learning/MILESTONES.md). The [reading guide](llms.txt) maps questions to their sources.

## Reproduce the result

Use Python 3.11 or later and NumPy. The first two commands use only the standard library.

```sh
python verification/verify_gap.py
python verification/budget.py
python verification/receiver.py 8 0.375
python verification/test_receiver.py -v
python verification/erasure_witness.py
python verification/erasure_direct.py
```

See [expected outputs and coverage](verification/README.md). The gate construction assumes ideal mode control. The sequential guarantee leaves optical losses, repeated memory errors and the engineering cost of the coupling open.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
