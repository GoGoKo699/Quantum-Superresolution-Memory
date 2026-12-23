# Where the result fits

## Optical discrimination and estimation

[Tsang, Nair and Lu](https://arxiv.org/abs/1511.00552) developed the quantum theory of two-source superresolution. [Tsang's treatment of spatial-mode demultiplexing](https://arxiv.org/abs/1703.08833) gives the Gaussian mode expansion and moment-sensitive measurements. The present work uses those foundations. Measuring adjacent modes to access skew is an established idea.

[Bonsma-Fisher et al.](https://arxiv.org/abs/1906.00081), section III and Fig. 6(b), analyze unequal intensities using variance and skew. Their adapted SPLICE analysis already identifies the inverse fourth root of photon count as a relevant separation scale under a relative-error criterion. We use that scale to ask a different question. Can a receiver preserve the full probability of a correct binary decision if it must release each photon before the next arrives?

[Grace and Guha](https://arxiv.org/abs/2107.00673) study object discrimination through quantum Chernoff exponents and spatial sorting. Their leading second-moment term cannot distinguish our rows. The higher-order discussion in their supplement is relevant, but a fixed-scene exponent alone does not determine a limiting probability when the scenes change with photon count. [Triggiani and Lupo](https://arxiv.org/abs/2509.03511) treat arbitrary intensity and covariance structure. The object covariance is common to our candidates. In addition, averaging the alternative here must happen **after** taking the conditional tensor powers.

[Deshler et al.](https://arxiv.org/abs/2608.19524) study joint receivers for multiparameter brightness estimation on a known grid. Their work motivates comparing collective and individual detection. A Fisher-information comparison does not specify the memory necessary for the single hidden-orientation decision. [Grateau et al.](https://arxiv.org/abs/2601.14876) use two displaced mode sorters for joint parameter estimation. The receiver here assumes ideal coherent mode processing and feedforward. We make no claim of a hardware improvement over either design.

## Sequential decisions

[Butucea, Guţă and Nussbaum](https://arxiv.org/abs/1705.03445), Theorem 4.1, give local asymptotic equivalence for pure-state ensembles. Our photon inputs are mixed with a vanishing minor eigenvalue. The [purification comparison](../science/reduction.md) supplies the separate step to a common classical flag and pure hits. Convergence of a three-column Gram matrix then suffices, with separate isometries on the two sides of the time cut.

[Blume-Kohout, Croke and Zwolak](https://arxiv.org/abs/1201.6625) show how to collect a set of pure product candidates sequentially into a memory of dimension at most the number of candidates. For three independent signal vectors lossless span storage takes three dimensions. Our [gate](../science/receiver.md) retains only orthogonality between opposite Helstrom signs. It uses two dimensions with classical branching.

[Walgate et al.](https://arxiv.org/abs/quant-ph/0007098) prove that two orthogonal pure states can be distinguished locally. This gives the [revealed-side control](../science/interpretation.md#reveal-the-bright-side) after diagonalizing the binary difference. With the side hidden the negative space is two-dimensional. The extra orthogonality constraint alone does not prove impossibility. The [completeness contradiction](../science/converse.md) rules out every one-way classical protocol on this support. The [quadratic bound](../science/certificate.md) goes further by quantifying a gap.

## Related imaging problems

[Quantum Imaging Calibration](https://github.com/GoGoKo699/Quantum-Imaging-Calibration/tree/d9087c70d4b1a9f7e8dcca631ccac922d9879a3e) trades a separation against independent jitter of uncertain variance. [Quantum Imaging Timing](https://github.com/GoGoKo699/Quantum-Imaging-Timing/tree/fffb5235fbabe42d4787b43aeea2f18040dae1d0) allows common Brownian motion and exploits arrival gaps. Both concern an equal pair versus a single source. Here the doublets are static, the response is known and the nuisance is which end is brighter. A resolution order alone would leave the one-qubit question unanswered.

## Readout after erasure

[Erasure-Hedged Quantum Readout](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout/blob/080d72651d627db18262e3ff741bc4b50663cf9e/science/bounded-memory.md) treats a post-encoding flag, a classical record and a bounded quantum memory. For Haar-distributed qutrits with one qubit it gives a survival-optimal encoder that stays optimal overall from survival probability 73/121 through one. We use its communication rules at the [limiting optical cut](../science/flagged-erasure.md). The optical input has fixed directions. The [basis comparison](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout/blob/5293cd2f4f1e76121cae36c11fc9367bccd06ac4/science/telescope.md) exhibits equal effect spectra with different survival and erasure scores for this input.

The optical [fallback bound](../science/fallback-certificate.md) uses equality in binary discrimination and completeness of the first measurement. Its attaining effects permit a rotation with a first-order gain after erasure and at most a second-order survival cost. The exact noisy telescope optimum remains open.

## Reading boundary

The [bibliography](references.bib) identifies the versions and the [Watrous bridge](../learning/WATROUS_BRIDGE.md) covers textbook tools. The comparison uses selected primary passages and abstracts. In particular the matched-moment supplement to Grace and Guha was checked through indexed material, and the comparison with Deshler et al. uses their abstract and indexed receiver discussion. The proofs here are self-contained at the level of the supplied model. No exhaustive priority claim is intended.
