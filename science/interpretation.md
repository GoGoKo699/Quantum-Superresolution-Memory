# What the qubit buys

The [two candidate separations](experiment.md) differ by 25% in the example. The change in brightness cancels the change in width. To understand why memory still helps, compare four measurements and one change to the source.

## Direct imaging loses the signal

Give the centroid to the observer. Write $`\phi`$ for a centered Gaussian image of variance $`1/4`$. For an offset law $`X`$, a position observation has density $`f_X`$ with likelihood ratio

```math
f_X(y)/\phi(y)=\mathbb E\exp(4Xy-2X^2).
```

For two such laws $`X,Y`$ the squared difference of these ratios in the Gaussian measure is exactly

```math
\int\frac{(f_X-f_Y)^2}{\phi}
=\sum_{j\ge0}\frac{4^j}{j!}
(\mathbb E X^j-\mathbb E Y^j)^2.
```

Multiply the ratios, integrate the Gaussian, then expand the resulting kernel $`\exp(4xy)`$ for two independent source draws. Bounded offsets justify the series. Matching moments through order two make this sum $`O(\epsilon^6)`$. By Jensen's inequality each density is at least $`\exp(-2v)\phi`$. The one-shot squared Hellinger distance is therefore of the same order or smaller. Affinities multiply, so the product total variation is $`O(\sqrt N\epsilon^3)=o(1)`$ for either orientation and by convexity for the mixture. The optimal position-only score tends to one half.

## Classical storage still permits spatial-mode measurements

Use the [pilot and filter](receiver.md) and count any hit in the $`F`$ direction as wide. Otherwise choose narrow. On the ideal hits the false alarm probability vanishes exactly and a wide row is missed with probability $`(1+s^2)^{-K}`$. The pilot and shortage estimates transfer the limit to the actual photons. This gives the achievable score

```math
1-\tfrac12 e^{-\alpha^2}=0.837673766\ldots
```

in the example. The [upper certificate](certificate.md) allows much more than such counting. It even allows arbitrary joint operations inside each half.

## Reveal the bright side

If the wider pair has a known orientation, there are just two pure signals after filtering. Their limiting score is $`(1+\sqrt{1-C^2})/2`$, about 0.910898 here. The two nonzero Helstrom signs are now single orthogonal kets. The [Walgate et al. result](../references/RELATED_WORK.md#sequential-decisions) lets the receiver distinguish them by sequential local measurements and classical feedforward. In this case the needed one-way construction also follows directly. The cross matrix on the first qubit between the two real orthogonal vectors has trace zero. Rotate the real basis until its first diagonal entry vanishes, which is possible since orthogonal directions have opposite values. Both diagonal entries then vanish. Measure in that basis and repeat on the conditional pair. This preserves the optimum with no stored qubit.

## Redraw the bright side for every photon

This is a different physical source with **identical one-photon marginals**. The [comparison states](reduction.md) can be averaged at each site before taking powers. The same approximation error holds by averaging over all sign strings, since the purification bound is uniform per factor. Averaging cancels the cross term in the hit plane. The narrow and wide states now commute. The location and number of hits have identical laws, and only wide can produce the perpendicular mode. Given the centroid, the optimum in the comparison model is

```math
1-\tfrac12\left(1-\frac{vs^2}{1+s^2}\right)^N.
```

It tends to the simple mode-counting score. The pilot bounds remain valid for the independent mixture, so no quantum memory is needed in this variation.

The original shared sign cancels odd **single-photon** amplitudes on averaging, while even products of the signed amplitudes survive across photons. Preserving these joint coherences accounts for the gap. The theorem identifies the least coherent dimension needed for one binary decision. A [single flagged erasure between two jointly processed halves](flagged-erasure.md) already changes the best encoder at arbitrarily high survival below one. The exact classical-record optimum, a useful finite crossover, repeated memory noise and implementation with restricted optics remain open.
