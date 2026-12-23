# Two separations, one image width

How much of an image's width comes from the spacing of two point sources, and how much from the way they share the light? We isolate a case where even perfect knowledge of the width leaves that question unanswered.

## What a photon carries

Divide physical positions by $`2\sigma`$, twice the known intensity standard deviation of the Gaussian point-spread function. A photon emitted at coordinate $`x`$ has a Gaussian position distribution of mean $`x`$ and variance $`1/4`$. Its spatial Hermite–Gaussian expansion is

```math
|\psi_x\rangle=e^{-x^2/2}\sum_{j=0}^\infty
  \frac{x^j}{\sqrt{j!}}|j\rangle.
```

Here $`j`$ counts spatial mode order. Every register holds one photon. The series gives overlap $`\exp(-(x-y)^2/2)`$ between displaced kets. Translations are unitary, so a receiver given the centroid may shift it to zero. We also charge the cost of learning it.

Let $`c`$ be an unknown static intensity centroid and $`X`$ the random offset from it. The density matrix of each register is

```math
\rho=\mathbb E_X |\psi_{c+X}\rangle\langle\psi_{c+X}|.
```

The receiver has no source label. It receives $`N`$ individually addressable photon registers, independent given the scene. This conditions on the detected count. No brightness information comes from arrival times.

## A pair that hides in the width

Write $`\epsilon=N^{-1/4}`$. The two separations have equal priors. The wider pair comes in either orientation with equal probability.

| Scene | Offsets in units of ε | Probabilities in that order | Separation |
| --- | --- | --- | --- |
| Narrow | −1, 1 | 1/2, 1/2 | 2ε |
| Wide, bright on left | −1/2, 2 | 4/5, 1/5 | 5ε/2 |
| Wide, bright on right | 1/2, −2 | 4/5, 1/5 | 5ε/2 |

All three rows have zero mean offset and variance $`\epsilon^2`$. The third moments in row order are $`0,3\epsilon^3/2,-3\epsilon^3/2`$. The image variance is always $`1/4+\epsilon^2`$.

**One orientation lasts for the whole exposure.** With subscripts in table order, the states to distinguish are

```math
\rho_0^{\otimes N},\qquad
\tfrac12\rho_+^{\otimes N}+\tfrac12\rho_-^{\otimes N}.
```

A new mirror choice on each photon changes the second matrix. That distinction will determine whether memory helps.

## Family and decision rule

Fix constants $`\nu,w\gt0`$. Set $`v=\nu\epsilon^2`$ and take $`t=0`$ for the narrow pair, $`t=\pm w\epsilon`$ for the wide pair. The offset takes the two roots of

```math
X^2=v+tX.
```

If these are $`a\lt0\lt b`$, the probabilities are $`b/(b-a)`$ and $`-a/(b-a)`$. Thus the mean vanishes, the second moment is $`v`$, the third is $`vt`$, and separation is $`\sqrt{4v+t^2}`$. The table uses $`\nu=1`$ and $`w=3/2`$. Only the row and translation are hidden.

Score a receiver by its probability of correctly reporting **narrow or wide**, averaged over the stated priors, in the worst case over the common translation. Denote the supremum by $`P_d(N)`$ when a quantum register of dimension at most $`d`$ can survive from one photon to the next on each branch. Classical storage and feedforward are unrestricted. Within a step one can apply arbitrary instruments with fresh workspace. Any delay line or entangled system carrying quantum information across the step counts against the budget. All trials receive a decision. Write $`P_{\rm all}(N)`$ for unrestricted joint access.

## Memory theorem

Define the amplitude $`\alpha=w\sqrt{\nu/2}`$ and put

```math
C=e^{-\alpha^2/2},\quad V=(1+C^4)/2,\quad
\eta=\frac{1-V+\sqrt{(1+V)^2-4C^2}}{2}.
```

For every fixed positive choice of the constants,

```math
\limsup_N P_1(N)\lt
\lim_N P_2(N)=\lim_N P_{\rm all}(N)=\frac{1+\eta}{2}.
```

The classical bound continues to hold if each of the two consecutive halves can be measured jointly, with a classical message from the first half to the second. Even giving this receiver the centroid leaves a gap. For the table, the limiting joint success exceeds **0.875485178**, while this stronger classical receiver has limiting upper bound **0.871139174**. Its exact optimum remains open.

The [optical reduction](reduction.md) isolates a rare spatial mode. The [sequential receiver](receiver.md) preserves the binary decision. The [classical converse](converse.md) shows why every classical message loses information. The [polynomial certificate](certificate.md) quantifies the loss.
