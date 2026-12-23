# Why a classical record loses information

Give one receiver the entire first half of the exposure and another receiver the entire second half. The first can send an unlimited classical message to the second. No quantum system or prior entanglement connects the halves. This includes every adaptive receiver with only classical storage between photons.

By the [local Gram reduction](reduction.md#from-hit-counts-to-three-kets), it suffices to separate this one-way optimum from the joint optimum on the limiting products $`Z,P,M`$. Each side has three linearly independent real unit kets $`z,p,m`$ with overlaps

```math
\langle z,p\rangle=\langle z,m\rangle=g=e^{-\alpha^2/4},
\qquad \langle p,m\rangle=h=g^4.
```

The Gram determinant is $`(1-h)(1-g^2)^2\gt0`$. Write $`x=g^2`$ and $`V=(1+x^4)/2`$. The global Gram matrix is the entrywise square of the local one.

## Why an optimum exists

Refine the first measurement into rank-one effects and let the second receiver use the best test for each refined outcome. This can only improve the score. In a real basis the first effects may be taken real. Replacing each Hermitian effect by its real part preserves positivity, completeness and the three probabilities on the local kets. Those probabilities determine the second receiver's conditional hypotheses because each label is a product. Now refine the real effects.

Equivalently optimize positive measures on the unit sphere in real three-dimensional space with second moment matrix equal to identity. Their mass is three. The reward per direction is continuous, since it is the optimized binary score for two unnormalized matrices, expressible by a trace norm. The measure set is weakly compact, so a maximizer exists. This argument includes continuous records. Failure of equality therefore implies a strictly positive gap at each fixed $`\alpha\gt0`$.

## Equality forces a constraint on every outcome

Let $`k`$ be the smaller root of $`x(1+k^2)=(1+V)k`$. Then $`0\lt k\lt x`$, because the left minus right changes sign between zero and $`x`$. The positive Helstrom vector has coefficients $`a=(1,-k/2,-k/2)^T`$ in the ordered global kets. Its inner products with those kets are $`\eta(1,k,k)^T`$, where $`\eta=1-kx`$. The other two directions in the signal span are strictly negative.

If a global effect attains the optimum, it accepts the positive unit eigenvector with certainty and every negative one with probability zero. These are equality conditions in the spectral bound on the score. After any refined first outcome, the second receiver must therefore perfectly distinguish the surviving positive vector from the surviving negative space. Their cross inner products vanish, almost everywhere for a continuous outcome measure.

For a first bra let $`z_i`$ denote its three amplitudes and put $`T=\mathrm{diag}(z_0,z_+,z_-)`$. If $`G`$ is the local Gram matrix, the conditional Gram is $`T^TGT`$. Its product with $`a`$ must annihilate all coefficient vectors perpendicular to the positive ray in the global inner product. Thus

```math
T^TGT a\ \text{is proportional to}\ (1,k,k)^T.
```

If $`z_0=0`$, the proportionality factor vanishes. Positive definiteness of $`G`$ forces $`Ta=0`$, so the outcome can be discarded. Otherwise divide all three amplitudes by $`z_0`$, writing them as $`1,u+d,u-d`$.

## The obstruction is completeness

Subtracting and adding the last two components of the proportionality relation gives

```math
(g-ku)d=0,
```

```math
(1-h)d^2=2gu/k-(1+h)u^2-2+2kgu.
```

Any branch sensitive to the odd component has $`d\ne0`$, hence $`u=g/k\gt1/g`$ and $`d^2=u^2-2/(1+x)`$. On these branches

```math
(1+x)(u-g)^2\gt(1-x)d^2.
```

To see this, substitute for $`d^2`$. The difference is a quadratic with derivative $`4xu-2(1+x)g`$, positive for $`u\ge1/g`$. At $`1/g`$ its value is $`(1-x)(2/(1+x)-x)\gt0`$. On the remaining branches the weak inequality is automatic.

Average with the original squared amplitudes $`z_0^2`$ as probability weights, including any measure weights. A complete measurement reproduces the inner products of the signal kets. Applied to the even and odd combinations this requires

```math
\mathbb E u=g,\quad
\mathbb E u^2=(1+h)/2,\quad
\mathbb E d^2=(1-h)/2.
```

Hence $`\mathbb E(u-g)^2=(1-x)^2/2`$. Both sides of the branch inequality have **equal** expectation, even though the right side is positive on a set of positive measure where the inequality is strict. This contradicts completeness. Checking a single compatible outcome would miss the obstruction.

The argument gives a strict gap for every fixed signal strength. The [numerical gap certificate](certificate.md) supplies an explicit bound at the 4:1 example. Neither argument forbids useful classical measurements or claims an advantage over unrestricted two-way communication.
