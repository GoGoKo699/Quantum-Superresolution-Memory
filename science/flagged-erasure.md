# What if the qubit disappears between halves?

How much information can a telescope leave in a classical record while keeping the best possible accuracy on surviving trials?

At 90% survival the best such receiver succeeds with probability **0.872250925116…**. A four-outcome instrument reaches **0.872905696214…** by accepting a small loss on surviving trials. It beats every random mixture of classical readout and receivers optimal on survival. For each survival probability from 0.81 up to but excluding 1, some instrument beats that entire class. The instrument may depend on the probability.

## The cut and the flag

Take the [limiting halves of the 4:1 experiment](reduction.md#from-hit-counts-to-three-kets). In a local basis the states are

```math
g=e^{-9/32},\quad z=(1,0,0),\quad
p,m=\left(g,\frac{1-g^2}{\sqrt2},\ \pm\sqrt{\frac{1-g^4}{2}}\right).
```

Juxtaposition means tensor product. Decide narrow on $`zz`$ (prior 1/2) and wide on either $`pp`$ or $`mm`$ (each 1/4). One hidden sign persists across both halves.

Use the [flagged memory rules of Erasure-Hedged Quantum Readout](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout/blob/080d72651d627db18262e3ff741bc4b50663cf9e/science/bounded-memory.md). The first instrument sends a classical record and at most one qubit. After encoding, a flag reports whether the qubit survived, independently with probability $`\eta`$. On loss only the record and second input remain. There is no prior entanglement, bypass, feedback to the encoder, environment access or postselection. This model places **one erasure at the cut**. It allows unrestricted processing inside each half and gives no guarantee for a noisy gate after every photon.

## A concrete receiver

Put $`Q=A_{\rm in}(A_{\rm in}^T A_{\rm in})^{-1/2}`$ for

```math
A_{\rm in}=\begin{pmatrix}
18&-8&0\\6&10&0\\0&0&16\\4&11&9\\4&11&-9
\end{pmatrix}.
```

Group its rows as **1 | 23 | 4 | 5**. Each group is one Kraus map $`K`$. Since $`Q^TQ=I`$, they form a complete instrument. Keep the two amplitudes of group 23 as a qubit. A one-row group leaves only a fixed quantum state. Two classical bits suffice.

Write $`\Pi(a)=aa^\dagger`$ even for unnormalized vectors. With signed priors $`c_z=1/2`$ and $`c_p=c_m=-1/4`$, the two contrasts on record $`K`$ are

```math
\begin{aligned}
H_K&=\sum_{a\in\{z,p,m\}}c_a\Pi(Ka\otimes a),\\
L_K&=\mathrm{Tr}_{\rm mem}H_K
=\sum_{a\in\{z,p,m\}}c_a\|Ka\|^2\Pi(a).
\end{aligned}
```

Use the positive space for the narrow guess. If $`\tau`$ sums positive eigenvalues, the survival and erasure successes are $`S=1/2+\sum_K\tau(H_K)`$ and $`F=1/2+\sum_K\tau(L_K)`$. This starts from always guessing wide. Keeping each record's weight in the contrast is essential.

| Record | Gain on survival | Gain on erasure |
| --- | ---: | ---: |
| 1 | 0.327912866256 | 0.327912866256 |
| 23 | 0.028608726750 | 0.009162926579 |
| 4 | 0.009164341613 | 0.009164341613 |
| 5 | 0.009164341613 | 0.009164341613 |

Thus $`S=0.87485027623158\ldots`$ and $`F=0.85540447606045\ldots`$. With 90% survival the weighted success is **0.87290569621447** to fourteen decimal places. Changing just the two entries $`\pm9`$ to $`\pm37/4`$ before recomputing $`Q`$ improves the result to **0.87291169746625**. Neither value is asserted optimal.

The [interval calculation](../verification/erasure_witness.py) uses the even block with rows (392, 4) and (4, 406) and odd scalar 418 of the original $`A_{\rm in}^TA_{\rm in}`$. For either list of columns $`Ka\otimes a`$ or $`\|Ka\|a`$, take its Gram matrix $`G`$. The signed product $`\mathrm{diag}(c)G`$ has the same nonzero eigenvalues as the contrast by interchanging two factors. There is only one positive root to bracket since a rank-one positive term is reduced by a positive matrix. The [product-space calculation](../verification/erasure_direct.py) also shows that reading the two rows of 23 separately gives only 0.862522355231… in either flag state.

## What optimal survival forces

Write $`v=(p+m)/2`$, $`r=(p-m)/2`$, $`h=g^2`$, $`A=\|v\|^2=(1+h^2)/2`$ and $`B=\|r\|^2=1-A`$. Here $`r`$ is orthogonal to both $`z,v`$ and $`\langle z,v\rangle=g`$. Put

```math
Z=zz,\quad E=vv+rr,\quad O=vr+rv,\quad J=1+A^2+B^2.
```

Twice the joint contrast is $`\Pi(Z)-\Pi(E)-\Pi(O)`$. Since $`\langle Z,E\rangle=h`$ and $`\|E\|^2=J-1`$, its positive ray is $`Z-kE`$ and its negative space is spanned by $`E-kZ,O`$, where

```math
k=\frac{2h}{J+\sqrt{J^2-4h^2}},\qquad
S_*=1-\frac{kh}{2}=0.875485178349\ldots .
```

Indeed $`h(1+k^2)=Jk`$ and the positive eigenvalue is $`1-kh`$. The [attaining construction](fallback-certificate.md#four-records-attain-the-bound) realizes the unrestricted bound $`S_*`$ with a qubit.

Refine each first outcome into individual Kraus maps. A decoder can ignore that extra classical information, so refinement preserves optimal survival and can only help on loss. This includes continuous records by taking densities with respect to the trace measure of the effects and using columns of the positive Choi square root as a measurable Kraus decomposition.

An optimal survival measurement must accept the positive ray with certainty and reject every negative direction. Errors on these vectors are nonnegative and sum to zero. Thus almost every $`K\otimes I`$ maps the positive ray orthogonally to the negative space. Conversely these orthogonalities suffice by testing the mapped positive ray on each record.

For $`M=K^\dagger K`$, let $`T=[z\ v\ r]`$, $`N=\mathrm{Re}(T^\dagger M T)`$ and $`\mu=N_{11}`$. Expanding the two zero overlaps and taking real parts gives

```math
\begin{aligned}
(1+k^2)g N_{12}&=k(\mu+A N_{22}+B N_{33}),\\
gN_{13}&=kN_{23}.
\end{aligned}
```

If $`\mu=0`$, positivity kills the first row and the first equation forces both remaining diagonal entries to vanish. Discard this null effect. Otherwise set $`u=k/g`$, $`q=g/J`$. The normalized matrix has the form

```math
\frac{N}{\mu}=\begin{pmatrix}
1&d&uy\\d&e&y\\uy&y&f
\end{pmatrix},\qquad d=q(1+Ae+Bf).
```

Taking the real part preserves positivity and the three likelihoods $`\mu(1,e+f+2y,e+f-2y)`$. A possible increase of rank only enlarges the set used for the upper bound. Completeness makes $`\mu`$ probability weights with means

```math
\mathbb E e=A,\qquad \mathbb E f=B,\qquad
\mathbb E y=0,\qquad \mathbb E d=g .
```

The [sharp fallback certificate](fallback-certificate.md) bounds the erasure gain by an affine function of $`e,f`$ and constructs a complete instrument attaining that bound. It proves that the best fallback among **all** instruments with $`S=S_*`$ satisfies

```math
0.843142646022295828\lt F_*\lt 0.843142646022295830 .
```

## Why a small loss risk matters

The [four-record optimizer](fallback-certificate.md#four-records-attain-the-bound) uses three types of effect. For its first two records, written in the columns of $`T`$, use the factors

```math
\begin{aligned}
K_0T&=\sqrt{\mu_0}\,(1,t_0,0),\\
K_1T&=\sqrt{\mu_1}
\begin{pmatrix}1&t_1&0\\0&0&\sqrt{f_1}\end{pmatrix}.
\end{aligned}
```

Before reading the record, mix **only their first rows** by the rotation with rows $`(\cos\theta,\sin\theta)`$ and $`(-\sin\theta,\cos\theta)`$. Leave all other rows fixed. The columns of the stacked physical maps stay orthonormal and the output sizes stay unchanged.

Keep the original optimal survival measurement fixed. Its score is smooth in the angle and has a global maximum at zero. It loses at most $`O(\theta^2)`$, even if some spectral subspaces of a reoptimized measurement change discontinuously.

On either changed record, let $`a_0`$ be the probability on $`z`$ and $`b_0`$ its common probability on $`p,m`$. Diagonalizing the even block of the erased contrast gives a gain

```math
R(a_0,b_0)=\frac{a_0-Ab_0+
\sqrt{(a_0-Ab_0)^2+4(A-h)a_0 b_0}}{4}.
```

At zero these pairs are $`\mu_i(1,s_i)`$, with $`s_0=t_0^2`$ and $`s_1=t_1^2+f_1`$. Their velocities are $`\pm2\sqrt{\mu_0\mu_1}(1,t_0t_1)`$, respectively. Differentiating the sum of their gains and [enclosing the derivative](../verification/erasure_endpoint.py) gives

```math
0.10607546\lt F'(0)\lt 0.10607547 .
```

For every fixed $`\eta\lt1`$ a small enough positive angle improves on the best survival-optimal score. Near one, choosing the angle to be a sufficiently small constant times $`1-\eta`$ gives at least a constant times $`(1-\eta)^2`$ in improvement.

## Comparing all mixtures

Let $`C`$ be the best classical success. The [classical certificate](certificate.md) gives $`C\lt0.871139174`$. An input-independent random choice before encoding, even with the choice revealed to the decoder, scores at most

```math
\max\{C,\ \eta S_*+(1-\eta)F_*\}.
```

At 90% survival the second term wins and is below **0.872250925116330929**. The original five rows beat this by more than **0.00065477109813**. They beat both the classical cap and the survival-optimal line at 0.81 and 0.95 as well. Affinity covers the interval between those two points. From 0.95 upward the survival-optimal line already exceeds the classical cap, so the rotation gives strict advantage for every $`0.95\le\eta\lt1`$. The exact onset and unrestricted noisy optimum remain open.

The [Haar comparison for the same dimensions](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout/blob/080d72651d627db18262e3ff741bc4b50663cf9e/science/bounded-memory.md) admits a survival-optimal encoder throughout $`73/121\le\eta\le1`$. There simultaneous unitary invariance reduces each record to its effect spectrum. The fixed telescope directions require the orientation of the effect as well. See [Erasure-Hedged Quantum Readout](https://github.com/GoGoKo699/Erasure-Hedged-Quantum-Readout) for the comparison and its limits.
