# Why the rare photons carry a coherent signal

The [three scenes](experiment.md) agree in their first two moments. A typical photon occupies nearly the same spatial mode in every row. About $`Nv`$ photons occupy an orthogonal two-mode space. Each of these carries a small rotation whose **sign** persists across the exposure. We first show that no collective measurement can extract extra limiting information from the remaining modes.

## A comparison that survives tensor powers

Give the centroid to the receiver and translate by its negative. Set

```math
B=\frac{|0\rangle+v|2\rangle/\sqrt2}{\sqrt{1+v^2/2}},
\qquad F=\frac{\sqrt2|2\rangle-v|0\rangle}{\sqrt{2+v^2}}.
```

These unit vectors are orthogonal. In the plane spanned by $`|1\rangle,F`$, let $`D_t`$ be the normalized vector of coordinates $`(1,t/\sqrt{2+v^2})`$. Compare the actual single-photon state with

```math
\tau_t=(1-v)BB^\dagger+vD_tD_t^\dagger.
```

Only sufficiently large $`N`$ is needed, so $`v\lt1`$. We prove a trace distance of order $`N^{-1/4}`$ for the entire record. Using a per-copy trace bound times $`N`$ would waste the crucial power of the displacement.

For the two-point law, $`1,X/\sqrt v`$ are an orthonormal basis of functions of the hidden source. Consequently the two columns

```math
U=\mathbb E|\psi_X\rangle,\qquad
W=\mathbb E[X|\psi_X\rangle]/\sqrt v
```

satisfy $`UU^\dagger+WW^\dagger=\rho_t`$. Read the pair of columns as a purification using a two-dimensional auxiliary label. Put $`L=|2\rangle/\sqrt2-|0\rangle/2`$. Taylor expansion in Hilbert norm gives

```math
|\psi_x\rangle=|0\rangle+x|1\rangle+x^2 L+R_x,
\qquad \|R_x\|\le \sqrt{15}|x|^3/6.
```

Indeed, differentiating the Gaussian overlap three times in each coordinate at coincidence gives squared third derivative norm 15, independent of position. Since the offsets are bounded multiples of $`\epsilon`$,

```math
U=|0\rangle+vL+O(\epsilon^3),\quad
W=\sqrt v (|1\rangle+tL)+O(\epsilon^3).
```

To match the second column's ground-mode term, rotate the purification of $`\tau_t`$. Write $`A=\sqrt{1-v}B`$, $`D=\sqrt v D_t`$ and $`\theta=t\sqrt v/2`$. The pair

```math
(A\cos\theta+D\sin\theta,\ -A\sin\theta+D\cos\theta)
```

has the same expansions as $`(U,W)`$ through degree two. The rotation only changes the auxiliary label. Thus the norm distance of the purifications is $`O(\epsilon^3)`$. Unit vectors a distance $`d`$ apart have tensor powers at trace distance at most $`\sqrt N d`$, by the pure-state overlap formula. Partial trace cannot increase this distance. We obtain

```math
\tfrac12\|\rho_t^{\otimes N}-\tau_t^{\otimes N}\|_1
=O(\sqrt N\epsilon^3)=O(\epsilon).
```

This bound holds row by row, hence also for the shared-sign mixture. It controls the change in any fixed decision probability. The same statement applies after optimizing over any common receiver class.

## From hit counts to three kets

The two terms of $`\tau_t`$ are supported in orthogonal spaces. Reading which term occurred preserves the state. The hit locations have the same independent Bernoulli law of parameter $`v`$ under all labels. Conditional on the locations, remove the common factors $`B`$. Each half with $`k`$ hits has just three possible pure products. Put $`s=w\epsilon/\sqrt{2+v^2}`$. Their overlaps in order zero-to-plus, zero-to-minus, plus-to-minus are

```math
r_k=(1+s^2)^{-k/2},\quad r_k,\quad
h_k=\left(\frac{1-s^2}{1+s^2}\right)^k.
```

In each half $`k/(Nv)\to1/2`$ in probability, by the binomial variance. Thus $`r_k\to g=e^{-\alpha^2/4}`$ and $`h_k\to g^4`$ for $`\alpha=w\sqrt{\nu/2}`$. These are the overlaps of the real coherent kets with amplitudes $`0,\pm\alpha/\sqrt2`$. These kets describe the statistical limit. They require no coherent illumination.

This convergence respects a cut between halves. Given the flags, represent the three kets in each half by the columns of the positive square root of their Gram matrix. Equal Gram matrices give an isometry on the signal span. Matrix square roots are continuous, so the three two-block product states converge in trace distance under **local** isometries. The distances are bounded by one, hence converge in mean. In a converse one may freely reveal the entire pattern to both blocks and average their conditional optima. The flags have no label information. A single isometry across the whole exposure would not justify this step for separated receivers.

## The collective decision

Let $`Z,P,M`$ denote the products of the two limiting half states, in order zero, plus, minus. Their overlaps are $`C,C,C^4`$ with $`C=g^2`$. Write $`E=(P+M)/2`$, $`O=(P-M)/2`$. The unweighted difference of hypotheses is

```math
\Delta=ZZ^\dagger-EE^\dagger-OO^\dagger.
```

The odd vector is orthogonal to both even vectors. In the even plane $`\|E\|^2=V=(1+C^4)/2`$, $`\langle Z,E\rangle=C`$. The positive eigenvalue solves

```math
\eta^2-(1-V)\eta-V+C^2=0.
```

There is exactly one positive eigenvalue since $`V-C^2=(1-C^2)^2/2\gt0`$. For equal priors one gains half the sum of positive eigenvalues over random guessing, by projecting onto the positive space. This yields the [stated upper limit](experiment.md#memory-theorem). The [receiver](receiver.md) attains it without being given the centroid. The [classical bound](converse.md) uses the local structure of the two-block representation.
