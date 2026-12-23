# How finite photon budgets enter

The [memory theorem](experiment.md#memory-theorem) is a local limit as the two spacings shrink. Here we bound the approach to the limit. Write $`P_*=(1+\eta)/2`$, and let $`P_{\to}`$ denote the optimum on the limiting pair of half blocks with only a classical message.

For fixed $`\nu,w\gt0`$ the preceding constructions give

```math
\begin{aligned}
P_2(N)&\ge P_*-O(N^{-1/6}),\\
P_{\rm all}(N)&\le P_*+O(N^{-1/4}),\\
P_1(N)&\le P_{\to}+O(N^{-1/4}).
\end{aligned}
```

We give conservative constants for the 4:1 example below. In particular, **every integer $`N\ge10^{18}`$ suffices for a success advantage above 0.0013**. This deliberately loose sufficient count illustrates a uniform guarantee. It is far too large to infer an experimental threshold. The finite formulas also allow more informative checks of individual costs.

## Upper bounds from two half records

Set $`e=N^{-1/4}`$, $`b=N^{-1/6}`$. In the example $`v=e^2`$ and the absolute offset is at most $`2e`$. For the stated range of counts we have $`e\le 0.000032`$.

**Purification cost.** Use the [two columns](reduction.md#a-comparison-that-survives-tensor-powers). The remainders in $`U,W`$ have norms at most $`2e^3,3e^3`$ respectively, since $`\mathbb E|X|^3\le2e^3`$, $`\mathbb E X^4\le4e^4`$. For the model columns, put $`A_0=|0\rangle+e^2L`$, $`D_0=e(|1\rangle+t|2\rangle/\sqrt2)`$. Then

```math
\|A-A_0\|\le 2e^4,\qquad \|D-D_0\|\le 3e^3.
```

For the first inequality expand the scalar $`\sqrt{(1-e^2)/(1+e^4/2)}`$ about $`1-e^2/2`$ by subtracting squares. For the second, the normalization changes the vector by at most $`e t^2/4`$, while $`\|F-|2\rangle\|\le e^2`$ and the slope correction is at most $`|t|e^4`$. The rotation angle has magnitude at most $`3e^2/4`$. Using $`|\sin\theta-\theta|\le|\theta|^3/6`$ and $`1-\cos\theta\le\theta^2/2`$, the rotated first column is within $`2e^3`$ of $`A_0`$ and the second within $`4e^3`$ of $`D_0-\theta|0\rangle`$. The two column errors together cost at most $`\sqrt{4^2+7^2}\,e^3`$ in norm. We charge **$`10e`$** for the whole record.

**Random counts.** Put $`u=s^2=(9/8)e^2/(1+e^4/2)`$ and

```math
p=\tfrac12\log(1+u),\quad q=\log((1+u)/(1-u)).
```

The two distinct overlaps at count $`k`$ are $`\exp(-kp),\exp(-kq)`$. Their limiting exponents per half are $`9/32,9/8`$. With $`k_0=1/(2e^2)`$, elementary logarithm bounds give

```math
\begin{aligned}
0\le p&\le0.57e^2,& |k_0p-9/32|&\le e^2,\\
0\le q&\le2.26e^2,& |k_0q-9/8|&\le 2e^2.
\end{aligned}
```

Indeed $`0\le u-\log(1+u)\le u^2/2`$ and $`0\le q-2u\le 2u^3/(1-u^2)`$. Either half has $`\mathbb E|k-k_0|\le\sqrt{k_0+e^2}+e^2\le0.71/e`$. By the unit Lipschitz constant of the decaying exponential, the mean absolute overlap errors are at most $`0.41e`$ and $`1.62e`$. The expected Frobenius norm of the Gram error is bounded by $`2(0.41e)+\sqrt2(1.62e)\lt4e`$.

**Moving from overlaps to probabilities.** The limiting half Gram $`G`$ has minimum eigenvalue above $`1/16`$. The odd eigenvalue is $`1-g^4`$ and the smaller even eigenvalue is

```math
(2+g^4-\sqrt{g^8+8g^2})/2
```

with $`g=\exp(-9/32)`$ between 0.75483 and 0.75485. For a sample Gram $`J`$, set $`T=\sqrt J-\sqrt G`$. Since $`\sqrt J T+T\sqrt G=J-G`$, diagonalizing on the left and right separately gives $`\|T\|_F\le4\|J-G\|_F`$. This holds even when the sample Gram is singular. Each column's Euclidean error bounds its ket trace distance. The product error adds over halves, so both upper bounds hold with **$`42e`$** total error. For other fixed positive constants only the numerical factors change, since the limiting Gram remains positive definite.

## A lower bound for the gate sequence

Use $`m,n,K`$ from the [receiver](receiver.md#pay-for-centering). The pilot failure probability is at most $`0.26b^2`$. The shortage probability on the good event is at most $`\exp(-1/(9b))`$, using $`n\ge(1-2b)N`$. On this event the hit probability is at least $`0.99v`$ and the per-hit infidelity at most $`25r^2`$. The mean trace distance cost is bounded by

```math
5\sqrt{K\mathbb E r^2}\le 3b.
```

For a sharper estimate average the squared discrepancy over the two offsets before bounding it. Since $`\mathbb E_X(2X-t+r)^2=4v+(t-r)^2\le10.25v`$ on the good event, the infidelity there is at most $`5.125\exp(9v)r^2`$. The trace distance charge improves to

```math
\sqrt{5.125\exp(9v)K(1/4+v)/m}\le1.17b.
```

For $`b\le0.001`$, rounding down the target costs at most $`e^2=b^3`$ in $`Ke^2`$, and rounding up the pilot costs at most $`1/N`$. Hence $`1-2.01b\le Ke^2\le1`$. By the logarithm bounds above,

```math
|Kp-9/16|\le1.14b,\qquad |Kq-9/4|\le4.53b.
```

Apply the mean value theorem to the decaying exponential. Its absolute derivative on these ranges is at most 0.571 and 0.107 respectively. Thus $`|C_K-C|\le0.66b`$ and $`|V_K-V|\le0.25b`$, including the factor one half in the definition of $`V_K`$. On the rectangle joining these pairs we have $`0\le C\le0.58`$ and $`0.55\le V\le0.56`$. Direct differentiation of

```math
P(C,V)=\tfrac14(3-V+\sqrt{(1+V)^2-4C^2})
```

bounds the absolute partial derivatives by 0.60 and 0.16 respectively. The ideal score loses at most $`0.44b`$. Including pilot tails, shortages and trace distance costs at most $`1.65b`$ in total, since $`0.26b^2+\exp(-1/(9b))\le0.001b`$ on this range. For each fixed family member the same orders follow by local smoothness at its strictly positive discriminant.

Finally, by the [exact certificate](certificate.md),

```math
P_2(N)-P_1(N)\gt0.004346004-1.65b-42e.
```

At $`N=10^{18}`$, $`b=0.001`$ and $`e\lt0.000032`$, so the difference exceeds 0.0013. Both error terms decrease thereafter.

## What the bounds say at smaller budgets

For a nonempty remaining sample and positive target, the following calculation uses the actual target count and hit overlap. It applies even below the uniform comparison threshold. Write $`U=(1/4+v)/m`$, $`\mu=nv\exp(-9v)`$. A lower bound for the qubit receiver is the ideal score at $`K`$ hits minus

```math
U/v+\exp\left(-\frac{\max(0,\mu-K)^2}{2\mu}\right)
+\sqrt{5.125\exp(9v)KU}.
```

These terms charge the pilot tail, binomial shortage and hit error, respectively. The [budget script](../verification/budget.py) evaluates this formula. Values are rounded. The last column gives a lower bound before rounding.

| Photons | Target hits | Ideal hit score | After error allowances |
| ---: | ---: | ---: | ---: |
| 10⁶ | 810 | 0.840654 | 0.712404 |
| 10¹² | 980,100 | 0.872273 | 0.861042 |
| 10¹⁸ | 998,001,000 | 0.875167 | 0.874036 |
| 10²⁴ | 999,800,010,000 | 0.875453 | 0.875340 |

Changing the photon count also changes the two scene spacings. The first two rows alone cannot certify an advantage over the best adaptive classical receiver at those counts.
