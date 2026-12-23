# A certified gap for the 4:1 pair

In each half of the limiting experiment the amplitudes are $`0,\pm3/4`$. This page upper-bounds any one-way receiver by a quadratic function of the first measurement amplitudes. It uses the [same real rank-one refinement](converse.md#why-an-optimum-exists). The [exact checker](../verification/verify_gap.py) uses rational arithmetic throughout.

## A bound payable from completeness

Let $`r=e^{-9/32}`$, $`t_*=r^4`$ be the local zero-to-side and side-to-side overlaps. For an outcome with nonzero central amplitude $`z_0`$, write the other amplitudes divided by $`z_0`$ as $`x\pm\sqrt y`$, exchanging signs if necessary. Thus $`x`$ is an even amplitude and $`y\ge0`$ is a squared odd amplitude. Denote the second receiver's local projectors by $`P_0,P_+,P_-`$. Its unweighted conditional difference divided by $`z_0^2`$ is, up to reflection,

```math
H=P_0-\tfrac12(x+\sqrt y)^2 P_+
       -\tfrac12(x-\sqrt y)^2 P_-.
```

There is at most one positive eigenvalue. We certify that the positive trace is bounded above by

```math
q(x)=1.316-1.054x+0.335x^2.
```

This polynomial is everywhere positive. Outcomes with zero central amplitude have no positive trace. Completeness gives $`\sum z_0^2=1`$ and $`\sum z_0^2x=r`$. The sum of $`z_0^2 x^2`$ over nonzero central amplitudes is at most $`(1+t_*)/2`$, since a zero central amplitude could still carry part of the even norm. The resulting bound is

```math
P_{\to}\le\frac{1+1.316-1.054r+0.335(1+t_*)/2}{2}
\lt0.871139174.
```

Here the baseline is always guessing wide. Each branch improves it by half the positive trace of its unscaled difference. The price of the quadratic can be summed without optimizing over measurements.

## Why the quadratic works

It suffices to prove $`\det(qI-H)\gt0`$ on the three-dimensional span, since two eigenvalues of $`H`$ are nonpositive. Expanding by principal minors of the weighted Gram matrix gives, with $`S=x^2+y`$,

```math
\begin{aligned}
\det(qI-H)&=q^2(q+S-1)-(1-r^2)qS\\
&\quad+\tfrac14(x^2-y)^2 J,\\
J&=(1-t_*^2)q-(1-t_*)(1-r^2)^2.
\end{aligned}
```

The factor in the constant term of $`J`$ is the three-ket Gram determinant. Use the degree 13 and 12 alternating Taylor sums for $`r`$ as lower and upper bounds. They imply

```math
1-r^2\lt0.43022,\qquad J/4\ge C_q=0.22365 q-1/32\gt0.
```

Writing $`j=0.43022`$, the determinant is bounded below by $`A+By+C_q y^2`$, where

```math
\begin{aligned}
A&=q^2(q+x^2-1)-jqx^2+C_qx^4,\\
B&=q^2-jq-2C_qx^2,\\
D&=(4AC_q-B^2)/q.
\end{aligned}
```

The last expression is a polynomial, as the checker verifies by multiplication. On the middle interval the signs of $`A,B`$ suffice for $`y\ge0`$. On the outer intervals positivity of $`D`$ suffices by completing the square.

| Polynomial proved positive | Intervals checked separately |
| --- | --- |
| A | [−1, 0.62], [0.62, 0.8] |
| B | [−1, 0.8] |
| D | (−∞, −1], [0.8, 1.44], [1.44, ∞) |

On a bounded interval $`[a,b]`$, substitute $`x=(a+bu)/(1+u)`$ and multiply by $`(1+u)^d`$ where $`d`$ is the degree. On the rays substitute the endpoint minus or plus $`u`$. In each case $`u\ge0`$ and every transformed coefficient exceeds 0.00068. The leading coefficient also checks the missing right endpoint of the rational substitution. This finite test covers the entire continuum.

For the joint score use $`C=r^2`$ and $`V=(1+t_*^2)/2`$ in the [eigenvalue equation](reduction.md#the-collective-decision). The same rational enclosures make its polynomial negative at $`2(0.875485178)-1`$. Thus the joint score is above **0.875485178** and the limiting success difference exceeds **0.004346004**. This is a certified lower bound on the advantage. The optimal one-way measurement could perform worse than its upper bound.
