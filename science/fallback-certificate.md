# The best fallback at optimal survival

In the [flagged two-half test](flagged-erasure.md), let $`F_*`$ be the largest erasure success among instruments attaining the joint survival optimum $`S_*`$. Then

```math
0.843142646022295828 \lt F_* \lt 0.843142646022295830.
```

The key is to bound the gain from each erased record by an affine function of two quantities whose means are fixed. Four records meet the bound exactly. This proves both the fallback optimum and the attainability of $`S_*`$ with a qubit.

## What one record can reveal

Use the [survival equality conditions](flagged-erasure.md). Here $`v=(p+m)/2`$, $`r=(p-m)/2`$, $`T=[z\ v\ r]`$, $`h=g^2`$, $`A=\|v\|^2`$, and $`B=\|r\|^2`$. For a nonzero refined effect $`M`$, write $`N=\mathrm{Re}(T^\dagger M T)`$ and $`\mu=N_{11}\gt0`$. The conditions give

```math
\frac{N}{\mu}=
\begin{pmatrix}
1 & d & uy\\
d & e & y\\
uy & y & f
\end{pmatrix},
\qquad d=q(1+Ae+Bf),
```

where $`u=k/g`$ and $`q=g/J`$. Under the weights $`\mu`$, completeness fixes the means of $`e,f,y,d`$ at $`A,B,0,g`$, respectively. We allow any positive semidefinite matrix of this form for the upper bound, including those of rank three.

Put $`t=\sqrt e`$. Positivity gives $`0\lt d\le t`$, so $`0\le f\le f_{\max}(t)`$ with

```math
f_{\max}(t)=\frac{t/q-1-At^2}{B}.
```

The roots $`t_0,t_+`$ of this quadratic bound the allowed interval. Write $`f=w f_{\max}(t)`$ with $`0\le w\le1`$. Where the maximum is zero, any $`w`$ represents the same point. The remaining useful restrictions come from a principal minor and the determinant,

```math
\begin{aligned}
D &= 1-2ud+u^2e=(1-ud)^2+u^2(e-d^2),\\
y^2 &\le ef,\qquad Dy^2\le f(e-d^2).
\end{aligned}
```

In particular $`D(ef-y^2)\ge f(d-ue)^2`$. Keeping this inequality free of division will let us cover $`D=0`$.

## The erasure decision and an affine upper bound

Set $`s=e+f`$. The record probabilities on $`z,p,m`$ are $`\mu`$, $`\mu(s+2y)`$, and $`\mu(s-2y)`$. On erasure the receiver has only the second half and this record. Dividing its weighted contrast by $`\mu/2`$ gives

```math
H=\Pi(z)-\tfrac12(s+2y)\Pi(p)-\tfrac12(s-2y)\Pi(m).
```

The two negative terms leave at most one positive eigenvalue. Using $`\langle p,m\rangle=A-B`$ and $`\langle z,p\rangle=\langle z,m\rangle=g`$, expansion of $`P(x)=\det(xI-H)`$ gives

```math
\begin{aligned}
c &= B[(x-1)A+h],\\
P(x) &= x(x-1)(x+s)+hsx+c(s^2-4y^2).
\end{aligned}
```

For $`x\gt0`$, the two nonpositive eigenvalues contribute strictly positive factors to the determinant. Hence $`P(x)\ge0`$ bounds the record's gain over always guessing wide by $`\mu x/2`$.

For $`c\gt0`$, use $`s^2-4y^2=(e-f)^2+4(ef-y^2)`$ to obtain two tests independent of $`y`$,

```math
\begin{aligned}
P(x)&\ge L=x(x-1)(x+s)+hsx+c(e-f)^2,\\
DP(x)&\ge G=DL+4cf(d-ue)^2.
\end{aligned}
```

At the left endpoint $`e_0=t_0^2`$, one has $`f=y=0`$. Let $`X_0`$ be the positive root of

```math
X^2-(1-Ae_0)X-(A-h)e_0=0.
```

Choose a plane through this first contact,

```math
x=X_0+a(e-e_0)+bf.
```

The slopes are approximately $`a=0.19029174234`$ and $`b=-0.50764059187`$. The [contact equations and sign checks](#certifying-the-plane) below specify the exact slopes and prove $`x,c\gt0`$ and $`P(x)\ge0`$ throughout the domain. Adding the gain bounds to the baseline success of one half yields

```math
F_*\le \tfrac12[1+X_0+a(A-e_0)+bB].
```

## Four records attain the bound

The plane meets the positive eigenvalue at three types of record. Values in the table are rounded. The two signs in the last row are separate records, each with half the indicated mass.

| Type | $`t`$ | $`w`$ | Total mass $`\mu_i`$ | $`y`$ |
| --- | ---: | ---: | ---: | --- |
| 0 | 0.603366564450 | 0 | 0.788597645246 | 0 |
| 1 | 1.247454078022 | 1 | 0.169951001607 | 0 |
| 2 | 1.634702477696 | 0.937993613125 | 0.041451353147 | $`\pm\sqrt{f(e-d^2)/D}`$ |

At the exact points $`(t_i,w_i)`$, put $`e_i=t_i^2`$ and $`f_i=w_i f_{\max}(t_i)`$. Solve

```math
\sum_i\mu_i=1,\qquad
\sum_i\mu_i e_i=A,\qquad
\sum_i\mu_i f_i=B.
```

The checker verifies a nonzero determinant, positive masses and $`D\gt0`$ at all three contacts. The signs cancel the mean of $`y`$, and the formula for $`d`$ gives mean $`q(1+A^2+B^2)=g`$. Thus the four weighted matrices $`N`$ sum to $`T^\dagger T`$.

For types 0 and 1, $`d=t`$ and $`y=0`$, giving ranks one and two, respectively. Type 2 has $`e\gt d^2`$. Its Schur complement after the first entry has positive first diagonal and zero determinant by $`Dy^2=f(e-d^2)`$. Each sign therefore gives a positive semidefinite matrix of rank two. All four records saturate the determinant inequality, so $`DP(x)=G=0`$ there. Since $`x,D\gt0`$, the positive eigenvalue is exactly $`x`$.

Use real physical effects $`M=(T^{-1})^\dagger N T^{-1}`$. They sum to identity and factor as $`K^\dagger K`$ with at most two rows per record. The real matrices satisfy both survival orthogonality equations, so a qubit suffices to attain the joint score. On loss the baseline plus the four gains equals the affine upper bound. This also supplies the instrument for the [two-row perturbation](flagged-erasure.md).

## Certifying the plane

The [interval checker](../verification/erasure_endpoint.py) uses only the Python standard library. From the repository root run

```sh
python3 verification/erasure_endpoint.py
```

The proof checks the exact contact locations and the signs between them. The rounded table alone would leave both questions open.

### Determine the contacts

After substituting the plane and $`f=w f_{\max}(t)`$, regard $`G`$ as a polynomial in $`t,w`$. The second contact lies on the top edge, so tangency is required along that edge. At the interior contact both partial derivatives vanish. With unknowns $`(a,b,t_1,t_2,w_2)`$, the five components of $`\mathcal H=0`$ are given by

```math
\begin{aligned}
G(t_1,1)&=G_t(t_1,1)=0,\\
G(t_2,w_2)&=G_t(t_2,w_2)=G_w(t_2,w_2)=0.
\end{aligned}
```

The checker encloses $`g`$ by the alternating exponential sums through orders 39 and 40. It rounds interval operations outward on a $`10^{-74}`$ grid. Use the center $`v_0`$ and fixed matrix $`M_0`$ in the script and take the closed sup-norm box of radius $`\rho=10^{-32}`$ about that center. For $`\Phi(v)=v-M_0\mathcal H(v)`$ the verified inequalities are

```math
\begin{aligned}
\|\Phi(v_0)-v_0\|_\infty &\lt \rho/4,\\
\sup_v\|I-M_0\mathcal H'(v)\|_\infty &\lt 1/2.
\end{aligned}
```

The supremum runs over the box, and the matrix norm is the maximum absolute row sum. These inequalities make the map a contraction into the box. The second inequality implies that $`M_0\mathcal H'(v)`$, hence $`M_0`$, is invertible. The unique fixed point in the box solves the five equations.

### Check signs near tangencies

Extend the contact intervals by $`10^{-11}`$ in each coordinate, clipping at the top edge. Both rectangles have $`ut\lt1`$, hence $`D\ge(1-ut)^2\gt0`$.

- At type 1, $`G_w\lt0`$ places the minimum on the top edge. There $`G_{tt}\gt0`$, so the stationary contact is the minimum and has value zero.
- At type 2, $`G_{tt}\gt0`$ and $`G_{tt}G_{ww}-G_{tw}^2\gt0`$ throughout the rectangle. The Hessian is positive definite, so its stationary contact also gives a minimum of zero.

### Cover the entire domain

Use the scalar coordinate $`z=(t-t_0)/(t_+-t_0)`$ for this subdivision. At $`z=0`$, $`f=0`$, $`d=t_0`$ and $`x=X_0`$. Directly,

```math
L=(x+Be_0)[x^2-(1-Ae_0)x-(A-h)e_0].
```

Thus $`G(0,w)=0`$ identically in these coordinates. The exact identity permits dividing the polynomial by $`z`$ even though the computed constant coefficients have interval width.

On every rectangle in the unit square the checker proves $`x,c\gt0`$ and at least one of the following facts.

- $`L\gt0`$, sufficient even at $`D=0`$.
- $`G/z\gt0`$. For $`z\gt0`$ this gives $`G\gt0`$ and forces $`D\gt0`$, since $`D=0`$ would imply $`d=ue`$ and $`G=0`$. At $`z=0`$ the first contact already gives equality.
- The whole rectangle lies inside one of the two verified neighborhoods.

For a polynomial of bidegree $`(n,m)`$, the monomial $`z^i w^j`$ contributes to Bernstein coefficient $`(k,l)`$ with multiplier

```math
\frac{\binom{k}{i}\binom{l}{j}}{\binom{n}{i}\binom{m}{j}}.
```

The basis functions are nonnegative and sum to one. Positive lower bounds on all coefficients thus certify strict positivity throughout a rectangle. The checker subdivides by de Casteljau bisection, alternating axes and carrying integer lower bounds with a common positive scale. The final cover has **519 leaves** with maximum depth **77**. Five leaves use the local derivative tests. This proves the gain bound over the full continuum and completes the matching construction.

Return to [the flagged two-half comparison](flagged-erasure.md) or the [classical receiver bound](certificate.md).
