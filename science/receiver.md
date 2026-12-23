# One qubit between photons

The receiver uses a pilot to aim a mode sorter. On a hit it couples two spatial modes to a memory qubit, measures one output bit and keeps the other output coherent. The classical record sets the next gate. We first establish the optical interface and then specify those gates.

## Pay for centering

Use $`m=\lceil N^{5/6}\rceil`$ photons for direct position detection, translate subsequent photons by the negative sample mean, and write $`r`$ for the residual centroid. For each row

```math
\mathbb E r^2=(1/4+v)/m.
```

The distribution of the error is independent of the unknown translation. On each subsequent photon measure membership in the plane spanned by $`|1\rangle,F`$ from the [reduction](reduction.md). Preserve the state inside that plane on a hit. A miss leaves the memory unchanged. For a true offset $`X`$, writing $`x=X+r`$, the unnormalized hit has coordinates

```math
e^{-x^2/2}\left(x,\frac{x^2-v}{\sqrt{2+v^2}}\right).
```

At exact centering both source points give the same ray $`D_t`$, since $`X^2-v=tX`$. Subtracting the common width in the second coordinate is essential. With imperfect centering the discrepancy in the numerator is

```math
x^2-v-tx=r(2X-t+r).
```

Put $`n=N-m`$, $`b=N^{-1/6}`$ and $`K=\lfloor(1-b)nv\rfloor`$. Use the first $`K`$ hits. If there are fewer, guess fairly. Also guess if the budget gives no positive target. Neither the arrival pattern nor the pilot is used to change the priors for the final test.

For $`|r|\le\epsilon`$, let $`R`$ be the largest absolute value of $`X/\epsilon`$ across the rows. The hit probability $`p`$, conditioned on the pilot and row, satisfies

```math
p\ge e^{-(R+1)^2\epsilon^2}(v+r^2).
```

This uses just the first component. Eventually $`p\ge(1-b/2)v`$, so binomial lower-tail concentration gives a shortage probability at most $`\exp(-b^2 nv/8)`$. The discarded pilot event has probability at most $`(1/4+v)/(m\epsilon^2)`$. Both bounds vanish.

Let $`\omega`$ be the normalized mixed hit state. Projecting the two amplitudes onto the ray perpendicular to $`D_t`$ gives

```math
1-\langle D_t|\omega|D_t\rangle
\le \frac{r^2(2R+w+1)^2\epsilon^2}{2p}.
```

Given a row and pilot, the retained hits are independent copies of $`\omega`$ even conditioned on any particular sufficient hit pattern. The trace distance to the ideal product is at most

```math
\sqrt{K(1-\langle D_t|\omega|D_t\rangle)}.
```

This follows from fidelity with a pure state and $`1-a^K\le K(1-a)`$ for $`0\le a\le1`$. Averaging costs $`O(\sqrt{K/m})=O(N^{-1/6})`$. We compare each row separately, charging shortages and the bad pilot event in full. Thus treating the hits as ideal during gate design is valid for the limiting score. The deterministic target makes the last required gate identifiable online.

## The decision to preserve

On each ideal hit the three real unit columns are the normalizations of $`(1,0),(1,s),(1,-s)`$, with $`s=w\epsilon/\sqrt{2+v^2}`$. Use $`Z,P,M`$ for their respective $`K`$-fold products. Define $`E,O`$ as in the [collective calculation](reduction.md#the-collective-decision). Now $`C_K=r_K`$ and $`V_K=(1+h_K)/2`$. Set

```math
k=\frac{2C_K}{1+V_K+\sqrt{(1+V_K)^2-4C_K^2}}.
```

The positive ray is $`Z-kE`$. The negative space is spanned by $`E-kZ`$ and $`O`$, omitting a zero vector. Indeed $`C_K(1+k^2)=(1+V_K)k`$, so these spaces are orthogonal and invariant under the difference. The optimal success is $`1-kC_K/2`$. This also covers one hit, when the even plane collapses. As $`K/(Nv)\to1`$, the overlaps converge to $`C,C^4`$ and the score tends to the joint limit.

It suffices to keep the positive ray orthogonal to both negative directions **on every classical branch**. Orthogonality within either sign space is immaterial. If this condition holds at the last hit, a measurement can read the sign exactly on the corresponding eigenvectors. By linearity it implements an optimal test on the original hypotheses.

## A binary instrument for each nonfinal hit

Initialize the memory in $`|0\rangle`$. A classical table has three columns of size two, initially all $`(1,0)`$. They are the unnormalized memory kets conditional on each possible label and the observed branch. A common rescaling is allowed. Individual column normalization would erase likelihoods.

1. Append the incoming signal to each column. The three resulting columns fit inside a real three-dimensional space in four dimensions. Choose an orthonormal frame for this space, extending a smaller span if necessary. Use a fourth vector perpendicular to the frame.
2. Inside the frame find a nonzero traceless real symmetric matrix $`H`$ preserving the two cross inner products at zero when inserted on the current system. The future is untouched. These are two homogeneous real equations on five variables, so a solution always exists.
3. Diagonalize $`H`$ with eigenvalues $`l\le m'\le u`$. Nonzero trace-free $`H`$ has $`l\lt u`$. Put $`a=(u-m')/(u-l)`$. In the frame the effects $`(uI-H)/(u-l)`$ and its complement have diagonal entries $`(1,a,0)`$ and $`(0,1-a,1)`$. Both preserve the two zeros because identity does.
4. Let $`e_0,e_1,e_2`$ be the corresponding eigenvectors in physical coordinates and $`e_3`$ the fourth vector. Use the following rows as a real orthogonal gate, reading the first output bit to choose the pair of rows.

```math
\begin{pmatrix}
e_0^T\\
\sqrt a\,e_1^T+\sqrt{1-a}\,e_3^T\\
e_2^T\\
\sqrt{1-a}\,e_1^T-\sqrt a\,e_3^T
\end{pmatrix}
```

The two remaining amplitudes are a qubit. Apply the selected row pair to all three appended columns for the next table. On the frame the branch effects are precisely those in step 3. The gate is defined even on the unused fourth direction. Any zero-probability ideal branch may be completed with a fair guess on physical inputs.

To implement step 2, write $`A_i`$ for the appended columns in frame coordinates. For $`j`$ future hits let $`G_{i d}`$ be the one-hit inner product raised to power $`j`$. For $`p=(1,-k/2,-k/2)`$ and each of $`q=(-k,1/2,1/2),(0,1/2,-1/2)`$, solve

```math
\sum_{i,d}p_i q_d G_{i d}\,A_i^T H A_d=0.
```

This contracts the entire untouched suffix. At the last hit, with appended columns $`A`$ in physical coordinates, decide narrow on the positive space of

```math
A\,\mathrm{diag}(1,-1/2,-1/2)A^T.
```

The positive and negative images are orthogonal by induction. Each branch therefore loses no trace norm. A four-dimensional projective measurement suffices at the end.

The [implementation](../verification/receiver.py) uses fixed-size matrix operations per hit with powers evaluated from counts. There are $`K-1`$ nonfinal couplings and one final joint readout on a sufficient record. The model permits arbitrary accurate gates, classical arithmetic and mode conversion. It supplies no fault tolerance, gate synthesis bound, or lossless transducer design. The [finite bounds](finite.md) quantify the ideal optical and statistical costs.
