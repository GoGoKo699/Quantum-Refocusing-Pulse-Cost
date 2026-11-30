# Pulse lower bounds

## From arbitrary local rotations to time-dependent operators

Let $`U^0(t)=\bigotimes_b U_b^0(t)`$ denote the propagator with all spectator couplings set to zero. It factors because the baseline drift and every permitted control act inside individual pairs. Normalize time to $`s=t/T\in[0,1]`$. For $`i`$ in pair $`b`$, set

```math
A_i(s)=U_b^0(Ts)^\dagger Z_i U_b^0(Ts).
```

Use the real Hilbert space of traceless Hermitian operators on pair $`b`$ with inner product $`\langle A,B\rangle=\operatorname{tr}(AB)/4`$. Each $`A_i(s)`$ has norm one. During free evolution, the laboratory-frame pair Hamiltonian commutes with $`Z_i`$. A pulse on the partner of $`i`$ also commutes with $`Z_i`$. Since both operations multiply $`U_b^0`$ on the left, each leaves $`A_i`$ unchanged. An addressed pulse on $`i`$ can change $`A_i`$. The endpoint closes because the target pair propagator commutes with $`Z_i`$. Pulses at either endpoint contribute to the total available jump count on the time circle.

Differentiating the propagator at zero spectators gives the response on a cross-pair edge

```math
M_{ij}=\int_0^1 A_i(s)\otimes A_j(s)\,ds.
```

The operator acts on the two touched pairs, with identity on all remaining pairs. The normalized Hilbert–Schmidt norm is unchanged by tensoring these identities. The response formula uses the actual baseline evolution, so the $`K_b`$ can be fixed and nonzero. The same formula proves that exact spectator cancellation up to a coupling-dependent scalar phase implies $`M_{ij}=0`$, since $`M_{ij}`$ is traceless.

## A projection that charges changes on the time circle

Select one site from every pair. For this transversal $`S`$, expand $`A_i(s)`$ in an orthonormal traceless Hermitian basis for its pair and call the 15 resulting real functions $`f_{i,a}(s)`$. Introduce the positive finite-rank operator on real $`L^2([0,1])`$

```math
Q=\sum_{i\in S}\sum_a |f_{i,a}\rangle\langle f_{i,a}|.
```

The trace equals $`r`$, since every operator path has pointwise unit norm. For distinct selected sites, the squared sum of their coordinate overlaps is $`\|M_{ij}\|_{\mathrm{HS},\mathrm{n}}^2`$. For the same site, the sum is at most one because that site's covariance is a positive matrix of trace one. Consequently

```math
\operatorname{tr}(Q^2)\le r\bigl[1+(r-1)\epsilon^2\bigr].
```

Let $`\Pi_m`$ project onto step functions on $`m`$ equal cells of the time circle. Then $`\operatorname{tr}(\Pi_m Q)\le\sqrt{m\operatorname{tr}(Q^2)}`$ by Hilbert–Schmidt Cauchy–Schwarz. At $`\epsilon=0`$, the coordinate subspaces of distinct sites are orthogonal and the positive operator from one site has operator norm at most its trace of one. Thus $`Q\le I`$ and the sharper bound is $`\operatorname{tr}(\Pi_mQ)\le m`$.

Consider one vector-valued unit path $`A`$ and one cell $`I=[a,a+h]`$, with $`h=1/m`$. Write $`\bar A_I`$ for its cell mean. The mean-squared projection loss on the cell has the exact identity

```math
\int_I\|A(s)-\bar A_I\|^2ds
=\frac{1}{2h}\int_I\int_I\|A(s)-A(u)\|^2\,ds\,du.
```

For an instantaneous pulse schedule, the squared difference vanishes if there are no jumps between $`s`$ and $`u`$, and is at most four otherwise. Bounding it by four times the number of jumps between those times gives a contribution of at most $`4(\tau-a)(a+h-\tau)/h`$ from a jump at $`\tau`$. Average over a uniform shift of the whole grid through one cell width. Each jump has a uniform position inside its cell and contributes at most $`2/(3m)`$ in expectation. Successive pulses at the same time can be charged individually even if their net change is smaller.

If $`P_S`$ counts the addressed pulses on the selected sites, the average total loss is at most $`2P_S/(3m)`$. The trace bound controls this loss from below for every shift. Averaging also over all transversals gives $`\mathbb{E}_S P_S=P/2`$. Therefore for every positive integer $`m`$,

```math
P\ge 3m\left[r-\sqrt{mr\bigl(1+(r-1)\epsilon^2\bigr)}\right].
```

At $`\epsilon=0`$ this strengthens to $`P\ge 3m(r-m)`$. The integer maximizer gives $`P\ge 3\lfloor r^2/4\rfloor`$. The lower bounds impose no restriction on pulse axes, simultaneous control, or the number or duration of free intervals.

## Optimizing the projection size

Set $`a=1+(r-1)\epsilon^2`$. If $`r/a\ge 4`$, take $`m=\lfloor r/(4a)\rfloor`$. Then $`m\ge r/(8a)`$ and $`\sqrt{mra}\le r/2`$, so $`P\ge 3r^2/(16a)`$. If $`r/a<4`$ and $`\epsilon<1`$, at most one site of any transversal can have no addressed pulses. Two such sites would have constant operator paths, giving a cross-edge response of norm one. Each transversal then costs at least $`r-1`$ pulses, and the physical cost is at least $`2(r-1)`$. Together these yield a uniform $`\Omega(r^2/(1+r\epsilon^2))`$ converse for $`0\le\epsilon\le 1/2`$.

## Packing argument for sign controls

For sign controls the normalized disagreement time between distinct paths in a transversal is at least $`(1-\epsilon)/2\ge1/4`$. At least $`r/2`$ sites have no more than $`K=\lceil2P_S/r\rceil`$ pulses each. Round each jump time on those sites to the nearest point of a common grid with $`m=\max\{1,\lceil16K\rceil\}`$ cells. Disagreement between a path and its rounding has measure at most $`K/m`$. Two such paths cannot round to the same pattern, since their original disagreement would then be at most $`2K/m<1/4`$. There are at most $`2^m`$ rounded sign patterns. This yields $`P_S=\Omega(r\log r)`$, hence $`P=\Omega(r\log r)`$ in the sign-control model for $`0\le\epsilon\le1/2`$.
