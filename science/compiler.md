# Schedule construction and gate error

## Compile a sign table into local pulses

Assign one row $`f_b\in\{+1,-1\}^D`$ to each pair. Use the same row on both sites in the pair. Start every row at $`+1`$, multiplying the entire row by $`-1`$ if needed. Every absolute row correlation survives this multiplication. Divide the free-evolution time $`T`$ into $`D`$ equal windows and apply $`X`$ to both sites of a pair at each sign change, including the closing transition back to the initial sign. The cycle applies at most $`2rD`$ addressed pulses in at most $`D`$ pulse layers and uses no auxiliary qubits or measurements.

Conjugating $`Z_i`$ by the accumulated $`X`$ pulses multiplies it by the current sign. Both signs coincide on a desired pair, so its coupling is retained exactly. At the end of every cycle the control frame is restored. All toggling-frame drifts commute, hence the target-relative unitary and edge correlations are exactly

```math
\begin{aligned}
U_\star^\dagger U(T;J)&=e^{-iTH_{\mathrm{err}}},\\
H_{\mathrm{err}}&=\sum_{i<j:\,b(i)\ne b(j)}J_{ij}C_{b(i)b(j)}Z_iZ_j,\\
C_{bc}&=\frac{1}{D}\sum_{\ell=1}^D f_b(\ell)f_c(\ell).
\end{aligned}
```

## Walsh schedule for exact cancellation

Let $`D=2^{\lceil\log_2 r\rceil}`$. Index the windows by $`x\in\mathbb F_2^{\log_2 D}`$ and assign distinct characters $`f_b(x)=(-1)^{v_b\cdot x}`$. Put $`x=0`$ first. Distinct rows are orthogonal, which cancels all unwanted couplings and costs $`O(r^2)`$ local pulses. If $`D=r`$ and all rows are used, any ordering of the distinct columns has exactly $`r/2`$ sign changes per transition, including the return. This gives $`r^2`$ addressed pulses across $`2r`$ qubits.

## Kerdock schedule for small nonzero tolerance

For each $`D=4^k`$ with $`k\ge1`$, the construction below gives $`D^2/2`$ rows of length $`D`$, with mutual absolute correlation at most $`D^{-1/2}`$. It uses the real Kerdock construction from coding theory.

Let $`F=\mathrm{GF}(2^{2k-1})`$ and let $`\operatorname{Tr}:F\to\mathbb F_2`$ be its field trace. Put $`V=F\oplus\mathbb F_2`$, a binary vector space of dimension $`2k`$. For $`a\in F`$ and $`u=(x,s),v=(y,t)\in V`$, define the bilinear form

```math
B_a(u,v)=\operatorname{Tr}(a^2xy)+\operatorname{Tr}(ax)\operatorname{Tr}(ay)
         +s\operatorname{Tr}(ay)+t\operatorname{Tr}(ax).
```

This form is alternating because $`\operatorname{Tr}(z^2)=\operatorname{Tr}(z)`$. For distinct $`a,b`$ the difference $`B_a+B_b`$ is nondegenerate. To see this, put $`c=a+b`$ and take a vector $`(x,s)`$ in its kernel. Testing against $`(0,1)`$ gives $`\operatorname{Tr}(cx)=0`$, hence $`\operatorname{Tr}(ax)=\operatorname{Tr}(bx)`$. Write this common value as $`\ell`$. Testing against $`(y,0)`$ for all $`y`$ then gives

```math
0=\operatorname{Tr}\!\left([c^2x+(\ell+s)c]y\right)\quad\forall y\in F.
```

The trace pairing is nondegenerate, so $`cx=\ell+s\in\mathbb F_2`$. The field extension degree is odd, and thus $`\operatorname{Tr}`$ is the identity on $`\mathbb F_2`$. Since $`\operatorname{Tr}(cx)=0`$, this forces $`x=0`$ and $`s=0`$.

In any coordinate basis $`(e_j)`$ of $`V`$, form the quadratic refinement $`Q_a(z)=\sum_{i<j}B_a(e_i,e_j)z_i z_j`$. Its polar form is $`B_a`$. For every linear functional $`\beta\in V^*`$, use the sign row

```math
f_{a,\beta}(z)=(-1)^{Q_a(z)+\beta(z)},\qquad z\in V.
```

Place $`z=0`$ first. Rows at fixed $`a`$ are orthogonal by the character sum over $`V`$. For $`a\ne b`$ the dot sum of rows is $`S=\sum_z(-1)^{q(z)}`$, where $`q=Q_a+Q_b+\beta+\gamma`$ has polar form $`B_a+B_b`$. Set the second variable in $`S^2`$ to $`z+w`$. The sum over $`z`$ at fixed $`w`$ vanishes for $`w\ne0`$ by nondegeneracy. The term at $`w=0`$ is $`D`$. This proves $`|S|=\sqrt D`$ and gives the stated correlation after division by $`D`$. There are $`D/2`$ choices for $`a`$ and $`D`$ choices for $`\beta`$.

For $`\epsilon\le r^{-1/2}`$, use the exact Walsh schedule. For $`r^{-1/2}<\epsilon\le\min\{1/2,r^{-1/4}\}`$, take the smallest $`D=4^k`$ at least $`\max\{\epsilon^{-2},\sqrt{2r}\}`$ and use any $`r`$ rows. In this range $`D=O(\epsilon^{-2})`$. The cost is $`O(r\epsilon^{-2})`$ pulses in at most $`D`$ layers, matching the order of the converse. Row construction is offline using binary coordinates and finite-field arithmetic. A verifier can check the complete table by integer dot products before generating the physical pulse list.

## Sign schedules at fixed tolerance

For $`0<\epsilon\le1/2`$, sample an $`r\times D`$ table of independent uniform signs. For any fixed pair of rows, the $`D`$ pointwise products are independent uniform signs. Hoeffding's bound gives a probability at most $`2e^{-D\epsilon^2/2}`$ that their absolute correlation exceeds $`\epsilon`$. With $`D=\lceil2\epsilon^{-2}\log[2r(r-1)]\rceil`$, the probability that a table fails any of its tests is at most $`1/2`$. Generate and check tables offline until one passes. The executed schedule is deterministic once the table is fixed, and the verification costs $`O(r^2D)`$ arithmetic operations per draw. The local pulse cost is $`O(r\epsilon^{-2}\log r)`$. At fixed $`\epsilon`$ it matches the sign-control packing bound in order.

## Gate-level error at finite spectator strengths

Write $`\|J\|_p`$ for the $`\ell_p`$ norm of the unwanted coefficients. If all absolute correlations are at most $`\epsilon`$, the Hamiltonian operator norm is at most $`\epsilon\|J\|_1`$. The half diamond distance of the corresponding unitary channels then obeys

```math
\frac12\|\mathcal U-\mathcal U_\star\|_\diamond
\le\min\{1,T\epsilon\|J\|_1\}.
```

In the maximally mixed state distinct Pauli strings are orthogonal and the error Hamiltonian is traceless. Its eigenvalue variance is exactly $`\sum_{ij}J_{ij}^2C_{b(i)b(j)}^2`$. For independent uniform eigenvalue draws $`E,E'`$, the entanglement infidelity is $`\mathbb E[1-\cos(T(E-E'))]`$. Applying $`1-\cos x\le x^2/2`$ proves

```math
1-F_{\mathrm e}(\mathcal U,\mathcal U_\star)
\le\min\{1,T^2\epsilon^2\|J\|_2^2\}.
```

Average gate infidelity is $`d/(d+1)`$ times entanglement infidelity for $`d=2^{2r}`$. A single nonzero spectator with angle $`\theta=TJ_{ij}C_{b(i)b(j)}`$ has entanglement infidelity $`\sin^2\theta`$ and, for $`|\theta|\le\pi/2`$, half diamond distance $`|\sin\theta|`$. Thus the local residual metric has direct implications for both error measures. The global error bounds retain their explicit dependence on the physical coupling norms.
