# Model and guarantees

## Native pair gates on a dense array

Partition $`2r`$ qubits into $`r\ge 2`$ designated pairs. Write $`b(i)`$ for the pair containing qubit $`i`$. The static drift is

```math
\begin{aligned}
H(J)&=H_0+H_{\mathrm{s}}(J),\\
H_0&=\sum_{b=1}^r K_bZ_{b,0}Z_{b,1},\\
H_{\mathrm{s}}(J)&=\sum_{i<j:\,b(i)\ne b(j)}J_{ij}Z_iZ_j.
\end{aligned}
```

The $`K_b`$ are fixed and may be nonzero. The $`J_{ij}`$ are unknown. Each cross-pair edge is allowed and its coefficient can vary independently in a neighborhood of zero. The target for duration $`T>0`$ is $`U_\star=e^{-iTH_0}`$. This target specifies simultaneous angles $`TK_b`$. The model gives access to the native coupling and a clock, so implementing the target requires neither a separate estimate of each angle nor the ability to program arbitrary angles.

The instantaneous-control model permits local unitaries at arbitrary times, with arbitrary positive free-evolution intervals. A pulse layer addressing $`k`$ sites costs $`k`$ pulses. The total pulse count $`P`$ includes frame restoration. Parallel depth, free-evolution time and total local pulse count are separate quantities. All schedules are fixed independently of the spectator strengths. There are no ancillas, measurements or feedback.

## Accuracy on one spectator edge

Let $`U(T;J)`$ be the implemented unitary and assume $`U(T;0)=U_\star`$ up to a global phase. For a single cross-pair edge $`ij`$ use $`J=\lambda e_{ij}`$ and define the dimensionless response generator

```math
M_{ij}=\frac{i}{T}U(T;0)^\dagger
\left.\frac{\partial U(T;\lambda e_{ij})}{\partial\lambda}\right|_{\lambda=0}.
```

We measure the generator with the normalized Hilbert–Schmidt norm $`\|A\|_{\mathrm{HS},\mathrm{n}}=(\operatorname{tr}(A^\dagger A)/d)^{1/2}`$ in dimension $`d`$. The per-edge requirement is $`\max_{ij}\|M_{ij}\|_{\mathrm{HS},\mathrm{n}}\le\epsilon`$. Exact cancellation for every admissible spectator vector implies zero response. The proof of the converse uses only this first-order necessary condition.

For the compiled $`X`$ schedules, $`M_{ij}=C_{ij}Z_iZ_j`$ with $`C_{ij}`$ the signed time overlap of the two control patterns. Every drift term stays diagonal in the toggling frame. The same $`C_{ij}`$ therefore controls the exact residual at any spectator strength, including when several spectator edges are present simultaneously. For general local controls, the response bound concerns the derivative at zero spectators.

The response tolerance is measurable in terms of average gate infidelity on one weak test edge. The relative unitary satisfies $`V(\lambda)=U(T;0)^\dagger U(T;\lambda e_{ij})=I-iT\lambda M_{ij}+O(\lambda^2)`$. The generator has trace zero. Unitarity fixes the real trace of the second-order term, giving

```math
1-F_{\mathrm{avg}}(V(\lambda),I)
=\frac{d}{d+1}(T\lambda)^2\|M_{ij}\|_{\mathrm{HS},\mathrm{n}}^2
+O((T\lambda)^3),\qquad d=2^{2r}.
```

## Pulse scales

Let $`P_\star(r,\epsilon)`$ minimize absolute pulse count in the instantaneous model subject to the baseline gate and the per-edge response tolerance. For the range below, both sides use the same response criterion. The constructive side uses the stronger, exact coefficient tolerance.

```math
P_\star(r,\epsilon)=\Theta\!\left(\frac{r^2}{1+r\epsilon^2}\right),
\qquad 0\le \epsilon\le \min\{1/2,r^{-1/4}\}.
```

At zero tolerance, this gives a quadratic pulse cost even if all intervals and axes can be chosen freely. For example, at $`\epsilon=r^{-1/4}`$ and $`r\ge16`$ the schedule costs $`O(r^{3/2})`$ pulses and the converse requires $`\Omega(r^{3/2})`$. For sign controls, the absolute cost is $`\Theta(r\log r)`$ at every fixed $`0<\epsilon\le1/2`$, with an upper-bound constant that depends on $`\epsilon`$. A gap remains when $`\epsilon`$ tends to zero more slowly than $`r^{-1/4}`$.
