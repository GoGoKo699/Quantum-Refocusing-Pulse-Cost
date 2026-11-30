# Finite-width controls

Two bounds address different questions. A stability bound compares the compiled schedule with a shaped-pulse implementation. A converse measures the amount of transverse drive needed by arbitrary continuous controls when the unwanted interactions remain active.

## Error from drift during a shaped pulse

Let the free windows total $`T_{\mathrm f}`$. Replace the instantaneous pulse layers of a sign schedule by disjoint control windows whose union has physical duration $`W`$. On each window the prescribed local control would implement the intended product of $`X`$ gates up to phase if the drift were paused. This specifies the ideal net action and permits different pulse shapes on different sites. Outside these windows there is no drive. The total wall time is $`T_{\mathrm f}+W`$.

Compare two evolutions with identical controls and the same wall time. The reference evolution pauses the drift in the control windows and therefore realizes exactly the sign schedule at free time $`T_{\mathrm f}`$. In the actual evolution the full drift $`H(J)=H_0+H_{\mathrm s}(J)`$ remains on. For any bounded, integrable Hamiltonians with propagators $`U,V`$, the interaction-picture identity gives

```math
\|U(T)-V(T)\|_{\mathrm{op}}
\le\int_0^T\|H_U(t)-H_V(t)\|_{\mathrm{op}}\,dt.
```

Here the Hamiltonian difference is $`H(J)`$ only during the control windows. A global phase in the net control pulses does not change the channel. With a compiled schedule of tolerance $`\epsilon`$, the resulting half diamond error against $`e^{-iT_{\mathrm f}H_0}`$ is at most

```math
\min\!\left\{1,
W\|H(J)\|_{\mathrm{op}}+T_{\mathrm f}\epsilon\|J\|_1\right\}.
```

The term $`W`$ is the duration of the union of pulse windows. Concurrent site controls use one window while each site still charges an addressed pulse. If each of at most $`D`$ layers has duration no more than $`w`$, then $`W\le Dw`$. If the wall time is fixed at $`T`$ and the target is $`e^{-iTH_0}`$, the sign schedule instead obtains $`T_{\mathrm f}=T-W`$ of full pair evolution, so add $`W\|H_0\|_{\mathrm{op}}`$ to account for the missing pair angle. When the reference Pauli action is exact and all drift can be switched off in practice, the first error term vanishes.

This comparison includes interactions during the pulse. It has no small-angle or commuting-drive assumption. It can be loose when the sum of interaction strengths grows with the array size. Guarantees about waveform calibration, leakage or which pulses can run concurrently require their own device model.

## Lower bound on continuous transverse drive

Assume a wall time $`T`$ with always-on static drift, only local control, and independently unknown cross-pair edges. Write the local control Hamiltonian acting on qubit $`i`$ as

```math
h_i(t)=\tfrac12\left(\Omega_{ix}(t)X_i+\Omega_{iy}(t)Y_i+\Omega_{iz}(t)Z_i\right).
```

At zero spectators the propagator still factors across the pairs. For a site $`i`$ in pair $`b`$, set $`A_i(t)=U_b^0(t)^\dagger Z_iU_b^0(t)`$. Its derivative comes entirely from $`h_i(t)`$, since all other baseline terms commute with the laboratory $`Z_i`$. Using the normalized pair Hilbert–Schmidt norm gives

```math
\|\dot A_i(t)\|_{\mathrm{HS},\mathrm n}
=\|i[h_i(t),Z_i]\|_{\mathrm{HS},\mathrm n}
=\sqrt{\Omega_{ix}(t)^2+\Omega_{iy}(t)^2}.
```

The total path length $`L=\sum_i\int_0^T\|\dot A_i(t)\|_{\mathrm{HS},\mathrm n}\,dt`$ is therefore the integrated transverse drive in radians, summed over sites. Time normalization $`s=t/T`$ preserves this length. If the zero-spectator baseline is the target $`ZZ`$ layer up to phase, every path closes. The same conclusion holds whenever the baseline commutes with each laboratory $`Z_i`$. For a general baseline, extend each path periodically and count a chord of length $`d_i=\|A_i(T)-A_i(0)\|_{\mathrm{HS},\mathrm n}`$ at the seam. The added length then accounts for all boundary discontinuities.

The derivative and trace estimates of the [pulse converse](pulse-converse.md) use the response relative to the actual zero-spectator baseline and therefore still hold. To bound projection loss for any path of bounded variation, let $`\mu`$ be its length measure on the time circle, including the seam chord if present. On a cell $`I=[a,a+h]`$, two points separated along the cell satisfy $`\|A(s)-A(u)\|^2\le2\mu([s,u])`$: their chord has length at most two and no more than the variation between them. The cell-mean identity gives

```math
\int_I\|A(s)-\bar A_I\|^2\,ds
\le \frac{2}{h}\int_I (v-a)(a+h-v)\,d\mu(v).
```

A uniformly shifted time grid gives expected total loss at most $`(L_i+d_i)/(3m)`$ for the site, where $`L_i`$ is its drive area. The rigorous loss bound follows by integrating cell contributions over the grid shift, since each point has a uniform offset within its cell. Select and average transversals as in the instantaneous proof. For every positive integer $`m`$ and per-edge weak response at most $`\epsilon`$, the result is

```math
L+\sum_i d_i
\ge 6m\left[r-\sqrt{mr\bigl(1+(r-1)\epsilon^2\bigr)}\right].
```

At exact response cancellation the square root can be replaced by $`m`$. For a closed baseline this gives $`L\ge 6\lfloor r^2/4\rfloor`$ radians at zero tolerance. For a perfectly closed instantaneous schedule, the same argument can charge at most two units of path length per jump, recovering the instantaneous lower bound.

The continuous statement bounds drive area. If the available transverse amplitude summed across sites is at most $`B`$ at every time, then $`L\le BT`$, so the bound also supplies a time constraint. A pulse count follows only after bounding the transverse area the hardware can supply per addressed pulse. These conditions are separate from the sign-table compiler and its ideal timing.
