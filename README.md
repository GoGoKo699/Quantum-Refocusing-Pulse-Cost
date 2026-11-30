# Quantum Refocusing Pulse Cost

**How many local pulses does it take to run a layer of parallel ZZ gates on a processor with unwanted always-on ZZ couplings?** For $`r`$ disjoint target pairs in a dense array, exact cancellation of all cross-pair couplings requires a quadratic number of addressed single-qubit pulses. Allowing a small residual on each cross-pair edge gives a matching pulse-count tradeoff.

| Task | Guarantee |
| --- | --- |
| Suppress every cross-pair term exactly | The minimum pulse count is $`\Theta(r^2)`$. The lower bound allows arbitrary instantaneous local rotations and unequal free-evolution intervals. |
| Leave at most an $`\varepsilon`$ fraction of each unwanted coefficient | For $`0\leq\varepsilon\leq\min(1/2,r^{-1/4})`$, the optimal order is $`\Theta\!\left(r^2/(1+r\varepsilon^2)\right)`$. The converse uses the response to each individual weak spectator coupling. The compiled schedule bounds the residual coefficient exactly. |
| Account for pulses with nonzero duration | An operator-path bound limits the integrated transverse control required. A separate error budget bounds the deviation of shaped pulses from the ideal schedule. |

The desired ZZ evolution on each pair runs for the entire ideal free-evolution time. The construction leaves the pair's native angle intact. It needs no ancillas, measurement, or feedback.

## Run the parallel gate layer

1. Supply the disjoint target pairs, free-evolution time, and per-edge residual tolerance. The input may be an arbitrary quantum state, including one entangled with a reference.
2. Compile one sign row per pair. Use distinct Walsh rows for exact cancellation and binary Kerdock rows for the approximate regime. Apply the same row to both qubits in a pair.
3. Divide the free-evolution time into equal slots. Apply a local $`X`$ on each qubit whose sign changes between slots. Apply the final flips to bring every qubit back to its original frame. The output is the parallel native gate layer with the stated residual ZZ evolution.

One flipped pair uses two addressed pulses. For cross-pair coupling vector $`J`$ and free time $`T`$, the constructed unitary has half-diamond error

```math
d_\diamond(U,U_{\mathrm{pair}})\leq \min(1,T\varepsilon\lVert J\rVert_1).
```

The tolerance controls each coefficient, so the aggregate error still depends on the total coupling strength.

## Read the science

| Question | Account |
| --- | --- |
| Which controls, interactions, and error metrics are compared? | [Model](science/model.md) |
| Why can neither arbitrary timing nor a different pulse axis beat the ideal bound? | [Pulse-count converse](science/pulse-converse.md) |
| How do Walsh and Kerdock signs compile to a gate layer? | [Constructive compiler](science/compiler.md) |
| What survives when pulses take time? | [Finite-width controls](science/finite-width.md) |

See the [scientific overview](science/README.md) and [related work](references/RELATED_WORK.md) for the relationship to selective recoupling, chromatic dynamical decoupling, and parallel trapped-ion gates.

## Program independent ZZ angles

The sister project [Single-Time-Ising-Calibration](https://github.com/GoGoKo699/Single-Time-Ising-Calibration) estimates the native pair strengths from repeated preparations at one calibration duration. The [calibrated gate compiler](science/calibrated-gates.md) uses those estimates to choose an angle for each pair and cancels the spectator interactions in each refocused stage. Its resource account compares the calibration shots needed for one global half-diamond tolerance across short-duration arbitrary-axis controls and longer composite controls.

## Verify and learn

Run `python3 verification/verify.py` for the refocusing checks and `python3 verification/verify_calibrated_gates.py` for the calibrated compiler checks. The [verification guide](verification/README.md) also shows how to compile a schedule. The [learning route](learning/README.md) connects the proofs and circuits to John Watrous's *The Theory of Quantum Information* through [30 milestones](learning/MILESTONES.md).

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
