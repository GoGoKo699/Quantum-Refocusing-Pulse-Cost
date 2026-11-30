# Related work

## Selective recoupling and pulse counts

Leung, Chuang, Yamaguchi, and Yamamoto [LGYY00] give Hadamard selective recoupling and a quadratic physical pulse upper bound. Assigning identical orthogonal sign rows to the two partners in each desired pair is the same exact recoupling mechanism used here. Votto, Zeiher, and Vermersch [VZV24] use Walsh sign controls, decomposition into matching layers, and average-Hamiltonian analysis for a broader spin model. They also investigate control errors. Bolsmann, Kahan, Bermúdez, and Müller [BKBM26] give the identical-row/orthogonal-row construction for parallel transversal gates in ion arrays. That construction supplies the exact branch of this project's compiler.

Brown and Lidar [BL25] relate parallel sequence depth to graph coloring. Their follow-up [BL26] distinguishes circuit depth, absolute pulse count, and pulse repetition rate. It minimizes the Walsh count for a fixed Hadamard column order and studies full binary and Gray traversals. A Gray traversal can reduce the fraction of active qubit/slot pairs by adding slots. The converse here compares **absolute local operations** and applies to any number and duration of free-evolution intervals. Its approximate version controls the normalized weak response of each unwanted edge, including when a desired ZZ coupling is fixed and nonzero.

Tsunoda et al. [TBJJL20] obtain near-time-optimal control and linear total pulse counts in sparse nearest-neighbor arrays. The lower bound here uses independently variable cross couplings across every pair of target blocks. It does not apply to that sparse support model.

## Finite-field signs and operational measures

The real Kerdock family [CCKS97] supplies flat real orthogonal bases whose cross-basis inner products have constant magnitude. This project uses those signs as a deterministic schedule for bounded spectator coefficients and compares it against a physical resource converse across arbitrary timings. The coding construction is established mathematics. The channel norms and operator-space conventions follow the [Watrous bridge](../learning/ANCHOR_BRIDGE.md).

## Bibliography

| Key | Source |
| --- | --- |
| LGYY00 | D. W. Leung, I. L. Chuang, F. Yamaguchi, and Y. Yamamoto, *Efficient implementation of selective recoupling in heteronuclear spin systems using Hadamard matrices*, [Phys. Rev. A 61, 042310 (2000)](https://doi.org/10.1103/PhysRevA.61.042310). |
| VZV24 | M. Votto, J. Zeiher, and B. Vermersch, *Universal quantum processors in spin systems via robust local pulse sequences*, [arXiv:2311.10600](https://arxiv.org/abs/2311.10600). |
| BKBM26 | K. Bolsmann, A. Kahan, A. Bermúdez, and M. Müller, *Parallel transversal entangling gates for fault-tolerant trapped-ion quantum computing*, [arXiv:2611.25740](https://arxiv.org/abs/2611.25740). |
| BL25 | A. F. Brown and D. A. Lidar, *Efficient chromatic-number-based multiqubit decoherence and crosstalk suppression*, [PRX Quantum (2025)](https://doi.org/10.1103/1d4l-73x6). |
| BL26 | A. F. Brown and D. A. Lidar, *Trading circuit depth for pulse sparsity in chromatic dynamical decoupling*, [arXiv:2609.30175](https://arxiv.org/abs/2609.30175). |
| TBJJL20 | T. Tsunoda, G. Bhole, S. A. Jones, J. A. Jones, and P. J. Leek, *Efficient Hamiltonian programming in qubit arrays with nearest-neighbour couplings*, [Phys. Rev. A 102, 032405 (2020)](https://doi.org/10.1103/PhysRevA.102.032405). |
| CCKS97 | A. R. Calderbank, P. J. Cameron, W. M. Kantor, and J. J. Seidel, *Z₄-Kerdock codes, orthogonal spreads, and extremal Euclidean line-sets*, [Proc. Lond. Math. Soc. 75, 436–480 (1997)](https://doi.org/10.1112/S0024611597000403). |
