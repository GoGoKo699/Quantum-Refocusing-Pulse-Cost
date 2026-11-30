# Scientific account

This project studies the total number of addressed one-qubit operations needed to implement a layer of native $`ZZ`$ gates while suppressing static spectator couplings. Each qubit belongs to a designated pair. The target retains each pair's native interaction for the full free-evolution time. The schedule can use the pairing alone, without the numerical values of the couplings.

- [Model and guarantees](model.md) defines the gate task, error measures and resources.
- [Pulse lower bounds](pulse-converse.md) covers arbitrary pulse timings and axes, including fixed nonzero target interactions during the control cycle.
- [Schedule construction and gate error](compiler.md) gives exact Walsh schedules, approximate Kerdock schedules, fixed-tolerance schedules, and the error of the resulting gate layer.
- [Finite-width controls](finite-width.md) gives a simulation bound for shaped pulses and a separate lower bound on integrated transverse drive.
