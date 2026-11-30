# Learn the refocusing argument

Start with two qubits whose unwanted coupling rotates their joint phase during an idle interval. A local $`X`$ pulse reverses the sign of $`Z`$ at its addressed site. Two equal intervals with opposite coupling signs cancel the rotation. When both qubits receive the pulse, the two sign reversals preserve their interaction. The project turns these two observations into a schedule that preserves any designated matching while suppressing all cross-pair couplings.

The [30-milestone map](MILESTONES.md) builds the argument from a single sign reversal to the resource theorem. The [Watrous bridge](ANCHOR_BRIDGE.md) connects the textbook's operator and channel language to this model. The [scientific account](../science/README.md) gives the exact hypotheses and proofs. The [verifier guide](../verification/README.md) shows how to generate and check a schedule.

## One layer on four qubits

Give qubits 1 and 2 the sign row $`(+,+)`$ and qubits 3 and 4 the row $`(+,-)`$ over two intervals of duration $`T/2`$. Apply $`X`$ to qubits 3 and 4 at the midpoint and at the end. The four local pulses preserve both pair phases because each pair's sign product stays $`+1`$. Every cross-pair sign product has zero time average, so every unwanted phase cancels for any static cross-pair coupling strengths. The final two pulses restore the computational frame.

Scale up by assigning one row per pair. The resulting problem has two separate costs: the free intervals in the schedule and the total number of local pulse addresses at their boundaries. The [compiler](../science/compiler.md) constructs suitable rows. The [converse](../science/pulse-converse.md) proves that arbitrary local rotation axes and unequal times have a matching-order pulse cost in the specified tolerance range.
