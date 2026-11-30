# Verification

Run these commands from the repository root with Python 3.10 or later.

```sh
python3 verification/verify.py
python3 verification/refocusing.py 5 0 --show-pulses
python3 verification/refocusing.py 65 1/4
```

The scheduler labels designated pairs `(0, 1), (2, 3), ...` and accepts the number of pairs and an exact rational tolerance. Each line from `--show-pulses` gives the time as a fraction of the total free-evolution duration `T` and the physical qubits that receive an instantaneous `X` at that time. Pulse counts include each addressed qubit and the closing boundary at `T`. The five-pair exact example uses 36 local pulses in eight intervals. The 65-pair approximate example uses 1,040 local pulses in 16 intervals, with maximum unwanted overlap (1/4).

The standard-library verifier checks Walsh orthogonality, the full real Kerdock Gram matrices at 4, 16, and 64 intervals, and pulse counts and frame closure. It independently simulates each of the 1,024 computational-basis inputs for two five-pair schedules with signed, nonuniform rational couplings. It integrates the shifted-grid projection loss exactly on separate unequal-duration schedules and checks the loss bound, including a case that saturates it. See the [scientific account](../science/README.md) for the proof over all parameters in the stated regime.

## Calibrated gate synthesis

```sh
python3 verification/verify_calibrated_gates.py
```

The companion check covers finite instances of the [calibrated gate analysis](../science/calibrated-gates.md), which programs independent matching angles from fixed-time calibration data. The linked proof gives the assumptions on the synthesis duration and the shot-count guarantees.
