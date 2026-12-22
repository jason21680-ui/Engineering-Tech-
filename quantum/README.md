# Quantum speed limits | Numerical tests

How quickly can a state reach a given fidelity if both mean energy and variance are fixed? The script normalizes mean energy to one and tests a proposed lower bound as a function of fidelity and relative energy spread.

From this folder in a Python virtual environment, run

```sh
python3 -m pip install -r requirements.txt
python3 qsl_verify.py
```

The seeded run tested 300,000 random states. No time fell below the candidate bound by more than 1e-9. The smallest numerical slack was about −3.3e−15. A separate sweep ran 25 finite-grid linear programs. The final lines track a three-level example as the upper energy increases.

Finite grids and random trials can miss counterexamples. The experiment alone establishes neither a general proof nor novelty.
