# Engineering-Tech- · Chemical tracers

Can a distribution of cleaved tips reveal uneven treatment when two runs have the same mean? The four-arm model explores that question. The six-arm revision tests how much measurement error can hide an out-of-range population.

These are theoretical models with simulated readings. The checks verify calculations. Experimental validation of the compounds, tip independence and instrument response remains open.

## Reproduce both studies

From the repository root, use Python 3.9 or later with the standard library and assertions enabled.

```sh
python3 four_arm/verify_probe.py
python3 six_arm/Six_Arm_Check.py
```

- [Four-arm report](four_arm/Four_Arm_Tracer.pdf) · [model guide](four_arm/README.md) · [chemical formulas and masses](four_arm/chemical_states.csv) · [structures](four_arm/four_arm_probe.sdf)
- [Six-arm revision and error bounds](six_arm/Six_Arm_Bounds.pdf) · [exact calculations](six_arm/Six_Arm_Check.py)

Open [the four-arm demo](four_arm/tracer_demo.html) locally in a browser after downloading the branch.

## Model

Given a per-tip cleavage probability $p$, the $n$ tips react independently. For population fractions $a_i$ summing to one, the predicted fraction with $j$ cleavages is

$$f_j=\sum_i a_i\binom{n}{j}p_i^j(1-p_i)^{n-j}.$$

Use normalized, response-corrected molecular fractions. The target interval includes both endpoints, $1/4$ and $3/4$.

For four arms the ideal lower bound on the fraction outside the target is

$$\max\left(0,\frac{9f_0-12f_1+13f_2-12f_3+9f_4}{9}\right).$$

For the six-arm hidden-extremes example, set $H=f_0+(301/370)f_3+f_6$ and $U=169/592$. With total variation radius $\delta$ around the reading, the lower bound is

$$\max\left(0,\frac{H-U-\delta}{1-U}\right).$$

The bypass example uses different weights. When starting from an ideal profile, account for both the shift to the reading and the fit radius around that reading. The six-arm script checks why a 3% allowance can give a zero guarantee in the bypass case.
