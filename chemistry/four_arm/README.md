# A four-arm tracer for uneven chemical treatment

Research proposal, 22 December 2026. The structures and results in this archive are theoretical. No compound was made, measured or validated here.

## Try the model

Extract the ZIP and open tracer_demo.html in a browser. No network or installation is needed. Choose **Match A**, **At limits**, then **Report example**. The first three moments of the two example runs remain equal while the fourth changes. The error slider applies an assumed bound on the discrepancy in molecular fractions. Its value must be justified experimentally for real use.

To repeat the numerical checks, use Python 3.9 or later. No extra packages are needed. Run the following from the extracted folder, including in Termux.

```sh
python3 verify_probe.py
```

The optional command below rewrites the two numerical tables in this folder.

```sh
python3 verify_probe.py --csv
```

## Files and quantities

- **four_arm_probe.sdf** contains five V2000 structures with 2D coordinates. Record 1 is the proposed parent with all caps attached. The four following records depict successive hydrolysis states. Hydrogen atoms are implicit. Each record represents a connectivity, with no claim about conformation or chemical stability.
- **chemical_states.csv** lists the cap counts, formulas, SMILES and calculated monoisotopic masses in daltons. These are neutral masses. Account for ionic adducts and charge before comparing to a mass spectrum.
- **ideal_mixtures.csv** contains the two simulated runs and a mathematical alternative C. Cases B and C produce identical readings but have different outside fractions. Exactly 0 and 1 are permitted probability endpoints in the mathematical model.
- **kinetic_stress.csv** contains a hypothetical test where after j hydrolyses, each remaining tip reacts at (1 + gamma*j) times the initial per-tip rate. Total rate = (4-j)*(1+gamma*j). Each row represents a single uniform exposure. Compare its raw score with zero only for mean_per_tip between 0.25 and 0.75 inclusive when investigating false positives.
- **verify_probe.py** checks the model by exact rational arithmetic on the examples, a 1,001-point grid, 10,000 random mixtures including perturbed readings, and a five-state kinetic simulation. The score function takes normalized, response-corrected mole fractions. A negative score is clipped to zero for the lower bound.
- **tracer_demo.html** is a local simulation with no external dependencies.

## Why the chemistry could carry information

The design has a pentaerythritol core and four ether-linked arms of identical length. Each ends in an acetate ester. Only the terminal esters are intended to hydrolyze in the test. Removing a cap converts R-O-C(=O)-CH3 into R-OH, so each retained molecule loses C2H2O in net composition. The nominal reaction is R-O-C(=O)-CH3 + H2O -> R-OH + CH3COOH, with acid speciation dependent on pH. The probe must stay dissolved, follow the test liquid throughout reaction, and retain its ether backbone.

Along a fluid path, suppose each tip independently follows first-order loss at the same rate k(t). With dimensionless cumulative exposure D equal to the integral of k(t) over time, the chance of losing a given cap is p = 1 - exp(-D). The illustrative target 0.25 <= p <= 0.75 corresponds to ln(4/3) <= D <= ln(4). An exposure distribution does not determine separate pH, temperature or residence-time histories. Different paths with the same p look alike in this model.

For n independent tips and a fixed p, the chance of j caps lost is choose(n,j) times p^j times (1-p)^(n-j). This polynomial has degree at most n. The two simulation runs are symmetric around 0.5 and have variance 0.04, so the first three raw moments agree. This proves that all such reporters with n <= 3 return the same count profile for A and B. Four tips distinguish this pair. Other types of chemical sensors may use different mechanisms.

Averaging coefficients [9, -12, 13, -12, 9]/9 against the five fractions gives a score S. At fixed p the conditional score equals z*(4*z-1)/3 with z=(2*p-1)^2. It is at most zero within the target and at most one outside. Thus max(0,S) is a lower bound on the tracer fraction outside. It is sharp for case B under the stated probability model. A zero lower bound is inconclusive. Real controls must quantify reaction dependence and detector response. No actual product or safety limit follows from this illustration.

For the proposed experiment and literature, see the accompanying research note. The underlying statistical ideas have precedents. Novelty of this molecule or of the combined method remains unconfirmed.
