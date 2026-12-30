# Jason Northrup | Engineering and applied mathematics

I work in CNC field service, controls, machining and programming. A question from the shop runs through these projects. When a measurement looks right, what could it still be hiding?

Start with the [five-reading CNC example](cnc/), explore the [airframe drawings](airframe/), or run the [chemical tracer models](chemistry/).

[![AFRA-U 600 mm electric demonstrator, closed arrangement drawing](airframe/overview.png)](airframe/AFRA_U_Review.pdf)

## Engineering projects

| Project | What to explore | Evidence |
| --- | --- | --- |
| [CNC Industrial Intelligence](CNC-Industrial-Intelligence/) | Replay alarm events, check probe deviations and explore cutting physics and fleet monitoring. | Offline demo and 17 checks |
| [CNC repeatability](cnc/) | How far is a probe reading from the target, and how much does it vary? | Python example with synthetic data |
| [Ocean Station](ocean/) · [Live Ocean Station app](https://oceanstation.floot.app/) | Collect buoy, tide and sensor records in SQLite and compare forecasts with observations. | Offline self-test with sample records |
| [AFRA-U](airframe/) | Inspect how the avionics, landing gear and cooling system fit inside a 600 mm demonstrator. | 22-page concept review, DXF views and fit models |
| [Chemical tracers](chemistry/) | Compare two batches with the same average treatment but different extremes. | Four-arm simulation and six-arm error bounds |

## Mathematical studies

| Project | What to explore |
| --- | --- |
| [Central binomial identities](https://github.com/jason21680-ui/Central-binomial-engine) | Search 1,313,400 index triples and independently check two matches outside the programmed family. |
| [Three-colour circular words](words/) | Count repeats at fixed signed current. Compare a draft derivation with exact enumeration. |
| [Quantum speed limits](quantum/) | Look for numerical counterexamples to a candidate bound on evolution time. |
| [Hypercube faces](hypercube/) | Enumerate vertices, edges and higher-dimensional faces using three symbols. |
| [Divisibility matching](matching/) | Assign every integer through n a distinct multiple in the shortest following interval. |

## Reproduce a result

With Python 3.10 or later, run these commands from the repository root. No extra packages are needed for these examples.

```sh
python3 cnc/repeatability.py cnc/synthetic.csv
python3 chemistry/six_arm/Six_Arm_Check.py
python3 hypercube/cube.py
```

The first example gives a mean signed error of +2 µm and a range of 2 µm. The five-dimensional cube has 32 vertices and 80 edges.

These projects include AI-assisted code, writing and design. Each folder explains what was checked and what remains open. The [original chemistry branch](https://github.com/jason21680-ui/Engineering-Tech-/tree/chemistry) preserves the standalone tracer study.
