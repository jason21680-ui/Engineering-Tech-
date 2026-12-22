# Engineering Technology

Engineering projects by [Jason Northrup](https://github.com/jason21680-ui).

## [Chemical tracers for uneven treatment](https://github.com/jason21680-ui/Engineering-Tech-/tree/chemistry)

Can two batches have the same average treatment while one contains more material outside the target range? These simulations explore what a tracer with several reactive tips could reveal.

| Study | Question | Materials |
| --- | --- | --- |
| Four-arm tracer | What can the fourth moment reveal when the first three agree? | [Study and interactive demo](https://github.com/jason21680-ui/Engineering-Tech-/tree/chemistry/four_arm) |
| Six-arm tracer | How much measurement error can hide a bypass? | [Report and Python checks](https://github.com/jason21680-ui/Engineering-Tech-/tree/chemistry/six_arm) |

The proposed compounds still need experimental validation. The programs check the mathematical models using simulated readings.

### Run both studies

```sh
git clone --branch chemistry --single-branch https://github.com/jason21680-ui/Engineering-Tech-.git tracer-study
cd tracer-study
python3 four_arm/verify_probe.py
python3 six_arm/Six_Arm_Check.py
```

Use Python 3.9 or later. Open `four_arm/tracer_demo.html` locally to compare simulated batches.

## More work

[Central Binomial Identity Search Engine](https://github.com/jason21680-ui/Central-binomial-engine) explores equal products of central binomial coefficients.
