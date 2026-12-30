# IEEE 33-Bus Load Flow

A backward/forward sweep load flow for radial distribution feeders, written in Python and MATLAB and checked against published results.

## Problem

Long radial feeders lose voltage along their length. Before adding solar, batteries or capacitors, an engineer needs the base-case voltages and losses. This project calculates them for the IEEE 33-bus, 12.66 kV test feeder.

## Results

| Quantity | This code | Published [2] |
|---|---|---|
| Active power loss | 202.68 kW | 202.68 kW |
| Reactive power loss | 135.14 kvar | 135.14 kvar |
| Minimum voltage | 0.9131 pu (bus 18) | 0.9131 pu (bus 18) |

At this load, 21 of the 33 buses are below 0.95 pu.

![Voltage profile](voltage_profile.png)

## Run it

**Python**

```
pip install -r requirements.txt
python load_flow.py
python -m unittest
```

**MATLAB** (tested in R2023b)

```matlab
cd matlab
run_ieee33
runtests("test_load_flow")
```

Both versions read `feeder33.csv` and give the same bus voltages to within 1e-12 pu.

## Method

All quantities are in per unit. The iteration starts with every bus at 1.0 pu.

1. **Load current** at bus *i*: `I_i = conj(S_i / V_i)`
2. **Backward sweep:** add the load currents from the feeder ends to the source. This gives each branch current `J_k`.
3. **Forward sweep:** update each voltage from the source outward: `V_t = V_f - Z_k * J_k`
4. Repeat until no voltage changes by more than 1e-10 pu.

Here `S_i` is the complex load at bus *i*, `V_i` is its voltage, `Z_k` is the impedance of branch *k*, and *f* and *t* are the sending and receiving buses of that branch. The total loss is the sum of `Z_k * |J_k|^2`.

## Tests

- Total load, losses and minimum voltage match the published base case.
- The solution satisfies the nodal power equations, built separately from the admittance matrix.
- A two-bus case matches its exact solution.
- An overloaded feeder and a non-radial feeder both raise an error.

## Limitations

- Balanced three-phase operation, solved as one phase
- Constant-power loads at a single load level
- Radial feeders only: the five normally open tie switches are left out
- No line current limits, because the benchmark data do not include them

## References

1. M. E. Baran and F. F. Wu, "Network reconfiguration in distribution systems for loss reduction and load balancing," *IEEE Transactions on Power Delivery*, vol. 4, no. 2, pp. 1401-1407, 1989. [doi:10.1109/61.25627](https://doi.org/10.1109/61.25627)
2. T. Shegaw and Y. Shferaw, "Memory-based metaheuristic optimization for loss minimization and voltage stability in radial distribution networks using crow search algorithm," *Discover Energy*, vol. 6, no. 1, art. 112, 2026. [doi:10.1007/s43937-026-00228-2](https://doi.org/10.1007/s43937-026-00228-2)

Feeder data are from [1], taken from the MATPOWER file [`case33bw.m`](https://github.com/MATPOWER/matpower/blob/master/data/case33bw.m).
