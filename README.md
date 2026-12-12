# Battery life projection: calendar and cycle ageing

Projects capacity and internal resistance year by year from a monthly temperature profile, the mean state of charge and the cycling rate.

## Model
- **Calendar ageing:** square-root-of-time law, Arrhenius temperature dependence and a state-of-charge factor. Accumulated state-based (`q² += k²·Δt`), so a change of temperature or SoC part-way through life is handled correctly, unlike a time-based formula.
- **Cycle ageing:** linear in equivalent full cycles, with its own activation energy.
- **Resistance growth:** proportional to the calendar and cycle losses.
- Starting losses (`q_cal0`, `q_cyc0`) let you continue from a battery that is already aged.

## Result of the demo (85 % mean SoC, 0.5 cycles per day)

| Climate | Capacity after 10 years | Resistance factor |
|---|---|---|
| cool cabinet, 12 to 24 C | 91.5 % | 1.18 |
| warm cabinet, 20 to 34 C | 84.9 % | 1.30 |

A cabinet about 10 C warmer roughly doubles the capacity lost over ten years.

![Capacity projection](figures/capacity_projection.png)

## Run
```
pip install -r requirements.txt
python life_projection.py
```
The ageing coefficients in `AgeingModel` are illustrative; fit them to your own cell test data before using results for design decisions.
