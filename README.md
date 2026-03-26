# BJT Amplifier Design-Space Explorer

A Python tool that automates BJT amplifier design-space exploration for analog electronics lab work. Given target specifications, it sweeps E12/E24 standard resistor values across a 3-stage topology and ranks valid designs by performance margin.

## Topology

**Stage 1 — Common-Emitter (CE):** Main gain stage with bypassed/unbypassed emitter resistor split for gain vs. stability control.

**Stage 2 — Emitter-Follower (EF) buffer:** Provides a low-impedance Thevenin drive to Stage 3 without loading Stage 1's collector.

**Stage 3 — Emitter-Follower (EF) output:** Drives the load with low output impedance. Rout is evaluated *after* the output coupling capacitor to match real droop-method measurement behavior.

## What It Does

- Sweeps E12 or E24 standard resistor values across all stages
- Computes DC bias points, small-signal gain, input impedance, and output impedance
- Evaluates all metrics **worst-case across the full beta (β) range** — not just nominal
- Filters designs that violate any hard constraint
- Ranks passing designs by a weighted performance margin score
- Prints full component values and DC operating points for each candidate

## Specifications (defaults)

| Parameter | Value |
|-----------|-------|
| VCC | 15 V |
| Load (RL) | 10 kΩ |
| β range | 150 – 250 |
| Min voltage gain \|Av\| | 100 |
| Min input impedance Rin | 600 Ω |
| Max output impedance Rout | 8 Ω |
| Max supply current | 20 mA |

All constraints are checked worst-case over the full β range.

## Usage

```bash
python bjt_design_explorer.py
```

Edit the `USER SETTINGS` block at the top of the file to change VCC, specs, beta range, current candidates, or switch between E12/E24 series.

## Requirements

Python 3.7+ — no external dependencies (standard library only).
