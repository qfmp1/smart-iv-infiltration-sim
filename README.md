# Smart IV Cannula Infiltration Detection Simulation

MATLAB simulation and ablation benchmark for the paper *"Smart IV Cannula Infiltration Detection System using Multi-Sensor Fusion and Embedded Intelligence"*.

## Contents
- `iv_infiltration_sim.m` — Base MATLAB simulation (500 trials, ablation baselines, confounder stress tests, 95% Wilson confidence intervals, ROC-AUC, and detection latency/volume analysis).
- `fig_roc_ieee.png` — ROC curves across threshold sweeps (Impedance-Only, Diff. Temp-Only, and Proposed Fused + 10 s).
- `fig_latency_volume_ieee.png` — Distributions of onset-to-alarm latency and estimated infiltrated volume at alarm.

## Requirements
- Base MATLAB (no additional toolboxes required)

## How to Run
1. Open `iv_infiltration_sim.m` in MATLAB.
2. Run the script (`F5`). A fixed seed (`rng(42)`) reproduces all printed tables and both 300-DPI IEEE figures.
