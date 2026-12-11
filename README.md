# SAFE-VTEAM

**Worst-case design of memristor-aided logic (MAGIC) from a VTEAM parameter set.**

SAFE-VTEAM is a MATLAB tool, with a function interface and a graphical
interface, that finds the compute voltage and pulse duration at which the
MAGIC NOT, NOR2 and NOR3 gates switch their output while every input keeps
its stored state, for all joint corners of a set of parameter tolerances. You enter the VTEAM parameters of your device and
the tolerances you want to cover. The tool returns:

- the safe voltage window of each gate and the common window of all gates,
- the selected operating voltage and the converged operating pulse `T_op`,
- the worst-case compute energy,
- the limiting parameter corner and the reason that closes each window edge.

This repository accompanies the article

> M. C. Mumcu, Z. G. Çam Taşkıran, U. E. Ayten,
> *SAFE-VTEAM framework for the worst-case design of memristor-aided logic
> under common-mode parameter variation*, Scientific Reports (under review).

It contains the tool, examples, and the scripts and result files that
reproduce every figure and table of the article and its Supplementary
Information.

## Quick start

```matlab
addpath('path/to/SAFE-VTEAM')

% reference profile of the paper (Section 3.3)
res = safe_vteam();
% -> common window 1.16-1.32 V, V = 1.28 V, T_op = 6.5076 ns

% your own device (illustrative values)
dev = struct('Ron',2e3, 'Roff',100e3, 'von',1.2, 'voff',-0.4, ...
             'kon',-100, 'koff',0.05, 'alphaon',3, 'alphaoff',3);
res = safe_vteam(dev, 'TolOn',0.10, 'TolOff',0.20, 'Voltages',0.8:0.02:1.8);
fprintf('V = %.2f V, T_op = %.4f ns\n', res.common.V, res.common.Top*1e9);
```

If the window is empty, the report gives the reason at every voltage
(output not switched within the budget, or an input leaving its retention
band). See `examples/example_own_device.m` for a complete workflow: a quick
nominal check that locates the window, followed by the full joint-corner
analysis.

## Graphical interface

```matlab
addpath('path/to/SAFE-VTEAM')
safe_vteam_app
```

opens a window that runs the same analysis without writing code.

- **Device**: the VTEAM parameters of your device, with the reference
  profile of the article as the starting point; a device can be saved to
  and loaded from a `.mat` file.
- **Tolerances**: ON-side and OFF-side tolerances, or lower and upper
  multipliers for each parameter; the number of joint corners is shown.
- **Analysis**: voltage grid, compute-time budget, write and retention
  bands, guard band, objective, gates, operand state, input criterion,
  switches, converged pulse `T_op`, paired-family diagnosis, parallel
  pool, and a quick nominal check that locates the window in minutes.
- **Output**: folder and base name of the result file.

**Run analysis** shows the progress of the run. The results appear in four
tabs: **Summary** (common window, operating voltage, `T_op`, worst-case
energy; window, optimum and limiting corner of each gate; family windows;
converged pulse and operand drift), **Sweep** (pulse, accepted voltages and
energy over the voltage grid), **Rejected voltages** (the reason at every
rejected voltage) and **Log** (the console report and the command that
repeats the run from the command line). Results can be saved and loaded
as `.mat` files and exported as a PDF figure and CSV tables.

The window collects the inputs and calls `safe_vteam`, so its results are
identical to those of the function.

## What the tool does

1. **Corners.** Every one of the eight VTEAM parameters
   (`Ron, Roff, von, voff, kon, koff, alphaon, alphaoff`) is set to its lower
   or upper tolerance limit, giving 2^8 joint corners plus the nominal
   device (257 realizations). The same realization is applied to all
   devices of a gate (common-mode variation).
2. **Common pulse.** At each voltage of the grid, the pulse is the longest
   time any switching pattern needs, over all corners, for the output to
   reach its write band. Logic-1 inputs start at the edge of their write
   band, which is the slowest case.
3. **Replay.** All corners and input patterns, including the all-zero hold
   pattern, are run again with this pulse. A voltage is accepted only if
   every output reaches its write band and every input stays in its
   retention band. The worst-case energy is taken from this replay.
4. **Operating point.** The common window of the gates is reduced by a
   guard band below its upper edge, and the voltage with the lowest energy
   is selected. The pulse at that voltage is recomputed with halved step
   limits and Richardson-extrapolated, then rounded up to 0.1 ps (`T_op`).

Acceptance bands are referenced to each device's own endpoints: a written
logic 1 must satisfy `R <= Ron(1 + WriteBand)`, a stored logic 0
`R >= Roff(1 - HoldBand)`, and so on.

## Inputs and options

| Device field | Meaning | Reference value |
|---|---|---|
| `Ron`, `Roff` | low and high resistance (ohm) | 1e3, 300e3 |
| `von`, `voff` | SET and RESET thresholds (V) | 1.5, -0.3 |
| `kon`, `koff` | rate constants (m/s), `kon < 0` | -216.2, 0.091 |
| `alphaon`, `alphaoff` | threshold exponents | 4, 4 |
| `won`, `woff` | state boundaries (m) | 0, 3e-9 |
| `pwin` | window-function exponent | 10 |

Polarity follows the article: a positive voltage above `von` drives the
device to `Ron` (SET), a negative voltage below `voff` drives it to `Roff`
(RESET). Fields that you leave out take the reference value.

| Option | Default | Meaning |
|---|---|---|
| `TolOn`, `TolOff` | 0.15, 0.30 | relative tolerance of the ON-side and OFF-side parameters |
| `Tolerances` | – | struct of `[low high]` multipliers per parameter; overrides `TolOn`/`TolOff` |
| `Voltages` | 1.00:0.02:1.60 | compute amplitudes to test (V) |
| `Budget` | 10e-9 | compute-time budget (s) |
| `WriteBand`, `HoldBand` | 1e-3, 1e-2 | write and retention bands, fraction of the endpoint |
| `GuardFrac` | 0.15 | part of the window width kept below its upper edge |
| `Objective` | `'energy'` | `'energy'`, `'edp'` or `'delay'` |
| `Gates` | [1 2 3] | fan-ins to analyse (NOT, NOR2, NOR3) |
| `SwitchR`, `nSwitch` | 2, 2 | switch on-resistance (ohm) and number in series |
| `OperandState` | `'bandEdge'` | `'ideal'`: logic-1 operands at Ron and logic-0 operands at Roff |
| `Converge` | true | derive the converged pulse `T_op` |
| `Family` | true | also run the paired-family diagnosis |
| `Plot` | true | save a summary figure (PDF) |
| `OutDir`, `Name` | `pwd`, `'safe_vteam'` | location and base name of the outputs |
| `Parallel` | true | use `parfor` if the Parallel Computing Toolbox is installed |
| `ProgressFcn` | `[]` | function handle called with a status message between the stages of the run |

The result struct `res` holds `res.gate(i)` (window, optimum, limiting
corner and the full sweep with the rejection reason at every voltage),
`res.common` (common window, operating voltage, `T` and `T_op`),
`res.convergence`, `res.drift` and the raw results. It is also saved as
`<Name>_results.mat`.

**Choosing the voltage grid.** The window of another device can lie far
from that of the reference profile. Start with a wide grid and
`'TolOn',0,'TolOff',0,'Family',false,'Converge',false`, which runs in
minutes, then repeat the full analysis on a grid around the nominal window.
An empty window is reported together with the reason at each voltage
(output not switched within the budget, or an input leaving its retention
band).

## Requirements

- MATLAB R2020b or later (`tiledlayout`, `exportgraphics`, the graphical
  interface); the analysis itself also runs on older releases with
  `'Plot', false`, and in GNU Octave.
- Parallel Computing Toolbox: optional, used by `parfor`.
- Python 3 with NumPy, SciPy and Matplotlib: only for
  `measured/measured_kinetics_fit.py`.
- OrCAD PSpice 16.6 or later: only for the files in `pspice/`.

Run times on a desktop computer: the reference analysis with the
paired-family diagnosis and the converged pulse about two hours; the
one-bit full adder at the refined resolution about 37 min.

## Reproducing the article

All scripts in `paper/` run from inside that folder and write their
results next to themselves. The result files of the article are included,
so the figures can be redrawn without repeating the simulations.

| Script | Article |
|---|---|
| `fig_vteam_model.m` (+ `set_sweep.csv`, `reset_sweep.csv`) | Fig. 1, Section 2.2 |
| `table4_device_screen.m` | Table 4 (initial-divider screen of published VTEAM profiles) |
| `fig_magic_validity_nominal.m` | Fig. 3 |
| `fig_matlab_workflow.m` | Fig. 4 (workflow diagram) |
| `fig_write_window_summary_fig5.m` | Fig. 5, Table 5 (initialization) |
| `fig_not_tolerance_summary.m`, `fig_nor_tolerance_summary.m`, `fig_nor3_tolerance_summary.m` | Section 3.2, paired-family analysis, Tables 6–7 |
| `fig_magic_family_combined.m` | Fig. 6 |
| `magic_logic_corner_analysis.m` | Section 3.3, Tables 8–9, Fig. 7, `T_op` |
| `replot_fig_joint_corner_bandEdge.m` | Fig. 7 from `corner_results_bandEdge.mat` |
| `table10_profiles.m` | Table 10: `table10_profiles('ferroelectric')` and `table10_profiles('team')` |
| `gaussian_oat_monte_carlo.m` | Section 3.4, Table 11 (one-at-a-time truncated-Gaussian Monte Carlo; writes `gaussian_compute_energy_results/gaussian_mc_results.mat`)¹ |
| `paper_figs_gaussian.m` | Figs. 8–9 from `gaussian_mc_results.mat` |
| `magic_gate_mismatch_mc.m` | Table 12 (joint Monte Carlo, λ = 0) and the within-gate mismatch analysis |
| `aging_headroom.m` | Section 3.5, Table 13 (endurance-type drift) |
| `full_adder_nominal_sweep.m`, `nominal_benchmark.m` | Section 4.3, Table 15 (nominal column) |
| `full_adder_joint_corner_analysis_final.m` | Section 4.4, Tables 15–16, Fig. 10 |
| `replot_full_adder_summary.m` | Fig. 10 from the result CSV |
| `four_bit_rca_analysis.m` | Section 4.5 (four-bit ripple-carry adder) |
| `measured/measured_kinetics_fit.py` | Supplementary Fig. S1 |
| `pspice/` | PSpice testbench, VTEAM subcircuit and SET/RESET analyses of the cross-check (Section 2.2, Fig. 1 markers); see `pspice/README.md` |

¹ This run uses the base-resolution compute pulse, 6.507088 ns, instead
of `T_op` = 6.5076 ns; the difference (0.008 %) changes the reported
energies by less than 0.01 %.

`magic_logic_corner_analysis.m` and `safe_vteam.m` use the same solver;
the script prints the full diagnostic report of the article, the function
is the general-purpose interface.

`measured/bottger2020_fig4a_digitized.csv` contains the 66 SET switching
events digitized from Fig. 4 of Böttger et al., *Sci. Rep.* **10**, 16391
(2020), used for Supplementary Fig. S1.

## Citation

If you use SAFE-VTEAM, please cite the article above (see `CITATION.cff`).

## License

MIT, see `LICENSE`.

## Contact

Muhammet Cihat Mumcu, cihat.mumcu@std.yildiz.edu.tr
