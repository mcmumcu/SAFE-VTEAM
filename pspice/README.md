# PSpice cross-check (Section 2.2, Fig. 1)

The MATLAB solver is checked against an independent PSpice implementation
of the VTEAM model (Biolek et al., 2021) at three SET and three RESET
amplitudes, with the same parameters, window function and 0.1 % band.

| File | Content |
|---|---|
| `magic_shared_driver_testbench.net` | testbench netlist (OrCAD PSpice) |
| `vteam_b.lib` | VTEAM subcircuit `VTEAMb_s` used by the netlist |
| `set_sweep.cir`, `reset_sweep.cir` | transient analyses, SET at 2.4/3.0/4.0 V and RESET at -2.0/-2.5/-3.5 V |
| `pspice_crosscheck_fig1.csv` | switching times read from the PSpice traces, compared with Eq. (7) and with the same topology in MATLAB |

**Testbench.** The switched device shares its driver and its two 2-ohm
switches with a second device that is already in the target state (`M22`
at Ron during SET, `M26` at Roff during RESET). During SET the second
device draws current and lowers the voltage across the switched device by
about R_s/(R_s + R_ON) = 0.4 %, which explains the 2.4–4.7 % longer SET
times relative to the single-device expression; during RESET it sits at
Roff and its effect is negligible.

The resistance traces exported from these runs are `paper/set_sweep.csv`
and `paper/reset_sweep.csv`; `paper/fig_vteam_model.m` reads them and
draws the PSpice markers of Fig. 1.
