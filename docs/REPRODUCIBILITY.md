# Reproducibility guide / 复现及验证指南

## Environment checks

Before executing optimization examples, run the following commands in MATLAB:

```matlab
version
ver
which cvx_begin
which cvx_setup
```

If CVX is installed but unavailable, follow its installation instructions and run `cvx_setup` in the CVX distribution directory. For the DFT example, also check `which wgn` and `which syms`.

## Suggested verification procedure

Run each example individually from the repository root. Save existing work first because scripts may use `clear all` and `close all`.

| Script | Qualitative checks |
| --- | --- |
| `DFTbeamforming.m` | Examine the output waveform and error figure. |
| `task2_DFT_Fractional_Delay_FIR.m` | Compare designed responses and delayed waveforms for the different optimization norms. |
| `arbitrary_response_FIR_filter.m` | Examine designed magnitude and phase responses against the specified response. |
| `FIR_wide_cbf_norm_2.m` | Examine FIR output and frequency-response figures; record optimization status. |
| `FIR_wide_cbf_norm_mixed.m` | Examine passband/stopband response and time-domain behavior; record optimization status. |
| `wideband_const_beamwidth_FIR_1.m` | Inspect mainlobe/wideband response, sidelobe behavior and FIR approximation. |
| `wideband_SL_control_intersuppress_sbs.m` | Inspect sidelobe control and interference-suppression behavior. |

Record MATLAB/CVX/solver versions, parameters, solver status, warnings or errors, and figures for a successful reproduction. Compare with the referenced textbook examples, allowing for differences in solver tolerances and plotting conventions.

## Validation status

These checks are proposed verification steps, not completed test results. The scripts have been inspected statically, but the current MATLAB/CVX environment and numerical outputs have not yet been verified by execution. No simulated figures or numerical benchmarks are asserted here.

## Maintenance priorities

- Verify each example in a documented supported MATLAB/CVX environment.
- Capture representative figures from successfully executed scripts.
- Document precise dependencies and solver settings.
- Clarify remaining upstream reference and license details.
- Add numerical regression tests where reliable baseline results are available.
