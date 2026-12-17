# Relaxation Assisted Separation Toolbox

Relaxation assisted separation (RAS) is a method for analyzing and resolving NMR data using relaxation in MATLAB.

## Continuation
Continued development for RAS from rschurko, with added python distribution.

## Requirements
- All testing has been done on MATLAB 2020a and newer
- The Parallel Computing Toolbox in MATLAB
- Previously developed NNLS functions are included with this distribution

## Installation
- Download the 'functions' folder and add it to the MATLAB path
- Example scripts and data are provided in the other folders to demonstrate usage

## Examples
Each example folder runs on its own. Add `functions/` to the MATLAB path and run the scripts
from inside the folder.

| Folder | Data | Run |
|---|---|---|
| `Exp_2D` | 35Cl WCPMG-IR, Bruker dataset in `100/` | `Proc_IR_RAS.m`, then `Run_R1_RAS.m` or `Run_R2_RAS.m` |
| `Exp_3D` | the same dataset, as a 3D frequency x T1 x T2 cube | `Proc_IR_RAS.m`, then `RAS3D_Exp_Xyla_Isox.m` |
| `Sim_2D` | simulated 35Cl, two sites (SIMPSON) | `Sim_R2_RAS.m`; `L_curve.m` and `S_curve.m` pick the regularisation |
| `Sim_3D` | simulated 35Cl, two sites (SIMPSON) | `RAS3D_v6.m` |

How the experimental examples run:

1. `Proc_IR_RAS.m` steps into `100/`, reads the Bruker `ser` file and steps back out. It then
   coadds the CPMG echoes, phases, and denoises with PCA. It saves the spectra as `.mat`
   files: `rawR1`, `rawR2`, `deR1` and `deR2` in `Exp_2D`, and `3Drawspec` and `3Ddespec` in
   `Exp_3D` (`raw` = phased only, `de` = PCA denoised). The `.mat` files are already in the
   repository, so this step can be skipped.
2. The RAS script loads the denoised spectra and the delays (the IR delays from the VD list,
   or the echo times in `t2Cl.mat`) and fits the relaxation.
3. It plots the separated spectra. The row ranges that split the sites (`a`, `b`, `c`) are
   set by hand: find them with `contour(RAS.spec)` or `mesh(RAS.spec)`.

For your own data, change the acquisition parameters at the top of `Proc_IR_RAS.m` (dwell
time, points per echo, dead points, number of echoes and IR delays, the decimation size) and
the phase values passed to `phi_v3`.

## Features
- Some basic processing example scripts are provided with experimental datasets to demonstrate how to pre-process relaxation data into the appropriate matrix or 3D object including: Reading Bruker FIDs/SERs, CPMG echo coaddition, phasing, automatic phasing up to second order, denoising relaxation data with PCA
- 2D RAS functions are provided for processing T1 and T2-type datasets
- 3D RAS scripts are provided for processing T1-T2 datasets
- The kernel structure of either of the above can be simply modified to process other types of exponential decays (e.g., T1rho, dipolar T1, diffusion, etc.)

## Citing
If you use RAS please cite the following:
A.R. Altenhof, M.J. Jaroszewicz, L. Frydman, and R.W. Schurko. 3D Relaxation-Assisted Separation of Wideline Solid-State NMR Patterns for Achieving Site Resolution. PhysChemChemPhys. https://doi.org/10.1039/D2CP00910B

## Creators
- Michael Jaroszewicz
- Adam Altenhof

## Contact
Please contact adamaltenhof@gmail.com with any questions, feedback, or suggestions.

## Support
This software was supported (in part) by the National Science Foundation Chemical Measurement and Imaging Program, with partial co-funding from the Solid State and Materials Chemistry Program (NSF-2003854).

## License
MIT, see LICENSE.

Two sets of functions in `functions/` come from other authors and keep their own licences:

- `csvd.m` and `get_l.m` are from Regularization Tools by Per Christian Hansen, © 2015,
  distributed under the 3-Clause BSD License in `LICENSES/RegularizationTools-BSD-3-Clause.txt`.
- `l1_ls.m` and `l1_ls_nonneg.m` (with `l1_ls_usrguide.pdf`) are from l1_ls by Kwangmoo Koh,
  Seung-Jean Kim and Stephen Boyd, © 2007–2008, distributed under the permission notice in
  `LICENSES/l1_ls.txt`.

[//]: # ()

   [dill]: <https://github.com/joemccann/dillinger>
