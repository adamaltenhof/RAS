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
