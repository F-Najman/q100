This folder contains the Magma files used in the paper "Quadratic points on modular curves X_0(N) for N<=100" by F. Najman and I. Novak. The code to compute the quadratic points on X_0(N) is contained in the file named N.m. 

To check a level, run the corresponding file from this folder, for example `magma -b 70.m < /dev/null`. All claims are checked by `assert` statements, so a run that ends without an error message has succeeded. The files have been tested with Magma V2.30-1.

The remaining files contain auxiliary functions:
- `models_and_maps.m` and `pullbacks.m` are from https://github.com/TimoKellerMath/QuadraticPoints, with small changes.
- `model_equation_finder.m` is a part of the file of the same name from https://github.com/AWS2020QC/ModularCurvesX0plusG4-6. It is used only for N=86.
- `coleman.m`, `applications.m`, `auxpolys.m`, `coho.m`, `froblift.m`, `reductions.m` and `singleintegrals.m` are from https://github.com/jtuitman/Coleman.
