#!/bin/sh

# the system shifts from quiscent to stationary around 40 s
# with current setings

cp -r 0_orig 0

blockMesh -dict system/blockMeshDict
> oo.foam

## Run
idealGasSolverStationary

## Run in parallel
#decomposePar
#mpirun -np 4 idealGasSolver -parallel > log&
#reconstructPar

## Calculate Phi
for i in 0 [1-9] [1-9]? [1-9]??; do cp 0_orig/psiField $i/ ; done
calculatePsi
integrateFields psiField
integrateFields magSqrUov2

# -----------------------------------------------------------------------------
