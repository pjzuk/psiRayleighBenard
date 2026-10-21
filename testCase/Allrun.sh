#!/bin/sh

# the system shifts from quiscent to stationary around 40 s
# with current setings

cp -r 0_orig 0

blockMesh -dict system/blockMeshDict
presetTp
mv 0/pst 0/p
mv 0/Ust 0/U
mv 0/Tst 0/T
> oo.foam

## Pertrub velocity field
setFields

## Run
idealGasSolver

## Run in parallel
#decomposePar
#mpirun -np 4 idealGasSolver -parallel
#reconstructPar

## Calculate Phi
for i in 0 [1-9] [1-9]? [1-9]??; do cp 0_orig/psiField $i/ ; done
calculatePsi
integrateFields psiField
integrateFields magSqrUov2

# -----------------------------------------------------------------------------
