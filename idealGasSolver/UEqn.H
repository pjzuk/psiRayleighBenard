// Solve the Momentum equation

tmp<fvVectorMatrix> UEqn
(
    fvm::ddt(rho, U)
  + fvm::div(phi, U)
  + turbulence->divDevRhoReff() // this approach takes bulk viscosity as equal to 0
);

UEqn().relax
(
    mesh.solutionDict().equationRelaxationFactor(U.select(pimple.finalIter()))
);

if (pimple.momentumPredictor())
{
    solve
    (
        UEqn() == 
        fvc::reconstruct
            (
                fvc::interpolate(rho)*(g & mesh.Sf())
              - fvc::snGrad(p)*mesh.magSf()
            )
    );
    K = 0.5*magSqr(U);
}
