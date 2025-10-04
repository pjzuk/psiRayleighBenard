rho = thermo.rho();

volScalarField rUA = 1.0/UEqn().A();
U = rUA*UEqn().H();

surfaceScalarField rhorUAf("(rho*(1|A(U)))", fvc::interpolate(rho*rUA));

if (pimple.nCorrPISO() <= 1)
{
    UEqn.clear();
}

if (pimple.transonic())
{}
else
{

    surfaceScalarField phiU =
        fvc::interpolate(rho)*
        (
            (fvc::interpolate(U) & mesh.Sf())
          + fvc::ddtPhiCorr(rUA, rho, U, phi)
        );

    phi = phiU + fvc::interpolate(rho)* rhorUAf*(g & mesh.Sf()); 

    while (pimple.correctNonOrthogonal())
    {
        // Pressure corrector
        fvScalarMatrix pEqn
        (
            fvm::ddt(psi, p)
          + psi*correction(fvm::ddt(p))
          + fvc::div(phi)
          - fvm::laplacian(rhorUAf, p)
        );

        pEqn.solve
        (
            mesh.solutionDict().solver(p.select(pimple.finalInnerIter()))
        );

        if (pimple.finalNonOrthogonalIter())
        {
            phi += pEqn.flux();
        }
    }


    U += rUA*fvc::reconstruct((phi - phiU)/rhorUAf);
    K = 0.5*magSqr(U);

    #include "rhoEqn.H"
    #include "compressibleContinuityErrs.H"

}


//if (oCorr != nOuterCorr-1)
{
    // Explicitly relax pressure for momentum corrector
    p.relax();

    rho = thermo.rho();
    rho.relax();
    Info<< "rho max/min : " << max(rho).value()
        << " " << min(rho).value() << " total mass: " << fvc::domainIntegrate(rho) << endl;
}

U.correctBoundaryConditions();

// For closed-volume cases adjust the pressure and density levels
// to obey overall mass continuity

if (closedVolume)
{
    p += (initialMass - fvc::domainIntegrate(psi*p))
        /fvc::domainIntegrate(psi);
}


