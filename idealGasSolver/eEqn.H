{

    e.correctBoundaryConditions();
    rho.correctBoundaryConditions();

    volSymmTensorField tauMC = turbulence->muEff()*dev(twoSymm(fvc::grad(U)));
    surfaceScalarField sigmaDotU =
    (
        ( (mesh.Sf()/mesh.magSf()) & fvc::interpolate(tauMC) ) & ( (mesh.Sf()/mesh.magSf()) * phi/fvc::interpolate(rho))
    );
    
    volScalarField spuriousCorrection = (fvc::domainIntegrate( fvc::ddt(rho) ) + fvc::domainIntegrate( fvc::div(phi) ))/totalVolume*eAverage;
    fvScalarMatrix eEqnSources
    (
        fvm::Su(lambda/eSubtractAv,eSubtractAv)
      + fvc::ddt(rho, K) + fvc::div(phi, K)
      + fvc::div
            (
                phi/fvc::interpolate(rho),
                p,
                "div(phiv,p)"
            )
      - fvc::div(sigmaDotU)
      - (g & fvc::reconstruct(phi))
      + fvc::div(phi) * eAverage
      + fvc::ddt(rho) * eAverage
      - spuriousCorrection
    );

    fvScalarMatrix eEqn 
    (
        fvm::ddt(rho, eSubtractAv) + fvm::div(phi, eSubtractAv)
      - fvm::laplacian(turbulence->alphaEff(), eSubtractAv)
      + eEqnSources
    );

    eEqn.relax
    (
        mesh.solutionDict().equationRelaxationFactor(e.select(pimple.finalIter()))
    );

    eEqn.solve(mesh.solutionDict().solver("e"));

    e = eSubtractAv + eAverage;

    thermo.correct();
    volScalarField tempT = thermo.T();
    tempT.correctBoundaryConditions();

} 
