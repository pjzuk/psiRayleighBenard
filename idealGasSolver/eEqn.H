{

//    Info<< "rho max/min : " << max(rho).value()
//        << " " << min(rho).value() << " total mass: " << fvc::domainIntegrate(rho) << endl;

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

    eEqn.solve();

//    Info << endl;
//    Info << "Source 1 is "  << fvc::domainIntegrate(fvc::ddt(rho, K) + fvc::div(phi, K))   << endl;
//    Info << "Source 2 is "  << fvc::domainIntegrate(fvc::div
//                                                             (
//                                                                 phi/fvc::interpolate(rho),
//                                                                 p,
//                                                                 "div(phiv,p)"
//                                                             )
//                                                   )   << endl;
//    Info << "Source 3 is "  << fvc::domainIntegrate(fvc::div(phi, eSubtractAv))   << endl;
//    Info << "Source 4 is "  << fvc::domainIntegrate(-fvc::div(sigmaDotU)) << endl;
//    Info << "Source 5 is "  << fvc::domainIntegrate(p *  fvc::div (phi/fvc::interpolate(rho))  ) << endl;
//    Info << "Source 6 is "  << fvc::domainIntegrate(p * fvc::div
//                                                             (
//                                                                 U,
//                                                                 "div(phiv,p)"
//                                                             )
//                                                   )   << endl;
//    Info << "Source 7 is " << fvc::domainIntegrate( fvc::div(phi) * eAverage ) << endl;
//    Info << "Source 8 is " << fvc::domainIntegrate( fvc::ddt(rho) * eAverage ) << endl;
//
//    spuriousSource = ((fvc::domainIntegrate( fvc::ddt(rho) * eAverage ) + fvc::domainIntegrate( fvc::div(phi) * eAverage )) );
//
//    Info << "Source 9 is " << spuriousSource << endl;

    e = eSubtractAv + eAverage;

    thermo.correct();
    volScalarField tempT = thermo.T();
    tempT.correctBoundaryConditions();

//    volVectorField gradT = fvc::grad(tempT);
//    surfaceScalarField snGrade = fvc::snGrad(eSubtractAv);
//    volScalarField  alpha = turbulence->alphaEff();
//
//    label patchI = mesh.boundaryMesh().findPatchID("wallTop");
//        scalar wTVal = gSum
//                   (
//                       mesh.Sf().boundaryField()[patchI]
//                      & gradT.boundaryField()[patchI]
//                   );
//        scalar weTVal = gSum
//                   (
//                       mesh.magSf().boundaryField()[patchI]
//                      * alpha.boundaryField()[patchI]
//                      * snGrade.boundaryField()[patchI]
//                   );
//    scalar wTVal2 = 0;
//    patchI = mesh.boundaryMesh().findPatchID("wallBottom");
//        scalar wBVal = gSum
//                   (
//                       mesh.Sf().boundaryField()[patchI]
//                      & gradT.boundaryField()[patchI]
//                   );
//        scalar weBVal = gSum
//                   (
//                       mesh.magSf().boundaryField()[patchI]
//                      * alpha.boundaryField()[patchI]
//                      * snGrade.boundaryField()[patchI]
//                   );
//    Info  << "Int gradT & Sf at time " << runTime.timeName() <<  " wallTop: "  << wTVal << " wallBottom: " << wBVal << " and sum: " << wTVal + wBVal
//          << " energy flux " << (wTVal + wBVal)*0.0853531147250019 << " energy flux take 2 " <<  weTVal + weBVal  << nl;
//
//    volScalarField powerG = 
//            g & fvc::reconstruct
//            (
//                phi 
//            );
//    dimensionedScalar totalPowerG = fvc::domainIntegrate(powerG);
//
//    Info  << "Int of rho g & v d vol at time " << runTime.timeName() <<  " is: " << totalPowerG.value()  <<  nl;
//    Info << endl;


} 
