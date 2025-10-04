volVectorField inertAcc
(
    IOobject
    (
        "inertAcc",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("inertAcc",dimensionSet(0,1,-2,0,0,0,0),vector::zero)
);

volScalarField psiField
(
    IOobject
    (
        "psiField",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

dimensionedScalar coeffDTdt = dimensionedScalar("dDTdt",dimensionSet(0,-2,1,0,0,0,0),.1e-3);
