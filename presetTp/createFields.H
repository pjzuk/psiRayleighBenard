IOdictionary stationaryParameters
(
    IOobject
    (
        "stationaryParameters",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

scalar r1
(
    stationaryParameters.lookupOrDefault("r1",0.)
);
scalar r2
(
    stationaryParameters.lookupOrDefault("r2",1.)
);
scalar t1
(
    stationaryParameters.lookupOrDefault("t1",300.)
);
scalar t2
(
    stationaryParameters.lookupOrDefault("t2",300.)
);

volVectorField Ubc
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);
volVectorField U
(
    IOobject
    (
        "Ust",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    Ubc
);

volScalarField Tbc
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);
volScalarField T
(
    IOobject
    (
        "Tst",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    Tbc
);

volScalarField pbc
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);
volScalarField p
(
    IOobject
    (
        "pst",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    pbc
);

volScalarField rho
(
    IOobject
    (
        "rhost",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimMass/dimLength/dimLength/dimLength
);


autoPtr<basicPsiThermo> pThermo
(
    basicPsiThermo::New(mesh)
);
basicPsiThermo& thermo = pThermo();

rho=thermo.rho();

#   include "compressibleCreatePhi.H"
autoPtr<compressible::turbulenceModel> turbulence
(
    compressible::turbulenceModel::New
    (
        rho,
        U,
        phi,
        thermo
    )
);

#include "readGravitationalAcceleration.H"

