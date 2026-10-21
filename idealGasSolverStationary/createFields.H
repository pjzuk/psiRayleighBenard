    Info<< "Reading thermophysical properties\n" << endl;

    autoPtr<basicPsiThermo> pThermo
    (
        basicPsiThermo::New(mesh)
    );
    basicPsiThermo& thermo = pThermo();

    volScalarField& p = thermo.p();
    volScalarField& e = thermo.e();
    const volScalarField& psi = thermo.psi();

    volScalarField rho
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo.rho()
    );

    Info << endl;
    Info << "creating eAverage field" << endl;
    dimensionedScalar  eAverageValue("eAverageValue",fvc::domainIntegrate(e*rho)/fvc::domainIntegrate(rho));
    volScalarField eAverage
    (
        IOobject
        (
            "eAverage",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        eAverageValue
    );

    volScalarField eAverageInit = eAverage;

    //Info << "The value of eAverage is: " << eAverageValue << endl; 
    //Info << "The value of eAverage from file is: " << fvc::domainIntegrate(eAverage*rho)/fvc::domainIntegrate(rho) << "\n" << endl; 

    Info << thermo.Cp() << endl;
    Info << thermo.Cv() << endl;

    const volScalarField::GeometricBoundaryField& ebf = thermo.e().boundaryField();
    wordList ebt = ebf.types();

    forAll(ebf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(ebf[patchi]))
        {
            ebt[patchi] = fixedShiftedInternalEnergyFvPatchScalarField::typeName;
        }
    }

    volScalarField eSubtractAv
    (
        IOobject
        (
            "eSubtractAv",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionSet(0, 2, -2, 0, 0),
        ebt 
    );
    eSubtractAv.correctBoundaryConditions(); 
    eSubtractAv = e - eAverage;

    dimensionedScalar spuriousSource("spuriousSource",dimensionSet(1, 2, -3, 0, 0),0);

    Info<< "Reading field U\n" << endl;
    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    Info<< "Creating field kinetic energy K\n" << endl;
    volScalarField K("K", 0.5*magSqr(U));

    volScalarField lambda
    (
        IOobject
        (
            "lambda",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, 1, -5, 0, 0, 0, 0), 0.0)
    );

#   include "compressibleCreatePhi.H"

    Info<< "Creating turbulence model\n" << endl;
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
    dimensionedScalar totalVolume("totalVolume",dimensionSet(0, 3, 0, 0, 0), gSum(mesh.V()));
    dimensionedScalar initialMass = fvc::domainIntegrate(rho);

    mesh.schemesDict().setFluxRequired(p.name());

    bool closedVolume(thermo.lookup("closedVolume"));

    dimensionedScalar rhoMax(pimple.dict().lookup("rhoMax"));
    dimensionedScalar rhoMin(pimple.dict().lookup("rhoMin"));

    Info<< "\nReading gVector" << endl;
   
    #include "readGravitationalAcceleration.H"

    IOdictionary gravityTimeSeries
    (
        IOobject
        (
            "gTimeSeriesDict",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    interpolationTable<scalar> gTimeSeries(gravityTimeSeries);
    Foam::uniformDimensionedVectorField g0 = g;
