/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    getPsiField 

Description
    Calculates psi potential field
    created by Pawel Jan Zuk

\*---------------------------------------------------------------------------*/
#include <iostream>
#include <fstream>
#include <string>

#include "stringOps.H"

#include "fvCFD.H"
#include "OSspecific.H"
#include "fixedValueFvPatchFields.H"

#include "argList.H"
#include "objectRegistry.H"
#include "foamTime.H"
#include "fvMesh.H"

#include "timeSelector.H"
#include "interpolationTable.H"

#include "turbulenceModel.H"
#include "basicPsiThermo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


int main(int argc, char *argv[])
{
    Foam::timeSelector::addOptions();
    Foam::argList::validOptions.insert("noWrite", "");
    Foam::argList::validOptions.insert("dict", "dictionary name");
    Foam::argList::validOptions.insert("normalize", "");
    Foam::argList::validOptions.insert("fixedReference", "fixed reference point as vector x,y,z");

#   include "setRootCase.H"
#   include "createTime.H"
    Foam::instantList timeDirs = Foam::timeSelector::select0(runTime, args);
#   include "createMesh.H"

    bool normalize = false;
    if (args.optionFound("normalize"))
    {
        normalize = true;
    }

    bool fixedReference = false;
    point refPoint;
    label refCelli;
    if (args.optionFound("fixedReference"))
    {
        word wordReferencePoint = args.option("fixedReference");

        size_t i = wordReferencePoint.find(',');
        word coordX = wordReferencePoint.substr(0,i);
        scalar sCX = std::stof(coordX);
        wordReferencePoint  = wordReferencePoint.substr(i+1,wordReferencePoint.size() - 1);
        i = wordReferencePoint.find(',');
        word coordY = wordReferencePoint.substr(0,i);
        scalar sCY = std::stof(coordY);
        word coordZ  = wordReferencePoint.substr(i+1,wordReferencePoint.size() - 1);
        scalar sCZ = std::stof(coordZ);
        refPoint = vector(sCX,sCY,sCZ);
        Info << "ref point is " << refPoint << endl;
        refCelli = mesh.findNearestCell(refPoint);
        Info << "zero will be set at cell " << refCelli << ", with position " << mesh.C()[refCelli] << nl <<endl;

        fixedReference = true;
    }

    autoPtr<basicPsiThermo> pThermo
    (
        basicPsiThermo::New(mesh)
    );
    basicPsiThermo& thermo = pThermo();


    forAll(timeDirs, timeI)
    {
        runTime.setTime(timeDirs[timeI], timeI);

        Foam::Info<< "Time = " << runTime.timeName() << Foam::endl;

        mesh.readUpdate();

        IOobject Uheader
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ
        );

        IOobject rhoHeader
        (
            "rho",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ
        );

        IOobject phiHeader
        (
            "phi",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ
        );

        if (Uheader.headerOk() and rhoHeader.headerOk())
        {
            
            #include "createFields.H"

            Info<< "    Reading U" << endl;
            volVectorField U(Uheader, mesh);
            Info<< "    Reading rho" << endl;
            volScalarField rho(rhoHeader, mesh);
            volScalarField invRho(1./rho);


            #include "compressibleCreatePhi.H"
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

            inertAcc = -(U & fvc::grad(U));
            inertAcc.correctBoundaryConditions();
            
            volScalarField magInertAcc(mag(inertAcc));
            volScalarField::GeometricBoundaryField& magInertAccBoundary =
                    magInertAcc.boundaryField();

            volScalarField magU(mag(U));
            volScalarField::GeometricBoundaryField& magUBoundary =
                    magU.boundaryField();

            runTime.setTime(timeDirs[timeI], timeI);

            dimensionedScalar minField =  dimensionedScalar("minField",dimensionSet(0,2,-2,0,0,0,0),gMax(psiField));

            runTime.setTime(timeDirs[timeI], timeI);
            label keepSolving = 0;
            while (keepSolving < 1)
            {
                runTime++;

                psiField.storePrevIter();

                volScalarField field = -fvc::div(inertAcc,"div(phi,U)");

                fvScalarMatrix potEqn
                (
                   fvm::ddt(coeffDTdt,psiField) 
                   + 
                   fvm::laplacian(psiField) 
                   == 
                   field
                   + 
                   fvc::ddt(coeffDTdt,psiField) 
                );

                psiField.correctBoundaryConditions();
                potEqn.solve();
                
                keepSolving++;
                Info << runTime.timeName() << endl;
                Info << psiField[4] << endl;
            }
            runTime.setTime(timeDirs[timeI], timeI);

            Info << "psiField min " <<  psiField[findMin(psiField)] <<  " positioned in cell "  << findMax(psiField) << " is " << mesh.C()[findMin(psiField)] << endl;

            if (normalize)
            {
                minField.value() = gMin(psiField);
                dimensionedScalar kineticEnergy = 0.5*fvc::domainIntegrate(rho*(U&U))/fvc::domainIntegrate(rho);
                psiField = (psiField - minField ) - 2 * kineticEnergy;
                psiField.correctBoundaryConditions();
            }

            if(fixedReference)
            {
                minField.value() = psiField[refCelli];
                psiField = psiField - minField;
                psiField.correctBoundaryConditions();
            }

            if (phiHeader.headerOk())
            {
                surfaceScalarField phi(phiHeader, mesh);
            }

            inertAcc.write();
            psiField.write();

        }
        else
        {
            Info<< "    No U" << endl;
        }

        Foam::Info<< Foam::endl;
    }

    return 0;
}


// ************************************************************************* //
