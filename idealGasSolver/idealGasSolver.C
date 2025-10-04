/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.1
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

Application
    idealGasSolver

Description
    Transient solver for laminar flow of compressible fluids.
    Commented section contain useful information to be printed in output log

    Uses the flexible PIMPLE (PISO-SIMPLE) solution

    Uses the internal energy for energy conservation equation.
    It is divided into average and variable part. 

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "basicPsiThermo.H"
#include "turbulenceModel.H"
#include "pimpleControl.H"

#include "interpolationTable.H"

#include "BCs/fixedShiftedInternalEnergy/fixedShiftedInternalEnergyFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    pimpleControl pimple(mesh);

    #include "createFields.H"
    #include "initContinuityErrs.H"
    #include "createTimeControls.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "compressibleCourantNo.H"
        #include "setDeltaT.H"

        runTime++;

        Info<< endl;
        Info<< "Time = " << runTime.timeName() << endl;
        Info<< "deltaT = " << runTime.deltaT() << nl << endl;

        Info << "g multiplier = " << runTime.time().timeOutputValue()  << " " << gTimeSeries(runTime.time().timeOutputValue()) << endl;
        scalar aa = gTimeSeries(runTime.time().timeOutputValue());
        dimensionedScalar tMult("one",dimless,aa);
        g = g0 * tMult;

        #include "rhoEqn.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            #include "UEqn.H"
        
            #include "eEqn.H"

            // --- PISO loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            turbulence->correct();

        }

        //Info << endl;
    	//Info << "Total internal energy post solve is " << fvc::domainIntegrate(rho*e) << endl;
        //Info << "Total kinetic energy post solve is  " << fvc::domainIntegrate(rho*K) << endl;

        //Info << nl
        // << "center of mass at time " 
        // << runTime.timeName()
        // << " is "
        // <<  gSum(rho*Ccells.internalField())/gSum(rho)
        // << nl << endl;

        //forAll(mesh.boundaryMesh(),patchI)
        //{
        //    if (not isA<processorPolyPatch>(mesh.boundaryMesh()[patchI]))
        //    Info<< "    Integral of p" 
        //        << " over vector area of patch "
        //        << mesh.boundaryMesh()[patchI].name() << '[' << patchI << ']' 
        //        << " at time " 
        //        << runTime.timeName() 
        //        << " is "
        //        << gSum
        //           (
        //               mesh.Sf().boundaryField()[patchI]
        //              *p.boundaryField()[patchI]
        //           )
        //        << nl;
        //}

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
