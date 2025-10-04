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
    medium.H

Description
    template for porous medium shape
\*---------------------------------------------------------------------------*/


// volVectorField containig coordinates of cell centers
const volVectorField& Ccells = U.mesh().C();
const pointField& points = mesh.points();
vector mask(0,0,1);
scalar gSc = g.value() & mask;

scalar r = r1;
scalar z;
scalar zMin = gMin(points & mask);
scalar p0 = p[1];

scalar R = Foam::specie::RR();
volScalarField mField = 1./(thermo.Cv()/(3./2.*R));
scalar M;

forAll(Ccells, celli)
{
   r = Ccells[celli].z() - r1;
   z = Ccells[celli].z() - zMin;
   T[celli] = t1 + r/(r2-r1)*(t2-t1);
   M = mField[celli];
   if (t2 == t1)
   {
       p[celli] = p0*Foam::exp(  (gSc * M * r / R / t1 ));
   }
   else
   {
       p[celli] = p0*Foam::pow( T[celli], (gSc * M * (r2-r1) / R / (t2-t1) ));
   }
}
p.correctBoundaryConditions();
T.correctBoundaryConditions();
rho = (mField/R)*(p/T);
