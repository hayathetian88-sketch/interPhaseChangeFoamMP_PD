/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

class
        Foam::phaseChangeTwoPhaseMixtures::MultiProcess

Description 
    multi-process cavitation model.
    
sorceFiles
        MultiProcess.C

\*--------------------------------------------------------------------*/

#ifndef MultiProcess_H
#define MultiProcess_H

#include "phaseChangeTwoPhaseMixture.H"

//**************************************************************************//

namespace Foam
{
namespace phaseChangeTwoPhaseMixtures
{

/*--------------------------------------------------------------------*\
                              Class Multiprocess
\*--------------------------------------------------------------------*/

class MultiProcess
:
    public phaseChangeTwoPhaseMixture
{
	// Private data

        //- Number density of bubble nuclei 
        dimensionedScalar N0_;
          
        //- Maximum bubble nuclei radius
        dimensionedScalar r0_;
        dimensionedScalar Cl_;
        dimensionedScalar Cg_;

        dimensionedScalar sigma_;


        //numerical offset of alpha  for G(R) and J0 
        dimensionedScalar alpha0_;

        //flag to switch on on/off of source turm representing babble inception 
        dimensionedScalar jswitch;

        //parameter to contol significance of source term for pressure-equation
        dimensionedScalar sCoeff;


        dimensionedScalar p0_;

        //- Averaged bubbler radius 
        tmp<volScalarField>AveR(const volScalarField& F0, 
                                 const volScalarField& F1
   				) const;

//        tmp<volScalarField>pCoeff1(const volScalarField& limitedAlpha1) const;

//        tmp<volScalarField>pCoeff2(const volScalarField& F2) const;
       
      

public:

  //runtime information
   TypeName("MultiProcess");

    // Constructors
       //-construct from components
       MultiProcess
       (
            const volVectorField& U,
            const surfaceScalarField& phi
       );

    //- destructor
    virtual ~MultiProcess() = default;
    
    //Member Functioins
    virtual Pair<tmp<volScalarField>> mDotAlphal() const;
    virtual Pair<tmp<volScalarField>> mDotP() const;
    virtual void correct();
    virtual bool read();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace phaseChangeTwoPhaseMixtures
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
