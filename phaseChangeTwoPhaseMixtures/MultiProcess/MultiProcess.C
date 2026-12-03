/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "MultiProcess.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //


namespace Foam
{
namespace phaseChangeTwoPhaseMixtures
{
    defineTypeNameAndDebug(MultiProcess, 1);
    addToRunTimeSelectionTable
    (
        phaseChangeTwoPhaseMixture,
        MultiProcess,
        components
    );
}
}

//

Foam::phaseChangeTwoPhaseMixtures::MultiProcess::MultiProcess
(
    const volVectorField& U,
    const surfaceScalarField& phi
)
:
    phaseChangeTwoPhaseMixture(typeName, U, phi),

    N0_("N0", dimless/dimLength/dimVolume, phaseChangeTwoPhaseMixtureCoeffs_),
    r0_("r0", dimLength, phaseChangeTwoPhaseMixtureCoeffs_),
    Cl_("Cl", dimless,  phaseChangeTwoPhaseMixtureCoeffs_),
    Cg_("Cg", dimless,  phaseChangeTwoPhaseMixtureCoeffs_),
    sigma_("sigma", dimPressure*dimLength,  phaseChangeTwoPhaseMixtureCoeffs_),
    alpha0_("alpha0", dimless, phaseChangeTwoPhaseMixtureCoeffs_),
    jswitch("jswitch", dimless, phaseChangeTwoPhaseMixtureCoeffs_),
    sCoeff("sCoeff", dimless, phaseChangeTwoPhaseMixtureCoeffs_),


    p0_(pSat().dimensions(),Zero)
{
        correct();
}


    //memberfunctions//


Foam::tmp<Foam::volScalarField>
Foam::phaseChangeTwoPhaseMixtures::MultiProcess::AveR
(
    const volScalarField& F0, 
    const volScalarField& F1
) const
{
      return ((N0_*r0_*r0_/3.0)+F1)/((N0_*r0_/3.0)+F0);
}



      
//Foam::tmp<Foam::volScalarField>
//Foam::phaseChangeTwoPhaseMixtures::MultiProcess::pCoeff1
//(
//	const volScalarField& limitedAlpha1
//) const
//{	  
//
//    dimensionedScalar dimCorrP("dimCorrP", dimArea/dimMass/dimVelocity, 1.0);
//    return
//        (4/3*constant::mathematical::pi*rho1()/3*dimCorrP
//        /(alpha0_+limitedAlpha1*(1-limitedAlpha1)));
//}


//Foam::tmp<Foam::volScalarField>
//Foam::phaseChangeTwoPhaseMixtures::MultiProcess::pCoeff2
//(
//	const volScalarField& F2
//) const
//{
//   const volScalarField& F0 = alpha1_.db().lookupObject<volScalarField>("F0");
//   const volScalarField& F1 = alpha1_.db().lookupObject<volScalarField>("F1");	
//       volScalarField AveR(this->AveR(F0,F1));
//   
//    volScalarField limitedAlpha1(min(max(alpha1_, scalar(0)), scalar(1)));
//
//    return
//        (3*AveR*limitedAlpha1*F2+limitedAlpha1*limitedAlpha1*N0_*r0_*r0_*r0_*r0_*jswitch_);
//}



Foam::Pair<Foam::tmp<Foam::volScalarField>>
Foam::phaseChangeTwoPhaseMixtures::MultiProcess::mDotAlphal() const
{
   const volScalarField& F0 = alpha1_.db().lookupObject<volScalarField>("F0");
   const volScalarField& F1 = alpha1_.db().lookupObject<volScalarField>("F1");	
       volScalarField AveR(this->AveR(F0,F1));
    
    const volScalarField& p = alpha1_.db().lookupObject<volScalarField>("p");

    return Pair<tmp<volScalarField>>
    (
        Cg_*pos(pSat()-p-2*sigma_/AveR)*sqrt(2.0/3.0/rho1()),

        Cl_*neg(pSat()-p-2*sigma_/AveR)*sqrt(2.0/3.0/rho1())
    );
}


Foam::Pair<Foam::tmp<Foam::volScalarField>>
Foam::phaseChangeTwoPhaseMixtures::MultiProcess::mDotP() const
{
   const volScalarField& F0 = alpha1_.db().lookupObject<volScalarField>("F0");
   const volScalarField& F1 = alpha1_.db().lookupObject<volScalarField>("F1");
   const volScalarField& F2 = alpha1_.db().lookupObject<volScalarField>("F2");	
       volScalarField AveR(this->AveR(F0,F1));
    
    const volScalarField& p = alpha1_.db().lookupObject<volScalarField>("p");
         volScalarField limitedAlpha1(min(max(alpha1_, scalar(0)), scalar(1)));
	

    return Pair<tmp<volScalarField>>
    (
        -4.0/3.0*constant::mathematical::pi*(rho1()-rho2())*3*F2
	*sCoeff*Cg_*pos(pSat()-p-2.0*sigma_/AveR)
	*0.8164965*sqrt(1.0/rho1()/((mag(pSat()-p-2.0*sigma_/AveR))+0.01*pSat())),
//	-4/3*constant::mathematical::pi*rho1()*limitedAlpha1*N0_*r0_*r0_*r0_
//	*sCoeff*Cg_*pos(p0_-p-2*sigma_/r0_)
//	*0.8164965*sqrt(1/rho1()/mag(p0_-p-2*sigma_/r0_))*jswitch,

        4.0/3.0*constant::mathematical::pi*(rho1()-rho2())*3*F2
	*sCoeff*Cl_*neg(pSat()-p-2.0*sigma_/AveR)
	*0.8164965*sqrt(1.0/rho1()/((mag(pSat()-p-2.0*sigma_/AveR))+0.01*pSat()))
//	+4/3*constant::mathematical::pi*rho1()*limitedAlpha1*N0_*r0_*r0_*r0_
//	*sCoeff*Cl_*neg(p0_-p-2*sigma_/r0_)
//	*0.8164965*sqrt(1/rho1()/mag(p0_-p-2*sigma_/r0_))*jswitch  
	);
}

void Foam::phaseChangeTwoPhaseMixtures::MultiProcess::correct()
{}


bool Foam::phaseChangeTwoPhaseMixtures::MultiProcess::read()
{
    if (phaseChangeTwoPhaseMixture::read())
    {
        phaseChangeTwoPhaseMixtureCoeffs_ = optionalSubDict(type() + "Coeffs");

        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("N0", N0_);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("Cl", Cl_);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("Cg", Cg_);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("r0", r0_);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("sigma", sigma_);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("alpha0", alpha0_);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("jswitch", jswitch);
        phaseChangeTwoPhaseMixtureCoeffs_.readEntry("sCoeff", sCoeff);


        return true;
    }

    return false;
}

// ************************************************************************* //
