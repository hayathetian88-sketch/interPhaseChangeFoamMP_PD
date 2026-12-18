{	
    surfaceScalarField phiB("phiB", phi + fvc::interpolate(limitedAlpha1*rho1/rho)*phiVs);
    volScalarField divUb("divUb", fvc::div(phiB));

    volScalarField divU
    (
        mesh.moving()
      ? fvc::div(phi + mesh.phi())
      : fvc::div(phi)
    );
    



//    Info<< "AveR = "
//        << AveR.weightedAverage(mesh.V()).value()
//        << "  Min(" << AveR.name() << ") = " << min(AveR).value()
//        << "  Max(" << AveR.name() << ") = " << max(AveR).value()
//        << endl;



// expansion/shrinkage speed of bubble
    volScalarField gR(
	"gR", 
	// ((1.0-alpha1)*Cg_*pos(pSat_-p_rgh-2.0*sigma_/AveR)-alpha1*Cl_*neg(pSat_-p_rgh-2.0*sigma_/AveR))
    //             /(alpha0_+alpha1*(1.0-alpha1))
	// *0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/AveR))
	(Cg_*pos(pSat_-p_rgh-2.0*sigma_/AveR)-Cl_*neg(pSat_-p_rgh-2.0*sigma_/AveR))
	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/AveR))
	);


//    Info<< "G(R) = "
//       << gR.weightedAverage(mesh.V()).value()
//        << "  Min(" << gR.name() << ") = " << min(gR).value()
//        << "  Max(" << gR.name() << ") = " << max(gR).value()
//        << endl;



// inception speed of bubble
    volScalarField js(
	"js", 
//	N0_*(alpha1*Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)-(1.0-alpha1)*Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
//	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_)*jswitch)
	N0_*(Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)-Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_))
	);

//    Info<< "Js = "
//       << js.weightedAverage(mesh.V()).value()
//        << "  Min(" << js.name() << ") = " << min(js).value()
//        << "  Max(" << js.name() << ") = " << max(js).value()
//        << endl;



    dimensionedScalar dimCorr("dimCorr", dimArea/dimMass/dimVelocity, 1);

    dimensionedScalar zero_F0("zero_F0", dimless/dimVolume, 0);
    dimensionedScalar zero_F1("zero_F1", dimLength/dimVolume, 0);
    dimensionedScalar zero_F2("zero_F2", dimArea/dimVolume, 0);
    dimensionedScalar zero_F3("zero_F3", dimVolume/dimVolume, 0);


//    volScalarField fx0("fx0", alpha1*js);
//    volScalarField fx3("fx3", Gswitch*alpha1*r0_*r0_*r0_*js+3.0*gR*F2);

    volScalarField fx0("fx0", alpha1*js);
    volScalarField fx3("fx3", jswitch*Gswitch*alpha1*r0_*r0_*r0_*js+3.0*gR*F2);



        fvScalarMatrix F0Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F0)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phiB,
                upwind<scalar>(mesh, phiB)
            ).fvmDiv(phiB, F0)
          + fvm::SuSp(-divUb, F0)
         ==
            fx0 - fvm::SuSp(4.0/3.0*constant::mathematical::pi*fx3,F0)
        );

      F0Eqn.solve();

	F0  =   max(F0, zero_F0);

   	 volScalarField fx1("fx1", jswitch*Gswitch*alpha1*r0_*js+gR*F0);


        fvScalarMatrix F1Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F1)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phiB,
                upwind<scalar>(mesh, phiB)
            ).fvmDiv(phiB, F1)
          + fvm::SuSp(-divUb, F1)
         ==
            fx1- fvm::SuSp(4.0/3.0*constant::mathematical::pi*fx3,F1)
        );

        F1Eqn.solve();

	F1  =   max(F1, zero_F1);

	forAll(F1, cellI)
	{
	if (F0[cellI] == 0)
	F1[cellI]=0;
	}
 

    volScalarField fx2("fx2", jswitch*Gswitch*alpha1*r0_*r0_*js+2.0*gR*F1);

        fvScalarMatrix F2Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F2)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phiB,
                upwind<scalar>(mesh, phiB)
            ).fvmDiv(phiB, F2)
          + fvm::SuSp(-divUb, F2)
         ==
            fx2- fvm::SuSp(4.0/3.0*constant::mathematical::pi*fx3,F2)

        );

        F2Eqn.solve();

	F2  =   max(F2, zero_F2);

	forAll(F2, cellI)
	{
	if (F1[cellI] == 0)
	F2[cellI]=0;
	}

 
	fx3 = (jswitch*Gswitch*alpha1*r0_*r0_*r0_*js+3.0*gR*F2) * alpha1;

// fvScalarMatrix F3Eqn
//        (
//            fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F3)
//          + fv::gaussConvectionScheme<scalar>
//            (
//                mesh,
//                phi,
//                upwind<scalar>(mesh, phi)
//            ).fvmDiv(phi, F3)
//          - fvm::Sp(divU, F3)
//         ==
//            alpha1*alpha1*r0_*r0_*r0_*js
//            +alpha1*3.0*gR*F2
//        );

        fvScalarMatrix F3Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F3)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phiB,
                upwind<scalar>(mesh, phiB)
            ).fvmDiv(phiB, F3)
          + fvm::SuSp(-divUb, F3)
         ==
           fx3
        );

        F3Eqn.solve();



//volScalarField FX0
//(
//    "FX0",
//    alpha1*js
//);




//volScalarField FX1
//(
//    "FX1",
//    alpha1*r0_*js+gR*F0
//);



//volScalarField FX2
//(
//    "FX2",
//    alpha1*r0_*r0_*js+2*gR*F1
//);



//volScalarField FX3
//(
//    "FX3",
//    alpha1*r0_*r0_*r0_*js+3*gR*F2
//);



//volScalarField FVX
//(
//    "FVX",
//    4*constant::mathematical::pi/3*FX3
//);




//	FX3 = FX3*alpha1;
//	FX2 = FX2-F2*FVX;
//	FX2 = FX2*alpha1;
//    Info<< "FX2 = "
//       << FX2.weightedAverage(mesh.V()).value()
//        << "  Min(" << FX2.name() << ") = " << min(FX2).value()
//        << "  Max(" << FX2.name() << ") = " << max(FX2).value()
//        << endl;

//	FX1 = FX1-F1*FVX;
//	FX1 = FX1*alpha1;
//    Info<< "FX1 = "
//        << FX1.weightedAverage(mesh.V()).value()
//        << "  Min(" << FX1.name() << ") = " << min(FX1).value()
//        << "  Max(" << FX1.name() << ") = " << max(FX1).value()
//        << endl;

//	FX0 = FX0-F0*FVX;
//	FX0 = FX0*alpha1;
//    Info<< "FX0 = "
//       << FX0.weightedAverage(mesh.V()).value()
//        << "  Min(" << FX0.name() << ") = " << min(FX0).value()
//        << "  Max(" << FX0.name() << ") = " << max(FX0).value()
//        << endl;
    const scalar alphaMin = 1e-5;
    F3 = min
    (
        max(F3, zero_F3),
        dimensionedScalar(dimless, 3.0/(4.0*constant::mathematical::pi)*(1.0 - alphaMin))
    );
    forAll(F3, cellI)
	{
	if (F2[cellI] == 0)
	F3[cellI]=0;
	}

    tmp<surfaceScalarField> talphaPhi;

    dimensionedScalar dimCorrFlux("dimCorrFlux", dimless/dimVelocity/dimArea, 1);
        talphaPhi  =  (phi + pslipf) - 4.0/3.0*constant::mathematical::pi*F3Eqn.flux();
    dimensionedScalar dimCorrFlux2("dimCorrFlux", dimArea*dimVelocity, 1);


	alpha1 = 1.0-4.0/3.0*constant::mathematical::pi*F3;
	alpha1 =   max(alpha1, 0.0);
        alpha2 = 1.0 - alpha1;


	rhoPhi = talphaPhi()*(rho1 - rho2) + (phi+ pslipf)*rho2;

    rho = rho1*alpha1+rho2*alpha2;
	M0 = F0/max(alpha1, alphaMin);
	M1 = F1/max(alpha1, alphaMin);
	M2 = F2/max(alpha1, alphaMin);
	M3 = F3/max(alpha1, alphaMin);

}

