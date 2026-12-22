{
    volScalarField rAU("rAU", 1.0/UEqn.A());
    surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU));
    volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p_rgh));

// Info<< "\DebugInfo_PEqn_1\n" << endl;


    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::flux(HbyA)
      + fvc::interpolate(rho*rAU)*fvc::ddtCorr(U, phi)
    );

 //Info<< "\DebugInfo_PEqn_2\n" << endl;
    adjustPhi(phiHbyA, U, p_rgh);

    // 1. 面上の Ksf を直接使って Dslipf を構築（セル中心への2重補間ボケを排除）
    surfaceScalarField cSlipf
    (
        "cSlipf",
        fvc::interpolate(limitedAlpha1*(1.0 - limitedAlpha1)*((rho1 - rho2)/rho))
    );
    surfaceScalarField Dslipf("Dslipf", cSlipf * Ksf);

    // 非結合境界（壁面・流入出など）ではスリップ流束が 0 になるよう Dslipf = 0 に固定
    forAll(Dslipf.boundaryField(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            Dslipf.boundaryFieldRef()[patchi] = 0.0;
        }
    }

    // 滑り速度の慣性による持ち越し分（VsEqn.H の phiVsHbyA）に対応するスリップ流束
    surfaceScalarField phiSlipHbyA("phiSlipHbyA", cSlipf*phiVsHbyA);
    forAll(phiSlipHbyA.boundaryField(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            phiSlipHbyA.boundaryFieldRef()[patchi] = 0.0;
        }
    }

    surfaceScalarField phig
    (
        (
            interface.surfaceTensionForce()
          - ghf*fvc::snGrad(rho)
        )*rAUf*mesh.magSf()
    );

 //Info<< "\DebugInfo_PEqn_3\n" << endl;
    phiHbyA += phig;


 //Info<< "\DebugInfo_PEqn_4\n" << endl;


    // Update the pressure BCs to ensure flux consistency
    constrainPressure(p_rgh, U, phiHbyA, rAUf);

 //Info<< "\DebugInfo_PEqn_5\n" << endl;

    Pair<tmp<volScalarField>> vDotP = mixture->vDotP();

              
    const volScalarField& vDotcP = vDotP[0]();
    const volScalarField& vDotvP = vDotP[1]();




    volScalarField phiHbyA_("phiHbyA",  fvc::div(phiHbyA));

//    Info<< "phiHbyA_ = "
//       << phiHbyA_.weightedAverage(mesh.V()).value()
//        << "  Min(" << phiHbyA_.name() << ") = " << min(phiHbyA_).value()
//        << "  Max(" << phiHbyA_.name() << ") = " << max(phiHbyA_).value()
//        << endl;

    volScalarField lapP_("lapP_",  fvc::laplacian(rAUf, p_rgh));

//    Info<< "lapP_ = "
//       << lapP_.weightedAverage(mesh.V()).value()
//        << "  Min(" << lapP_.name() << ") = " << min(lapP_).value()
//        << "  Max(" << lapP_.name() << ") = " << max(lapP_).value()
//        << endl;


    volScalarField LHS("LHS",  phiHbyA_ - lapP_);

//    Info<< "LHS = "
//       << LHS.weightedAverage(mesh.V()).value()
//        << "  Min(" << LHS.name() << ") = " << min(LHS).value()
//        << "  Max(" << LHS.name() << ") = " << max(LHS).value()
//        << endl;


//    Info<< "alpha1 = "
//       << alpha1.weightedAverage(mesh.V()).value()
//        << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
//        << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
//        << endl;

    volScalarField gR(
	"gR", 
	-4.0/3.0*constant::mathematical::pi*(rho1-rho2)*3.0*F2*alpha1
	*sCoeff*(Cg_*pos(pSat_-p_rgh-2.0*sigma_/AveR) + Cl_*neg(pSat_-p_rgh-2.0*sigma_/AveR))
	*0.8164965*sqrt(1.0/rho1/(mag(pSat_+rho*gh-p_rgh-2.0*sigma_/AveR)+0.01*pSat_))
	);


//    Info<< "gR = "
//       << gR.weightedAverage(mesh.V()).value()
//        << "  Min(" << gR.name() << ") = " << min(gR).value()
//        << "  Max(" << gR.name() << ") = " << max(gR).value()
//        << endl;

//    volScalarField js(
//	"js", 
//	N0_*(alpha1*Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)-(1.0-alpha1)*Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
//	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_)*jswitch)
//	-4.0/3.0*constant::mathematical::pi*(rho1-rho2)*alpha1*alpha1*r0_*r0_*r0_
 //               *N0_*(Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)+Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
//	*0.8164965*sqrt(1.0/rho1/mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_))
//
//	);



    dimensionedScalar dimCoeff("dimCoeff", dimMass/dimVolume, 1);


 //Info<< "\DebugInfo_PEqn_6\n" << endl;

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix p_rghEqn
        (
            fvc::div(phiHbyA) - fvm::laplacian(rAUf, p_rgh)
	==
                         -gR/rho*(pSat_- rho*gh - 2.0*sigma_/AveR)
     	    +  fvm::Sp(gR/rho, p_rgh)
          );
        
        // スリップ流束 = cSlipf*phiVs
        //   = cSlipf*phiVsHbyA（慣性の持ち越し分, 陽的） - Dslipf*snGrad(p_rgh)*|Sf|（陰的）
        fvScalarMatrix pSlipEqn
        (
            fvc::div(phiSlipHbyA)
          - fvm::laplacian(Dslipf, p_rgh)
        );
 //Info<< "\DebugInfo_PEqn_7\n" << endl;

       p_rghEqn.setReference(pRefCell, pRefValue);

       solve
       (
           p_rghEqn + pSlipEqn,
           mesh.solver(p_rgh.select(pimple.finalInnerIter()))
       );

//    Info<< "p_rgh = "
//       << p_rgh.weightedAverage(mesh.V()).value()
//        << "  Min(" << p_rgh.name() << ") = " << min(p_rgh).value()
//        << "  Max(" << p_rgh.name() << ") = " << max(p_rgh).value()
//        << endl;



 //Info<< "\DebugInfo_PEqn_8\n" << endl;

        if (pimple.finalNonOrthogonalIter())
        {
            phi = phiHbyA + p_rghEqn.flux();

            // スリップフラックス = 陽的な持ち越し分 + 陰的に解かれた分 (-Dslipf * snGrad(p_rgh) * magSf)
            pslipf = phiSlipHbyA + pSlipEqn.flux();
            pslipdiv = fvc::div(pslipf);

            // 【重要】新しい圧力場 p_rgh に合わせて phiVs と Vs も同期させる
            // これにより次ステップの alphaEqn での pslipf と phiVs の不整合が完全に消える
            // VsEqn.H の時間発展式: phiVs = phiVsHbyA - Ksf*snGrad(p_rgh)*|Sf|
            phiVs = phiVsHbyA - Ksf * fvc::snGrad(p_rgh) * mesh.magSf();
            forAll(phiVs.boundaryField(), patchi)
            {
                if (!mesh.boundary()[patchi].coupled())
                {
                    phiVs.boundaryFieldRef()[patchi] = 0.0;
                }
            }
            Vs = fvc::reconstruct(phiVs);
            Vs.correctBoundaryConditions();
            pcoeff = ((rho1 - rho2)/rho)*Vs;

            U = HbyA + rAU*fvc::reconstruct((phig + p_rghEqn.flux())/rAUf);
            U.correctBoundaryConditions();
            fvOptions.correct(U);
        }
    }

    p == p_rgh + rho*gh;

    if (p_rgh.needReference())
    {
        p += dimensionedScalar
        (
            "p",
            p.dimensions(),
            pRefValue - getRefCellValue(p, pRefCell)
        );
        p_rgh = p - rho*gh;
    }

    volScalarField pRef("pRef", p_rgh - mixture->pSat());


//    Info<< "pRef = "
//       << pRef.weightedAverage(mesh.V()).value()
//        << "  Min(" << pRef.name() << ") = " << min(pRef).value()
//        << "  Max(" << pRef.name() << ") = " << max(pRef).value()
//        << endl;

}
