{
    // =====================================================================
    //  滑り速度 Vs の時間発展式（気泡の相対運動方程式）
    //
    //    mEff dVs/dt = - sqrt(alpha1) grad(p_rgh) - K Vs
    //
    //    mEff = rho2 + CA*rho1                 （仮想質量を含む有効質量）
    //    K    = 9 rho1 nu/(2 R^2) * max(1 + 0.15 Re^0.687, 0.44 Re/24)
    //           （Schiller-Naumann: C_D = max(24/Re (1+0.15 Re^0.687), 0.44)）
    //    Re   = 2 R |Vs| / nu                   （前反復の Vs で評価して抗力を線形化）
    //    R    = AveR
    //
    //  定常 (dVs/dt = 0) では従来の終端速度（Stokes 側 S0 / C_D=0.44 側 sN）と一致する。
    //
    //  Euler 陰解法で離散化すると
    //    Vs = As*Vs^n - Bs*grad(p_rgh)
    //    As = (mEff/dt)/(mEff/dt + K),   Bs = sqrt(alpha1)/(mEff/dt + K)
    //  となる。面フラックスで書いて
    //    phiVs = phiVsHbyA - Ksf*snGrad(p_rgh)*|Sf|
    //    phiVsHbyA = interpolate(As)*phiVs^n,   Ksf = interpolate(Bs)
    //  とし、-Ksf*snGrad(p_rgh) の部分は pEqn で圧力と連立して陰的に解く。
    //
    //  Vs^n には phiVs.oldTime()（前時間ステップ終了時の面フラックス）を使うので、
    //  PIMPLE の外部反復ごとに呼んでも時間離散は崩れない。
    //  K, Bs は alpha1, AveR, |Vs| に依存するので外部反復ごとに更新する。
    // =====================================================================

    const dimensionedScalar nu
    (
        "nu",
        dimViscosity,
        mixture->subDict(mixture->phase1Name())
    );

    // 仮想質量係数（transportProperties の MultiProcessCoeffs に CA があれば使う）
    const dimensionedScalar CA
    (
        dimensionedScalar::getOrDefault("CA", MPCoeffs_, dimless, 0.5)
    );

    const dimensionedScalar mEff("mEff", rho2 + CA*rho1);
    const dimensionedScalar mByDt("mByDt", mEff/runTime.deltaT());

    // 前反復の Vs で Re_b を評価
    Reb = 2.0*AveR*mag(Vs)/nu;

    volScalarField Kdrag
    (
        "Kdrag",
        4.5*rho1*nu/sqr(AveR)
       *max(1.0 + 0.15*pow(Reb, 0.687), (0.44/24.0)*Reb)
    );

    volScalarField rDenom("rDenom", 1.0/(mByDt + Kdrag));

    // Bs（圧力勾配に対する係数）: createFields.H のグローバルな Ks, Ksf に代入
    Ks  = sqrt(limitedAlpha1)*rDenom;
    Ksf = fvc::interpolate(Ks);

    // 慣性による前時間ステップからの持ち越し分
    phiVsHbyA = fvc::interpolate(mByDt*rDenom)*phiVs.oldTime();

    forAll(phiVsHbyA.boundaryField(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            phiVsHbyA.boundaryFieldRef()[patchi] = 0.0;
        }
    }

    // 予測子（現在の p_rgh を使用）。UEqn の taus と MPEqn 以外の出力用。
    // 圧力修正後の値は pEqn.H で同じ式により更新される。
    phiVs = phiVsHbyA - Ksf*fvc::snGrad(p_rgh)*mesh.magSf();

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
    Reb = 2.0*AveR*mag(Vs)/nu;

    // 慣性の効き具合: tau = mEff/K（緩和時間）と deltaT の比
    volScalarField tauByDt("tauByDt", (mEff/Kdrag)/runTime.deltaT());

    Info<< "Vs: CA = " << CA.value()
        << "  tau/dt min = " << gMin(tauByDt.primitiveField())
        << "  max = " << gMax(tauByDt.primitiveField()) << nl
        << "    max(Ks) = " << gMax(Ks.primitiveField())
        << "  Re_b min = " << min(Reb).value()
        << "  max = " << max(Reb).value()
        << "  max|Vs| = " << gMax(mag(Vs.primitiveField())) << " [m/s]"
        << endl;
}
