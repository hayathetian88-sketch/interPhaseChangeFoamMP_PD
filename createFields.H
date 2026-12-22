Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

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

#include "createPhi.H"
Info<< "Creating phaseChangeTwoPhaseMixture\n" << endl;
autoPtr<phaseChangeTwoPhaseMixture> mixture =
    phaseChangeTwoPhaseMixture::New(U, phi);

volScalarField& alpha1(mixture->alpha1());
volScalarField& alpha2(mixture->alpha2());

const dimensionedScalar& rho1 = mixture->rho1();
const dimensionedScalar& rho2 = mixture->rho2();


// Need to store rho for ddt(rho, U)
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT
    ),
    alpha1*rho1 + alpha2*rho2
);
rho.oldTime();


// Construct interface from alpha1 distribution
interfaceProperties interface(alpha1, U, mixture());

// Construct incompressible turbulence model
autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, mixture())
);


#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"


volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rho*gh
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell
(
    p,
    p_rgh,
    pimple.dict(),
    pRefCell,
    pRefValue
);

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

mesh.setFluxRequired(p_rgh.name());
mesh.setFluxRequired(alpha1.name());

#include "createFvOptions.H"

IOobject alphaPhi10Header
(
    IOobject::groupName("alphaPhi0", alpha1.group()),
    runTime.timeName(),
    mesh,
    IOobject::NO_READ,
    IOobject::NO_WRITE
);

volScalarField Ks
(
    IOobject
    (
        "Ks",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Ks", dimVelocity/(dimPressure/dimLength), 0.0)
);

surfaceScalarField Ksf
(
    IOobject
    (
        "Ksf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Ksf", dimVelocity/(dimPressure/dimLength), 0.0)
);

volScalarField limitedAlpha1
(
    IOobject
    (
        "limitedAlpha1",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    min(max(alpha1, scalar(1e-8)), scalar(1))
);

volVectorField Vs
(
    IOobject
    (
        "Vs",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

surfaceScalarField phiVs
(
    IOobject
    (
        "phiVs",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::flux(Vs)
);

forAll(phiVs.boundaryField(), patchi)
{
    if (!mesh.boundary()[patchi].coupled())
    {
        phiVs.boundaryFieldRef()[patchi] = 0.0;
    }
}

// 滑り速度の時間発展式で phiVs.oldTime() を使うため、旧時刻値の保存を有効にする
phiVs.oldTime();

// 滑り速度の慣性による持ち越し分の面フラックス（VsEqn.H で設定）
surfaceScalarField phiVsHbyA
(
    IOobject
    (
        "phiVsHbyA",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimVolume/dimTime, Zero)
);

volVectorField pcoeff
(
    IOobject
    (
        "pcoeff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    ((rho1 - rho2)/rho)*Vs
);

surfaceScalarField pslipf
(
    IOobject
    (
        "pslipf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::flux(pcoeff * limitedAlpha1 * (1.0 - limitedAlpha1))
);

forAll(pslipf.boundaryField(), patchi)
{
    if (!mesh.boundary()[patchi].coupled())
    {
        pslipf.boundaryFieldRef()[patchi] = 0.0;
    }
}

volScalarField Reb
(
    IOobject("Reb", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("Reb", dimless, 0.0)
);

volScalarField pslipdiv
(
    IOobject
    (
        "pslipdiv",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE // 時間ディレクトリに出力
    ),
    mesh,
    dimensionedScalar("pslipdiv", dimless/dimTime, 0.0) // 次元は [1/(Pa・s)]
);

volVectorField taus
(
    IOobject
    (
        "taus",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("taus", dimForce/dimVolume, vector::zero)
);

//MP model 



Info<< "Reading field M0\n" << endl;
volScalarField M0
(
    IOobject
    (
        "M0",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

Info<< "Reading field M1\n" << endl;
volScalarField M1
(
    IOobject
    (
        "M1",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

Info<< "Reading field M2\n" << endl;
volScalarField M2
(
    IOobject
    (
        "M2",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

Info<< "Reading field M3\n" << endl;
volScalarField M3
(
    IOobject
    (
        "M3",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);


volScalarField F0
(
    IOobject
    (
        "F0",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

volScalarField F1
(
    IOobject
    (
        "F1",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

volScalarField F2
(
    IOobject
    (
        "F2",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

volScalarField F3
(
    IOobject
    (
        "F3",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
        mesh
);

F0 = M0*alpha1;
F1 = M1*alpha1;
F2 = M2*alpha1;
F3 = M3*alpha1;


