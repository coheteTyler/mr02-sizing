// Passive GOX tracer Y_gox, solved every time step on the transient VOF flow.
//
// Y_gox is the GOX-origin fraction of the GAS in a cell (1 = gas that came in
// through the GOX inlet, 0 = gas from elsewhere or liquid). The conserved
// quantity per unit volume is alpha_g * Y_gox, transported by the gas
// volumetric flux phi_g = phi - alphaPhi10, where alphaPhi10 is the MULES
// diesel flux satisfying ddt(alpha_diesel) + div(alphaPhi10) = 0. Since
// div(phi) = 0, ddt(alpha_g) + div(phi_g) = 0, so a uniform Y_gox stays
// uniform (boundedness of the carrier equation).
// Optional gas diffusivity D_gox from transportProperties (default 0).
{
    volScalarField alphaG
    (
        "alphaG",
        max(scalar(1) - alpha1, scalar(0))
    );
    surfaceScalarField phiG("phiG", phi - alphaPhi10);
    surfaceScalarField alphaGf("alphaGf", fvc::interpolate(alphaG));

    fvScalarMatrix YgoxEqn
    (
        fvm::ddt(alphaG, Ygox)
      + fvm::div(phiG, Ygox, "div(phiG,Ygox)")
      - fvm::laplacian(Dgox*alphaGf, Ygox)
    );
    // Liquid-filled cells (alpha_g -> 0) have an all-zero row: no gas to carry
    // the tracer. Pin Y_gox there to its previous value with a diagonal term of
    // size 1/dt, which vanishes as alpha_g -> 1, so gas cells are unaffected.
    const volScalarField pin
    (
        "YgoxPin",
        (scalar(1) - alphaG) / runTime.deltaT()
    );
    YgoxEqn += fvm::Sp(pin, Ygox) - pin*Ygox.oldTime();

    YgoxEqn.relax();
    YgoxEqn.solve();

    Ygox.max(0.0);
    Ygox.min(1.0);
    // Cells that are essentially liquid carry no gas; store 0 there.
    Ygox = Ygox*pos0(alphaG - scalar(1e-3));
    Ygox.correctBoundaryConditions();

    const dimensionedScalar gasVol(fvc::domainIntegrate(alphaG));
    Info<< "Y_gox: min " << min(Ygox).value() << " max " << max(Ygox).value()
        << " gas-weighted mean "
        << (fvc::domainIntegrate(alphaG*Ygox)/max(gasVol, dimensionedScalar("smallVol", dimVolume, SMALL))).value()
        << endl;
}
