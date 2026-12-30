"""Build a coarse compressibleInterFoam smoke case: one 5/32 in (3.969 mm) square-equivalent GOX slot
sonic inlet into a chamber at the Phase 1 open-pipe face pressure. SMOKE / PREDICTED.
Runs on ESI OpenFOAM v2412 (box: /workspace/.of2412). No GOX tracer (stock solver)."""
import math, sys
from pathlib import Path

G = 1.395
R = 259.84
T0 = 293.15
P0 = 4.7846e5          # GOX total pressure, Cd 0.75, phase1_trade
RC = (2 / (G + 1)) ** (G / (G - 1))
PE = RC * P0           # sonic hole-exit static
TE = T0 * 2 / (G + 1)
UE = math.sqrt(G * R * TE)
PC = 1.1451e5          # Phase 1 face static, Sch 80S, eta 0.90
D = 5 / 32 * 0.0254
SIDE = math.sqrt(math.pi / 4) * D   # square of equal area

HDR = "FoamFile{version 2.0; format ascii; class %s; object %s;}\n"

def w(p, cls, name, body):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(HDR % (cls, name) + body)

def build(case: Path, end=2.0e-4, n=(24, 24, 48)):
    L = 0.040; H = 0.020
    s = SIDE / 2
    xs = [-H, -s, s, H]
    nx = [ (n[0] - n[0]//3)//2, n[0]//3, (n[0] - n[0]//3)//2 ]
    # vertices: 4 x-lines * 4 y-lines * 2 z
    v = []
    for z in (0.0, L):
        for y in xs:
            for x in xs:
                v.append((x, y, z))
    def vid(i, j, k):
        return k * 16 + j * 4 + i
    blocks, bnd = [], {"inlet": [], "face": [], "outlet": [], "sides": []}
    for j in range(3):
        for i in range(3):
            b = [vid(i, j, 0), vid(i+1, j, 0), vid(i+1, j+1, 0), vid(i, j+1, 0),
                 vid(i, j, 1), vid(i+1, j, 1), vid(i+1, j+1, 1), vid(i, j+1, 1)]
            blocks.append("hex (%s) (%d %d %d) simpleGrading (1 1 1)" % (" ".join(map(str, b)), nx[i], nx[j], n[2]))
            bottom = (b[0], b[3], b[2], b[1])
            (bnd["inlet"] if (i == 1 and j == 1) else bnd["face"]).append(bottom)
            bnd["outlet"].append((b[4], b[5], b[6], b[7]))
            if i == 0: bnd["sides"].append((b[0], b[4], b[7], b[3]))
            if i == 2: bnd["sides"].append((b[1], b[2], b[6], b[5]))
            if j == 0: bnd["sides"].append((b[0], b[1], b[5], b[4]))
            if j == 2: bnd["sides"].append((b[3], b[7], b[6], b[2]))
    fmt = lambda f: "(" + " ".join(map(str, f)) + ")"
    bm = "scale 1;\nvertices (\n" + "\n".join("(%.8g %.8g %.8g)" % p for p in v) + "\n);\nblocks (\n" + "\n".join(blocks) + "\n);\nedges ();\nboundary (\n"
    bm += "inlet { type patch; faces (%s); }\n" % " ".join(fmt(f) for f in bnd["inlet"])
    bm += "injectorFace { type wall; faces (%s); }\n" % " ".join(fmt(f) for f in bnd["face"])
    bm += "outlet { type patch; faces (%s); }\n" % " ".join(fmt(f) for f in bnd["outlet"])
    bm += "sides { type patch; faces (%s); }\n" % " ".join(fmt(f) for f in bnd["sides"])
    bm += ");\nmergePatchPairs ();\n"
    w(case / "system/blockMeshDict", "dictionary", "blockMeshDict", bm)
    w(case / "system/controlDict", "dictionary", "controlDict", f"""application compressibleInterFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT 1e-8;
writeControl runTime; writeInterval {end/4}; purgeWrite 0; writeFormat ascii; writePrecision 8;
adjustTimeStep yes; maxCo 0.3; maxAlphaCo 0.3; maxDeltaT 1e-6;
""")
    w(case / "system/fvSchemes", "dictionary", "fvSchemes", """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes {
  div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear;
  div(rhoPhi,U) Gauss upwind; div(rhoPhi,T) Gauss upwind; div(rhoPhi,K) Gauss upwind; div(phi,p) Gauss upwind; div(phid1,p_rgh) Gauss upwind; div(phid2,p_rgh) Gauss upwind;
  div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    w(case / "system/fvSolution", "dictionary", "fvSolution", """solvers {
  "alpha.diesel.*" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; MULESCorr no; nLimiterIter 5;
    solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
  ".*(rho|rhoFinal)" { solver diagonal; }
  "pcorr.*" { solver PCG; preconditioner { preconditioner GAMG; tolerance 1e-5; relTol 0; smoother DICGaussSeidel; } tolerance 1e-5; relTol 0; maxIter 100; }
  p_rgh { solver GAMG; tolerance 1e-8; relTol 0.01; smoother GaussSeidel; }
  p_rghFinal { solver GAMG; tolerance 1e-8; relTol 0; smoother GaussSeidel; }
  U { solver smoothSolver; smoother GaussSeidel; tolerance 1e-7; relTol 0; nSweeps 1; }
  "(T|k|B|nuTilda).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
}
PIMPLE { momentumPredictor no; transonic yes; nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; }
""")
    rho_e = PE / (R * TE)
    rho_c = PC / (R * T0)
    w(case / "constant/thermophysicalProperties", "dictionary", "thermophysicalProperties", "phases (diesel gas);\npMin 1000;\nsigma { type constant; sigma 0.0279; }\n")
    w(case / "constant/thermophysicalProperties.gas", "dictionary", "thermophysicalProperties.gas", f"""thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }}
mixture {{ specie {{ molWeight {8314.462618 / R:.4f}; }} thermodynamics {{ Cp {G * R / (G - 1):.3f}; Hf 0; }} transport {{ mu {2.08e-5}; Pr 0.7; }} }}
""")
    w(case / "constant/thermophysicalProperties.diesel", "dictionary", "thermophysicalProperties.diesel", """thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; }
mixture { specie { molWeight 170; } equationOfState { rho 846.9; } thermodynamics { Cp 2000; Hf 0; } transport { mu 2.371e-3; Pr 10; } }
""")
    w(case / "constant/turbulenceProperties", "dictionary", "turbulenceProperties", "simulationType laminar;\n")
    w(case / "constant/g", "dictionary", "g", "dimensions [0 1 -2 0 0 0 0]; value (0 0 0);\n")
    walls = "injectorFace sides"
    w(case / "0/U", "volVectorField", "U", f"""dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField {{
  inlet {{ type fixedValue; value uniform (0 0 {UE:.4f}); }}
  injectorFace {{ type noSlip; }}
  sides {{ type slip; }}
  outlet {{ type pressureInletOutletVelocity; value uniform (0 0 0); }}
}}
""")
    w(case / "0/p_rgh", "volScalarField", "p_rgh", f"""dimensions [1 -1 -2 0 0 0 0];
internalField uniform {PC:.1f};
boundaryField {{
  inlet {{ type fixedValue; value uniform {PE:.1f}; }}
  injectorFace {{ type fixedFluxPressure; value uniform {PC:.1f}; }}
  sides {{ type fixedFluxPressure; value uniform {PC:.1f}; }}
  outlet {{ type totalPressure; p0 uniform {PC:.1f}; }}
}}
""")
    w(case / "0/p", "volScalarField", "p", f"""dimensions [1 -1 -2 0 0 0 0];
internalField uniform {PC:.1f};
boundaryField {{ ".*" {{ type calculated; value uniform {PC:.1f}; }} }}
""")
    w(case / "0/T", "volScalarField", "T", f"""dimensions [0 0 0 1 0 0 0];
internalField uniform {T0};
boundaryField {{
  inlet {{ type fixedValue; value uniform {TE:.3f}; }}
  injectorFace {{ type zeroGradient; }}
  sides {{ type zeroGradient; }}
  outlet {{ type inletOutlet; inletValue uniform {T0}; value uniform {T0}; }}
}}
""")
    w(case / "0/alpha.diesel", "volScalarField", "alpha.diesel", f"""dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField {{ inlet {{ type fixedValue; value uniform 0; }} injectorFace {{ type zeroGradient; }} sides {{ type zeroGradient; }} outlet {{ type inletOutlet; inletValue uniform 0; value uniform 0; }} }}
""")
    return dict(PE=PE, TE=TE, UE=UE, rho_e=rho_e, rho_c=rho_c, side_mm=SIDE * 1e3, pe_over_pc=PE / PC)

if __name__ == "__main__":
    print(build(Path(sys.argv[1])))
