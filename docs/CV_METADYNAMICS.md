# Native CV metadynamics in SimpleMD (`-cvmtd_file`)

AI-generated (Dec 2026), machine-tested only; human production testing pending. Code:
`src/capabilities/colvar/` (`collective_variables.*`, `cv_metadynamics.*`), hook in `SimpleMD::ApplyCVBias()`.

## Purpose

Metadynamics on a few collective variables (CVs) without PLUMED and without a PLUMED input file: standard
(Laio, Parrinello, PNAS 99, 12562 (2002)) and well-tempered (Barducci, Bussi, Parrinello, PRL 100, 020603 (2008)).
Not a PLUMED replacement: a small CV set for conformational changes (distance, dihedral, linear combination).
Energies and forces equal PLUMED's METAD for the same hills (see Validation). Files are in PLUMED format, so
`plumed sum_hills` and existing COLVAR/HILLS scripts keep working.

## Usage

```sh
curcuma -md 5hel.xyz -method gfn2 -T 298.15 -dt 1 -MaxTime 20000 \
  -cvmtd_file helsum.json -cvmtd_height 2.0 -cvmtd_pace 25 -cvmtd_biasfactor 60
```

```json
{ "cvs": [
    { "name": "hel", "type": "combination", "sigma": 0.1, "unit": "rad",
      "terms": [ { "type": "dihedral", "atoms": [3,4,22,21], "coeff": 1.0 },
                 { "type": "dihedral", "atoms": [4,22,21,20], "coeff": 1.0 },
                 { "type": "dihedral", "atoms": [22,21,20,19], "coeff": 1.0 } ] },
    { "name": "t1", "type": "dihedral", "atoms": [3,4,22,21], "bias": false } ],
  "walls": [ { "cv": "hel", "type": "upper", "at": 2.0, "kappa": 500, "exp": 2 } ] }
```

This is PLUMED's `t1: TORSION ATOMS=3,4,22,21 ... hel: COMBINE ARG=t1,t2,t3 PERIODIC=NO`,
`METAD ARG=hel SIGMA=0.1 HEIGHT=2.0 PACE=25 BIASFACTOR=60 TEMP=298.15`, `UPPER_WALLS ARG=hel AT=2.0 KAPPA=500`.

## cv file

- **CV types**: `distance` (`atoms` [a,b], Angstrom), `dihedral` (`atoms` [a,b,c,d], rad, IUPAC sign as PLUMED
  TORSION and `umbrella_cv`), `combination` (`terms`: list of distance or dihedral terms with `coeff`, default 1).
  Distances and dihedrals cannot be mixed in one CV. Atoms are 1-based, as in PLUMED.
- **Periodicity**: a single dihedral (coeff +-1) is periodic in [-pi, pi); hills and walls act across +-180 deg.
  A combination of dihedrals is not periodic (PLUMED `COMBINE PERIODIC=NO`): it jumps when one term crosses +-180 deg.
- **`bias`** (default true): hills act on all biased CVs (one hill dimension each). `false`: the CV is only written
  to COLVAR and can carry walls. **`sigma`** (required when biased) and wall `at`/`kappa` are in **`unit`**:
  `rad` (default) or `deg` for dihedrals, `A` (default) or `nm` for distances.
- **Walls** (optional, on any CV): `upper` = kappa (s - at)^exp for s > at, `lower` = kappa |s - at|^exp for
  s < at (PLUMED UPPER/LOWER_WALLS with EPS 1, OFFSET 0), `harmonic` = kappa/2 (s - at)^2 (PLUMED RESTRAINT).
  kappa in kJ/mol per unit^exp, exp default 2.

## Parameters (module `simplemd`)

| Flag | Default | Meaning |
|---|---|---|
| `cvmtd_file` | "" | cv file; empty = off |
| `cvmtd_height` | 1.0 | W0 in kJ/mol |
| `cvmtd_pace` | 100 | hill every N steps, first after step N; 0 = fixed bias (walls, `cvmtd_hills_in`) |
| `cvmtd_biasfactor` | 0 | gamma > 1 = well-tempered with T = the MD temperature (`-T`); <= 1 = standard |
| `cvmtd_kernel` | stretched | `stretched` = PLUMED (cut at dp2 = 6.25, i.e. 3.54 sigma, shifted to zero there); `gaussian` = plain |
| `cvmtd_hills_in` | "" | start from a PLUMED-format HILLS file (this code's or PLUMED's, same biased CV names) |
| `cvmtd_colvar_stride` | 5 | COLVAR line every N steps |
| `cvmtd_fes_bins` | 0 | grid points per CV of fes.csv; 0 = 200 (1D) or 100 (2D) |

## Formulas

- V(s) = sum_n h_n K(dp2_n), dp2_n = 1/2 sum_k ((s_k - c_nk)/sigma_k)^2 (difference wrapped for a periodic CV);
  stretched K = A e^-dp2 + B for dp2 < 6.25 else 0, A = 1/(1 - e^-6.25), B = -e^-6.25 A (PLUMED `Tools.h`).
- Well-tempered: h = W0 exp(-V(s)/(kB dT)), kB dT = R T (gamma - 1); F(s) = -gamma/(gamma - 1) V(s); standard: F = -V.
- Force: dV/dR = sum_k dV/ds_k ds_k/dR (analytic, Blondel-Karplus dihedral gradient), added to the gradient before
  `m_gradient_true` is stored (Verlet and RATTLE integrator), so both velocity half-kicks see it.
- Order per step: forces with the current hills; after the step COLVAR (bias before the new hill), then the hill.

## Output (BMT directory; with `-no_bmt` in `<basename>.snapshots/`, like md.csv)

- `<basename>.COLVAR`: `time` (ps), all CVs (nm or rad), `metad.bias`, `walls.bias` (if walls), `md.epot`,
  `md.ekin` (kJ/mol; Epot excludes V, so Epot + Ekin + V is the NVE conserved quantity with fixed hills).
- `<basename>.HILLS`: PLUMED METAD format, height column h gamma/(gamma - 1) for WT, `biasf` gamma or -1;
  the hills of `cvmtd_hills_in` are written first, so the file holds the whole bias.
- `<basename>.fes.csv`: F(s) from the hills for 1 or 2 biased CVs (CV in its `unit`, F in kJ/mol and kcal/mol, F_min = 0);
  periodic axis [-pi, pi), otherwise hill centres +- 4 sigma.

## Validation (Dec 22, 2026)

- `test_cv_mtd` (ctest `test_simplemd_cv_mtd`): ds/dR of all CV types and dV/dR of hills + walls (both kernels, a hill
  across the +-pi seam) vs central FD, rel. <= 3e-10; dihedral bit-identical to `SimpleMD::dihedralAngle`; kernel
  values = PLUMED formula; WT height; HILLS round trip rel. 4e-14; PLUMED HILLS snippet read; FES factor; parser rejections.
- `cli_simplemd_18_cv_mtd` (butane, GFN-FF): **sign** (harmonic wall at 2.8 / 4.6 A moves <d(C1,C11)> from 3.24 A
  free to 2.96 / 4.12 A); **NVE with fixed hills** (200 hills, 5 ps, dt 0.5 fs): std(Epot + Ekin + V) 0.043 kJ/mol
  against 0.052 without bias, while V spans 9-22 kJ/mol and std(Epot + Ekin) is 2.9 kJ/mol.
- **Against PLUMED** (5hel/GFN2 runs of the bundled PLUMED 2.10.0-dev via curcuma `-mtd`, after the sign fix): native bias from PLUMED's
  HILLS at PLUMED's COLVAR points, 5 runs (helsum STD/WT, periodic torsion WT, 2D helsum/a WT up to 20000 hills),
  131 000 points: every difference below the rounding bound of the 6-digit COLVAR (max ratio 0.998, |dV| <= 1.2e-4 kJ/mol).
  CV values (helsum, three torsions, a = t1 - t3, a single torsion) at the start frame equal PLUMED's to all 6 printed digits.
- **FES** (ethane H-C-C-H, GFN-FF, 300 K, WT gamma 6, W0 1 kJ/mol, sigma 0.2 rad, pace 100): barrier 2.34 +- 0.05
  kcal/mol (3 x 1 ns, SE) against 2.45 +- 0.04 from an unbiased 2 ns histogram (5 deg bins, 4 blocks); 2.31 +- 0.08 after 200 ps.
  Difference 0.11 kcal/mol (0.2 kT), about 2 sigma; not resolved whether hill width or the histogram binning causes it.

## Not tested / not implemented

- Not tested: RATTLE integrator (code path present), thermostats other than the default and `none`, GPU runs, NEB-MD,
  temperature ramps (WT uses the start temperature), molecules other than butane, ethane and the 5hel PLUMED cross-check
  (offline, from files), long production runs.
- Not implemented relative to PLUMED: grids (cost grows with the hill count: fine against GFN2 for 1e4-1e5 hills,
  measured 2 x 1e4 hills in 1D/2D), adaptive or multivariate hills, multiple walkers, INTERVAL, reweighting, other CVs
  (Phase 2: `rmsd`, `rmsd_diff`, path s/z, see PLAN). The curcuma restart file does not store hills: restart with
  `cvmtd_hills_in`. Excludes `-mtd` (PLUMED) and `adaptive_step` (a redone step would deposit twice).
- PLUMED's own first hill: curcuma's PLUMED runs show a hill at time 0; here the first hill follows step `pace`.
