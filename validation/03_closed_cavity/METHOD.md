# T3: Closed-cavity mass-conservation check

Date: 2026-12-16. Status: method, generator, checkers and a self-test are ready and tested on synthetic data. No 3D-GAPS run has been made.

Evidence labels follow the protocol in the user preferences: [Fact] verified with a source or a file, [Hypothesis] established interpretation with author and year, [Inference] my own connection, not sourced, [Unverified] not checked.

## Abbreviations

| Term | Meaning |
|---|---|
| 3D-GAPS | Monte Carlo code for particle transport, erosion and redeposition inside narrow gaps |
| D, W, Cu, Fe | deuterium, tungsten, copper, iron |
| INJ | the surface named `INJ` in the `.pf`; it carries the D source (`BG.surface = INJ`). In T3 it is the lid of the box |
| ST | surface type: `ST_Normal` wall, `ST_LossRegion` particles leave, `ST_Reflection`, `ST_Sticking`, `ST_Transparent`, `ST_Periodic` |
| `.pf` | 3D-GAPS input file |
| `stat.dat` | per-step statistics file written by 3D-GAPS (`StepNo elem subtype ndone adone %traplaststep %trap %refl`) |
| `ephys` | row of `stat.dat` for the physical-sputtering source of one element; its increment per step is the gross sputtered amount |
| `surf.csv` | per-surface net change rates written by `erosion_rate.py --csv` (columns `surface, elem, rate, stderr`) |
| Γ, A, Δt | D flux through INJ (cm⁻² s⁻¹), lid area (cm²), step time (s) |
| I | D injected per second, I = Γ · A (atoms/s) |
| S_m | gross sputtered amount of metal m per second (increment of `ephys`) |
| r(m, s) | net change rate of metal m on surface s: deposition minus sputtering (negative means net erosion) |
| F_bl | view factor from the whole bottom to the lid for cosine emission |
| SE | standard error of the mean over steps |
| R_N | D particle reflection coefficient |

## 1. What the test establishes

An atom cannot be created or destroyed by transport. In a box with no exit, every sputtered atom must end on some wall, so the books of 3D-GAPS must close. The test checks whether they do, using two ledgers that the code writes independently:

- **Surface ledger:** the net rate r(m, s) of every surface, taken from `surf.csv`.
- **Source ledger:** the gross sputtered amount S_m and the trapped percentage of the sputtered atoms (`%traplaststep` of `ephys`), taken from `stat.dat`.

T1 (flat plate) tests the value of the sputtered amount against a hand calculation. T3 tests the bookkeeping that every later result relies on: where sputtered atoms go, whether they are counted once, and whether the "INJ is the only exit" assumption of `erosion_rate.py` holds. The assumption matters because the element balance printed by `erosion_rate.py` defines "to INJ" as erosion minus redeposition, so it cannot check itself [Fact: the column "INJ direct" was empty in the FW17 output].

## 2. Logic

### 2.1 The identities

For every metal m in a closed box and averaged over steps:

| ID | Identity | Ledger | Needs yield data |
|---|---|---|---|
| E1 | Σ over all surfaces of r(m, s) = 0 | surface | no |
| E2 | Σ over all surfaces of r(D, s) = I, and `%traplaststep` of D = 100 % | surface and source | no |
| E3 | `%traplaststep` of `ephys` for every metal = 100 % | source | no |
| E4 | With normal D incidence and R_N = 0: no D reaches side walls or lid; each bottom strip receives I × (strip share); a surface that receives no D cannot lose metal | surface | no |

For an open lid (`ST_LossRegion`), used as a negative control:

| ID | Identity | Ledger | Needs yield data |
|---|---|---|---|
| E1′ | Σ r(m, s) is clearly negative (atoms escape), so E1 has the power to fail | surface | no |
| E5 | escape fraction from the surface sums equals 1 minus the trapped fraction of `ephys` | both | no |
| E6 | escape fraction of metal m equals the view factor from the strip of m to the lid | surface | no |

E1 is conservation of the amount. E3 is the same statement seen from the source side. When both hold, the two ledgers agree and the code is consistent. When only one fails, the failure points to a ledger (see section 6).

### 2.2 Why the control is needed

A check that passes is only informative if the same check can fail. With the lid open, the same arithmetic gives a non-zero sum, and the size of the non-zero sum is known from geometry: normal incident D sputters only the bottom (R_N = 0, vertical walls), and sputtered atoms leave the bottom with a cosine law. An atom escapes if its straight path meets the lid before a side wall. The probability is the view factor from the point of emission to the lid. Averaged over a strip it gives the expected escape fraction of that element. This number does not depend on any yield, so the control tests the bookkeeping, the cosine emission (`mXsp.Ainj_model = @AM_COS`) and the sticking of metal atoms on the walls together.

For a rectangle a × b at height h above the bottom, a point at (x, y) sees the lid with the view factor

F(x, y) = G(x₂, y₂) − G(x₁, y₂) − G(x₂, y₁) + G(x₁, y₁), where G(X, Y) = sign(X) sign(Y) / (2π) · [ X/√(X²+h²) · atan(Y/√(X²+h²)) + Y/√(Y²+h²) · atan(X/√(Y²+h²)) ],

and x₁, x₂, y₁, y₂ are the lid edges relative to the point. The strip value is the average of F(x, y) over the strip [Inference: the point-to-rectangle formula is written from memory].

The same value at box level is the aligned parallel-rectangle view factor. For the 100 × 100 × 100 mm cube it is 0.1998. The tabulated value for two aligned unit squares at unit distance is 0.1998 [Fact: collection of view factors citing Howell, see references]. My implementation reproduces it, and a direct sampling of the cosine law (2 million rays) gives 0.1996, so both formulas are verified numerically here.

| Height H (mm) | F_bl (whole bottom) | W strip | Cu strip (centre) | Fe strip |
|---|---|---|---|---|
| 50 | 0.4153 | 0.3867 | 0.4723 | 0.3867 |
| 100 | 0.1998 | 0.1916 | 0.2163 | 0.1916 |
| 200 | 0.0686 | 0.0675 | 0.0707 | 0.0675 |

The escape fraction depends on the position of the strip. The centre strip sees the lid better than the outer strips. My first draft of the test assumed one value for all three metals and the reference Monte Carlo showed the mistake; the check now uses the strip value.

### 2.3 How T1 and T3 pin down the meaning of `%traplaststep`

The meaning of the percentage on the `ephys` rows is not documented in what I have seen [Unverified]. If it is the percentage of sputtered atoms that stick on a wall again, then:

| Geometry | Expected `%traplaststep` of `ephys` |
|---|---|
| Flat plate (T1) | 0 % |
| Open box (T3, K_open) | 1 − strip view factor, about 80 % at H = 100 mm |
| Closed box (T3) | 100 % |

Three independent expectations on one column leave little room for a wrong interpretation. In the FW17 output the Cu `ephys` row of step 1 shows 8.1817e15 atoms and 58.80 %, which gives an escape of 3.37e15 atoms/s, while the surface sums for steps 900 to 1000 give 3.28e15 atoms/s to INJ. The two numbers are within 3 %, which is consistent with the interpretation but is not a test, because they refer to different steps and the deposits change the surface composition [Inference].

### 2.4 What the test does not cover

- The value of the yield and its dependence on energy and angle (T1).
- The angular distribution of the emitted atoms beyond the cosine law, and the energy of the emitted atoms (10 eV constant in `mXsp`).
- Re-sputtering of deposits by D, except through the conservation identity, which holds whatever the yield is.
- Time-dependent surface composition: the checks use steps 6 to 20 and the identities do not depend on composition.

## 3. Design

### 3.1 Geometry

A box with x = ±50 mm, y = ±50 mm, z = 0 to H (default H = 100 mm). Every face is a `GT_PLANE` written with the layout and the rules of `input_FW17.pf`: `e0` is the normal into the box, `e1 = e2 × e0`, `lim[1]` runs ±half-width along `e1` around `O`, `lim[2]` runs from 0 to the length along `e2` [Fact: `check_pf.py` accepts these rules for the original file].

| Surface | Type | Material | O (mm) | e0 | e2 | Length along e2 | Half-width along e1 |
|---|---|---|---|---|---|---|---|
| BottomW, BottomCu, BottomFe | `ST_Normal` | W, Cu, Fe | (−50 + k·33.3, 0, 0) | (0, 0, 1) | (1, 0, 0) | 33.3 | 50 |
| SideXm | `ST_Normal` | Fe | (−50, 0, 0) | (1, 0, 0) | (0, 0, 1) | H | 50 |
| SideXp | `ST_Normal` | Fe | (50, 0, 0) | (−1, 0, 0) | (0, 0, 1) | H | 50 |
| SideYm | `ST_Normal` | Fe | (0, −50, 0) | (0, 1, 0) | (0, 0, 1) | H | 50 |
| SideYp | `ST_Normal` | Fe | (0, 50, 0) | (0, −1, 0) | (0, 0, 1) | H | 50 |
| INJ (lid) | case parameter | W or Fe | (−50, 0, H) | (0, 0, −1) | (1, 0, 0) | 100 | 50 |

There are no periodic planes, so nothing in the box is open except through the lid. Cells are 5 mm, which gives about 2000 cells in total (420 on the bottom, 400 on each side wall, 1 on the lid); only totals are tested [Inference: coarser cells do not change a conservation law].

### 3.2 The lid and the closure probe

The type of the lid decides whether the box is closed. The meaning of the types is not documented in the files I have [Unverified], so four candidate closures are run as probes:

| Case | Lid | Closes the box if |
|---|---|---|
| K_refl | `ST_Reflection` | the surface returns every particle |
| K_norm | `ST_Normal`, Fe | the D source works on an ordinary wall (most likely to close) |
| K_stick | `ST_Sticking` | the surface absorbs every particle |
| K_transp | `ST_Transparent` INJ 1 mm below a wall lid `Lid` | the D source works on a transparent plane; the box is closed whatever INJ does |

A lid closes the box when E1 and E3 pass. The checker prints the first lid type that passes and tells you which value to put into `S.lid_closed` for the generic cases.

### 3.3 Cases

| Case | Lid | D | Reflection | Establishes |
|---|---|---|---|---|
| K_refl, K_norm, K_stick, K_transp | one candidate each | normal, 1000 eV | none | E1 to E4 and the closure probe |
| K_open | `ST_LossRegion` | normal | none | E1′, E5, E6 (H = 100 mm) |
| K_open_h50, K_open_h200 | `ST_LossRegion` | normal | none | E6 for two more heights; escape falls as H grows |
| K_cos | `S.lid_closed` | cosine | constant 0.5 | E1 to E3 with D hitting every wall repeatedly and mixed deposits |
| K_cos_ero | `S.lid_closed` | cosine | ERO data | E1 to E3 with energy dependent reflection |

The settings behind the choices:

- Reflection of the metal atoms is zero in SECTION 06 (`A[0][0] = 0.0` for Fe, Cu and `[_w]`), so a sputtered atom sticks at its first hit [Inference: constant coefficient 0 means no reflection].
- With D reflection constant at 0.5, each D hit traps with probability 0.5, so every D is trapped after a finite number of hits and E2 has a definite answer [Inference].
- Normal incidence requires the same angle value as in T1 (`S.ang_normal`, settled by the T1 probe cases P0 and P90).
- 20 steps, D particles per step 100 000 and sputtered particles per cell 100.

## 4. Procedure

1. **Generate the inputs (MATLAB or Octave).**
   ```matlab
   input_closedcavity('cases')
   ```
   Nine `input_cav_*.pf` files and `cases.csv` appear. The console prints the D injected per step, 8.7607×10¹⁷ atoms.
2. **Check the geometry before running.**
   ```bash
   python3 -I check_cavity_pf.py cases/input_cav_*.pf
   ```
   Every file must report 0 failures: unit vectors, handedness, the six box planes tiled without gaps or overlaps, area vectors adding to zero, no periodic planes.
3. **Test the judge.**
   ```bash
   python3 -I selftest_cavity.py --cases cases/cases.csv
   ```
4. **Run the closure probe and the open-lid control first.**
   ```bash
   SRC=~/codes/runs_gapFW17/FWP17 RUNS=~/codes/runs_cavity ./run_cavity_cases.sh K_refl K_norm K_stick K_transp K_open
   python3 -I cavity_check.py batch --cases cases/cases.csv --runs ~/codes/runs_cavity --only K_refl,K_norm,K_stick,K_transp,K_open
   ```
   Read the "closure probe" lines in the cross-case block. Set `S.lid_closed` to a type that closes the box and regenerate.
5. **Run the rest and judge everything.**
   ```bash
   RUNS=~/codes/runs_cavity JOBS=4 ./run_cavity_cases.sh
   python3 -I cavity_check.py batch --cases cases/cases.csv --runs ~/codes/runs_cavity --out result.csv
   ```
   The exit code is 0 only if no check failed. No yield file is needed.

## 5. Expected values and tolerances

| ID | Quantity | Expected | Pass criterion |
|---|---|---|---|
| E1 | Σ r(m, s) over all surfaces | 0 | abs sum ≤ 1e-3 · S_m + 2 σ_S / N |
| E2 | Σ r(D, s) | I = Γ · A | within max(3 SE, 0.1 %) |
| E2 | D `%traplaststep` | 100 % | within 0.1 % |
| E3 | `%traplaststep` of `ephys`, per metal | 100 % | within 0.1 % |
| E4 | D on side walls and lid | 0 | below 1e-4 · I |
| E4 | D on each bottom strip | I / 3 | within max(3 SE, 2 %) |
| E4 | metal lost from surfaces that receive no D | 0 | below 1e-4 · S_m |
| E5 | escape fraction, surfaces versus 1 − `ephys` trapped fraction | equal | within max(3 σ, 2 %) |
| E6 | escape fraction of metal m | strip view factor | within max(3 σ, 2 %) |

σ_S is the step-to-step standard deviation of the sputtered amount and N the number of steps averaged. The second term of E1 is the boundary residue that appears if the emission of the atoms lags the D impact by one step, which the FW17 `stat.dat` suggests (`ephys` is 0 at step 0 and non-zero from step 1) [Inference]. With no lag the sum is zero to the rounding of the CSV file, about 1e-5 of S_m, because every amount is conserved event by event. I did not use the sum of the per-surface standard errors as tolerance. Conservation makes the per-surface errors cancel in the sum, so the quadrature sum is too loose; in the first version of the self-test it let a 0.5 % leak pass.

## 6. Reading a failure

| Pattern | Likely cause |
|---|---|
| E1 and E3 both fail by the same fraction | atoms are lost, for example through gaps at the edges of the box or a particle cut-off |
| E1 fails, E3 passes | the surface ledger misses something: lid rows absent from `surf.csv`, a surface name not read by `erosion_rate.py`, or an amount not written to the step files |
| E3 fails, E1 passes | the meaning of `%traplaststep` differs from the assumed one, or the percentage is taken over a different set of particles |
| E2 fails | D is lost or created; check the lid type and whether D reflected at the lid is counted |
| E4 fails, E1 passes | D is not incident along the normal: the angle value convention is wrong (see T1) |
| K_open: E1′ fails | the open lid does not let atoms out; the lid type is not `ST_LossRegion` in effect |
| K_open: E6 fails, E5 passes | the two ledgers agree but the emission is not cosine or the sticking on the walls is not complete |
| K_open: E5 fails | the two ledgers disagree; this is the check on "INJ is the only exit" |
| No lid type closes the box | see the next section |

If no lid closes the box, the fallback is to treat K_open only as an accounting test: E5 still compares the two ledgers, and the escape fraction E6 still checks the geometry. The closed-box identities would then have to wait for a closed geometry, for example a periodic box built from `ST_Periodic` planes on all four sides with the flat plate and a wall lid.

## 7. Implementation

| File | Role |
|---|---|
| `input_closedcavity.m` | MATLAB function (also runs in Octave). Writes the whole `.pf` for each case and `cases.csv`; SECTION 00 to 02 and 05 to 07 are copies of `input_FW17.pf` with the listed changes; faces are written by one function, `print_plane` |
| `check_cavity_pf.py` | Calls the generic checks of `../01_flat_plate/check_pf.py`, then verifies the box: each face lies on one of six planes with the normal inward, the faces tile each plane exactly, Σ area · normal = 0, no periodic plane, the lid or the transparent INJ is where it should be |
| `cavity_check.py` | Reads `stat.dat` and `surf.csv`, applies E1 to E6, prints the table, and compares the closure probes. Contains the view factor formulas |
| `cavity_mc.py` | Independent reference Monte Carlo of the box (numpy). Used to make synthetic output and to verify the view factors |
| `selftest_cavity.py` | Builds synthetic runs for all cases, checks that a correct run passes and that seven injected faults and one missing-rows situation are caught |
| `run_cavity_cases.sh` | Copies the inputs and executables into one folder per case, runs, and calls `erosion_rate.py` |

How the checker works:

1. It finds `RUNS/<case>/*_ITER_cav_<case>/ITER_cav_<case>_stat.dat` and `RUNS/<case>/surf.csv`.
2. From `stat.dat` it takes, over steps 6 to 20, the mean increment of each `ephys` row (S_m), its step-to-step standard deviation, and the mean `%traplaststep` for D and for each `ephys` row.
3. From `surf.csv` it classifies surfaces by name (`Bottom*`, `Side*`, `INJ` or `Lid`), sums the rates per element, and combines the standard errors in quadrature only where the quantity is a ratio or a single surface.
4. It evaluates E1 to E6 according to the lid type and the `normal` flag in `cases.csv`.

The reference Monte Carlo follows the physics of the input: D from the lid (normal or cosine), trapping with probability 1 − R_N and diffuse reflection otherwise, a synthetic yield per hit, cosine emission of sticking atoms, and the four lid behaviours. It loses no particle, so its output must pass every conservation check.

## 8. What was tested here

| Test | Result |
|---|---|
| `input_closedcavity` in Octave 8.4 | 9 `.pf` files and `cases.csv` |
| Generated `.pf` against `input_FW17.pf`, section by section | only the intended lines differ |
| `check_cavity_pf.py` on all nine files | 0 failures; a copy with one side wall shortened gives 2 failures |
| View factors: strip average against the box formula; formula against 2 million cosine-law rays; strips against the reference Monte Carlo | agree within 1e-6, 0.0002 and the Monte Carlo error (about 0.003) |
| `selftest_cavity.py` | correct run: 104 PASS, 0 FAIL; leak, bookkeeping error, D loss, oblique D, wrong percentage, lid that does not close, wrong height, missing lid rows: all caught by the intended check and not by the others |
| `run_cavity_cases.sh` with stub executables | folder layout and arguments of `erosion_rate.py` correct |

Not tested: a real 3D-GAPS run, MATLAB itself, and `erosion_rate.py` on the new surface names.

## 9. Unverified assumptions

- The behaviour of `ST_Reflection`, `ST_Sticking` and `ST_Transparent`, and whether the D source (`BG.surface = INJ`) works on each of them. The closure probe settles the first question by observation.
- The meaning of `%traplaststep` on `ephys` rows, as discussed in section 2.3.
- That `erosion_rate.py` accepts the surface names `BottomW`, `SideXm`, `INJ`, `Lid` and lists a wall lid in its CSV. The checker reports missing lid rows and relies on E3 in that case.
- That a constant `[_d].segment[0][0].A[0][0]` under `RM_FIT` gives a constant reflection coefficient (also assumed in T1).
- That the code tracks every particle to its end within the step. A lag of one step is covered by the E1 tolerance; a longer lag would show up as a residue that does not shrink with the number of steps.
- The synthetic yields and reflection of the reference Monte Carlo are not physical values.

## 10. Correction to the first outline of this test

The first description of this test (item 3 of the first answer) contained three inaccuracies.

| Statement | Problem | Error type | Corrected |
|---|---|---|---|
| "incident particles × Y = total sputtered atoms" in a closed box | holds only for the first impact. With D reflection the same D hits several times | overscoped | S_m = Σ over impacts of Y · weight; T3 therefore uses no yield and leaves the value of Y to T1 |
| "a very deep and narrow gap" as an alternative to a closed box | the mouth still lets atoms out, so the escape is small but not zero | overscoped | only a lid that closes the box gives zero escape; a gap is an open box with a small view factor |
| escape in the open case is a single number | the escape fraction depends on the position of the emitting strip | false generalisation (found while building the reference Monte Carlo) | one value per strip, equal to the strip view factor |

## References

- Howell, J. R., A Catalog of Radiation Configuration Factors (1982), aligned parallel rectangles. Formula context: [University of Waterloo, ME 353 view factor worksheet](https://www.mhtlab.uwaterloo.ca/courses_old/me353/maple/rad/view11.html). The value 0.1998 for X = Y = 1 appears in a [collection of radiation view factors](https://www.scribd.com/doc/201836127/Radiation-View-Factors) that cites Howell; I did not read the catalogue itself.
- `input_FW17.pf` and `input_gapFW17_panels.m` supplied by the user: surface layout, SECTION 05 to 07, the unit conventions that `check_pf.py` verifies.
- FW17 session of 12 December 2026: `stat.dat` layout and the Cu `ephys` numbers quoted in section 2.3.
