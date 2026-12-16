# Benchmark 1: flat plate under a single D flux (3D-GAPS)

> **Superseded in part (2026-12-16).** Run D below cannot be tested with a flat plate (no sputtered atom returns to a wall). The commands in section 6 are replaced by `PROCEDURE_ko.md`. See section 0 there.

Date: 2026-12-15. Status: method and checking script ready; the runs have not been made.

## Abbreviations

| Term | Meaning |
|---|---|
| 3D-GAPS | Monte Carlo code for particle transport, erosion and redeposition inside narrow gaps |
| CXN | charge-exchange neutral: a fast neutral atom made when a plasma ion takes an electron from a neutral |
| D, W, Cu, Fe | deuterium, tungsten, copper, iron |
| INJ | the injection plane of the model; it is also the loss surface (`ST_LossRegion`) |
| EM_CTE, EM_TAB | energy model: constant energy, or energies drawn from the table `cxn_tab.dat` |
| AM_ISO, AM_COS | angle model: isotropic, or cosine distribution |
| RM_ERO, RM_FIT | reflection model: ERO reflection data, or the fitted formula with coefficient `A[0][0]` |
| PPS, PPC | test particles per step, test particles per wall cell |
| Y, R_N | sputtering yield (atoms per incident D), particle reflection coefficient |
| Γ | D flux through INJ (cm⁻² s⁻¹) |
| n | atomic number density of the target (m⁻³) |
| SE | standard error of the mean over steps |
| BCA | binary-collision approximation (TRIM.SP, SDTrimSP) |

Evidence labels follow your protocol: [Fact] verified, [Hypothesis] published interpretation, [Inference] my own connection, [Unverified] not checked.

## 1. Purpose and principle

The gap runs give erosion and redeposition that no formula can predict, because the geometry mixes direct hits, reflection and redeposition. A flat plate removes all three couplings. Every D crosses INJ, hits the plate once, and is either trapped or reflected back to INJ, where it is lost. Every sputtered atom leaves the plate into the half-space above it and reaches INJ, so nothing can redeposit. [Inference: geometry argument; valid if 3D-GAPS has no gas-phase collisions in the gap volume, which the FW17 model settings suggest.]

Under these conditions the code must reproduce five hand-calculated numbers:

| Check | Expected value | What a failure points to |
|---|---|---|
| C1 injected D per step | Γ · A_INJ · Δt | flux units (cm⁻² vs m⁻²), INJ area, length unit, step time |
| C2 trapped D fraction | 1 − R_N(E, θ) | reflection model, `A[0][0]` value, species label in the `.pf` |
| C3 sputtered atoms per step | Y(E, θ) · Γ · A_INJ · Δt | yield data, yield lookup in energy and angle, threshold |
| C4 net erosion of the plate | −Y · Γ · A_INJ, and redeposition 0 | wall bookkeeping in the `*_StNNN.m` files and in `erosion_rate.py` |
| C5 erosion depth rate | Y · Γ / n | atomic density in SECTION 05, conversion of atoms to thickness |

C1 to C3 come from `stat.dat`. C4 comes from the `erosion_rate.py` CSV. C5 is a hand calculation that tests how you convert atoms to nm in your reports.

## 2. What the earlier sessions already established

The FW17 session (12 Dec) already passed C1 for the real gap run. The D `adone` at step 0 in `stat.dat` was 5.6945×10¹⁷, equal to Γ × 65 cm² × 1 s with Γ = 8.7607×10¹⁵ cm⁻² s⁻¹ [Fact, FW17 session]. This fixes the units: `amount` is atoms, length is mm, and Γ is in cm⁻² s⁻¹. The flat-plate run repeats C1 only as a sanity check. Its new content is C2 to C5.

The same session recorded these model settings, which the benchmark must change or keep on purpose [Fact, FW17 session, read from `input_gapFW17_TAB_FWP17.pf`]:

| Setting in the FW17 run | Role in the benchmark |
|---|---|
| `mDbgn.Einj_model = @EM_TAB`, `Ainj_model = @AM_ISO` | Replace by `@EM_CTE` and a fixed angle for runs A to C; keep EM_TAB for run E |
| `mDbgn.RNmain_model = @RM_ERO`, `RNfall_model = @RM_FIT`, `[_d] A[0][0] = 0.5` | Run A switches reflection off; run B keeps RM_ERO to test C2 |
| `mXsp.Einj_model = @EM_CTE` (10 eV), `Ainj_model = @AM_COS` | Keep: sputtered atoms leave the plate and are lost either way |
| `[_d]->[w],[fe],[cu].Y = 0.0` with the comment "if no Eckstein or old ERO data" | Shows that the real yield comes from Eckstein or ERO data inside the code [Inference] |
| `[w_].segment[0][0].A[0][0] = 0.0` at line 546, while every other line writes `[_w]` | Possible typo [Unverified]; run D tests whether it matters |
| Material constants (SECTION 05) | W: M 183.85, Z 74, n 0.06306 Å⁻³, Esb 8.82 eV. Cu: 63.546, 29, 0.08486 Å⁻³, 3.499 eV. Fe: 55.847, 26, 0.08491 Å⁻³, 4.306 eV |

`stat.dat` columns are `StepNo elem subtype ndone adone %traplaststep %trap %refl`, and `adone` is cumulative [Fact: step 0 5.6945×10¹⁷, step 1 1.1389×10¹⁸]. The `ephys` row of each metal is the physical-sputtering source, so its per-step increment is the gross sputtered amount. In the FW17 run `ephys` was 0 at step 0 and non-zero from step 1 [Fact], which suggests a one-step lag between impact and emission [Inference]. The check therefore averages steps 10 to 20 and ignores the first steps.

## 3. Model to build

Start from your FW17 `.pf` and change only what the table lists. Keeping the rest identical makes any failure attributable to the original input.

| Item | Setting | Reason |
|---|---|---|
| Plate | One flat face at z = 0, 100 mm × 100 mm, cell size 0.8 mm as before | Same cell size as the production run |
| Plate material | Three runs, one each for W, Cu and Fe; or one run with three coplanar strips | Coplanar strips cannot see each other, so one run is enough if the geometry allows it [Inference] |
| INJ | Plane at z = 1 mm, same 100 mm × 100 mm, `ST_LossRegion`, so A_INJ = 100 cm² | A low INJ makes side leakage negligible |
| Side planes | `ST_Periodic` in x and y (y already periodic in FW17) | Makes the plate effectively infinite |
| D source | `mDbgn.Einj_model = @EM_CTE` at the energies below | Single energy: one value of Y to compare |
| D angle | Normal incidence if `const_gap.h` offers a fixed-angle model; otherwise `@AM_COS` | See §5 for the angle-averaged reference |
| Steps | `number_of_steps = 20`, `simulation_time_step = 1.0`, `output_each = 1` | 10 steps after the start-up lag give the mean and SE |
| Statistics | PPS 100000 and PPC 500, as in FW17 | Same noise level as the production run |
| Chemistry | `is_sputtering = 1`, `is_chemical_erosion = 0` | Physical sputtering only |

Energies for EM_CTE: 100, 300, 1000 and 3000 eV. The 100 eV case sits below the D→W threshold (about 216 eV by Bohdansky, 228.8 eV in the Eckstein coefficients [Fact, cited in your learning-plan doc from ESPUTR]) and must give exactly zero W sputtering. It sits above the estimated Cu and Fe thresholds (about 34 and 37 eV [Unverified, FW17 session estimate]) and must give non-zero Cu and Fe sputtering.

## 4. Run matrix

| Run | D reflection | D energy | Tests |
|---|---|---|---|
| A | RM_FIT with `[_d] A[0][0] = 0` (no reflection) | 100, 300, 1000, 3000 eV | C1, C3, C4, C5, threshold; C2 must read 100 % trapped |
| B | RM_ERO as in FW17 | 100 and 1000 eV | C2 against R_N; C3 must equal run A, because the yield is per incident D |
| C | as A | 1000 eV, three angles if a fixed-angle model exists (0°, 45°, 75°) | Angle dependence of Y |
| D | as A, with line 546 written `[_w]` instead of `[w_]` | 1000 eV, W plate | Whether the label typo changes W reflection and therefore the FW17 results |
| E | as FW17 (RM_ERO) | EM_TAB with the FWP17 `cxn_tab.dat` and Γ = 8.7607×10¹⁵ cm⁻² s⁻¹ | Effective yield of the real CXN spectrum, see §5 |

Each run is 20 steps on the flat plate. The FW17 run took about 4.5 s per step [Fact, FW17 log], so each benchmark run should finish in minutes [Inference].

## 5. Reference values

**Yield data source.** The strongest test compares the code with its own yield data, because then any difference must come from the code's plumbing. The yield data sit in the ERO files the code reads (`ERO.DATA`, path set in `MERLIN.CFG`) [Fact, 3D-GAPS manual as summarised in your learning-plan doc]. A second comparison against the literature tests the choice of data:

| Source | Use |
|---|---|
| Code's own D→W, D→Cu, D→Fe yield data from `ERO.DATA` | Primary reference for C3 (pass within 2 % or 3 SE) |
| Eckstein 1998, IPP 9/117, TRIM.SP tables | Literature check. D→W at 500 eV: Y = 2.2×10⁻³; R_N(D→W) = 0.65 at 100 eV and 0.52 at 1000 eV [Fact, cited in your learning-plan doc] |
| Eckstein & Preuss 2003 fit | Optional cross-check through `--eckstein`. The formula in the script is written from memory [Unverified]. With q = 0.0183, λ = 0.1572, μ = 1.4521, Eth = 228.84 eV it gives Y(500 eV) = 2.5×10⁻³, within 15 % of the table value above [Inference]; the coefficients are also from memory [Unverified] |

**Angle.** For a fixed angle θ, compare with Y(E, θ). If only AM_COS is available, compare with the flux-weighted average ⟨Y⟩ = 2∫Y(E, θ) cos θ sin θ dθ. That average needs the angular dependence of the code's yield, so run C is only possible once you know how the code handles angle [Unverified: whether 3D-GAPS uses Y(E, θ) or Y(E) only].

**EM_TAB, run E.** The table is 798 bins of 15 eV from 31 to 12001 eV, with integral 8.76068×10¹⁹ m⁻² s⁻¹ [Fact, FW17 run log]. The expected effective yield is

  Y_eff = Σ_i (g_i Δ_i / Γ) · ⟨Y⟩_i,

where ⟨Y⟩_i is the yield averaged over bin i. The script computes this from `cxn_tab.dat`. Agreement checks the energy sampling of EM_TAB and the yield lookup over the full CXN spectrum at once. For W only the tail above about 220 eV contributes, so this run also measures how much of the FWP17 spectrum drives W erosion.

**Worked example (run A, W, 1000 eV).** Γ = 8.7607×10¹⁵ cm⁻² s⁻¹ and A_INJ = 100 cm² give 8.76×10¹⁷ D per step. With Y = 2.2×10⁻³ (placeholder until the code's value is read), the plate must lose 1.93×10¹⁵ W atoms per step. The depth rate is Y Γ / n = 2.2×10⁻³ × 8.76×10¹⁹ m⁻² s⁻¹ / 6.306×10²⁸ m⁻³ = 3.1×10⁻³ nm s⁻¹. Redeposition must be zero.

## 6. Procedure

1. Copy the FW17 run folder layout: `gap.prg.gcc`, `MERLIN.CFG`, the new `.pf`, and `cxn_tab.dat` for run E.
2. Edit the `.pf` as in §3 and §4. Before running, `diff` it against `input_gapFW17_TAB_FWP17.pf` and confirm that only the intended lines differ.
3. Run as before, for example `nohup ./gap.prg.gcc input_flat_A_W_1000.pf > run.log 2>&1 &`, and confirm `Executed successfully!` at the end of the log.
4. Make the surface table with your existing script, steps 10 to 20:
   `python erosion_rate.py <TaskName folder> 10 20 --pf <pf> --csv flat_A_W_1000.csv`
5. Print the reference and run the check:

```bash
python3 flatplate_check.py expected --target W --E 1000 --flux 8.7607e15 --area 100 --Y <code value>
python3 flatplate_check.py check --target W --E 1000 --flux 8.7607e15 --area 100 --Y <code value> \
    --stat <TaskName>_stat.dat --csv flat_A_W_1000.csv --step-a 10 --step-b 20
```

For run B add `--RN 0.52` (or the code's own R_N). For run E replace `--E` by `--cxn-tab cxn_tab.dat` and `--Y` by `--ytable yield_D_W.csv`, a two-column file of energy and yield from the code's data.

The script prints each quantity with its SE, the expected value, the deviation and PASS or FAIL. PASS means the deviation is below the larger of 3 SE and 2 % (`--tol`). The script was tested on synthetic files that follow the FW17 `stat.dat` layout; it has not seen a real flat-plate output.

## 7. Reading the outcome

| Pattern | Likely cause |
|---|---|
| C1 off by 10⁴ or 10² | cm vs m in flux or area; mm vs cm in geometry |
| C1 passes, C3 off by a constant factor at all energies | yield normalised per trapped D instead of per incident D, or a wrong yield table |
| C3 non-zero for W at 100 eV | threshold missing in the yield lookup |
| C3 correct but C4 shows redeposition > 0 | INJ is not the only exit, or side planes are not periodic or lossy |
| C2 differs from 1 − R_N but C3 agrees | reflection data or the species label (`[w_]` vs `[_w]`) |
| C4 = C3 but your nm values differ from C5 | density or unit conversion in post-processing |
| Run E fails but run A passes | EM_TAB sampling or bin interpretation in `cxn_tab.dat` |

## 8. Data still needed

The earlier sessions supply the run settings, units, flux, constants and output formats above. The following were not recorded in any session and must come from your server:

| Item | Why | Command |
|---|---|---|
| Full `input_gapFW17_TAB_FWP17.pf` | The transcripts hold excerpts only; the flat-plate input is a copy of it | `cat` the file or upload it |
| Geometry syntax for a plane and for periodic sides | To write the plate and INJ correctly | the plane and `ST_Periodic` blocks of the `.pf`, and `input_FW17.m` |
| Angle models in `const_gap.h` | To know whether a fixed angle exists | `grep -n "AM_" source/const_gap.h` |
| How the code computes Y | To know whether it is Y(E) or Y(E, θ), and which file it reads | `grep -n -i "yield\|eckstein" source/*.cpp \| head -50` |
| D→W, D→Cu, D→Fe yield data from `ERO.DATA` | Primary reference for C3 | the file located by the previous command |
| `cxn_tab.dat` for FWP17 | Run E; also confirms the column layout the script assumes | upload the file |
