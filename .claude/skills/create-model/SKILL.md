---
name: create-model
description: Create a new FlexibleSUSY model from a physics description - the SARAH model files (sarah/<Model>/) and the FlexibleSUSY model file and SLHA input (model_files/<Model>/) - then generate, build, run and validate the spectrum generator. Use when the user wants to implement their own BSM model (SUSY or not), extend an existing one (add fields, couplings, symmetries), or turn a SARAH model into a FlexibleSUSY spectrum generator.
---

# Creating a FlexibleSUSY model

A FlexibleSUSY model has two layers:

- **SARAH model** (`sarah/<SARAHModel>/<SARAHModel>.m`, `parameters.m`, `particles.m`): the physics. It defines the gauge group, the fields, the Lagrangian or superpotential, symmetry breaking, the mixings and the names of all parameters and fields. SARAH also finds models in its own `Models/` directory.
- **FlexibleSUSY model file** (`model_files/<Model>/FlexibleSUSY.m.in`) and an SLHA input (`model_files/<Model>/LesHouches.in.<Model>`): the spectrum generator. It defines the input parameters, the boundary conditions at each scale, the EWSB output parameters, and the decays and observables to calculate.

The user owns the physics, so never guess physics input silently. Ask for what's missing, state every assumption, and get the Lagrangian and charges confirmed before generating code. Code generation takes minutes to hours, so catch mistakes at the SARAH stage.

Read the repository's `CLAUDE.md` first: it has the workflow, the run times, the Mathematica licence limits and the SARAH pitfalls this skill relies on.

## 1. Gather the physics

Ask, or extract from what the user gave (a paper, a Lagrangian, a UFO or SARAH model):

- SUSY or not; the gauge group, and the normalization of the U(1) charges.
- All fields with their representations, charges, number of generations, and real or complex scalars.
- Superpotential and soft terms (SUSY), or the scalar potential and Yukawa terms (non-SUSY). Note any discrete or global symmetries (Z2, lepton number, R-parity) and whether some term breaks them on purpose.
- Symmetry breaking: which neutral components get VEVs, and which mixings arise (CP-even/CP-odd/charged scalars, fermions, gauge bosons).
- What the user wants to calculate: the spectrum only, or also decays (`FSDecayParticles`), unitarity, g-2, EDMs, l -> l' gamma, ...; at which scale the inputs are given (low-energy, SUSY scale, GUT scale).

Then find the **closest existing model** and start from a copy:

- `doc/models.rst` lists the shipped models with one line each.
- `sarah/` has the SARAH models shipped with FlexibleSUSY, and `$sarahDir/Models/` has SARAH's own models. Look there by name: SM-like models are `SM`, `NSM` (real singlet), `THDM-II`, `S3` (leptoquark); SUSY models are `MSSM`, `NMSSM`, `UMSSM`, `MRSSM`.
- `model_files/<Model>/FlexibleSUSY.m.in` is the matching FlexibleSUSY model file (e.g. `SSM`, `THDMII`, `MSSM`, `NMSSM`).

Tell the user which model you start from and what you will change.

## 2. Write the SARAH model

Create `sarah/<SARAHModel>/` with the three files. The model name must not clash with an existing SARAH model. Copy the copyright and author header style of a shipped model, with the user as author.

- `<SARAHModel>.m`: gauge groups, `FermionFields`/`ScalarFields` (non-SUSY) or `SuperFields` (SUSY), `RealScalars`, the Lagrangian (`LagNoHC`, `LagHC`) or `SuperPotential`, `NameOfStates = {GaugeES, EWSB}`, `DEFINITION[EWSB][GaugeSector]`, `[VEVs]`, `[MatterSector]`, `[DiracSpinors]`, and `Global` for discrete and global symmetries.
- `parameters.m`: a description for each new parameter, `LesHouches` block names (**every** new parameter needs one: a parameter without a block, e.g. one whose `Description` matches an entry of SARAH's global `parameters.m` that has no `LesHouches`, is silently missing from the SLHA output), `Real -> True` where appropriate, and `DependenceSPheno`/`DependenceNum` for derived quantities. A derived mixing angle needs a **signed** expression (see `CLAUDE.md`, "Mixing angles derived from mixing matrices lose their sign").
- `particles.m`: a description and `PDG` codes for each new mass eigenstate. Physical fields need **unique** PDG codes; Goldstone bosons and ghosts get 0. Use the codes of the closest existing model where the particles are the same.
- `particles.m`: give charged mass eigenstates `ElectricCharge -> q` in `ParticleDefinitions[EWSB]` when SARAH can't be trusted to guess it, at least for the charged Goldstone of a doublet with Y = 1/2 (`Hp`, as in SARAH's `Models/SM/particles.m`): without it SARAH assigns -1, and the charges decide which vertices count as charge violating and which unitarity channels exist. The code generation warns when a Goldstone's charge differs from its vector boson's (`TreeMasses`CheckGoldstoneCharges`).

Conventions to keep, so that FlexibleSUSY recognizes the SM parts:

- SM gauge couplings `g1, g2, g3`; Yukawas `Yu, Yd, Ye`; mass eigenstates `Fu, Fd, Fe, Fv, VP, VZ, VWp, VG, hh, Ah, Hp`.
- **The SM-like VEV:** keep the parameter with `Description -> "EW-VEV"` (SARAH's `VEVSM`). With several VEVs it must be defined through them, e.g. `{v, {Description -> "EW-VEV", DependenceSPheno -> Sqrt[v1^2 + v2^2]}}`. The SM template has `DependenceSPheno -> None`, which is only right with one VEV. Otherwise FlexibleSUSY can't identify the SM-like VEV and **silently** determines the weak mixing angle from the W mass instead of G_F (Delta r). This shifts g1, g2 and the VEV by about 1e-3, and only a debug message says so.
- For SUSY models, keep the MSSM names (`Su`, `Sd`, `Chi`, `Cha`, `Glu`, ...) where the fields are the same.

Lagrangian terms:

- **Give all index contractions of a term, or none:** once a term contracts some indices explicitly (`Delta[lef1, lef2]`,
  `epsTensor[...]`), SARAH contracts no other index of it, and every index must appear exactly twice. The S3 model's quartic
  `lambdaS3 Delta[lef1,lef2] Delta[lef2b,lef3] Delta[lef3b,lef4] Delta[lef4b,lef1] conj[S3].S3.conj[S3].S3` contracted `lef1`
  twice and no colour index (bug fixed by #1033): SARAH generated charge- and colour-violating, non-hermitian vertices without
  any message. Write colour
  contractions too (`Delta[col1, col2] Delta[col3, col4]`). SARAH's `Generalised_GM` model shows the trace structures for an
  SU(2) triplet written as a matrix (indices `lef`, `lefb`).
- **Complete scalar potential:** write every renormalizable gauge-invariant term the symmetries allow, e.g. for an SU(2)
  triplet with hypercharge both portals (H^dagger H)(S^dagger S) and (H^dagger tau^a H)(S^dagger T^a S), and all independent
  self-quartics. A missing term is generated by the RG running, and SARAH (and PyR@TE) silently project its beta function
  onto the existing terms.

Check the model with SARAH, without touching the checkout's `Output/`:

```sh
math -script .claude/skills/create-model/check_sarah_model.m <SARAHModel>
```

The script runs `Start` and `MakeVertexList[EWSB]` in a scratch output directory. It prints the EWSB fields, the massless fields, the tree-level tadpole equations and the mass matrices. Then:

- **Read every SARAH message:** anomalies, `Superpotential::ViolationGlobal`, charge- or Lorentz-violating terms, `Vertex::ChargeViolating`, missing definitions. Each one must be fixed or explained to the user.
- **Check the SM-like VEV:** the script prints `VEVSM` and its definition. It must not be `None` or missing when the model has more than one VEV.
- **Check the physics:**
  - The massless fields are exactly the expected ones: photon, gluon, massless neutrinos, plus any new massless state.
  - The number of Goldstone bosons matches the broken generators.
  - The mass matrices agree with a short hand derivation for at least one new sector.
  - The tadpole equations can be solved for the parameters you plan to use as EWSB output (step 3).
- **Licence:** each run needs one Mathematica main kernel. Check `CLAUDE.md` for the licence limits before running it next to a code generation.

## 3. Write the FlexibleSUSY model file

Create `model_files/<Model>/FlexibleSUSY.m.in`, starting from the template model's file. The reference for every variable is `doc/model_file.rst`; decays and their options are in `doc/observables/FlexibleDecay.rst`.

- **Basics:**
  - `FSModelName = "@CLASSNAME@"; FSEigenstates = SARAH`EWSB;`
  - `FSDefaultSARAHModel = <SARAHModel>;`
- **Inputs:** `MINPAR`/`EXTPAR` (`IMEXTPAR` for imaginary parts) with numbered entries, or `FSExtraInputParameters`.
- **EWSB:**
  - **Output parameters:** `EWSBOutputParameters` are the parameters fixed by the tadpole equations, one per equation. Prefer parameters that enter the equations linearly, such as quadratic soft or mass terms: then FlexibleSUSY finds an analytic tree-level solution.
  - **Small VEVs:** read the "Small VEVs" notes in `CLAUDE.md` if a VEV is small or can vanish.
  - **Optional settings:** `TreeLevelEWSBSolution` and `FSSolveEWSBTreeLevelFor` only when needed.
- **Scales and boundary conditions:**
  - **Scales:** `LowScale`, `SUSYScale`, `HighScale`, with their `FirstGuess`es and `...Input` lists.
  - **Low-energy-only models:** `OnlyLowEnergyFlexibleSUSY = True` disables the high-scale boundary condition; parameters set in no boundary condition are then read from their SLHA blocks at the `SUSYScale` (`AutomaticInputAtMSUSY`).
  - **SM-like parameters:** use `{Yu, Automatic}`, `{Yd, Automatic}`, `{Ye, Automatic}` and the VEV from `MZMSbar`, as in the template. Quark mixing needs the CKM form described in `CLAUDE.md` ("CKM matrix").
- **Initial guesses:** `InitialGuessAtLowScale` (and at the high scale for high-scale models).
- **Pole masses:** `DefaultPoleMassPrecision` and `HighPoleMassPrecision`. Put all scalars whose masses matter (all Higgs bosons, not only `hh`) in the high-precision list: medium precision doesn't iterate the momentum, which moved M_A and M_H+ of a 2HDM by 4e-4 at one loop.
- **Decays and constraints:**
  - `FSCalculateDecays = True` with `FSDecayParticles` for the particles whose decays are wanted (scalars are fully supported).
  - `FSUnitarityConstraints` if wanted.
- **Observables and output:**
  - **Observables:** `ExtraSLHAOutputBlocks`, using only observables that apply to the model.
  - **Non-standard quantities** (e.g. mixing angles that other tools read) go in extra blocks. The standard SLHA blocks follow the SLHA standard; don't change them.

Write `model_files/<Model>/LesHouches.in.<Model>`:
- **Template:** start from the template model's input; the generated `models/<Model>/LesHouches.in.<Model>_generated` (after the first code generation) lists every block and entry the model reads.
- **Benchmark point:** choose a point that the user provides or that you derive, and say which.
- **Adapt the template's settings, don't copy them:** the SM input sets loop orders and corrections that exist only for the SM (3- and 4-loop RGEs, thresholds and Higgs mass corrections, `FlexibleSUSY[8-11]`, `[24]`, `[26-30]`) and an SM-only `Block FlexibleSUSYInput`. A new model has 2-loop RGEs and 1-loop pole masses unless the model file adds more, so set `FlexibleSUSY[4] = [5] = 1`, `[6] = [7] = 2` and switch off the SM-specific corrections. Take the SM inputs (`SMINPUTS`) from the comparison model when one is used.
- **Loop orders:** keep `FlexibleSUSY[4]` (pole masses) equal to `FlexibleSUSY[5]` (EWSB).
- **Loop library for decays:** decays need Collier or LoopTools (`FlexibleSUSY[31] = 1` or `2`).

## 4. Generate, build, run

```sh
./createmodel --name=<Model>          # copies model_files/<Model> to models/<Model>
./configure --with-models=<Model> ... # keep the user's other configure options (first line of config.status)
make -j<N>                            # runs the code generation, then compiles
models/<Model>/run_<Model>.x --slha-input-file=models/<Model>/LesHouches.in.<Model> --slha-output-file=out.spc
```

- **Iterate fast:**
  - While developing, append `FSCalculateDecays = False;` and `FSUnitarityConstraints = False;` to `models/<Model>/FlexibleSUSY.m`: decays dominate code generation and compilation time. Switch them back on at the end.
  - After a change of the model file, run `./createmodel --name=<Model> -f` and `configure` again.
  - After a change of the SARAH files, the code generation reruns.
- **Resources:** code generation takes minutes for small models and can take hours for large ones. Before starting, check free memory and that no other Mathematica main kernel is running (see `CLAUDE.md`).
- **Errors during code generation** usually point to the SARAH or model file. Read the first error in the log, not the last.
- **Check the weak mixing angle method:** the code generation warns "The weak mixing angle can't be calculated from the Fermi constant (Delta r) ..." when it falls back from G_F to the W pole mass, and names the reason. If the reason is the SM-like VEV, fix it (step 2). If it is physical (e.g. more than 3 neutrino mass eigenstates, which FlexibleSUSY's Delta r doesn't support), set `FSWeakMixingAngleInput = FSMassW;` in the model file with a comment giving the reason, so that the choice is explicit and the warning disappears.
- **Read the output:**
  - `SPINFO` (problems and warnings) and `DCINFO` (decay problems).
  - The `MASS` block: no tachyons, the expected light Higgs.
  - The EWSB output parameters.

## 5. Validate

Report what was checked and what wasn't:

- **Limits:** decoupling the new fields (heavy masses, small couplings) reproduces the SM or the parent model. Compare the outputs with the shipped `SM`/parent model at the same SM inputs. For the Higgs sector, `Block FlexibleDecay` entry `6 1` writes `NORMALIZEDEFFHIGGSCOUPLINGS`, the couplings of each Higgs boson normalized to FlexibleDecay's built-in SM at the same mass, and the SM width: in the SM limit they are 1 (to per mille), without building the SM model.
- **Tree level:**
  - With `FlexibleSUSY[4] = [5] = 0` (tree-level masses), compare the masses with the eigenvalues of the SARAH mass matrices at the output parameters.
  - Check that the EWSB output parameters solve the tree-level tadpoles.
  - Check that mixing matrices are unitary.
- **Symmetries:** Goldstone masses and couplings behave as expected. For CP phases, a rephasing test leaves all masses unchanged (see `CLAUDE.md`, "CP phases").
- **Conventions in comparisons:** before blaming a difference on a bug, compare the normalization of the couplings. For example, the quartic couplings of a 2HDM are written lambda_1/2 |H1|^4 in one convention and lambda_1 |H1|^4 in another (as in the shipped `THDM-II`). Masses that depend only on some couplings (e.g. M_A and M_H+ but not M_h) locate the mismatch. Then match the settings and SM inputs of the two runs, and look at the generated code for differences in method (e.g. the weak mixing angle).
- **Other codes**, where available: SARAH's SPheno for the same model, or CalcHEP/micrOMEGAs for tree-level decays (see the cross-check notes in `CLAUDE.md`). Every difference needs a physics explanation.

## Pitfalls

- **Patterns in SARAH:** `conj[_]` and `bar[_]` evaluate inside patterns. Use `HoldPattern` in any Mathematica you write against SARAH's output.
- **Field names:** prefer not to name a SARAH field `S`, `F`, `V`, `U` or `T`: these are also SARAH's symbols for the FeynArts field classes. A real field with such a name used to break the FeynArts model file of the NPointFunctions observables (`BrLTo3L`, `LToLConversion`); FlexibleSUSY now handles that case, but other clashes aren't excluded.
- **CP phases:** complex Higgs-potential parameters (or Yukawas not aligned with the fermion masses) need a SARAH model whose neutral scalars mix CP-even and CP-odd components (a VEV phase, as in MSSM/CPV). With separate `hh` and `Ah` the phases are dropped without a warning (mass matrices take `Re(...)`); see `meta/CLAUDE.md`, "CP violation needs a CP-violating SARAH model".
- **Global symmetries:** a symmetry that some term breaks counts as broken. FlexibleSUSY then generates decays it would forbid, which cost time but give zero widths.
- **Models sharing a SARAH model** must not be generated in parallel: they share SARAH's cache in `Output/<SARAHModel>/`.
- **Generated code:** never edit the files in `models/<Model>/` to fix the model. Change the SARAH or model file and regenerate.
- **Further SARAH documentation:** the model-file syntax (`Particles.m`, `Parameters.m`, eigenstates, gauge fixing, phases) is on SARAH's wiki. Read it as described in `CLAUDE.md` ("Further documentation").
