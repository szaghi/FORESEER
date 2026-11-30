# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

FORESEER (FOrtran RiEmann SolvErs EnviRonment) is a pure Fortran 2008+ OOP library of 1D Riemann solvers,
currently only for the compressible Euler equations. Status: unstable (last tag v0.1.0).

## Build

Dependencies are git submodules under `src/third_party/` (this repo has not been migrated to `fobis fetch`).
Initialise only the first level: FOODIE, WenOOF, FLOw, ... carry their own nested copies of the same libraries,
and `$EXDIRS` in `fobos` does not exclude all of them (e.g. `FiNeR/src/third_party/`).

```sh
git submodule update --init                                   # NOT --recursive

fobis build --mode static-gnu --preproc "-D__GFORTRAN__"      # ./static/libforeseer.a
fobis build --mode tests-gnu  --preproc "-D__GFORTRAN__"      # all tests, into ./exe/
fobis build --mode tests-gnu-debug --preproc "-DDEBUG -D__GFORTRAN__"

# a single test
fobis build --mode tests-gnu --preproc "-D__GFORTRAN__" --target src/tests/foreseer_test_riemann_solver_compressible_roe.f90
./exe/foreseer_test_riemann_solver_compressible_roe

./scripts/run_tests.sh                                        # run every executable in ./exe/
fobis build --lmodes                                          # list modes (gnu/intel/pgi, shared/static/tests, debug)
```

Why `--preproc "-D__GFORTRAN__"`: FiNeR `use`s a different StringiFor module depending on `#ifndef __GFORTRAN__`.
FoBiS resolves dependencies without the compiler's built-in macros, takes the wrong branch, and compiles
`finer_option_t.F90` before `stringifor.mod` exists. Without the flag a clean build fails with
`Cannot open module file 'stringifor.mod'`; this is not a parallel race (`--jobs 1` fails too), although rerunning
the build eventually succeeds.

`tests-gnu` and `tests-gnu-debug` share the same `./exe/` build directory: remove it (it is git-ignored) when
switching between them.

Rules (`fobis rule --ex <rule>`): `makecoverage`, `makedoc` (FORD, `doc/main_page.md`), `clean`, `maketar`.
CI is `.travis.yml`, which only runs `makecoverage`.

## Tests: what passing means

- The five `foreseer_test_riemann_solver_compressible_*` programs set `are_tests_passed = .true.` and never check
  anything. They print computed and exact fluxes, and always report `T`. Compare the printed values yourself.
  Their only input is Sod at rest, which leaves moving states, other normals and the transonic branches uncovered.
- `run_tests.sh` fails only on an explicit `F`. A crashing test yields an empty result and counts as passed.
- `foreseer_test_shock_tube` (1D) and `foreseer_test_riemann_problem_2d` are full Euler solvers with a FLAP CLI
  (`--p`, `--riemann`, `--weno-order`, `--weno-variables`, `--rk-scheme`, `--steps`/`--t-max`, ...; see `--help`).
  They print no pass/fail line. **Both segfault at present.** In the shock tube the cause is a FOODIE API change:
  `integrator_runge_kutta_ssp%initialize` now needs the integrand as mold (`U=domain`) to allocate its stages, and
  the test still calls it with `scheme=` only, before `domain` is initialised. The 2D test makes the same
  call, but its crash has not been traced.

## Architecture

`foreseer` (`src/lib/foreseer.f90`) is the public facade: it re-exports the FLOw types it depends on and the solvers,
and provides `foreseer_factory`.

Three layers:

1. **FLOw** (submodule) supplies states and thermodynamics: `conservative_object`, `primitive_object`, `eos_object`
   and their `*_compressible` implementations. Flux evaluation from a state (`compute_fluxes`,
   `compute_fluxes_from_primitive`) and `normalize` live there, not here.
2. **Pattern** (`foreseer_riemann_pattern_*`) is the wave structure of the Riemann fan.
   `riemann_pattern_compressible_object` holds states 1 (left), 2, 3, 4 (right), interface `u23`/`p23` and wave
   fronts `s_1..s_4`; the ASCII diagram in its type definition is the reference for the numbering. Its
   `compute_states23_from_u23` / `_from_up23` do the shock/rarefaction jumps, and `compute_fluxes` samples at `x=xo`.
   `_pvl` and `_roe` extend it, differing in the estimate of `u23`/`p23`. `_roe%compute` is an empty stub: only
   `compute_waves_extrema` and `compute_roe_state` are usable.
3. **Solver** (`foreseer_riemann_solver_*`) extends `riemann_solver_object` (`initialize`, `solve`, `destroy`,
   `description`, `=`). Solvers are nearly stateless; the pattern is a local variable of `solve`.

Every `solve` follows the same sequence: copy and `normalize` the two states along `normal`, initialise a PVL
pattern, compute either the whole pattern (PVL, Roe) or only `s_1`/`s_4` (LLF, HLLC), or iterate on `u23` (exact),
then pick the flux. Regions are selected with a `minloc([-s_1, s_1*s_2, s_2*u23, ...])` idiom, so case indices are
positional.

Things that are not visible from a single file:

- `normalize` keeps only the velocity component parallel to `normal`: tangential momentum is dropped before the flux
  is computed, so the returned fluxes carry no tangential momentum transport.
- Dummy arguments are polymorphic (`class(conservative_object)`); implementations narrow with `select type` with no
  `class default`, so a wrong dynamic type leaves `fluxes` untouched silently.
- The `config` string is used only by the exact solver (Newton tolerance). `'u23'`/`'up23'`/`'upr23'` are accepted by
  the other solvers but have no effect.
- Factory IDs are upper case (`EXACT`, `HLLC`, `LLF`, `PVL`, `ROE`). No test uses the factory: the 1D and 2D tests
  each have their own `select case` with lower-case names.
- The facade does not export `riemann_pattern_compressible_roe` (the PVL pattern is exported).
- `#ifdef __GFORTRAN__` guards field arithmetic. The other branch uses FLOw's `*_fast` procedures (LLF) or is
  `error stop` (HLLC), so HLLC works only with gfortran.

Adding a solver: new `foreseer_riemann_solver_compressible_<name>.F90` with a `..._id` parameter, then the facade's
`use`/`public` lists and the factory (both the `select case` and the error listing), and the `select case` plus
`--riemann` choices of the 1D and 2D tests.

Known defect: in `riemann_solver_compressible_roe`, the subsonic branch (`case(3, 4)`) subtracts scalar wave terms from
the momentum vector without `* normal` (cases 2 and 5 have it). VecFor adds a scalar to all components, so the
momentum flux is wrong whenever `normal` is not `+ex`, and has spurious transverse components even for `+ex`.

## Conventions

- Procedure argument order (`CONTRIBUTING.md`): pass argument, `intent(inout)`, `intent(in)`, `intent(out)`, optional.
- `!<` doc comments (FORD docmark `<`) on every entity; closing statements are written unspaced (`endsubroutine`,
  `endtype`).
- `.F90` when the file uses the preprocessor, `.f90` otherwise (here the modes pass `-cpp` for both).
- The README API example is out of date (`eos%energy` is now `eos%internal_energy`); use the programs in `src/tests/`.
