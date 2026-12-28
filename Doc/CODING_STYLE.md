# RegCM coding style

Rules for writing and changing RegCM source code. They are meant for
people and for coding assistants working on the code base: follow them
for new code, and for the lines you touch in existing code. Older code
does not always follow them; do not reformat code you are not otherwise
changing.

## 1. Source files

- Every Fortran source starts with the RegCM licence banner (copy it from
  any file in `Main/`).
- One module per file, named `mod_<name>` in a file `mod_<name>.F90`.
  Use the `.F90` suffix: all sources go through the C preprocessor.
- Modules start with `implicit none` and `private`, and list the public
  names with `public :: ...`. Every procedure has its own
  `implicit none`.
- Import with `use <module>, only : <names>`, never a bare `use`. Keep
  the `only` list in alphabetical order, wrapped at 80 columns.
- Physics shared between components lives once, in `Share/`. Common
  formulas are include files (`Share/*.inc`, e.g. `saturation.inc` is the
  only saturation formulation): include them, do not copy them.

## 2. Layout

- Lines are at most 80 characters, including comments. Wrap long
  statements with a trailing `&` and indent the continuation lines.
- One statement per line. Never join statements with `;`.
- Tables (data statements, parameter arrays) have one record per line.
- Indent by two spaces per level. No tab characters.
- Lower case for keywords and names.
- Write `if ( cond ) then`, `else if ( cond ) then`, `end if`, `end do`
  (two words), and `do concurrent ( j = jci1:jci2, i = ici1:ici2 )`.
- Comments start with `!` at the indentation of the code they describe.
  Say why the code does something when it is not obvious, not what each
  line does.

```fortran
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
      if ( ldmsk(j,i) == 1 ) then
        xsum = d_zero
        !$acc loop seq
        do n = 1, nnsg
          xsum = xsum + sw(n,j,i)
        end do
        sw_out(j,i) = xsum*rdnnsg
      else
        sw_out(j,i) = dmissval
      end if
    end do
```

## 3. Kinds, literals and constants

- Real variables are `real(rkx)`: the model working precision, set at
  configure time. Use `real(rk8)` only where double precision is always
  required (CLM4.5 uses `rk8` throughout). Integers are `integer(ik4)`
  (`ik8` when needed). Never write `real(8)`, `real*8` or `kind=8`.
- Every real literal carries its kind: `0.5_rkx`, `1.0e-3_rk8`.
- Use the named constants of `Share/mod_constants.F90` (`d_zero`,
  `d_one`, `d_half`, `d_100`, `egrav`, `regrav`, `tzero`, ...) rather
  than writing physical constants again. Add a constant there if it is
  missing.
- Only `mod_realkinds` uses `ieee_arithmetic`. Do not `use` it in other
  modules: with gfortran it adds a floating point state save and restore
  to every procedure of the module, which halves the model speed. Test
  for NaN with `is_nan` from `mod_realkinds`.

## 4. Arrays and memory

- Model fields are allocated with `getmem` from `mod_memutil` (and
  `assignpnt` for slices), into `pointer, contiguous` arrays. Do not
  write `allocate` for model fields.
- Horizontal index order is `(j,i)` with `j` fastest, then the vertical
  `k`: `t(j,i,k)`. Land subgrid fields put the subgrid index first:
  `sw(n,j,i)`.
- Loop bounds come from `mod_dynparam` (`jci1:jci2`, `ici1:ici2` for the
  internal points, `jce1:jce2`, `ice1:ice2` with the boundary, `kz`
  levels).

## 5. Messages, errors and debug code

- Stop on errors with `call fatal(__FILE__,__LINE__,'message')`.
- Write to the `stdout` and `stderr` units of `mod_stdio`, and only from
  the talking processor: `if ( myid == italk ) write(stdout,*) ...`.
- Diagnostic code goes inside `#ifdef DEBUG` blocks.

## 6. GPU code (OpenACC and standard parallelism)

The model runs on GPUs with nvfortran (`--enable-openacc` and
`--enable-openacc-stdpar`). Code in time-stepping routines must run on
the device.

The goal is standard parallelism: every parallel loop is a
`do concurrent`. `!$acc parallel loop` remains only in the `#else`
branch of `#ifdef STDPAR_FIXED` blocks, until each one is moved.

- Write parallel loops as `do concurrent`, with no `#ifdef` guard.
  Mark the sequential loops inside them with `!$acc loop seq`. Do not
  write new `!$acc parallel loop` code.
- When a loop needs `local(...)` or `reduce(...)`, put the clause under
  `#ifdef STDPAR` (defined by `--enable-openacc-stdpar`) and the same
  `do concurrent` without the clause in the `#else` branch:

```fortran
#ifdef STDPAR
    do concurrent ( j = jci1:jci2, i = ici1:ici2 ) local(qi,qf)
#else
    do concurrent ( j = jci1:jci2, i = ici1:ici2 )
#endif
```

  Keep this guard until gfortran, ifx and nvfortran have each supported
  the clause for at least two releases. Then remove the guard and keep
  the clause for every build.
- `#ifdef STDPAR_FIXED` marks loops whose `do concurrent` form crashes,
  does not compile, or gives wrong results with the current nvfortran.
  No build defines `STDPAR_FIXED`: every build uses the `#else` branch,
  written as `!$acc parallel loop`, with the per-iteration scalars in
  `private(...)` (in `local(...)` in the first branch):

```fortran
#ifdef STDPAR_FIXED
    do concurrent ( j = jci1:jci2, i = ici1:ici2 ) local(qi,qf)
#else
    !$acc parallel loop collapse(2) gang vector private(qi,qf)
    do i = ici1, ici2
    do j = jci1, jci2
#endif
      ...
#ifndef STDPAR_FIXED
    end do
#endif
    end do
```

- Move a `STDPAR_FIXED` loop only after a GPU test of its
  `do concurrent` form: it builds without errors, the run completes,
  and the results pass the GPU check in the last item of this section.
  To move it, delete the `#ifdef STDPAR_FIXED`, `#else`, `#endif`
  lines and the `!$acc` branch, and keep the `do concurrent` (with the
  `#ifdef STDPAR` form above if it needs a clause). Without a GPU to
  test on, leave `STDPAR_FIXED` loops unchanged.
- A procedure called inside a device loop is `pure` and has
  `!$acc routine seq` after its first line.
- Avoid array syntax on array sections inside device loops: it creates
  array temporaries. Write the explicit loop.
- Accumulators are per-iteration scalars, or explicit reductions. Never
  let iterations add into a shared scalar.
- Do not use automatic (stack) arrays of the routine, such as
  `real(rk8) :: work(lbc:ubc)`, to carry data from one offloaded region
  to another, for example zeroed in `!$acc kernels` and updated in a
  `do concurrent` loop. Their device copies can silently lose the
  updates. This made the CLM snow compaction a no-op on GPUs. Use a
  scalar private to the iteration when the value belongs to one column,
  or a field allocated with `getmem`.
- A change in device code must be checked on a GPU against the CPU
  build: same answers to round-off, and a bit-exact restart (run 2 days,
  and 1 day plus a 1-day restart).

## 7. Namelists and documentation

- A new namelist variable gets a default in the code, a line in
  `Doc/README.namelist`, and its description in the User Guide
  (`Doc/UserGuide/`). Change all three together, and the same when a
  default changes or a variable is removed.
- The Developer Guide (`Doc/DeveloperGuide/`) describes the code as it
  is now. No history: no "previously", "was changed to", "fixed bug".
  History belongs in the commit message.

## 8. Build system

- A new source file is added to the `Makefile.am` of its directory, with
  its module dependencies, and to git (`git add`) in the same change.
  Otherwise a fresh checkout does not build.
- After removing or renaming code, run a full top-level `make` (every
  program must still link), not only the directory you changed.
- `make` builds the programs in place. `make install` copies them to
  `bin/`, which is where the test scripts look by default.

## 9. Tests

- `make check` builds and runs the tests in `Testing/`: `mpplib`
  (parallel layer), `share` (one program per checked module in `Share/`)
  and `scm` (single column physics). Add a test program when you add or
  check a module.
- `Testing/model/run_model_regression.sh` runs namelists and compares
  their output with reference runs: `-x` and `-X` give the executables,
  `-s` saves new references. A change that is not meant to change
  results must give `IDENTICAL` for every case.
- Restarts must be bit-exact: a 2-day run equals 1 day plus a 1-day
  restart.

## 10. Changes

- Keep behaviour changes and mechanical changes (renames, moves,
  reformatting) in separate commits, so each can be reviewed and
  bisected.
- Do not change results silently: say in the commit message when outputs
  change, and why.
- Coding assistants: do not commit or push unless asked. Leave the
  changes in the working tree for the maintainer to review, test and
  commit.
