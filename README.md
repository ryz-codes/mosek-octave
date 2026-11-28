# mosekopt for GNU Octave

[![CI](https://github.com/ryz-codes/mosek-octave/actions/workflows/ci.yml/badge.svg)](https://github.com/ryz-codes/mosek-octave/actions/workflows/ci.yml)
[![License: BSD-2-Clause](https://img.shields.io/badge/license-BSD--2--Clause-blue.svg)](COPYING)
![Octave ≥ 6](https://img.shields.io/badge/Octave-%E2%89%A5%206-0790c0.svg)
![MOSEK ≥ 10](https://img.shields.io/badge/MOSEK-%E2%89%A5%2010-d92b2b.svg)

Use the [MOSEK](https://www.mosek.com) optimizer from [GNU Octave](https://octave.org) through
the same `mosekopt` interface as MOSEK's MATLAB toolbox. Existing `mosekopt` code, and
[YALMIP](https://yalmip.github.io) with `sdpsettings('solver','mosek')`, run in Octave unchanged.

```octave
prob.c   = [-1; -2];
prob.a   = sparse([1 1; 1 3]);
prob.blc = [-inf; -inf];   prob.buc = [4; 6];
prob.blx = [0; 0];         prob.bux = [inf; inf];
[r, res] = mosekopt('minimize echo(0)', prob);
res.sol.itr.xx             % => [3; 1]
```

## Why this exists

MOSEK's MATLAB toolbox does not run in Octave. MOSEK's old Octave interface,
[octmosek](https://github.com/MOSEK/octmosek) (2011), supports only MOSEK 6, has its own
`mosek(prob)` API and is no longer maintained. That leaves a lot of MATLAB research code that
calls `mosekopt` or uses YALMIP with MOSEK, which people without a MATLAB license cannot run.

This package fills that gap. It is a single MEX file written against the current MOSEK C API
(MOSEK 10 and later) and follows the `mosekopt` reference in MOSEK 11's *Optimization Toolbox
for MATLAB* manual.

## Requirements

| | |
|---|---|
| GNU Octave | 6 or later, with its development files (`mkoctfile`). Debian/Ubuntu: `sudo apt install octave octave-dev`; Fedora: `sudo dnf install octave octave-devel`; macOS: `brew install octave`; Windows: the [installer from octave.org](https://octave.org/download), which includes everything |
| C compiler | the one `mkoctfile` uses: gcc on Linux, clang on macOS (`xcode-select --install`). The Windows installer bundles its own gcc. |
| MOSEK | 10 or later (tested with 11.2), plus a license; [academic licenses are free](https://www.mosek.com/products/academic-licenses/) |

## Install

1. [Download MOSEK](https://www.mosek.com/downloads/) and unpack it into `~/mosek`, the default
   location (you get e.g. `~/mosek/11.2/tools/platform/linux64x86/`). Put your license file at
   `~/mosek/mosek.lic`. On Windows, either run MOSEK's installer (it installs into
   `C:\Program Files\Mosek`) or unpack the zip into `%USERPROFILE%\mosek`. The license goes in
   `%USERPROFILE%\mosek\mosek.lic`.
2. In Octave:

   ```octave
   pkg install https://github.com/ryz-codes/mosek-octave/archive/refs/heads/main.tar.gz
   pkg load mosekopt
   mosekopt_test()          % 56 checks; expect "0 failure(s)"
   ```

That's it. **There is no separate build step.** The first call to `mosekopt` compiles the MEX
file against your MOSEK installation. This takes a few seconds and prints:

```
mosekopt: compiling the MEX file against MOSEK in /home/you/mosek/11.2/tools/platform/linux64x86 ...
mosekopt: built .../mosekopt-0.3.1/build/8.4.0-x86_64-pc-linux-gnu/__mosekopt__.mex
```

Later calls and later sessions reuse the compiled file. The order of the two steps does not
matter either: you can install the package before MOSEK.

**Without `pkg`:** clone the repository and add `inst/` to the path, for example in
`~/.octaverc`:

```octave
addpath('/path/to/mosek-octave/inst')
```

### How the build works

`mosekopt_build()` is what the first call runs. You can also call it yourself.

1. **Find MOSEK.** It looks at `MOSEK_PLATFORM` (a `tools/platform/<platform>` directory), then
   `MOSEK_HOME`, `~/mosek` and `/opt/mosek`, and on Windows `%USERPROFILE%\mosek` and
   `C:\Program Files\Mosek` (each a MOSEK root, newest version first).
2. **Generate the constants table.** It reads `mosek.h` and writes the table that
   `mosekopt('symbcon')` returns, so the constants always match your MOSEK version.
3. **Compile.** It runs `mkoctfile --mex` on `inst/private/mosekopt.c` and links MOSEK's library.
   On Linux and macOS it records MOSEK's library directory in the MEX file (rpath), so no
   `LD_LIBRARY_PATH` is needed. Windows has no rpath, so it records the directory in a file next
   to the MEX, and `mosekopt` adds it to `PATH` before loading the MEX.
4. **Save the result** in a directory specific to the Octave version: `build/<octave version>-<host>/`
   inside the package if that is writable, otherwise `~/.cache/mosekopt-octave/` (or under
   `$XDG_CACHE_HOME`; `%LOCALAPPDATA%\mosekopt-octave` on Windows).

A new Octave version gets its own build automatically. The package also rebuilds by itself when
its C source is updated, and when the MOSEK library it was built against has moved or been
deleted. To build against a particular MOSEK, or to force a rebuild after upgrading MOSEK in
place:

```octave
mosekopt_build()                                              % rebuild, finding MOSEK as above
mosekopt_build('/opt/mosek')                                  % a MOSEK root
mosekopt_build('/opt/mosek/11.2/tools/platform/linux64x86')   % or a platform directory
```

If you call `mosekopt_build` in a session that has already used `mosekopt`, restart Octave (or
run `clear __mosekopt__`) to load the new build.

**Shared installations:** after a system-wide `pkg install -global`, run `mosekopt_build()` once
as the administrator. The build then lands inside the package, where every user finds it.

## Using it with YALMIP

Once `mosekopt` is on the path, YALMIP finds MOSEK automatically:

```octave
x = sdpvar(3,1);
F = [x >= 0, sum(x) == 1, norm(x - [1;2;3]) <= 3];
optimize(F, -x(3), sdpsettings('solver', 'mosek', 'verbose', 0));
value(x)
```

YALMIP R20250626 and earlier releases back to 2024 crash in solver detection under Octave,
because Octave returns an empty `version('-release')`. This is fixed by
[YALMIP PR #1580](https://github.com/yalmip/YALMIP/pull/1580), which has been merged into YALMIP's
`develop` branch. Until a release includes the fix, use the `develop` branch:

```octave
% download https://github.com/yalmip/YALMIP/archive/refs/heads/develop.zip, unzip it, then
addpath(genpath('/path/to/YALMIP-develop'))
```

## What is supported

`[rcode, res] = mosekopt(cmd, prob, param, callback, optserver)`

**Commands** (`cmd`)
- `minimize` and `maximize` set the objective sense and optimize. `min` and `max` set the sense
  only.
- `echo(n)`, `info`, `param`, `symbcon`, `version`, `statuskeys(n)`
- `write(file)`, `read(file)`, `log(file)`
- `anapro`, `primalrepair`, `nokeepenv`, `debug(n)`
- `lic`, which takes a license code passed as the last argument

**Problem** (`prob`)
- **Linear:** `a`, `c`, `cfix`, `blc`, `buc`, `blx`, `bux`
- **Quadratic:** objective `qosubi`/`qosubj`/`qoval`; constraints `qcsubk`/`qcsubi`/`qcsubj`/`qcval`
- **Affine conic constraints:** `f`, `g`, `accs`, `barf`, with every MOSEK domain: quadratic,
  rotated quadratic, exponential, power, geometric mean, SVEC PSD and linear
- **Semidefinite variables:** `bardim`, `barc`, `bara`
- **Deprecated `cones`**, as a struct or a cell array, converted to affine conic constraints. Cone
  duals are reported in `snx` (= Fᵀ·doty), as in MATLAB.
- **Integers:** `ints.sub`
- **Other:** `names`; initial solutions `sol.itr`, `sol.bas`, `sol.int`; `primalrepair` weights;
  sensitivity requests `prisen` and `duasen`

**Results** (`res`)
- `rcode`, `rcodestr`, `rmsg`
- `sol.itr`, `sol.bas`, `sol.int`, each with `prosta`, `solsta`, `skc`, `skx`, `xc`, `xx`, `y`,
  `slc`, `suc`, `slx`, `sux`, `snx`, `doty`, `barx`, `bars`, `pobjval`, `dobjval`
- `info`, `param`, `symbcon` (the full table), `version`, `prob` (after `read`), `prisen`, `duasen`

**Callbacks:** `log`/`loghandle` is called as `f(handle, str)`. `iter`/`iterhandle` is called as
`r = f(handle, where, info)`; a nonzero return stops the solver.

**Remote optimization:** set `optserver.host` to solve on a MOSEK OptServer.

**Helper functions:** `msklpopt`, `mskqpopt`, `mskoptimset`, `mskoptimget`

**Optimization Toolbox compatible functions:** `linprog`, `quadprog`, `intlinprog`, `lsqlin`,
`lsqnonneg`, all solved by MOSEK. They are opt-in, as in MOSEK's MATLAB toolbox, because they
shadow Octave's own functions with the same names. Turn them on with `mosek_optim_compat()` and
off with `mosek_optim_compat('off')`.

**Not supported:** the deprecated `toconic` command.

## Testing

`mosekopt_test()` runs 56 checks. Each test problem has a known optimum or a value derived by
hand, and the checks also confirm primal-dual optimality conditions. They cover:
- LP, QP, QCQP, SOCP (both `cones` formats), SDP with `barf`, MIP and infeasibility detection
- `min`/`max` without optimizing, status keys, `param`, `symbcon`, and `read`/`write` round trips
  with names
- `log`, `anapro`, `nokeepenv`, primal repair, sensitivity analysis (compared with MOSEK's Python
  API), warm starts and callbacks
- the helper functions and the Optimization Toolbox compatible functions

YALMIP's `yalmiptest` passes for every problem class MOSEK handles: LP, QP, SOCP, SDP, GP,
exponential cone, MILP, MIQP and MISOCP.

| Platform | Octave | MOSEK | `mosekopt_test` | `yalmiptest` (MOSEK classes) |
|---|---|---|---|---|
| Ubuntu 24.04, aarch64 | 8.4 | 11.2.3 | 56/56 | all pass |
| Ubuntu 22.04, x86_64 | 11.3 | 11.2.3 | 56/56 | all pass |
| macOS 13.4, Apple silicon | 9.4 (conda-forge) | 11.2.3 | 56/56 | all pass |

Continuous integration builds the package on every push, using the latest Octave on Ubuntu
(x86_64), macOS (Apple silicon) and Windows (x86_64). It runs the checks that need no MOSEK
license: compile on first call, load, `version`, `symbcon`, a `write`/`read` round trip, the
solve path up to MOSEK's license check, reuse of the build in a new session, and a clean exit.
Without a license, CI cannot solve problems, so solving on Windows has not been tested yet.
Reports from Windows users with a license are welcome.

## Troubleshooting

- **`MOSEK not found`:** install MOSEK into `~/mosek`, or call `mosekopt_build('/path/to/mosek')`.
- **`mkoctfile` missing, or `mex.h` not found:** install Octave's development package
  (`octave-dev` or `octave-devel`).
- **Compilation fails:** `mosekopt_build()` prints the compiler output. Please open an issue
  with it, along with your Octave and MOSEK versions.
- **License errors (`rcode` 1000–1028):** put `mosek.lic` in `~/mosek/`, or point the
  `MOSEKLM_LICENSE_FILE` environment variable at it.
- **Octave from conda-forge:** the build removes the NUL bytes that conda-forge stores in some
  compiler flags, which made `clang` fail with `no input files` on macOS. On Linux, its
  `mkoctfile` may refer to a compiler that does not exist on your machine; use a distribution or
  source build of Octave there.
- **Windows: `The specified module could not be found`:** the MEX cannot find MOSEK's DLLs.
  Check that MOSEK's `bin` directory still exists, or rebuild with
  `mosekopt_build('C:\path\to\mosek')`.

## Implementation notes

- **Layout.** `inst/mosekopt.m` is a thin front end that carries the help text, builds on the
  first call and dispatches to the compiled `__mosekopt__.mex`. `inst/mosekopt_build.m` builds it.
- **Single C file.** The whole interface is `inst/private/mosekopt.c`. It reads the MATLAB-style `prob` and
  `param` structs, builds an `MSKtask`, optimizes, and returns `res` in the layout of MATLAB's
  `mosekopt`. It runs inside the Octave process, with no extra processes or communication.
- **Library pinning.** MOSEK keeps worker threads alive between solves. The MEX pins the MOSEK
  library in memory (`RTLD_NODELETE`, or `GetModuleHandleEx` with the pin flag on Windows), so that Octave can unload the MEX at exit without
  crashing.
- **Sensitivity signs.** Sensitivity results are passed through exactly as the MOSEK C API
  returns them, which matches MOSEK's Python API.

## Status and support

This is an independent, community project. **It is not affiliated with, endorsed by or supported
by MOSEK ApS**, so please report problems with this interface
[here](https://github.com/ryz-codes/mosek-octave/issues), not to MOSEK support. Problems in the
solver itself can be reproduced with MOSEK's own APIs, for example by writing the task with
`mosekopt('write(prob.ptf)', prob)`.

Issues and pull requests are welcome.

## License

BSD 2-Clause; see [COPYING](COPYING). MOSEK is proprietary software with its own license and is
not included. MOSEK is a trademark of MOSEK ApS.
