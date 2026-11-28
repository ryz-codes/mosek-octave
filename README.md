# mosekopt for GNU Octave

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
| GNU Octave | 6 or later, with `mkoctfile` (Debian/Ubuntu: `sudo apt install octave octave-dev`) |
| MOSEK | 10 or later (tested with 11.2), plus a license; [academic licenses are free](https://www.mosek.com/products/academic-licenses/) |
| Compiler | the C compiler that `mkoctfile` uses (gcc or clang) |

## Install

1. [Download MOSEK](https://www.mosek.com/downloads/) and unpack it into `~/mosek`, the default
   location. Put your license file at `~/mosek/mosek.lic`.
2. In Octave:

   ```octave
   pkg install https://github.com/ryz-codes/mosek-octave/archive/refs/heads/main.tar.gz
   pkg load mosekopt
   mosekopt_test()          % 56 checks; expect "0 failure(s)"
   ```

If MOSEK is installed somewhere else, tell the build where it is before running `pkg install`:

```octave
setenv('MOSEK_PLATFORM', '/opt/mosek/11.2/tools/platform/linux64x86')   % the platform directory
% or
setenv('MOSEK_HOME', '/opt/mosek')                                       % the MOSEK root
```

**Building by hand:** clone the repository, then run `make -C src` and, in Octave,
`addpath src inst`.

**After upgrading Octave or MOSEK, rebuild.** The build generates the `symbcon` table from the
installed `mosek.h` and records the absolute path of the MOSEK library.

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

macOS and Windows have not been tested. Reports and fixes are welcome.

## Troubleshooting

- **`MOSEK not found` during the build:** set `MOSEK_PLATFORM` or `MOSEK_HOME`, as described under
  [Install](#install).
- **License errors (`rcode` 1000–1028):** put `mosek.lic` in `~/mosek/`, or point the
  `MOSEKLM_LICENSE_FILE` environment variable at it.
- **`symbcon` names missing, or MOSEK fails to load after an upgrade:** rebuild the package.
- **Octave from conda-forge:** its `mkoctfile` may refer to a compiler that does not exist on
  your machine. Use a distribution or source build of Octave instead.

## Implementation notes

- **Single file.** The whole interface is `src/mosekopt.c`. It reads the MATLAB-style `prob` and
  `param` structs, builds an `MSKtask`, optimizes, and returns `res` in the layout of MATLAB's
  `mosekopt`. It runs inside the Octave process, with no extra processes or communication.
- **Generated table.** `symbcon` is generated at build time from the installed `mosek.h`, so it
  always matches your MOSEK version.
- **Library pinning.** MOSEK keeps worker threads alive between solves. The MEX pins the MOSEK
  library in memory (`RTLD_NODELETE`), so that Octave can unload the MEX at exit without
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
