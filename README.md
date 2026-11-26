# mosekopt for GNU Octave

Use the [MOSEK](https://www.mosek.com) optimizer from [GNU Octave](https://octave.org) through the
same `mosekopt` interface as MOSEK's MATLAB toolbox. Existing `mosekopt` code and
[YALMIP](https://yalmip.github.io) (`sdpsettings('solver','mosek')`) run unchanged.

MOSEK's MATLAB toolbox does not run in Octave. MOSEK published an Octave interface,
[octmosek](https://github.com/MOSEK/octmosek), in 2011. It supports only MOSEK 6, uses its own
`mosek(prob)` API instead of `mosekopt`, and is no longer maintained. This package is a single
MEX file on the current MOSEK C API (MOSEK 10 and later). It follows the `mosekopt` reference in
MOSEK 11's *Optimization Toolbox for MATLAB* manual.

```octave
prob.c = [-1; -2];
prob.a = sparse([1 1; 1 3]);
prob.blc = [-inf; -inf];  prob.buc = [4; 6];
prob.blx = [0; 0];        prob.bux = [inf; inf];
[r, res] = mosekopt('minimize echo(0)', prob);
res.sol.itr.xx            % => [3; 1]
```

## Requirements
- GNU Octave >= 6 with `mkoctfile` (on Debian/Ubuntu: `octave-dev`)
- MOSEK >= 10 (tested with 11.2) and a license (free for academic use from mosek.com)

## Install
Download MOSEK and unpack it into `~/mosek` (the default location). Then, in Octave:

```octave
pkg install https://github.com/ryz-codes/mosek-octave/archive/refs/heads/main.tar.gz
pkg load mosekopt
mosekopt_test()           % 56 checks; needs a valid MOSEK license
```

If MOSEK lives elsewhere, point the build at it before installing, either with
`setenv('MOSEK_PLATFORM', '/opt/mosek/11.2/tools/platform/linux64x86')` or by setting
`MOSEK_HOME` to the MOSEK root.

To build by hand, run `make -C src`, then `addpath src inst`.

## What is supported
`[rcode, res] = mosekopt(cmd, prob, param, callback, optserver)`

**Commands** (`cmd`):
- `minimize`/`maximize` set the objective sense and optimize. `min`/`max` set the sense only.
- `echo(n)`, `info`, `param`, `symbcon`, `version`, `statuskeys(n)`.
- `write(file)`, `read(file)`, `log(file)`.
- `anapro`, `primalrepair`, `nokeepenv`, `debug(n)`.
- `lic`: a license code passed as the last argument.

**Problem** (`prob`):
- Linear part: `a`, `c`, `cfix`, `blc`, `buc`, `blx`, `bux`.
- Quadratic objective: `qosubi`/`qosubj`/`qoval`. Quadratic constraints: `qcsubk`/`qcsubi`/`qcsubj`/`qcval`.
- Affine conic constraints: `f`, `g`, `accs`, `barf`. All MOSEK domains are supported: quadratic,
  rotated quadratic, exponential, power, geometric mean, SVEC PSD, linear.
- Semidefinite variables: `bardim`, `barc`, `bara`.
- The deprecated `cones`, as a struct or as a cell array.
- Integers: `ints.sub`.
- Other: `names`, initial solutions `sol.itr`/`bas`/`int`, `primalrepair` weights, sensitivity
  requests `prisen` and `duasen`, and `param`.

**Results** (`res`):
- `rcode`, `rcodestr`, `rmsg`.
- `sol.itr`, `sol.bas` and `sol.int`, each with `prosta`, `solsta`, `skc`, `skx`, `xc`, `xx`,
  `y`, `slc`, `suc`, `slx`, `sux`, `snx`, `doty`, `barx`, `bars`, `pobjval` and `dobjval`.
- `info`, `param`, `symbcon` (the full table, generated from `mosek.h` at build time), `version`.
- `prob`, after `read`.
- `prisen` and `duasen`.

The `cones` field is converted to affine conic constraints, and the cone duals are reported in
`snx` (= Fᵀ·doty), as MATLAB's `mosekopt` does.

**Callbacks** (`callback`): `log`/`loghandle` is called as `f(handle, str)`, and
`iter`/`iterhandle` as `r = f(handle, where, info)`, where returning nonzero stops the solver.
**Remote optimization** (`optserver.host`) runs the solve on a MOSEK OptServer.

**Helper functions:** `msklpopt`, `mskqpopt`, `mskoptimset` and `mskoptimget`.

**Optimization Toolbox compatible functions:** `linprog`, `quadprog`, `intlinprog`, `lsqlin` and
`lsqnonneg`, all solved by MOSEK. They would shadow Octave's own functions of the same names, so
they are opt-in, as in MOSEK's MATLAB toolbox. Turn them on with `mosek_optim_compat()` and off
with `mosek_optim_compat('off')`.

**Not supported:** the deprecated `toconic` command.

## Testing
`mosekopt_test()` runs 56 checks. Each test problem has a known optimum or a value derived by hand,
and the checks also confirm primal-dual optimality conditions:
- LP, QP, QCQP, SOCP (both `cones` formats, several cones), SDP with `barf`, MIP and infeasibility.
- `min`/`max` without optimizing, status keys in string and numeric form, `param`, `symbcon`, and
  `read` round trips (LP, QCQP, SOCP, SDP) with names.
- `log`, `anapro`, `nokeepenv`, primal repair, sensitivity analysis (compared with MOSEK's Python
  API), warm starts, and callbacks.
- The helper functions and the Optimization Toolbox compatible functions.

Through YALMIP, `yalmiptest` passes for every problem class MOSEK handles: LP, QP, SOCP, SDP, GP,
exponential cone, MILP, MIQP and MISOCP.

Tested with Octave 8.4 and MOSEK 11.2 on Linux (aarch64).

## Notes
- MOSEK keeps worker threads alive between solves. The MEX pins the MOSEK library in memory
  (`RTLD_NODELETE`) so that Octave can unload the MEX file at exit without crashing.
- With YALMIP releases from 2026, Octave's empty `version('-release')` breaks YALMIP's solver
  detection. This is fixed in YALMIP PR #1580.
- MOSEK is a trademark of MOSEK ApS. This project is not affiliated with or endorsed by
  MOSEK ApS.

## License
BSD 2-Clause (see `COPYING`). MOSEK itself is proprietary, has its own license and is not included.
