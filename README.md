# mosekopt for GNU Octave

MOSEK's MATLAB toolbox does not run in [GNU Octave](https://octave.org). This package provides
`mosekopt` for Octave as a single MEX file built on the
[MOSEK](https://www.mosek.com) C API, with the same calling convention and result structure
as MATLAB's `mosekopt`. Existing `mosekopt` code and [YALMIP](https://yalmip.github.io)
(`sdpsettings('solver','mosek')`) run unchanged.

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
Download MOSEK and unpack it into `~/mosek` (the default location), then in Octave:

```octave
pkg install https://github.com/ryz-codes/mosek-octave/archive/refs/heads/main.tar.gz
pkg load mosekopt
mosekopt_test()           % 22 checks; needs a valid MOSEK license
```

If MOSEK lives elsewhere, point the build at its platform directory first, e.g.
`setenv('MOSEK_PLATFORM', '/opt/mosek/11.2/tools/platform/linux64x86')`, or set `MOSEK_HOME`
to the MOSEK root.

To build by hand: `make -C src`, then `addpath src`.

## What is supported
**Commands:** `minimize`/`min`, `maximize`/`max`, `echo(n)`, `info`, `write(file)`, `version`,
`symbcon`.

**Problem fields:** `c`, `cfix`, `a`, `blc`, `buc`, `blx`, `bux`;
quadratic objective `qosubi`, `qosubj`, `qoval`;
cones `prob.cones` as a struct (`type`, `sub`, `subptr`, `conepar`) or as a cell array of
structs (older format), with quadratic, rotated quadratic, exponential, power and zero cones;
affine conic constraints `f`, `g`, `accs` (MOSEK 10 style);
semidefinite variables `bardim`, `barc`, `bara`;
integer variables `ints.sub` and an initial integer solution `sol.int.xx`;
parameters in `prob.param` or the third argument (numeric or symbolic string values, e.g.
`param.MSK_IPAR_OPTIMIZER = 'MSK_OPTIMIZER_DUAL_SIMPLEX'`).

**Results:** `r`, `res.rcode`, `res.rcodestr`, `res.rmsg`, and for each available solution
(`res.sol.itr`, `res.sol.bas`, `res.sol.int`): `prosta`, `solsta`, `xx`, `xc`, `y`, `slc`,
`suc`, `slx`, `sux`, `snx`, `doty`, `barx`, `bars`, `pobjval`, `dobjval`.
With `info`, `res.info` holds every `MSK_DINF_*`, `MSK_IINF_*` and `MSK_LIINF_*` item.

Since MOSEK 10 the C API has no variable cones, so `prob.cones` is converted to affine conic
constraints with identity rows; the cone duals are reported in `snx` (= Fᵀ·doty), as MATLAB's
`mosekopt` does.

**Not supported (yet):** callbacks, `mosekopt('param')` queries, basis status keys
(`skc`, `skx`, `skn`), the geometric programming interface `mskgpopt`, and the full
`symbcon` table (common constants only).

## Testing
`mosekopt_test()` checks known optima and primal-dual optimality conditions for LP, QP,
SOCP (struct and cell cone formats, several cones), SDP (primal and dual matrices), MIP,
infeasibility detection, string parameters and `write()`. Through YALMIP it has also been
checked against SeDuMi and known optimal values on LP, QP, SOCP, SDP and MIP problems.

Tested with Octave 8.4 and MOSEK 11.2 on Linux (aarch64).

## Notes
- With YALMIP releases from 2026, Octave's empty `version('-release')` breaks YALMIP's
  solver detection; a one-line fallback in `YALMIP/solvers/definesolvers.m` fixes it.
- MOSEK is a trademark of MOSEK ApS. This project is not affiliated with or endorsed by
  MOSEK ApS.

## License
GPL-3.0-or-later (see `COPYING`), with an additional permission to link with MOSEK
(see `LICENSE-EXCEPTION`). MOSEK itself is proprietary, has its own license and is not included.
