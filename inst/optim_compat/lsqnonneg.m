## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn {} {[@var{x}, @var{resnorm}, @var{residual}, @var{exitflag}, @var{output}, @var{lambda}] =} lsqnonneg (@var{C}, @var{d}, @var{x0}, @var{options})
## MOSEK version of MATLAB's lsqnonneg:  min 0.5*||C*x - d||^2  s.t.  x >= 0  (x0 is ignored).
## lambda are the multipliers of x >= 0.  Enable with mosek_optim_compat().
## @end deftypefn
function [x, resnorm, residual, exitflag, output, lambda] = lsqnonneg (C, d, x0, options)
  if (nargin < 2)
    print_usage ();
  endif
  if (nargin < 4), options = []; endif
  n = columns (C);
  [x, resnorm, residual, exitflag, output, lam] = lsqlin (C, d, [], [], [], [], zeros (n, 1), [], [], options);
  lambda = [];
  if (isstruct (lam) && isfield (lam, "lower"))
    lambda = lam.lower;
  endif
endfunction
