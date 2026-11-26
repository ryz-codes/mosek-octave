## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn {} {[@var{x}, @var{resnorm}, @var{residual}, @var{exitflag}, @var{output}, @var{lambda}] =} lsqlin (@var{C}, @var{d}, @var{A}, @var{b}, @var{B}, @var{c}, @var{l}, @var{u}, @var{x0}, @var{options})
## MOSEK version of MATLAB's lsqlin:  min 0.5*||C*x - d||^2  s.t.  A*x <= b,  B*x = c,  l <= x <= u.
## resnorm = ||C*x - d||^2, residual = C*x - d (x0 is ignored).  exitflag: 1 optimal, 0 iteration
## limit, -2 infeasible, -1 other.  Enable with mosek_optim_compat().
## @end deftypefn
function [x, resnorm, residual, exitflag, output, lambda] = lsqlin (C, d, A, b, B, c, l, u, x0, options)
  if (nargin < 2)
    print_usage ();
  endif
  if (nargin < 4), A = []; b = []; endif
  if (nargin < 6), B = []; c = []; endif
  if (nargin < 7), l = []; endif
  if (nargin < 8), u = []; endif
  if (nargin < 10), options = []; endif
  [m, n] = size (C);
  d = full (d(:));
  ## Variables [x; r] with r = C*x - d:  min 0.5*||r||^2.  Keeps the problem sparse and well conditioned.
  H = blkdiag (sparse (n, n), speye (m));
  f = zeros (n + m, 1);
  Aext = []; if (! isempty (A)), Aext = [sparse(A), sparse(rows (A), m)]; endif
  Bext = [sparse(C), -speye(m)];
  cext = d;
  if (! isempty (B))
    Bext = [Bext; sparse(B), sparse(rows (B), m)];
    cext = [cext; c(:)];
  endif
  if (isempty (l)), l = -inf (n, 1); endif
  if (isempty (u)), u = inf (n, 1); endif
  lext = [l(:); -inf(m, 1)];
  uext = [u(:); inf(m, 1)];
  [z, ~, exitflag, output, lam] = mosek_lpqp (H, f, Aext, b, Bext, cext, lext, uext, [], [], options, "qp");
  if (isempty (z))
    x = []; resnorm = []; residual = []; lambda = struct ();
    return;
  endif
  x = z(1:n);
  residual = C * x - d;
  resnorm = residual' * residual;
  lambda = struct ("lower", lam.lower(1:n), "upper", lam.upper(1:n), "ineqlin", lam.ineqlin, ...
                   "eqlin", lam.eqlin(m+1:end));
endfunction
