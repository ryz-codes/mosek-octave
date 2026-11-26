## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {[@var{x}, @var{fval}, @var{exitflag}, @var{output}, @var{lambda}] =} quadprog (@var{H}, @var{f}, @var{A}, @var{b}, @var{B}, @var{c}, @var{l}, @var{u}, @var{x0}, @var{options})
## @deftypefnx {} {[@dots{}] =} quadprog (@var{problem})
## MOSEK version of MATLAB's quadprog:  min 0.5*x'*H*x + f'x  s.t.  A*x <= b,  B*x = c,  l <= x <= u
## (H symmetric positive semidefinite; x0 is ignored).  exitflag: 1 optimal, 0 iteration limit,
## -2 infeasible, -3 unbounded, -1 other.  Enable with mosek_optim_compat().
## @end deftypefn
function [x, fval, exitflag, output, lambda] = quadprog (H, f, A, b, B, c, l, u, x0, options)
  if (nargin == 1 && isstruct (H))
    p = H;
    g = @(names, d) getfirst (p, names, d);
    [H, f, A, b, B, c, l, u, options] = deal (g ({"H"}, []), g ({"f"}, []), g ({"Aineq", "A"}, []), ...
      g ({"bineq", "b"}, []), g ({"Aeq", "B"}, []), g ({"beq", "c"}, []), g ({"lb", "l"}, []), ...
      g ({"ub", "u"}, []), g ({"options"}, []));
  else
    if (nargin < 2 || isempty (f)), f = zeros (rows (H), 1); endif
    if (nargin < 4), A = []; b = []; endif
    if (nargin < 6), B = []; c = []; endif
    if (nargin < 7), l = []; endif
    if (nargin < 8), u = []; endif
    if (nargin < 10), options = []; endif
  endif
  if (isempty (f)), f = zeros (rows (H), 1); endif
  [x, fval, exitflag, output, lambda] = mosek_lpqp (H, f, A, b, B, c, l, u, [], [], options, "qp");
endfunction

function v = getfirst (s, names, d)
  v = d;
  for k = 1:numel (names)
    if (isfield (s, names{k}))
      v = s.(names{k});
      return;
    endif
  endfor
endfunction
