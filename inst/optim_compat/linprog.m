## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {[@var{x}, @var{fval}, @var{exitflag}, @var{output}, @var{lambda}] =} linprog (@var{f}, @var{A}, @var{b}, @var{B}, @var{c}, @var{l}, @var{u}, @var{options})
## @deftypefnx {} {[@dots{}] =} linprog (@var{problem})
## MOSEK version of MATLAB's linprog:  min f'x  s.t.  A*x <= b,  B*x = c,  l <= x <= u.
## exitflag: 1 optimal, 0 iteration limit, -2 infeasible, -3 unbounded, -1 other.
## lambda has fields lower, upper, ineqlin, eqlin (MATLAB sign conventions).
## Enable with mosek_optim_compat().  Options: see mskoptimset.
## @end deftypefn
function [x, fval, exitflag, output, lambda] = linprog (f, A, b, B, c, l, u, options)
  if (nargin == 1 && isstruct (f))
    p = f;
    g = @(names, d) getfirst (p, names, d);
    [f, A, b, B, c, l, u, options] = deal (g ({"f"}, []), g ({"Aineq", "A"}, []), g ({"bineq", "b"}, []), ...
      g ({"Aeq", "B"}, []), g ({"beq", "c"}, []), g ({"lb", "l"}, []), g ({"ub", "u"}, []), g ({"options"}, []));
  else
    if (nargin < 3), A = []; b = []; endif
    if (nargin < 5), B = []; c = []; endif
    if (nargin < 6), l = []; endif
    if (nargin < 7), u = []; endif
    if (nargin < 8), options = []; endif
  endif
  [x, fval, exitflag, output, lambda] = mosek_lpqp ([], f, A, b, B, c, l, u, [], [], options, "lp");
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
