## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {[@var{x}, @var{fval}, @var{exitflag}, @var{output}] =} intlinprog (@var{f}, @var{intcon}, @var{A}, @var{b}, @var{B}, @var{c}, @var{l}, @var{u}, @var{options})
## @deftypefnx {} {[@dots{}] =} intlinprog (@var{problem})
## MOSEK version of MATLAB's intlinprog:  min f'x  s.t.  A*x <= b,  B*x = c,  l <= x <= u,
## x(intcon) integer.  exitflag: 1 integer feasible solution, -2 infeasible, -4 MaxNodes reached,
## -5 MaxTime reached, -1 other.  Enable with mosek_optim_compat().
## @end deftypefn
function [x, fval, exitflag, output] = intlinprog (f, intcon, A, b, B, c, l, u, options)
  if (nargin == 1 && isstruct (f))
    p = f;
    g = @(names, d) getfirst (p, names, d);
    [f, intcon, A, b, B, c, l, u, options] = deal (g ({"f"}, []), g ({"intcon"}, []), g ({"Aineq", "A"}, []), ...
      g ({"bineq", "b"}, []), g ({"Aeq", "B"}, []), g ({"beq", "c"}, []), g ({"lb", "l"}, []), ...
      g ({"ub", "u"}, []), g ({"options"}, []));
  else
    if (nargin < 4), A = []; b = []; endif
    if (nargin < 6), B = []; c = []; endif
    if (nargin < 7), l = []; endif
    if (nargin < 8), u = []; endif
    if (nargin < 9), options = []; endif
  endif
  if (isempty (intcon))
    intcon = zeros (0, 1);
  endif
  [x, fval, exitflag, output] = mosek_lpqp ([], f, A, b, B, c, l, u, intcon, [], options, "milp");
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
