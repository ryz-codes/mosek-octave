## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn {} {@var{res} =} mskqpopt (@var{q}, @var{c}, @var{a}, @var{blc}, @var{buc}, @var{blx}, @var{bux}, @var{param}, @var{cmd})
## Solve the quadratic problem  min 0.5*x'*q*x + c'x  s.t.  blc <= a*x <= buc,  blx <= x <= bux
## with MOSEK (@var{q} symmetric positive semidefinite).  Empty bounds mean -inf/+inf.
## Returns the res structure of mosekopt.
## @end deftypefn
function res = mskqpopt (q, c, a, blc, buc, blx, bux, param, cmd)
  if (nargin < 3)
    print_usage ();
  endif
  if (nargin < 4), blc = []; endif
  if (nargin < 5), buc = []; endif
  if (nargin < 6), blx = []; endif
  if (nargin < 7), bux = []; endif
  if (nargin < 8 || isempty (param)), param = struct (); endif
  if (nargin < 9 || isempty (cmd)), cmd = "minimize"; endif
  [qi, qj, qv] = find (tril (sparse (q)));
  prob = struct ("c", c(:), "a", sparse (a), "blc", blc(:), "buc", buc(:), "blx", blx(:), "bux", bux(:), ...
                 "qosubi", qi, "qosubj", qj, "qoval", qv);
  [~, res] = mosekopt (cmd, prob, param);
endfunction
