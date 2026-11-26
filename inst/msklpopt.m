## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn {} {@var{res} =} msklpopt (@var{c}, @var{a}, @var{blc}, @var{buc}, @var{blx}, @var{bux}, @var{param}, @var{cmd})
## Solve the linear problem  min c'x  s.t.  blc <= a*x <= buc,  blx <= x <= bux  with MOSEK.
## Empty bounds mean -inf/+inf.  @var{param} (MOSEK parameters) and @var{cmd} (mosekopt command
## string, default "minimize") are optional.  Returns the res structure of mosekopt.
## @end deftypefn
function res = msklpopt (c, a, blc, buc, blx, bux, param, cmd)
  if (nargin < 2)
    print_usage ();
  endif
  if (nargin < 3), blc = []; endif
  if (nargin < 4), buc = []; endif
  if (nargin < 5), blx = []; endif
  if (nargin < 6), bux = []; endif
  if (nargin < 7 || isempty (param)), param = struct (); endif
  if (nargin < 8 || isempty (cmd)), cmd = "minimize"; endif
  prob = struct ("c", c(:), "a", sparse (a), "blc", blc(:), "buc", buc(:), "blx", blx(:), "bux", bux(:));
  [~, res] = mosekopt (cmd, prob, param);
endfunction
