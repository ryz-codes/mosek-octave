## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {@var{options} =} mskoptimset ()
## @deftypefnx {} {@var{options} =} mskoptimset (@var{old}, @var{name}, @var{value}, @dots{})
## @deftypefnx {} {@var{options} =} mskoptimset (@var{name}, @var{value}, @dots{})
## Create or modify an options structure for the MOSEK versions of linprog, quadprog, intlinprog,
## lsqlin and lsqnonneg.  Recognized options: Diagnostics ('on'/'off'), Display ('off', 'iter',
## 'final'), MaxIter, MaxTime, MaxNodes, Simplex ('on', 'primal', 'dual'), Write (file name), and
## any MOSEK parameter (e.g. 'MSK_IPAR_NUM_THREADS').  If the first argument is a string it is
## ignored when an odd number of arguments is given, as in MOSEK's MATLAB toolbox.
## @end deftypefn
function options = mskoptimset (varargin)
  options = struct ("Diagnostics", "off", "Display", "final", "MaxIter", 400, "MaxTime", [], ...
                    "MaxNodes", [], "Simplex", "off", "Write", "");
  args = varargin;
  if (! isempty (args) && isstruct (args{1}))
    old = args{1};
    for f = fieldnames (old)'
      options.(f{1}) = old.(f{1});
    endfor
    args(1) = [];
  elseif (mod (numel (args), 2) == 1 && ischar (args{1}))
    args(1) = [];
  endif
  if (mod (numel (args), 2) != 0)
    error ("mskoptimset: arguments must be name/value pairs");
  endif
  known = fieldnames (options);
  for k = 1:2:numel (args)
    name = args{k};
    hit = find (strcmpi (known, name), 1);
    if (! isempty (hit))
      name = known{hit};
    elseif (strncmp (name, "MSK_", 4))
      ## MOSEK parameter, passed through
    else
      error ("mskoptimset: unknown option '%s'", name);
    endif
    options.(name) = args{k+1};
  endfor
endfunction
