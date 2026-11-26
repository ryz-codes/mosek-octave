## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn {} {@var{val} =} mskoptimget (@var{options}, @var{param}, @var{default})
## Value of option @var{param} in the options structure @var{options} (see mskoptimset).
## If it is not set or empty, @var{default} is returned (or [] when no default is given).
## @end deftypefn
function val = mskoptimget (options, param, default)
  if (nargin < 2)
    print_usage ();
  endif
  if (nargin < 3)
    default = [];
  endif
  val = default;
  if (isstruct (options))
    names = fieldnames (options);
    hit = find (strcmpi (names, param), 1);
    if (! isempty (hit) && ! isempty (options.(names{hit})))
      val = options.(names{hit});
    endif
  endif
endfunction
