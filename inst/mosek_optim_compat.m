## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {} mosek_optim_compat ()
## @deftypefnx {} {} mosek_optim_compat ("off")
## Put (or remove) MOSEK's MATLAB Optimization Toolbox compatible functions on the path:
## linprog, quadprog, intlinprog, lsqlin and lsqnonneg, solved with MOSEK.  They shadow Octave's own
## functions of the same name, so they are not enabled by default (as in MOSEK's MATLAB toolbox,
## where installing them is optional).
## @end deftypefn
function mosek_optim_compat (onoff)
  d = fullfile (fileparts (mfilename ("fullpath")), "optim_compat");
  if (nargin > 0 && strcmpi (onoff, "off"))
    rmpath (d);
  else
    addpath (d);
  endif
endfunction
