## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn {} {[@var{param}, @var{cmd}] =} mosek_options2param (@var{options}, @var{kind})
## Internal helper: convert a mskoptimset options structure into a mosekopt parameter structure and
## command string.  @var{kind} is "lp", "qp" or "milp" and selects which iteration/node limits apply.
## @end deftypefn
function [param, cmd] = mosek_options2param (options, kind)
  param = struct ();
  cmd = "minimize";
  if (nargin < 1 || isempty (options))
    options = struct ();
  endif
  disp_opt = lower (mskoptimget (options, "Display", "off"));
  diag_opt = lower (mskoptimget (options, "Diagnostics", "off"));
  if (strcmp (disp_opt, "off") && ! strcmp (diag_opt, "on"))
    cmd = [cmd " echo(0)"];
  elseif (strcmp (disp_opt, "final"))
    cmd = [cmd " echo(1)"];
  endif
  maxiter = mskoptimget (options, "MaxIter", []);
  if (! isempty (maxiter) && ! strcmp (kind, "milp"))
    param.MSK_IPAR_INTPNT_MAX_ITERATIONS = maxiter;
    param.MSK_IPAR_SIM_MAX_ITERATIONS = maxiter;
  endif
  maxtime = mskoptimget (options, "MaxTime", []);
  if (! isempty (maxtime))
    param.MSK_DPAR_OPTIMIZER_MAX_TIME = maxtime;
  endif
  maxnodes = mskoptimget (options, "MaxNodes", []);
  if (! isempty (maxnodes))
    param.MSK_IPAR_MIO_MAX_NUM_BRANCHES = maxnodes;
  endif
  simplex = lower (mskoptimget (options, "Simplex", "off"));
  switch (simplex)
    case "on",     param.MSK_IPAR_OPTIMIZER = "MSK_OPTIMIZER_FREE_SIMPLEX";
    case "primal", param.MSK_IPAR_OPTIMIZER = "MSK_OPTIMIZER_PRIMAL_SIMPLEX";
    case "dual",   param.MSK_IPAR_OPTIMIZER = "MSK_OPTIMIZER_DUAL_SIMPLEX";
  endswitch
  file = mskoptimget (options, "Write", "");
  if (! isempty (file))
    cmd = [cmd " write(" file ")"];
  endif
  if (isstruct (options))
    for f = fieldnames (options)'
      if (strncmp (f{1}, "MSK_", 4))
        param.(f{1}) = options.(f{1});
      endif
    endfor
  endif
endfunction
