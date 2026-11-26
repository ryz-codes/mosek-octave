## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause
##
## Internal helper for the Optimization Toolbox compatible functions:
## solve  min 0.5*x'*H*x + f'*x  s.t.  A*x <= b,  B*x = c,  l <= x <= u,  x(intcon) integer
## with MOSEK and return MATLAB-style outputs.
function [x, fval, exitflag, output, lambda] = mosek_lpqp (H, f, A, b, B, c, l, u, intcon, x0, options, kind)
  f = full (f(:));
  n = numel (f);
  if (isempty (A)), A = sparse (0, n); endif
  if (isempty (B)), B = sparse (0, n); endif
  mi = rows (A);
  prob.c = f;
  prob.a = [sparse(A); sparse(B)];
  prob.blc = [-inf(mi, 1); full(c(:))];
  prob.buc = [full(b(:)); full(c(:))];
  if (isempty (l)), l = -inf (n, 1); endif
  if (isempty (u)), u = inf (n, 1); endif
  prob.blx = full (l(:));
  prob.bux = full (u(:));
  if (! isempty (H))
    [prob.qosubi, prob.qosubj, prob.qoval] = find (tril (sparse (H)));
  endif
  if (! isempty (intcon))
    prob.ints.sub = intcon(:);
    if (! isempty (x0) && numel (x0) == n)
      prob.sol.int.xx = x0(:);
    endif
  endif
  [param, cmd] = mosek_options2param (options, kind);
  [rcode, res] = mosekopt ([cmd " info"], prob, param);

  iters = 0;
  if (isfield (res, "info"))
    iters = res.info.MSK_IINF_INTPNT_ITER + res.info.MSK_IINF_SIM_PRIMAL_ITER + res.info.MSK_IINF_SIM_DUAL_ITER;
  endif
  output = struct ("iterations", iters, "algorithm", "MOSEK", "message", res.rcodestr);
  lambda = struct ("lower", [], "upper", [], "ineqlin", [], "eqlin", []);
  x = []; fval = [];
  if (isfield (res, "sol") && isfield (res.sol, "int"))
    sol = res.sol.int;
  elseif (isfield (res, "sol") && isfield (res.sol, "bas"))
    sol = res.sol.bas;
  elseif (isfield (res, "sol") && isfield (res.sol, "itr"))
    sol = res.sol.itr;
  else
    exitflag = -1;
    output.message = res.rmsg;
    return;
  endif
  x = sol.xx;
  fval = f' * x;
  if (! isempty (H))
    fval += 0.5 * x' * H * x;
  endif
  if (isfield (sol, "y"))
    lambda.lower = sol.slx;
    lambda.upper = sol.sux;
    lambda.ineqlin = sol.suc(1:mi);
    lambda.eqlin = -sol.y(mi+1:end);
  endif
  exitflag = status_to_flag (rcode, res.rcodestr, sol, ! isempty (intcon));
endfunction

function flag = status_to_flag (rcode, rcodestr, sol, isint)
  solsta = sol.solsta;
  prosta = sol.prosta;
  if (isint)
    if (any (strcmp (solsta, {"INTEGER_OPTIMAL", "PRIMAL_FEASIBLE"})))
      flag = 1;
    elseif (strcmp (rcodestr, "MSK_RES_TRM_MIO_NUM_BRANCHES"))
      flag = -4;
    elseif (strcmp (rcodestr, "MSK_RES_TRM_MAX_TIME"))
      flag = -5;
    elseif (! isempty (strfind (prosta, "INFEASIBLE")))
      flag = -2;
    else
      flag = -1;
    endif
    return;
  endif
  if (strcmp (solsta, "OPTIMAL"))
    flag = 1;
  elseif (strcmp (rcodestr, "MSK_RES_TRM_MAX_ITERATIONS"))
    flag = 0;
  elseif (strcmp (prosta, "PRIMAL_INFEASIBLE") || strcmp (solsta, "PRIMAL_INFEASIBLE_CER"))
    flag = -2;
  elseif (strcmp (prosta, "DUAL_INFEASIBLE") || strcmp (solsta, "DUAL_INFEASIBLE_CER"))
    flag = -3;
  else
    flag = -1;
  endif
endfunction
