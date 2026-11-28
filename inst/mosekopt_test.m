% Copyright (c) 2026, Richard Y. Zhang
% SPDX-License-Identifier: BSD-2-Clause

function nfail = mosekopt_test ()
  % -*- texinfo -*-
  % @deftypefn {} {@var{nfail} =} mosekopt_test ()
  % Self-test of the mosekopt bridge: LP, QP, SOCP, SDP, MIP, duals, infeasibility,
  % parameters and write().  Prints PASS/FAIL per check and returns the number of failures.
  % Requires a working MOSEK license.
  % @end deftypefn
  nfail = 0;

  tol = 1e-6;

  printf("version / symbcon\n");
  [r, res] = mosekopt('version symbcon');
  nfail += !check("version", r == 0 && isfield(res, 'version') && res.version.major >= 10, "");
  nfail += !check("symbcon", res.symbcon.MSK_CT_QUAD == 0 && res.symbcon.MSK_RES_OK == 0, "");

  ## every remaining check solves a problem, which needs a working MOSEK license
  [r, res] = mosekopt('minimize echo(0)', struct('c', 1, 'a', sparse(0, 1), 'blx', 0, 'bux', 1));
  if (r != 0)
    nfail += !check("solve a trivial LP", false, [res.rcodestr ": " res.rmsg]);
    printf("\nMOSEK cannot solve (rcode %d); check the license (~/mosek/mosek.lic). Stopping.\n", r);
    printf("\n%d failure(s)\n", nfail);
    return;
  endif

  printf("LP: min -x1-2x2  s.t. x1+x2<=4, x1+3x2<=6, x>=0   (opt x=(3,1), obj -5)\n");
  clear prob; prob.c = [-1; -2]; prob.a = sparse([1 1; 1 3]);
  prob.blc = [-inf; -inf]; prob.buc = [4; 6]; prob.blx = [0; 0]; prob.bux = [inf; inf];
  [r, res] = mosekopt('minimize echo(0) info', prob);
  s = res.sol.itr;
  nfail += !check("rcode", r == 0 && strcmp(res.rcodestr, 'MSK_RES_OK'), res.rcodestr);
  nfail += !check("status strings", strcmp(s.prosta, 'PRIMAL_AND_DUAL_FEASIBLE') && strcmp(s.solsta, 'OPTIMAL'), [s.prosta ' ' s.solsta]);
  nfail += !check("x", norm(s.xx - [3; 1]) < tol, mat2str(s.xx'));
  nfail += !check("objective", abs(s.pobjval + 5) < tol && abs(s.dobjval + 5) < tol, "");
  nfail += !check("dual feasibility c - A'y - slx + sux = 0", norm(prob.c - prob.a' * s.y - s.slx + s.sux) < tol, "");
  nfail += !check("info fields", isfield(res, 'info') && isfield(res.info, 'MSK_DINF_OPTIMIZER_TIME') && isfield(res.info, 'MSK_IINF_INTPNT_ITER'), "");
  [r, res] = mosekopt('maximize echo(0)', setfield(prob, 'c', -prob.c));
  nfail += !check("maximize", abs(res.sol.itr.pobjval - 5) < tol, "");

  printf("QP: min 1/2(x1^2+x2^2) - x1 - x2  s.t. x1+x2 <= 1   (opt x=(.5,.5))\n");
  clear prob; prob.c = [-1; -1]; prob.a = sparse([1 1]); prob.blc = -inf; prob.buc = 1;
  prob.qosubi = [1; 2]; prob.qosubj = [1; 2]; prob.qoval = [1; 1];
  [r, res] = mosekopt('minimize echo(0)', prob);
  nfail += !check("QP x", r == 0 && norm(res.sol.itr.xx - [.5; .5]) < 1e-5, mat2str(res.sol.itr.xx'));

  printf("SOCP (prob.cones struct): min t s.t. (t, x - a) in Q^3, x1 + x2 = 1   (dist from a to line)\n");
  a = [2; 0];
  % variables [t; x1; x2; z1; z2] with z = x - a
  clear prob; prob.c = [1; 0; 0; 0; 0];
  prob.a = sparse([0 1 1 0 0; 0 1 0 -1 0; 0 0 1 0 -1]); prob.blc = [1; a]; prob.buc = [1; a];
  prob.cones.type = 0; prob.cones.sub = [1 4 5]; prob.cones.subptr = 1;
  [r, res] = mosekopt('minimize echo(0)', prob);
  s = res.sol.itr; want = abs(a(1) + a(2) - 1) / sqrt(2);
  nfail += !check("SOCP objective", r == 0 && abs(s.pobjval - want) < 1e-6, sprintf("%g vs %g", s.pobjval, want));
  nfail += !check("SOCP dual feasibility incl. snx", norm(prob.c - prob.a' * s.y - s.slx + s.sux - s.snx) < 1e-6, "");
  nfail += !check("snx in cone", s.snx(1) >= norm(s.snx([4 5])) - 1e-7, mat2str(s.snx'));
  prob2 = prob; prob2.cones = {struct('type', 'MSK_CT_QUAD', 'sub', [1 4 5])};
  [r, res2] = mosekopt('minimize echo(0)', prob2);
  nfail += !check("cones as cell (old YALMIP format)", r == 0 && abs(res2.sol.itr.pobjval - want) < 1e-6, "");

  printf("Rotated cone + several cones: min t s.t. 2*t*1 >= x^2 (rquad), (u, x-3) in Q2, u <= 1\n");
  % vars [t, s, x, u, w], s = 1 (fixed), w = x - 3; rquad on (t, s, x): 2 t s >= x^2
  clear prob; prob.c = [1 0 0 0 0]';
  prob.a = sparse([0 0 1 0 -1]); prob.blc = 3; prob.buc = 3;
  prob.blx = [-inf 1 -inf -inf -inf]'; prob.bux = [inf 1 inf 1 inf]';
  prob.cones.type = [1 0]; prob.cones.sub = [1 2 3 4 5]; prob.cones.subptr = [1 4];
  [r, res] = mosekopt('minimize echo(0)', prob);   % |x-3| <= 1 => x >= 2 => t >= 2
  nfail += !check("two cones objective", r == 0 && abs(res.sol.itr.pobjval - 2) < 1e-6, num2str(res.sol.itr.pobjval));

  printf("SDP: min <C,X> s.t. tr(X) = 1, X psd   (= lambda_min(C))\n");
  C = [2 1 0; 1 3 1; 0 1 4];
  [I, J] = find(tril(ones(3)));                       % lower triangle, column-major
  clear prob; prob.c = []; prob.a = sparse(1, 0); prob.blc = 1; prob.buc = 1; prob.bardim = 3;
  v = C(sub2ind([3 3], I, J));
  prob.barc.subj = ones(numel(I), 1); prob.barc.subk = I; prob.barc.subl = J; prob.barc.val = v;
  prob.bara.subi = ones(3, 1); prob.bara.subj = ones(3, 1); prob.bara.subk = (1:3)'; prob.bara.subl = (1:3)'; prob.bara.val = ones(3, 1);
  [r, res] = mosekopt('minimize echo(0)', prob);
  s = res.sol.itr;
  nfail += !check("SDP objective = lambda_min", r == 0 && abs(s.pobjval - min(eig(C))) < 1e-6, sprintf("%g vs %g", s.pobjval, min(eig(C))));
  X = zeros(3); X(sub2ind([3 3], I, J)) = s.barx; X = X + tril(X, -1)';
  nfail += !check("barx is the rank-1 minimizer", abs(trace(X) - 1) < 1e-6 && min(eig(X)) > -1e-7 && abs(trace(C * X) - min(eig(C))) < 1e-6, "");
  S = zeros(3); S(sub2ind([3 3], I, J)) = s.bars; S = S + tril(S, -1)';
  nfail += !check("bars = C - y I (dual slack), psd", norm(S - (C - s.y * eye(3))) < 1e-6 && min(eig(S)) > -1e-7, "");

  printf("MIP: max x1 + x2 s.t. 2x1 + 2x2 <= 3, x integer >= 0   (opt 1)\n");
  clear prob; prob.c = [1; 1]; prob.a = sparse([2 2]); prob.blc = -inf; prob.buc = 3;
  prob.blx = [0; 0]; prob.bux = [10; 10]; prob.ints.sub = [1 2];
  [r, res] = mosekopt('maximize echo(0)', prob);
  nfail += !check("MIP", r == 0 && isfield(res.sol, 'int') && abs(res.sol.int.pobjval - 1) < 1e-9 && strcmp(res.sol.int.solsta, 'INTEGER_OPTIMAL'), "");

  printf("Infeasible LP: x >= 1, x <= 0\n");
  clear prob; prob.c = 1; prob.a = sparse(1); prob.blc = 1; prob.buc = inf; prob.blx = -inf; prob.bux = 0;
  [r, res] = mosekopt('minimize echo(0)', prob);
  nfail += !check("infeasibility reported", strcmp(res.sol.itr.prosta, 'PRIMAL_INFEASIBLE'), res.sol.itr.prosta);

  printf("Parameters and write()\n");
  clear prob; prob.c = [-1; -2]; prob.a = sparse([1 1; 1 3]); prob.blc = [-inf; -inf]; prob.buc = [4; 6]; prob.blx = [0; 0];
  param.MSK_IPAR_NUM_THREADS = 1; param.MSK_DPAR_INTPNT_TOL_REL_GAP = 1e-10; param.MSK_IPAR_OPTIMIZER = 'MSK_OPTIMIZER_DUAL_SIMPLEX';
  f = [tempname() '.ptf'];
  [r, res] = mosekopt(sprintf('minimize echo(0) write(%s)', f), prob, param);
  nfail += !check("simplex via string param gives basic solution", r == 0 && isfield(res.sol, 'bas') && norm(res.sol.bas.xx - [3; 1]) < tol, "");
  nfail += !check("write() produced a file", exist(f, 'file') == 2, f);


  ## ===================================================================================
  ## Extended mosekopt interface (MOSEK 11 reference, Sec. 15.2-15.3)
  ## ===================================================================================
  [~, res] = mosekopt ("symbcon");
  sc = res.symbcon;
  nfail += ! check ("symbcon: full table from mosek.h", numel (fieldnames (sc)) > 1000 ...
                    && sc.MSK_SOL_STA_OPTIMAL >= 0 && isfield (sc, "MSK_IPAR_NUM_THREADS"), "");

  lp.c = [-1; -2]; lp.a = sparse ([1 1; 1 3]); lp.blc = [-inf; -inf]; lp.buc = [4; 6]; lp.blx = [0; 0];
  simplex = struct ("MSK_IPAR_OPTIMIZER", "MSK_OPTIMIZER_DUAL_SIMPLEX");

  printf ("min/max: set the sense only\n");
  f1 = [tempname() ".ptf"];
  [r, res] = mosekopt (sprintf ("max echo(0) write(%s)", f1), lp);
  nfail += ! check ("min/max do not optimize; write() still works", r == 0 && ! isfield (res, "sol") ...
                    && exist (f1, "file") == 2 && ! isempty (regexpi (fileread (f1), "max")), "");
  unlink (f1);

  printf ("status keys\n");
  [r, res] = mosekopt ("minimize echo(0)", lp, simplex);
  s = res.sol.bas;
  nfail += ! check ("skc/skx as strings", ischar (s.skc) && isequal (cellstr (s.skc), {"UL"; "UL"}) ...
                    && isequal (cellstr (s.skx), {"BS"; "BS"}), "");
  [r, res] = mosekopt ("minimize echo(0) statuskeys(1)", lp, simplex);
  s = res.sol.bas;
  nfail += ! check ("statuskeys(1): numeric codes", s.prosta == sc.MSK_PRO_STA_PRIM_AND_DUAL_FEAS ...
                    && s.solsta == sc.MSK_SOL_STA_OPTIMAL && isequal (s.skc, [sc.MSK_SK_UPR; sc.MSK_SK_UPR]), "");

  printf ("param database\n");
  [r, res] = mosekopt ("param echo(0)", [], struct ("MSK_IPAR_NUM_THREADS", 3));
  nfail += ! check ("res.param holds all parameters (incl. the one set)", r == 0 && res.param.MSK_IPAR_NUM_THREADS == 3 ...
                    && isfield (res.param, "MSK_DPAR_INTPNT_CO_TOL_REL_GAP") && ischar (res.param.MSK_SPAR_PARAM_READ_FILE_NAME), "");

  printf ("QCQP: min x1 + x2 s.t. x1^2 + x2^2 <= 2   (opt -2 at (-1,-1))\n");
  qc.c = [1; 1]; qc.a = sparse (1, 2); qc.blc = -inf; qc.buc = 2;
  qc.qcsubk = [1; 1]; qc.qcsubi = [1; 2]; qc.qcsubj = [1; 2]; qc.qcval = [2; 2];
  [r, res] = mosekopt ("minimize echo(0)", qc);
  nfail += ! check ("quadratic constraint", r == 0 && norm (res.sol.itr.xx - [-1; -1]) < 1e-5, mat2str (res.sol.itr.xx', 4));

  printf ("barf: ACC with a semidefinite term, (t, X11 - 1/4) in Q2, tr X = 1, min t + X22   (opt 3/4)\n");
  bf.c = 1; bf.a = sparse (1, 1); bf.blc = 1; bf.buc = 1; bf.bardim = 2;
  bf.barc = struct ("subj", 1, "subk", 2, "subl", 2, "val", 1);
  bf.bara = struct ("subi", [1 1], "subj", [1 1], "subk", [1 2], "subl", [1 2], "val", [1 1]);
  bf.f = sparse (1, 1, 1, 2, 1); bf.g = [0; -0.25];
  bf.barf = struct ("subi", 2, "subj", 1, "subk", 1, "subl", 1, "val", 1);
  bf.accs = [sc.MSK_DOMAIN_QUADRATIC_CONE 2];
  [r, res] = mosekopt ("minimize echo(0)", bf);
  nfail += ! check ("barf objective", r == 0 && abs (res.sol.itr.pobjval - 0.75) < 1e-6, num2str (res.sol.itr.pobjval));

  printf ("read(): round trip through a file, then re-solve\n");
  lpn = lp; lpn.names = struct ("name", "lp1", "var", {{"x1", "x2"}}, "con", {{"c1", "c2"}});
  cn.c = [1 0 0 0 0]'; cn.a = sparse ([0 1 1 0 0; 0 1 0 -1 0; 0 0 1 0 -1]); cn.blc = [1; 2; 0]; cn.buc = [1; 2; 0];
  cn.cones.type = 0; cn.cones.sub = [1 4 5]; cn.cones.subptr = 1;
  cases = {lpn, "LP + names"; qc, "QCQP"; cn, "SOCP (cones)"; bf, "SDP + barf + ACC"};
  for k = 1:rows (cases)
    pk = cases{k, 1};
    [~, r0] = mosekopt ("minimize echo(0)", pk);
    f2 = [tempname() ".task"];
    mosekopt (sprintf ("min echo(0) write(%s)", f2), pk);
    [r, rr] = mosekopt (sprintf ("read(%s) echo(0)", f2));
    [~, r1] = mosekopt ("minimize echo(0)", rr.prob);
    unlink (f2);
    nfail += ! check (["read + re-solve: " cases{k, 2}], r == 0 && abs (r1.sol.itr.pobjval - r0.sol.itr.pobjval) < 1e-6, ...
                      sprintf ("%g vs %g", r1.sol.itr.pobjval, r0.sol.itr.pobjval));
  endfor
  f2 = [tempname() ".task"];
  mosekopt (sprintf ("min echo(0) write(%s)", f2), lpn);
  [~, rr] = mosekopt (sprintf ("read(%s) echo(0)", f2));
  unlink (f2);
  nfail += ! check ("read: data and names recovered", isequal (full (rr.prob.a), full (lp.a)) && isequal (rr.prob.c, lp.c) ...
                    && isequal (rr.prob.names.var(:), {"x1"; "x2"}) && isequal (rr.prob.names.con(:), {"c1"; "c2"}), "");

  printf ("log(), anapro, nokeepenv\n");
  f3 = [tempname() ".log"];
  [r, res] = mosekopt (sprintf ("minimize echo(0) anapro log(%s)", f3), lp);
  txt = fileread (f3); unlink (f3);
  nfail += ! check ("log(file) gets the solver log and the problem analysis", r == 0 && ! isempty (strfind (txt, "Optimizer")) ...
                    && ! isempty (regexpi (txt, "analy")), "");
  [r, res] = mosekopt ("minimize echo(0) nokeepenv", lp);
  [r2, res2] = mosekopt ("minimize echo(0)", lp);
  nfail += ! check ("nokeepenv releases the environment; next call recreates it", r == 0 && r2 == 0 ...
                    && abs (res2.sol.itr.pobjval + 5) < 1e-6, "");

  printf ("primal feasibility repair\n");
  inf1.c = 1; inf1.a = sparse (1); inf1.blc = 1; inf1.buc = inf; inf1.blx = -inf; inf1.bux = 0;
  [r, res] = mosekopt ("primalrepair echo(0)", inf1);
  nfail += ! check ("primalrepair returns a repaired solution", r == 0 && isfield (res, "sol"), res.rcodestr);

  printf ("sensitivity analysis (values derived by hand; prices as returned by MOSEK's C/Python API)\n");
  ls = lp; ls.prisen.cons.subu = [1; 2]; ls.duasen.sub = [1; 2];
  [r, res] = mosekopt ("minimize echo(0)", ls, simplex);
  pc = res.prisen.cons; ds = res.duasen;
  nfail += ! check ("prisen: rhs linearity intervals b1 in [2,6], b2 in [4,12]", isequal (pc.lr_bu, [-2; -2]) ...
                    && norm (pc.rr_bu - [2; 6]) < 1e-9, "");
  nfail += ! check ("prisen: shadow prices match MOSEK's reference (0.5, 0.5)", norm ([pc.ls_bu; pc.rs_bu] - 0.5) < 1e-9, "");
  nfail += ! check ("duasen: c1 in [-2,-2/3], c2 in [-3,-1]; prices = x = (3,1)", norm (ds.lr_c - [-1; -1]) < 1e-9 ...
                    && norm (ds.rr_c - [1/3; 1]) < 1e-9 && norm (ds.ls_c - [3; 1]) < 1e-9 && norm (ds.rs_c - [3; 1]) < 1e-9, "");

  printf ("initial (warm-start) basic solution\n");
  [~, res] = mosekopt ("minimize echo(0)", lp, simplex);
  ws = lp; ws.sol.bas = res.sol.bas;
  [r, res] = mosekopt ("minimize echo(0) info", ws, struct ("MSK_IPAR_OPTIMIZER", "MSK_OPTIMIZER_PRIMAL_SIMPLEX"));
  nfail += ! check ("optimal start: zero simplex iterations", r == 0 ...
                    && res.info.MSK_IINF_SIM_PRIMAL_ITER + res.info.MSK_IINF_SIM_DUAL_ITER == 0, "");

  printf ("callbacks\n");
  cb_iter ("reset"); cb_log ("reset");
  cb = struct ("iter", @cb_iter, "iterhandle", 7, "log", @cb_log, "loghandle", []);
  [r, res] = mosekopt ("minimize echo(0)", cn, [], cb);
  [ncalls, handle_ok] = cb_iter ("get");
  nfail += ! check ("iter callback is called, gets its handle and the info struct", r == 0 && ncalls > 0 && handle_ok, ...
                    sprintf ("%d calls", ncalls));
  nfail += ! check ("log callback receives the solver log", ! isempty (strfind (cb_log ("get"), "Optimizer")), "");
  [r, res] = mosekopt ("minimize echo(0)", cn, [], struct ("iter", @(h, w, i) 1));
  nfail += ! check ("iter callback returning 1 stops the solver", r == sc.MSK_RES_TRM_USER_CALLBACK, res.rcodestr);

  printf ("helper functions\n");
  res = msklpopt (lp.c, lp.a, lp.blc, lp.buc, lp.blx, [], [], "minimize echo(0)");
  nfail += ! check ("msklpopt", norm (res.sol.itr.xx - [3; 1]) < 1e-6, "");
  res = mskqpopt (eye (2), [-1; -1], [1 1], [], 1, [], [], [], "minimize echo(0)");
  nfail += ! check ("mskqpopt", norm (res.sol.itr.xx - [0.5; 0.5]) < 1e-5, "");
  o = mskoptimset ("Display", "off", "MaxIter", 50, "MSK_IPAR_NUM_THREADS", 1);
  nfail += ! check ("mskoptimset / mskoptimget", mskoptimget (o, "maxiter") == 50 && mskoptimget (o, "MSK_IPAR_NUM_THREADS") == 1 ...
                    && mskoptimget (o, "MaxNodes", 9) == 9, "");

  printf ("Optimization Toolbox compatible functions (mosek_optim_compat)\n");
  randn ("seed", 1); C = randn (8, 3); d = randn (8, 1);
  [x_ref, resnorm_ref] = lsqnonneg (C, d);   # Octave's own (exact, active-set) lsqnonneg, as reference
  mosek_optim_compat ();
  unwind_protect
    nfail += ! check ("optim_compat on the path", ! isempty (strfind (which ("linprog"), "optim_compat")), which ("linprog"));
    [x, fval, flag, out, lam] = linprog (lp.c, lp.a, lp.buc, [], [], lp.blx, [], o);
    kkt = lp.c + lp.a' * lam.ineqlin - lam.lower + lam.upper;
    nfail += ! check ("linprog: solution, exitflag, MATLAB-sign multipliers", norm (x - [3; 1]) < 1e-6 && abs (fval + 5) < 1e-6 ...
                      && flag == 1 && norm (kkt) < 1e-6 && all (lam.ineqlin >= -1e-9) && strcmp (out.algorithm, "MOSEK"), "");
    [x, fval, flag] = linprog (1, [], [], [], [], 1, 0, o);
    nfail += ! check ("linprog: infeasible -> exitflag -2", flag == -2, num2str (flag));
    [x, fval, flag] = linprog (-1, [], [], [], [], 0, [], o);
    nfail += ! check ("linprog: unbounded -> exitflag -3", flag == -3, num2str (flag));
    [x, fval, flag] = linprog (struct ("f", lp.c, "Aineq", lp.a, "bineq", lp.buc, "lb", lp.blx, "options", o));
    nfail += ! check ("linprog(problem)", norm (x - [3; 1]) < 1e-6 && flag == 1, "");
    [x, fval, flag] = quadprog (eye (2), [-1; -1], [1 1], 1, [], [], [], [], [], o);
    nfail += ! check ("quadprog", norm (x - [0.5; 0.5]) < 1e-5 && abs (fval + 0.75) < 1e-6 && flag == 1, "");
    [x, fval, flag] = intlinprog ([-1; -1], [1 2], [2 2], 3, [], [], [0; 0], [10; 10], o);
    nfail += ! check ("intlinprog", abs (fval + 1) < 1e-9 && flag == 1 && all (abs (x - round (x)) < 1e-9), "");
    [x, resnorm, residual, flag] = lsqlin (C, d, [], [], [], [], [], [], [], o);
    nfail += ! check ("lsqlin (unconstrained) = least squares C\\d", norm (x - C \ d) < 1e-6 && abs (resnorm - norm (C*x - d)^2) < 1e-9 ...
                      && flag == 1, "");
    [x, resnorm, residual, flag, out, lam] = lsqnonneg (C, d, [], o);
    nfail += ! check ("lsqnonneg matches Octave's exact lsqnonneg (objective to 1e-8, x to 1e-4)", ...
                      abs (resnorm - resnorm_ref) < 1e-8 * (1 + resnorm_ref) && norm (x - x_ref) < 1e-4 && all (x >= -1e-8), ...
                      sprintf ("|dx| = %.1e", norm (x - x_ref)));
  unwind_protect_cleanup
    mosek_optim_compat ("off");
  end_unwind_protect

  printf ("\n%d failure(s)\n", nfail);
end

function ok = check (name, cond, detail)
  if cond
    printf ("  PASS  %s\n", name);
  else
    printf ("  FAIL  %s  %s\n", name, detail);
  end
  ok = cond;
end

function [n, ok] = cb_iter (h, where, info)
  persistent count handle_seen
  if (isempty (count)), count = 0; handle_seen = true; endif
  if (ischar (h) && strcmp (h, "reset")), count = 0; handle_seen = true; n = 0; return; endif
  if (ischar (h) && strcmp (h, "get")), n = count; ok = handle_seen; return; endif
  count++;
  handle_seen = handle_seen && isequal (h, 7) && isstruct (info) && isfield (info, "MSK_DINF_OPTIMIZER_TIME");
  n = 0;   # keep going
end

function out = cb_log (h, str)
  persistent buf
  if (isempty (buf)), buf = ""; endif
  if (ischar (h) && strcmp (h, "reset")), buf = ""; out = ""; return; endif
  if (ischar (h) && strcmp (h, "get")), out = buf; return; endif
  buf = [buf str];
end
