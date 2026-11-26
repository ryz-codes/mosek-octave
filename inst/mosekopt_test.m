% Copyright (C) 2026 Richard Y. Zhang
% 
% This file is part of mosekopt for GNU Octave.
% 
% This program is free software: you can redistribute it and/or modify it under the terms of
% the GNU General Public License as published by the Free Software Foundation, either version 3
% of the License, or (at your option) any later version, with the additional permission to link
% with MOSEK given in LICENSE-EXCEPTION.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
% without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
% See the GNU General Public License for more details. You should have received a copy of the
% GNU General Public License along with this program (COPYING). If not, see
% <https://www.gnu.org/licenses/>.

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
