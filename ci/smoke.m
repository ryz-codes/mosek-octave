% Smoke test that needs no MOSEK license: build on first call, load, symbcon, write/read round
% trip, and the full solve path up to the license check. Exits nonzero on failure.
addpath (fullfile (fileparts (mfilename ("fullpath")), "..", "inst"));
fails = 0;
function ok = check (cond, what)
  if (cond), printf ("  PASS  %s\n", what); else, printf ("  FAIL  %s\n", what); endif
  ok = cond;
endfunction
[r, res] = mosekopt ("version symbcon");
fails += ! check (r == 0 && res.version.major >= 10, sprintf ("version %d.%d.%d", ...
                  res.version.major, res.version.minor, res.version.revision));
fails += ! check (numfields (res.symbcon) > 1000 && res.symbcon.MSK_INFINITY == 1e30, ...
                  sprintf ("symbcon has %d entries", numfields (res.symbcon)));
prob.c = [-1; -2];  prob.a = sparse ([1 1; 1 3]);
prob.blc = [-inf; -inf];  prob.buc = [4; 6];  prob.blx = [0; 0];  prob.bux = [inf; inf];
f = [tempname() ".ptf"];
r = mosekopt (sprintf ("write(%s) echo(0)", f), prob);
fails += ! check (r == 0 && exist (f, "file"), "write(.ptf)");
[r, res] = mosekopt (sprintf ("read(%s) echo(0)", f));
fails += ! check (r == 0 && isequal (full (res.prob.a), full (prob.a)) && isequal (res.prob.c, prob.c), ...
                  "read(.ptf) round trip");
delete (f);
[r, res] = mosekopt ("minimize echo(0)", prob);
licensed = r == 0;
fails += ! check (licensed || (r >= 1000 && r <= 1030), sprintf ("solve path reached (rcode %d %s)", r, res.rcodestr));
if (licensed)
  fails += ! check (norm (res.sol.itr.xx - [3; 1]) < 1e-6, "solution");
endif
printf ("%d failure(s)\n", fails);
exit (double (fails > 0));
