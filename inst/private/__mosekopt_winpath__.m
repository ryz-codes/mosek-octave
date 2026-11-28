## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## __mosekopt_winpath__ (builddir)
## Windows has no rpath: put the MOSEK bin directory recorded at build time (mosek_bin.txt in
## builddir) at the front of PATH, so that the MEX file finds the MOSEK DLLs when it loads.
function __mosekopt_winpath__ (builddir)
  if (! ispc ())
    return;
  endif
  f = fullfile (builddir, "mosek_bin.txt");
  if (! exist (f, "file"))
    return;
  endif
  bin = strtrim (fileread (f));
  p = getenv ("PATH");
  if (! any (strcmpi (strsplit (p, pathsep ()), bin)))
    setenv ("PATH", [bin pathsep() p]);
  endif
endfunction
