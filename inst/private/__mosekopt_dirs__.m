## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## dirs = __mosekopt_dirs__ ()
## Candidate directories for the compiled __mosekopt__.mex of this Octave version, in order
## of preference: inside the package (next to mosekopt.m), then the user's cache.
function dirs = __mosekopt_dirs__ ()
  tag = [OCTAVE_VERSION "-" __octave_config_info__("canonical_host_type")];
  here = fileparts (fileparts (mfilename ("fullpath")));
  cache = getenv ("XDG_CACHE_HOME");
  if (isempty (cache) && ispc ())
    cache = getenv ("LOCALAPPDATA");
  endif
  if (isempty (cache))
    cache = fullfile (getenv ("HOME"), ".cache");
  endif
  dirs = {fullfile(here, "build", tag), fullfile(cache, "mosekopt-octave", tag)};
endfunction
