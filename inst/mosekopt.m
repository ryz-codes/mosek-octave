## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {[@var{rcode}, @var{res}] =} mosekopt (@var{cmd})
## @deftypefnx {} {[@var{rcode}, @var{res}] =} mosekopt (@var{cmd}, @var{prob})
## @deftypefnx {} {[@var{rcode}, @var{res}] =} mosekopt (@var{cmd}, @var{prob}, @var{param}, @var{callback}, @var{optserver})
## Solve an optimization problem with MOSEK, as MOSEK's MATLAB function @code{mosekopt}.
##
## @var{cmd} is a string of commands, e.g.@: @code{"minimize echo(0)"}, @code{"maximize"},
## @code{"symbcon"}, @code{"write(prob.ptf)"} or @code{"read(prob.mps)"}.  @var{prob} holds the
## problem (@code{c}, @code{a}, @code{blc}, @code{buc}, @code{blx}, @code{bux}, and optionally
## quadratic, conic, semidefinite and integer data), @var{param} holds MOSEK parameters, and
## @var{res} returns the solutions in @code{res.sol.itr}, @code{res.sol.bas} and
## @code{res.sol.int}.  See the @code{mosekopt} reference in MOSEK's
## @cite{Optimization Toolbox for MATLAB} manual, and the package README for what is supported.
##
## On the first call, @code{mosekopt} compiles its MEX file against the installed MOSEK
## (a few seconds; see @code{mosekopt_build}).
##
## @example
## prob.c = [-1; -2];  prob.a = sparse ([1 1; 1 3]);
## prob.blc = [-inf; -inf];  prob.buc = [4; 6];
## prob.blx = [0; 0];  prob.bux = [inf; inf];
## [r, res] = mosekopt ("minimize echo(0)", prob);
## res.sol.itr.xx      # => [3; 1]
## @end example
## @seealso{mosekopt_build, msklpopt, mskqpopt, mskoptimset, mosek_optim_compat}
## @end deftypefn

function varargout = mosekopt (varargin)
  persistent ready = false;
  if (! ready)
    load_mex (false);
    ready = true;
  endif
  try
    [varargout{1:max (nargout, 1)}] = __mosekopt__ (varargin{:});
  catch err
    ## the MEX cannot load, e.g. because MOSEK moved or was upgraded: rebuild once
    if (! is_load_error (err))
      rethrow (err);
    endif
    load_mex (true);
    [varargout{1:max (nargout, 1)}] = __mosekopt__ (varargin{:});
  end_try_catch
endfunction

function load_mex (force)
  if (! force && exist ("__mosekopt__") == 3)
    __mosekopt_winpath__ (fileparts (which ("__mosekopt__")));
    return;   # already on the path
  endif
  src = fullfile (fileparts (mfilename ("fullpath")), "private", "mosekopt.c");
  if (! force)
    t_src = stat (src).mtime;
    dirs = __mosekopt_dirs__ ();
    for k = 1:numel (dirs)
      f = fullfile (dirs{k}, "__mosekopt__.mex");
      [st, e] = stat (f);
      if (e == 0 && st.mtime >= t_src)
        __mosekopt_winpath__ (dirs{k});
        addpath (dirs{k});
        return;
      endif
    endfor
  endif
  clear __mosekopt__
  mexfile = mosekopt_build ();
  addpath (fileparts (mexfile));
  rehash ();
endfunction

function tf = is_load_error (err)
  tf = any (regexp (err.message, ...
                    '(failed to load|cannot open shared object|image not found|Library not loaded|module could not be found)', ...
                    "once"));
  tf = tf || (strcmp (err.identifier, "Octave:undefined-function")
              && ! isempty (strfind (err.message, "__mosekopt__")));
endfunction
