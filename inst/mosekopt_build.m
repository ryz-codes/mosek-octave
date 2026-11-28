## Copyright (c) 2026, Richard Y. Zhang
## SPDX-License-Identifier: BSD-2-Clause

## -*- texinfo -*-
## @deftypefn  {} {} mosekopt_build ()
## @deftypefnx {} {} mosekopt_build (@var{mosek})
## @deftypefnx {} {@var{mexfile} =} mosekopt_build (@dots{})
## Compile the MEX file behind @code{mosekopt} against the installed MOSEK.
##
## You normally do not need to call this: @code{mosekopt} runs it on its first call.
## Call it by hand to rebuild after upgrading MOSEK, or to use a MOSEK installation
## that is not found automatically.  @var{mosek} is either the MOSEK root
## (e.g.@: @file{/opt/mosek}) or its platform directory
## (e.g.@: @file{/opt/mosek/11.2/tools/platform/linux64x86}).
##
## Without @var{mosek}, MOSEK is looked for in this order: the environment variable
## @env{MOSEK_PLATFORM} (a platform directory), then @env{MOSEK_HOME}, @file{~/mosek} and
## @file{/opt/mosek} (each a MOSEK root; the newest version found is used).
##
## The MEX file is written to a directory specific to this Octave version: next to this
## file if that is writable, otherwise under @file{$XDG_CACHE_HOME/mosekopt-octave}
## (default @file{~/.cache/mosekopt-octave}).  Returns the path of the MEX file.
## @seealso{mosekopt}
## @end deftypefn

function mexfile = mosekopt_build (mosek)
  if (ispc ())
    error ("mosekopt_build: Windows is not supported yet");
  endif
  if (nargin < 1)
    mosek = "";
  endif
  plat = find_mosek_platform (mosek);
  incdir = fullfile (plat, "h");
  libdir = fullfile (plat, "bin");

  here = fileparts (mfilename ("fullpath"));
  srcfile = fullfile (here, "private", "mosekopt.c");
  dirs = __mosekopt_dirs__ ();
  outdir = "";
  for k = 1:numel (dirs)
    [~, ~] = mkdir (dirs{k});
    if (is_writable_dir (dirs{k}))
      outdir = dirs{k};
      break;
    endif
  endfor
  if (isempty (outdir))
    error ("mosekopt_build: no writable build directory (tried %s)", strjoin (dirs, ", "));
  endif

  printf ("mosekopt: compiling the MEX file against MOSEK in %s ...\n", plat);
  fflush (stdout);
  tmp = tempname (outdir, "build-");
  mkdir (tmp);
  unwind_protect
    write_symbcon (fullfile (incdir, "mosek.h"), fullfile (tmp, "symbcon.h"));
    tmpmex = fullfile (tmp, "__mosekopt__.mex");
    args = {"--mex", "-O2", ["-I" tmp], ["-I" incdir], srcfile, "-o", tmpmex, ...
            ["-L" libdir], "-lmosek64", ["-Wl,-rpath," libdir]};
    [out, status] = mkoctfile (args{:});
    if (status != 0 || ! exist (tmpmex, "file"))
      error ("mosekopt_build: compilation failed:\n%s", out);
    endif
    mexfile = fullfile (outdir, "__mosekopt__.mex");
    ## rename into place, so that a concurrent session never sees a half-written file
    [ok, msg] = rename (tmpmex, mexfile);
    if (ok != 0)
      error ("mosekopt_build: cannot write %s: %s", mexfile, msg);
    endif
  unwind_protect_cleanup
    confirm_recursive_rmdir (false, "local");
    if (exist (tmp, "dir"))
      rmdir (tmp, "s");
    endif
  end_unwind_protect
  printf ("mosekopt: built %s\n", mexfile);
  if (nargout == 0)
    clear mexfile
  endif
endfunction

function plat = find_mosek_platform (mosek)
  if (! isempty (mosek))
    plat = platform_in (mosek);
    if (isempty (plat))
      error ("mosekopt_build: no MOSEK installation (h/mosek.h) found in %s", mosek);
    endif
    return;
  endif
  env = getenv ("MOSEK_PLATFORM");
  if (! isempty (env))
    if (! exist (fullfile (env, "h", "mosek.h"), "file"))
      error ("mosekopt_build: MOSEK_PLATFORM=%s does not contain h/mosek.h", env);
    endif
    plat = env;
    return;
  endif
  roots = {getenv("MOSEK_HOME"), fullfile(getenv("HOME"), "mosek"), "/opt/mosek"};
  for k = 1:numel (roots)
    if (! isempty (roots{k}))
      plat = platform_in (roots{k});
      if (! isempty (plat))
        return;
      endif
    endif
  endfor
  error (["mosekopt_build: MOSEK not found.  Install it into ~/mosek, or call\n" ...
          "  mosekopt_build ('/path/to/mosek')\n" ...
          "with the MOSEK root or its tools/platform/<platform> directory.  MOSEK is at " ...
          "https://www.mosek.com/downloads/"]);
endfunction

## the newest platform directory under a MOSEK root, or the directory itself
function plat = platform_in (d)
  plat = "";
  if (exist (fullfile (d, "h", "mosek.h"), "file"))
    plat = d;
    return;
  endif
  cands = [glob(fullfile(d, "tools", "platform", "*")); ...
           glob(fullfile(d, "*", "tools", "platform", "*"))];
  cands = cands(cellfun (@(c) exist (fullfile (c, "h", "mosek.h"), "file") > 0, cands));
  if (isempty (cands))
    return;
  endif
  ## sort by the version directory (e.g. .../10.2/... before .../11.2/...)
  keys = zeros (numel (cands), 3);
  for k = 1:numel (cands)
    tok = regexp (cands{k}, '(\d+)\.(\d+)(?:\.(\d+))?[/\\]tools', "tokens", "once");
    if (! isempty (tok))
      v = str2double (tok);
      v(isnan (v)) = 0;
      keys(k, 1:numel (v)) = v;
    endif
  endfor
  [~, i] = sortrows (keys);
  plat = cands{i(end)};
endfunction

function tf = is_writable_dir (d)
  tf = false;
  if (! exist (d, "dir"))
    return;
  endif
  f = [tempname(d, "w-") ".tmp"];
  fid = fopen (f, "w");
  if (fid >= 0)
    fclose (fid);
    delete (f);
    tf = true;
  endif
endfunction

## symbcon.h: the table returned by mosekopt ('symbcon'), from the enum constants and
## numeric #defines in mosek.h (first occurrence of each name wins)
function write_symbcon (header, out)
  txt = fileread (header);
  [s1, t1] = regexp (txt, '^[ \t]+(MSK_[A-Z0-9_]+)[ \t]*=[ \t]*(-?[0-9]+),?[ \t]*$', ...
                     "start", "tokens", "lineanchors");
  [s2, t2] = regexp (txt, '^#define[ \t]+(MSK_[A-Z0-9_]+)[ \t]+(-?[0-9][0-9.eE+-]*)[ \t]*$', ...
                     "start", "tokens", "lineanchors");
  [~, order] = sort ([s1, s2]);
  toks = [t1, t2](order);
  seen = struct ();
  fid = fopen (out, "w");
  fprintf (fid, "/* Generated from mosek.h by mosekopt_build -- do not edit. */\n");
  fprintf (fid, "typedef struct { const char *name; double value; } symbcon_entry;\n");
  fprintf (fid, "static const symbcon_entry symbcon_table[] = {\n");
  for k = 1:numel (toks)
    name = toks{k}{1};
    if (! isfield (seen, name))
      seen.(name) = true;
      fprintf (fid, "  {\"%s\", %s},\n", name, toks{k}{2});
    endif
  endfor
  fprintf (fid, "  {0, 0}\n};\n");
  fclose (fid);
endfunction
