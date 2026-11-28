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
## @env{MOSEK_PLATFORM} (a platform directory), then @env{MOSEK_HOME}, @file{~/mosek},
## @file{/opt/mosek} and, on Windows, @file{%USERPROFILE%\mosek} and
## @file{C:\Program Files\Mosek} (each a MOSEK root; the newest version found is used).
##
## The MEX file is written to a directory specific to this Octave version: next to this
## file if that is writable, otherwise under @file{$XDG_CACHE_HOME/mosekopt-octave}
## (default @file{~/.cache/mosekopt-octave}, or @file{%LOCALAPPDATA%\mosekopt-octave} on
## Windows).  Returns the path of the MEX file.
## @seealso{mosekopt}
## @end deftypefn

function mexfile = mosekopt_build (mosek)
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
  cleaned = {};
  unwind_protect
    write_symbcon (fullfile (incdir, "mosek.h"), fullfile (tmp, "symbcon.h"));
    tmpmex = fullfile (tmp, "__mosekopt__.mex");
    args = [{"--mex", "-O2", ["-I" tmp], ["-I" incdir], srcfile, "-o", tmpmex, ["-L" libdir]}, ...
            link_flags(libdir)];
    cleaned = clean_build_flags ();
    [out, status] = mkoctfile (args{:});
    if (status != 0 || ! exist (tmpmex, "file"))
      error ("mosekopt_build: compilation failed:\n%s", out);
    endif
    mexfile = fullfile (outdir, "__mosekopt__.mex");
    if (ispc ())
      ## no rpath on Windows: mosekopt puts this directory on PATH before loading the MEX
      fid = fopen (fullfile (tmp, "mosek_bin.txt"), "w");
      fprintf (fid, "%s\n", libdir);
      fclose (fid);
      [~, ~] = rename (fullfile (tmp, "mosek_bin.txt"), fullfile (outdir, "mosek_bin.txt"));
      __mosekopt_winpath__ (outdir);
      if (exist (mexfile, "file"))
        [~, ~] = unlink (mexfile);   # Windows cannot rename over an existing file
      endif
    endif
    ## rename into place, so that a concurrent session never sees a half-written file
    [ok, msg] = rename (tmpmex, mexfile);
    if (ok != 0)
      error (["mosekopt_build: cannot write %s: %s\n" ...
              "(If it is in use, restart Octave and run mosekopt_build again.)"], mexfile, msg);
    endif
  unwind_protect_cleanup
    cellfun (@unsetenv, cleaned);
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
  if (ispc ())
    roots = [roots, {fullfile(getenv("USERPROFILE"), "mosek"), ...
                     fullfile(getenv("ProgramFiles"), "Mosek")}];
  endif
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
  cands = subdirs (fullfile (d, "tools", "platform"));
  vers = subdirs (d);
  for k = 1:numel (vers)
    cands = [cands, subdirs(fullfile (vers{k}, "tools", "platform"))];
  endfor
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

function c = subdirs (d)
  c = {};
  if (! exist (d, "dir"))
    return;
  endif
  e = dir (d);
  e = e([e.isdir] & ! ismember ({e.name}, {".", ".."}));
  if (! isempty (e))
    c = cellfun (@(n) fullfile (d, n), {e.name}, "UniformOutput", false);
  endif
endfunction

## linker flags for libmosek in libdir
function f = link_flags (libdir)
  if (ispc ())
    ## MOSEK ships a MinGW import library libmosek64_<major>_<minor>.a next to the DLL
    a = dir (fullfile (libdir, "libmosek64_*.a"));
    if (isempty (a))
      d = dir (fullfile (libdir, "mosek64_*.dll"));
      if (isempty (d))
        error ("mosekopt_build: no libmosek64_*.a or mosek64_*.dll in %s", libdir);
      endif
      f = {fullfile(libdir, d(end).name)};   # MinGW can link a DLL directly
    else
      f = {["-l" regexprep(a(end).name, '^lib|\.a$', "")]};
    endif
  else
    f = {"-lmosek64", ["-Wl,-rpath," libdir]};
  endif
endfunction

## conda-forge's Octave stores some of mkoctfile's build flags with NUL bytes in them, which
## makes the compiler fail ("clang: error: no input files").  Pass NUL-free copies of those
## flags through the environment, which mkoctfile reads first.  Returns the variables set.
function cleaned = clean_build_flags ()
  vars = {"ALL_CFLAGS", "ALL_CXXFLAGS", "ALL_FFLAGS", "ALL_LDFLAGS", "BLAS_LIBS", "CC", ...
          "CFLAGS", "CPICFLAG", "CPPFLAGS", "CXX", "CXXFLAGS", "CXXLD", "CXXPICFLAG", ...
          "DL_LDFLAGS", "F77", "F77_INTEGER8_FLAG", "FFLAGS", "FPICFLAG", "INCFLAGS", ...
          "INCLUDEDIR", "LAPACK_LIBS", "LDFLAGS", "LD_STATIC_FLAG", "LIBDIR", "LIBOCTAVE", ...
          "LIBOCTINTERP", "OCTAVE_LINK_DEPS", "OCTAVE_LINK_OPTS", "OCTAVE_LIBS", ...
          "OCTINCLUDEDIR", "OCTLIBDIR", "OCT_LINK_DEPS", "OCT_LINK_OPTS", "RDYNAMIC_FLAG", ...
          "SPECIAL_MATH_LIB", "XTRA_CFLAGS", "XTRA_CXXFLAGS"};
  cleaned = {};
  for k = 1:numel (vars)
    if (! isempty (getenv (vars{k})))
      continue;   # set by the user: leave it alone
    endif
    try
      v = mkoctfile ("-p", vars{k});
    catch
      continue;
    end_try_catch
    if (any (v == char (0)))
      v = strtrim (regexprep (strrep (v, char (0), " "), '\s+', " "));
      setenv (vars{k}, v);
      cleaned{end+1} = vars{k};
    endif
  endfor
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
  [s1, t1] = regexp (txt, '^[ \t]+(MSK_[A-Z0-9_]+)[ \t]*=[ \t]*(-?[0-9]+),?[ \t\r]*$', ...
                     "start", "tokens", "lineanchors");
  [s2, t2] = regexp (txt, '^#define[ \t]+(MSK_[A-Z0-9_]+)[ \t]+(-?[0-9][0-9.eE+-]*)[ \t\r]*$', ...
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
