/*
 * Copyright (c) 2026, Richard Y. Zhang
 * SPDX-License-Identifier: BSD-2-Clause  (see COPYING)
 *
 * mosekopt.c -- MOSEK's MATLAB function `mosekopt` for GNU Octave, as a MEX file on the MOSEK C API.
 *
 *   [rcode, res] = mosekopt(cmd, prob, param, callback, optserver)
 *
 * Follows the "Optimization Toolbox for MATLAB" reference of MOSEK 11 (Sec. 15.2-15.3).
 *
 * cmd words: minimize, maximize (set sense and optimize); min, max (set sense only);
 *   echo(n), info, param, symbcon, version, statuskeys(n), write(file), read(file), log(file),
 *   anapro, primalrepair, nokeepenv, debug(n), lic (license code as the last argument).
 * prob: a, c, cfix, blc, buc, blx, bux, qosubi/qosubj/qoval, qcsubk/qcsubi/qcsubj/qcval,
 *   f, g, accs, barf, bardim, barc, bara, cones (deprecated; struct or cell), ints.sub,
 *   names, sol (initial guess: itr/bas/int), primalrepair (wlc,wuc,wlx,wux), prisen, duasen, param.
 * res: rcode, rcodestr, rmsg, sol.{itr,bas,int}, info, param, symbcon, version, prob (after read),
 *   prisen, duasen.
 * callback: log/loghandle (function(handle, str)), iter/iterhandle (r = function(handle, where, info)).
 * optserver: host (remote optimization on a MOSEK OptServer).
 *
 * Old-style cones (prob.cones) are converted to affine conic constraints; their duals are reported
 * in snx (= F' * doty), as MATLAB's mosekopt does.
 *
 * Built by mosekopt_build.m on the first call to mosekopt (see README.md).
 */
#define _GNU_SOURCE
#include <ctype.h>
#ifndef _WIN32
#include <dlfcn.h>
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mex.h"
#include "mosek.h"
#include "symbcon.h"

static MSKenv_t env = NULL;

static void cleanup(void) {
    if (env) { MSK_deleteenv(&env); env = NULL; }
}

/* MOSEK keeps worker threads alive after a solve. When Octave unloads this MEX file at exit (or on
 * `clear`), libmosek would be unmapped while those threads still run, crashing Octave. Pin libmosek
 * in memory (RTLD_NODELETE; GET_MODULE_HANDLE_EX_FLAG_PIN on Windows) so it is never unloaded. */
#ifdef _WIN32
/* declared here rather than via <windows.h>, whose macros (min, max, near, ...) leak into this file */
__declspec(dllimport) int __stdcall GetModuleHandleExA(unsigned long flags, const char *name, void **module);
#define MOSEKOPT_PIN_FLAGS 0x5UL /* GET_MODULE_HANDLE_EX_FLAG_PIN | GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS */
#endif
static void pin_mosek_library(void) {
#if defined(_WIN32)
    static int pinned = 0;
    void *h = NULL;
    if (pinned) return;
    pinned = GetModuleHandleExA(MOSEKOPT_PIN_FLAGS, (const char *)(void *)&MSK_makeenv, &h) != 0;
#elif defined(RTLD_NODELETE)
    static int pinned = 0;
    Dl_info info;
    if (pinned) return;
    if (dladdr((void *)&MSK_makeenv, &info) && info.dli_fname) {
        void *h = dlopen(info.dli_fname, RTLD_NOW | RTLD_NODELETE | RTLD_NOLOAD);
        if (!h) h = dlopen(info.dli_fname, RTLD_NOW | RTLD_NODELETE);
        pinned = h != NULL;
    }
#endif
}

/* ======================================================================================
 * Small helpers
 * ====================================================================================== */
static const mxArray *field(const mxArray *s, const char *name) {
    if (!s || !mxIsStruct(s)) return NULL;
    const mxArray *f = mxGetField(s, 0, name);
    return (f && !mxIsEmpty(f)) ? f : NULL;
}

static mwSize numel(const mxArray *a) { return a ? mxGetNumberOfElements(a) : 0; }

/* Copy a numeric (full or sparse) array to a freshly allocated double vector. */
static double *dvec(const mxArray *a, mwSize *n) {
    *n = numel(a);
    if (!a || *n == 0) return NULL;
    double *out = mxCalloc(*n, sizeof(double));
    if (mxIsSparse(a)) {
        mwIndex *ir = mxGetIr(a), *jc = mxGetJc(a);
        double *pr = mxGetPr(a);
        mwSize m = mxGetM(a), ncol = mxGetN(a);
        for (mwSize j = 0; j < ncol; j++)
            for (mwIndex k = jc[j]; k < jc[j + 1]; k++) out[j * m + ir[k]] = pr[k];
    } else if (mxIsDouble(a)) {
        memcpy(out, mxGetPr(a), *n * sizeof(double));
    } else if (mxIsLogical(a) || mxIsNumeric(a)) {
        mxArray *d = NULL, *in[1] = {(mxArray *)a};
        mexCallMATLAB(1, &d, 1, in, "double");
        memcpy(out, mxGetPr(d), *n * sizeof(double));
        mxDestroyArray(d);
    } else {
        mexErrMsgTxt("mosekopt: expected a numeric array.");
    }
    return out;
}

/* 1-based double vector -> 0-based int32 vector */
static MSKint32t *ivec0(const double *v, mwSize n) {
    MSKint32t *o = mxMalloc((n + 1) * sizeof(MSKint32t));
    for (mwSize k = 0; k < n; k++) o[k] = (MSKint32t)v[k] - 1;
    return o;
}

static char *mstr(const mxArray *a) { return (a && mxIsChar(a)) ? mxArrayToString(a) : NULL; }

static void check(MSKrescodee r, const char *what) {
    if (r != MSK_RES_OK) {
        char sym[MSK_MAX_STR_LEN], desc[MSK_MAX_STR_LEN];
        MSK_getcodedesc(r, sym, desc);
        mexErrMsgIdAndTxt("mosekopt:mosek", "mosekopt: %s failed: %s (%s)", what, sym, desc);
    }
}

static mxArray *colvec(const double *x, mwSize n) {
    mxArray *a = mxCreateDoubleMatrix(n, 1, mxREAL);
    if (n) memcpy(mxGetPr(a), x, n * sizeof(double));
    return a;
}

static mxArray *colvec_i32(const MSKint32t *x, mwSize n, double off) {
    mxArray *a = mxCreateDoubleMatrix(n, 1, mxREAL);
    for (mwSize k = 0; k < n; k++) mxGetPr(a)[k] = x[k] + off;
    return a;
}

static void setf(mxArray *s, const char *name, mxArray *v) {
    if (mxGetFieldNumber(s, name) < 0) mxAddField(s, name);
    mxSetField(s, 0, name, v);
}

static mxArray *newstruct(void) { return mxCreateStructMatrix(1, 1, 0, NULL); }

static MSKboundkeye bk(double lo, double up) {
    int fl = isfinite(lo), fu = isfinite(up);
    if (fl && fu) return lo == up ? MSK_BK_FX : MSK_BK_RA;
    if (fl) return MSK_BK_LO;
    if (fu) return MSK_BK_UP;
    return MSK_BK_FR;
}

static const char *strip(const char *s, const char *prefix) {
    size_t n = strlen(prefix);
    return strncmp(s, prefix, n) == 0 ? s + n : s;
}

/* Octave sparse(i, j, v, m, n) from 1-based double triplets */
static mxArray *make_sparse(const double *i, const double *j, const double *v, mwSize nnz, mwSize m, mwSize n) {
    mxArray *in[5], *out = NULL;
    in[0] = colvec(i, nnz); in[1] = colvec(j, nnz); in[2] = colvec(v, nnz);
    in[3] = mxCreateDoubleScalar((double)m); in[4] = mxCreateDoubleScalar((double)n);
    mexCallMATLAB(1, &out, 5, in, "sparse");
    for (int k = 0; k < 5; k++) mxDestroyArray(in[k]);
    return out;
}

/* ======================================================================================
 * Command parsing
 * ====================================================================================== */
static int has_word(const char *cmd, const char *w) {
    size_t n = strlen(w);
    for (const char *p = cmd; (p = strstr(p, w)); p += n) {
        int left = (p == cmd) || isspace((unsigned char)p[-1]);
        int right = p[n] == '\0' || isspace((unsigned char)p[n]) || p[n] == '(';
        if (left && right) return 1;
    }
    return 0;
}

static int arg_of(const char *cmd, const char *w, char *out, size_t cap) {
    size_t n = strlen(w);
    for (const char *p = cmd; (p = strstr(p, w)); p += n) {
        if ((p != cmd && !isspace((unsigned char)p[-1])) || p[n] != '(') continue;
        const char *b = p + n + 1, *e = strchr(b, ')');
        if (!e) return 0;
        size_t len = (size_t)(e - b) < cap - 1 ? (size_t)(e - b) : cap - 1;
        memcpy(out, b, len); out[len] = '\0';
        return 1;
    }
    return 0;
}

/* ======================================================================================
 * Callbacks
 * ====================================================================================== */
typedef struct { const mxArray *func, *handle; } logcb;
typedef struct { const mxArray *func, *handle; MSKtask_t task; } itercb;

static void MSKAPI printstr(void *h, const char *str) {
    (void)h;
    mexPrintf("%s", str);
    mexEvalString("fflush(stdout);");
}

static void MSKAPI user_log(void *h, const char *str) {
    logcb *cb = h;
    mxArray *in[3] = {(mxArray *)cb->func, cb->handle ? (mxArray *)cb->handle : mxCreateDoubleMatrix(0, 0, mxREAL),
                      mxCreateString(str)};
    mexSetTrapFlag(1);
    mexCallMATLAB(0, NULL, 3, in, "feval");
    mexSetTrapFlag(0);
    if (!cb->handle) mxDestroyArray(in[1]);
    mxDestroyArray(in[2]);
}

static MSKint32t MSKAPI user_iter(MSKtask_t task, MSKuserhandle_t h, MSKcallbackcodee where,
                                  const MSKrealt *dinf, const MSKint32t *iinf, const MSKint64t *liinf) {
    itercb *cb = h;
    char name[MSK_MAX_STR_LEN];
    mxArray *info = newstruct();
    if (dinf) for (int i = MSK_DINF_BEGIN; i < MSK_DINF_END; i++) {
        MSK_getinfname(task, MSK_INF_DOU_TYPE, i, name); setf(info, name, mxCreateDoubleScalar(dinf[i]));
    }
    if (iinf) for (int i = MSK_IINF_BEGIN; i < MSK_IINF_END; i++) {
        MSK_getinfname(task, MSK_INF_INT_TYPE, i, name); setf(info, name, mxCreateDoubleScalar(iinf[i]));
    }
    if (liinf) for (int i = MSK_LIINF_BEGIN; i < MSK_LIINF_END; i++) {
        MSK_getinfname(task, MSK_INF_LINT_TYPE, i, name); setf(info, name, mxCreateDoubleScalar((double)liinf[i]));
    }
    mxArray *in[4] = {(mxArray *)cb->func, cb->handle ? (mxArray *)cb->handle : mxCreateDoubleMatrix(0, 0, mxREAL),
                      mxCreateDoubleScalar((double)where), info}, *out = NULL;
    MSKint32t stop = 0;
    mexSetTrapFlag(1);
    if (mexCallMATLAB(1, &out, 4, in, "feval") != 0) stop = 1;  /* error in user callback: stop */
    mexSetTrapFlag(0);
    if (out) { if (!mxIsEmpty(out)) stop = mxGetScalar(out) != 0; mxDestroyArray(out); }
    if (!cb->handle) mxDestroyArray(in[1]);
    mxDestroyArray(in[2]); mxDestroyArray(info);
    return stop;
}

/* ======================================================================================
 * Loading a problem
 * ====================================================================================== */
typedef struct { MSKint64t n; MSKint32t *var; } conemap;  /* AFE k of old-style cones <- variable var[k] */

static int conetype(const mxArray *t, mwIndex i) {
    if (mxIsChar(t)) {
        char *s = mxArrayToString(t);
        const char *u = strip(s, "MSK_CT_");
        int r = !strcmp(u, "QUAD") ? MSK_CT_QUAD : !strcmp(u, "RQUAD") ? MSK_CT_RQUAD
              : !strcmp(u, "PEXP") ? MSK_CT_PEXP : !strcmp(u, "DEXP") ? MSK_CT_DEXP
              : !strcmp(u, "PPOW") ? MSK_CT_PPOW : !strcmp(u, "DPOW") ? MSK_CT_DPOW
              : !strcmp(u, "ZERO") ? MSK_CT_ZERO : -1;
        mxFree(s);
        if (r < 0) mexErrMsgTxt("mosekopt: unknown cone type string.");
        return r;
    }
    if (mxIsCell(t)) return conetype(mxGetCell(t, i), 0);
    return (int)mxGetPr(t)[i];
}

static MSKint64t append_cone_domain(MSKtask_t task, int type, MSKint64t n, double par) {
    MSKint64t dom;
    double alpha[2] = {par, 1.0 - par};
    switch (type) {
    case MSK_CT_QUAD:  check(MSK_appendquadraticconedomain(task, n, &dom), "quadratic cone"); break;
    case MSK_CT_RQUAD: check(MSK_appendrquadraticconedomain(task, n, &dom), "rotated quadratic cone"); break;
    case MSK_CT_PEXP:  check(MSK_appendprimalexpconedomain(task, &dom), "exponential cone"); break;
    case MSK_CT_DEXP:  check(MSK_appenddualexpconedomain(task, &dom), "dual exponential cone"); break;
    case MSK_CT_PPOW:  check(MSK_appendprimalpowerconedomain(task, n, 2, alpha, &dom), "power cone"); break;
    case MSK_CT_DPOW:  check(MSK_appenddualpowerconedomain(task, n, 2, alpha, &dom), "dual power cone"); break;
    case MSK_CT_ZERO:  check(MSK_appendrzerodomain(task, n, &dom), "zero cone"); break;
    default: mexErrMsgTxt("mosekopt: unsupported cone type.");
    }
    return dom;
}

static void add_cone(MSKtask_t task, conemap *cm, int type, const double *sub, MSKint64t n, double par) {
    MSKint64t first;
    check(MSK_getnumafe(task, &first), "getnumafe");
    check(MSK_appendafes(task, n), "appendafes");
    MSKint64t *afe = mxMalloc(n * sizeof(MSKint64t));
    MSKint32t *var = mxMalloc(n * sizeof(MSKint32t));
    double *one = mxMalloc(n * sizeof(double));
    cm->var = mxRealloc(cm->var, (cm->n + n) * sizeof(MSKint32t));
    for (MSKint64t k = 0; k < n; k++) {
        afe[k] = first + k; var[k] = (MSKint32t)sub[k] - 1; one[k] = 1.0;
        cm->var[cm->n + k] = var[k];
    }
    cm->n += n;
    check(MSK_putafefentrylist(task, n, afe, var, one), "putafefentrylist");
    check(MSK_appendacc(task, append_cone_domain(task, type, n, par), n, afe, NULL), "appendacc");
    mxFree(afe); mxFree(var); mxFree(one);
}

static void load_cones(MSKtask_t task, const mxArray *cones, conemap *cm) {
    if (!cones) return;
    if (mxIsCell(cones)) {
        for (mwIndex i = 0; i < numel(cones); i++) {
            const mxArray *c = mxGetCell(cones, i), *cp = field(c, "conepar");
            mwSize n;
            double *sub = dvec(field(c, "sub"), &n);
            add_cone(task, cm, conetype(field(c, "type"), 0), sub, n, cp ? mxGetScalar(cp) : 0.0);
            mxFree(sub);
        }
        return;
    }
    const mxArray *type = field(cones, "type");
    if (!type) return;
    mwSize ns, np, npar, nt = numel(type);
    double *sub = dvec(field(cones, "sub"), &ns), *ptr = dvec(field(cones, "subptr"), &np),
           *par = dvec(field(cones, "conepar"), &npar);
    if (!ptr) {
        add_cone(task, cm, conetype(type, 0), sub, ns, par ? par[0] : 0.0);
    } else {
        for (mwIndex i = 0; i < nt; i++) {
            mwIndex b = (mwIndex)ptr[i] - 1, e = (i + 1 < nt) ? (mwIndex)ptr[i + 1] - 1 : ns;
            add_cone(task, cm, conetype(type, i), sub + b, e - b, par && i < npar ? par[i] : 0.0);
        }
    }
    mxFree(sub); mxFree(ptr); mxFree(par);
}

static MSKint64t append_domain(MSKtask_t task, int dt, MSKint64t n, const double *alpha, MSKint64t nleft) {
    MSKint64t dom;
    switch (dt) {
    case MSK_DOMAIN_R: check(MSK_appendrdomain(task, n, &dom), "rdomain"); break;
    case MSK_DOMAIN_RZERO: check(MSK_appendrzerodomain(task, n, &dom), "rzerodomain"); break;
    case MSK_DOMAIN_RPLUS: check(MSK_appendrplusdomain(task, n, &dom), "rplusdomain"); break;
    case MSK_DOMAIN_RMINUS: check(MSK_appendrminusdomain(task, n, &dom), "rminusdomain"); break;
    case MSK_DOMAIN_QUADRATIC_CONE: check(MSK_appendquadraticconedomain(task, n, &dom), "quadratic cone"); break;
    case MSK_DOMAIN_RQUADRATIC_CONE: check(MSK_appendrquadraticconedomain(task, n, &dom), "rquadratic cone"); break;
    case MSK_DOMAIN_PRIMAL_EXP_CONE: check(MSK_appendprimalexpconedomain(task, &dom), "exp cone"); break;
    case MSK_DOMAIN_DUAL_EXP_CONE: check(MSK_appenddualexpconedomain(task, &dom), "dual exp cone"); break;
    case MSK_DOMAIN_PRIMAL_GEO_MEAN_CONE: check(MSK_appendprimalgeomeanconedomain(task, n, &dom), "geo mean cone"); break;
    case MSK_DOMAIN_DUAL_GEO_MEAN_CONE: check(MSK_appenddualgeomeanconedomain(task, n, &dom), "dual geo mean cone"); break;
    case MSK_DOMAIN_SVEC_PSD_CONE: check(MSK_appendsvecpsdconedomain(task, n, &dom), "svec psd cone"); break;
    case MSK_DOMAIN_PRIMAL_POWER_CONE: check(MSK_appendprimalpowerconedomain(task, n, nleft, alpha, &dom), "power cone"); break;
    case MSK_DOMAIN_DUAL_POWER_CONE: check(MSK_appenddualpowerconedomain(task, n, nleft, alpha, &dom), "dual power cone"); break;
    default: mexErrMsgTxt("mosekopt: unsupported domain type in prob.accs.");
    }
    return dom;
}

/* prob.f, prob.g, prob.barf, prob.accs: ACCs use consecutive rows of F in order. */
static void load_accs(MSKtask_t task, const mxArray *prob, MSKint32t numvar) {
    const mxArray *F = field(prob, "f"), *accs = field(prob, "accs"), *barf = field(prob, "barf");
    mwSize ng;
    double *g = dvec(field(prob, "g"), &ng);
    MSKint64t m = F ? (MSKint64t)mxGetM(F) : (MSKint64t)ng, base;
    if (!accs && !F) { mxFree(g); return; }
    check(MSK_getnumafe(task, &base), "getnumafe");
    if (m > 0) check(MSK_appendafes(task, m), "appendafes");
    if (F) {
        if (!mxIsSparse(F)) mexErrMsgTxt("mosekopt: prob.f must be sparse.");
        if ((MSKint32t)mxGetN(F) > numvar) mexErrMsgTxt("mosekopt: prob.f has more columns than variables.");
        mwIndex *ir = mxGetIr(F), *jc = mxGetJc(F);
        mwSize nnz = jc[mxGetN(F)];
        MSKint64t *afe = mxMalloc((nnz + 1) * sizeof(MSKint64t));
        MSKint32t *var = mxMalloc((nnz + 1) * sizeof(MSKint32t));
        for (mwIndex j = 0, k = 0; j < mxGetN(F); j++)
            for (mwIndex p = jc[j]; p < jc[j + 1]; p++, k++) { afe[k] = base + ir[p]; var[k] = (MSKint32t)j; }
        if (nnz) check(MSK_putafefentrylist(task, nnz, afe, var, mxGetPr(F)), "putafefentrylist");
        mxFree(afe); mxFree(var);
    }
    for (mwIndex i = 0; i < ng; i++)
        if (g[i] != 0.0) check(MSK_putafeg(task, base + i, g[i]), "putafeg");
    mxFree(g);
    if (barf) {
        mwSize nt, t;
        double *i = dvec(field(barf, "subi"), &nt), *j = dvec(field(barf, "subj"), &t),
               *k = dvec(field(barf, "subk"), &t), *l = dvec(field(barf, "subl"), &t), *v = dvec(field(barf, "val"), &t);
        MSKint64t *I = mxMalloc((nt + 1) * sizeof(MSKint64t));
        for (mwSize p = 0; p < nt; p++) I[p] = base + (MSKint64t)i[p] - 1;
        MSKint32t *J = ivec0(j, nt), *K = ivec0(k, nt), *L = ivec0(l, nt);
        if (nt) check(MSK_putafebarfblocktriplet(task, nt, I, J, K, L, v), "putafebarfblocktriplet");
        mxFree(i); mxFree(j); mxFree(k); mxFree(l); mxFree(v); mxFree(I); mxFree(J); mxFree(K); mxFree(L);
    }
    if (!accs) return;
    mwSize na;
    double *a = dvec(accs, &na);
    MSKint64t next = base;
    for (mwIndex i = 0; i < na;) {
        int dt = (int)a[i++];
        MSKint64t n = (MSKint64t)a[i++], nleft = 0;
        const double *alpha = NULL;
        if (dt == MSK_DOMAIN_PRIMAL_POWER_CONE || dt == MSK_DOMAIN_DUAL_POWER_CONE) {
            nleft = (MSKint64t)a[i++]; alpha = a + i; i += nleft;
        }
        MSKint64t dom = append_domain(task, dt, n, alpha, nleft);
        MSKint64t *idx = mxMalloc((n + 1) * sizeof(MSKint64t));
        for (MSKint64t k = 0; k < n; k++) idx[k] = next + k;
        check(MSK_appendacc(task, dom, n, idx, NULL), "appendacc");
        mxFree(idx);
        next += n;
    }
    mxFree(a);
}

static void load_names(MSKtask_t task, const mxArray *names, MSKint32t numvar, MSKint32t numcon) {
    if (!names) return;
    char *s;
    if ((s = mstr(field(names, "name")))) { MSK_puttaskname(task, s); mxFree(s); }
    if ((s = mstr(field(names, "obj")))) { MSK_putobjname(task, s); mxFree(s); }
    const char *lists[] = {"var", "con", "acc", "barvar"};
    for (int L = 0; L < 4; L++) {
        const mxArray *c = field(names, lists[L]);
        if (!c || !mxIsCell(c)) continue;
        for (mwIndex i = 0; i < numel(c); i++) {
            if (!(s = mstr(mxGetCell(c, i)))) continue;
            if (L == 0 && (MSKint32t)i < numvar) MSK_putvarname(task, (MSKint32t)i, s);
            if (L == 1 && (MSKint32t)i < numcon) MSK_putconname(task, (MSKint32t)i, s);
            if (L == 2) MSK_putaccname(task, (MSKint64t)i, s);
            if (L == 3) MSK_putbarvarname(task, (MSKint32t)i, s);
            mxFree(s);
        }
    }
}

/* Status keys given as a char matrix / cell of strings, or numeric codes. */
static MSKstakeye *stakeys(MSKtask_t task, const mxArray *a, mwSize n) {
    if (!a) return NULL;
    MSKstakeye *sk = mxCalloc(n + 1, sizeof(MSKstakeye));
    if (mxIsNumeric(a)) {
        for (mwSize i = 0; i < n && i < numel(a); i++) sk[i] = (MSKstakeye)mxGetPr(a)[i];
    } else if (mxIsCell(a)) {
        for (mwSize i = 0; i < n && i < numel(a); i++) {
            char *s = mstr(mxGetCell(a, i));
            if (s) { MSK_strtosk(task, s, &sk[i]); mxFree(s); }
        }
    } else if (mxIsChar(a)) {
        mwSize rows = mxGetM(a), cols = mxGetN(a);
        mxChar *c = mxGetChars(a);
        char buf[16];
        for (mwSize i = 0; i < n && i < rows; i++) {
            mwSize k = 0;
            for (mwSize j = 0; j < cols && k < sizeof buf - 1; j++)
                if (!isspace((int)c[i + j * rows])) buf[k++] = (char)c[i + j * rows];
            buf[k] = '\0';
            MSK_strtosk(task, buf, &sk[i]);
        }
    }
    return sk;
}

static void load_initial(MSKtask_t task, const mxArray *sol, MSKint32t numvar, MSKint32t numcon) {
    if (!sol) return;
    const char *names[] = {"itr", "bas", "int"};
    MSKsoltypee types[] = {MSK_SOL_ITR, MSK_SOL_BAS, MSK_SOL_ITG};
    for (int t = 0; t < 3; t++) {
        const mxArray *s = field(sol, names[t]);
        if (!s) continue;
        mwSize n;
        double *v;
#define PUTV(fname, len, fn) if ((v = dvec(field(s, fname), &n)) && n == (mwSize)(len)) fn(task, types[t], v); mxFree(v);
        PUTV("xx", numvar, MSK_putxx);
        PUTV("xc", numcon, MSK_putxc);
        if (types[t] != MSK_SOL_ITG) {
            PUTV("y", numcon, MSK_puty); PUTV("slc", numcon, MSK_putslc); PUTV("suc", numcon, MSK_putsuc);
            PUTV("slx", numvar, MSK_putslx); PUTV("sux", numvar, MSK_putsux);
        }
#undef PUTV
        MSKstakeye *sk;
        if ((sk = stakeys(task, field(s, "skc"), numcon))) { MSK_putskc(task, types[t], sk); mxFree(sk); }
        if ((sk = stakeys(task, field(s, "skx"), numvar))) { MSK_putskx(task, types[t], sk); mxFree(sk); }
    }
}

static void load_params(MSKtask_t task, const mxArray *p) {
    if (!p || !mxIsStruct(p)) return;
    for (int i = 0; i < mxGetNumberOfFields(p); i++) {
        const char *name = mxGetFieldNameByNumber(p, i);
        const mxArray *v = mxGetFieldByNumber(p, 0, i);
        if (!v || mxIsEmpty(v) || strncmp(name, "MSK_", 4) != 0) continue;
        MSKrescodee r;
        if (mxIsChar(v)) {
            char *s = mxArrayToString(v);
            r = MSK_putparam(task, name, s);
            mxFree(s);
        } else if (strstr(name, "_IPAR_")) {
            r = MSK_putnaintparam(task, name, (MSKint32t)mxGetScalar(v));
        } else if (strstr(name, "_DPAR_")) {
            r = MSK_putnadouparam(task, name, mxGetScalar(v));
        } else {
            continue;
        }
        if (r != MSK_RES_OK) mexWarnMsgIdAndTxt("mosekopt:param", "mosekopt: ignoring parameter %s", name);
    }
}

static void load_problem(MSKtask_t task, const mxArray *prob, conemap *cm, MSKint32t *pnumvar, MSKint32t *pnumcon) {
    /* sizes: from a (may be an empty m-by-0 or 0-by-n matrix), c, and the bound vectors */
    const mxArray *A = mxGetField(prob, 0, "a");
    mwSize nc;
    double *c = dvec(field(prob, "c"), &nc);
    MSKint32t numvar = (MSKint32t)(A ? mxGetN(A) : 0), numcon = (MSKint32t)(A ? mxGetM(A) : 0);
    if (nc > (mwSize)numvar) numvar = (MSKint32t)nc;
    if (numel(field(prob, "blx")) > (mwSize)numvar) numvar = (MSKint32t)numel(field(prob, "blx"));
    if (numel(field(prob, "bux")) > (mwSize)numvar) numvar = (MSKint32t)numel(field(prob, "bux"));
    if (numel(field(prob, "blc")) > (mwSize)numcon) numcon = (MSKint32t)numel(field(prob, "blc"));
    if (numel(field(prob, "buc")) > (mwSize)numcon) numcon = (MSKint32t)numel(field(prob, "buc"));
    if (A && mxIsEmpty(A)) A = NULL;
    check(MSK_appendvars(task, numvar), "appendvars");
    check(MSK_appendcons(task, numcon), "appendcons");

    for (MSKint32t j = 0; j < (MSKint32t)nc; j++)
        if (c[j] != 0.0) check(MSK_putcj(task, j, c[j]), "putcj");
    if (field(prob, "cfix")) check(MSK_putcfix(task, mxGetScalar(field(prob, "cfix"))), "putcfix");
    mxFree(c);

    if (A && numcon > 0) {
        mxArray *As = NULL;
        if (!mxIsSparse(A)) {
            mxArray *in[1] = {(mxArray *)A};
            mexCallMATLAB(1, &As, 1, in, "sparse");
            A = As;
        }
        mwIndex *ir = mxGetIr(A), *jc = mxGetJc(A);
        MSKint32t ncolA = (MSKint32t)mxGetN(A);
        mwSize nnz = jc[ncolA];
        MSKint32t *ptrb = mxMalloc((numvar + 1) * sizeof(MSKint32t)), *ptre = mxMalloc((numvar + 1) * sizeof(MSKint32t));
        MSKint32t *sub = mxMalloc((nnz + 1) * sizeof(MSKint32t));
        for (MSKint32t j = 0; j < numvar; j++) {
            ptrb[j] = j < ncolA ? (MSKint32t)jc[j] : (MSKint32t)nnz;
            ptre[j] = j < ncolA ? (MSKint32t)jc[j + 1] : (MSKint32t)nnz;
        }
        for (mwSize k = 0; k < nnz; k++) sub[k] = (MSKint32t)ir[k];
        if (numvar > 0) check(MSK_putacolslice(task, 0, numvar, ptrb, ptre, sub, mxGetPr(A)), "putacolslice");
        mxFree(ptrb); mxFree(ptre); mxFree(sub);
        if (As) mxDestroyArray(As);
    }

    mwSize n1, n2, n3, n4;
    double *blc = dvec(field(prob, "blc"), &n1), *buc = dvec(field(prob, "buc"), &n2);
    double *blx = dvec(field(prob, "blx"), &n3), *bux = dvec(field(prob, "bux"), &n4);
    for (MSKint32t i = 0; i < numcon; i++) {
        double lo = (blc && (mwSize)i < n1) ? blc[i] : -INFINITY, up = (buc && (mwSize)i < n2) ? buc[i] : INFINITY;
        check(MSK_putconbound(task, i, bk(lo, up), lo, up), "putconbound");
    }
    for (MSKint32t j = 0; j < numvar; j++) {
        double lo = (blx && (mwSize)j < n3) ? blx[j] : -INFINITY, up = (bux && (mwSize)j < n4) ? bux[j] : INFINITY;
        check(MSK_putvarbound(task, j, bk(lo, up), lo, up), "putvarbound");
    }
    mxFree(blc); mxFree(buc); mxFree(blx); mxFree(bux);

    /* quadratic objective and quadratic constraints (lower triangles, 1-based) */
    mwSize nq, t;
    double *qi = dvec(field(prob, "qosubi"), &nq);
    if (nq) {
        double *qj = dvec(field(prob, "qosubj"), &t), *qv = dvec(field(prob, "qoval"), &t);
        MSKint32t *ii = ivec0(qi, nq), *jj = ivec0(qj, nq);
        check(MSK_putqobj(task, (MSKint32t)nq, ii, jj, qv), "putqobj");
        mxFree(ii); mxFree(jj); mxFree(qj); mxFree(qv);
    }
    mxFree(qi);
    double *qk = dvec(field(prob, "qcsubk"), &nq);
    if (nq) {
        double *qi2 = dvec(field(prob, "qcsubi"), &t), *qj2 = dvec(field(prob, "qcsubj"), &t), *qv2 = dvec(field(prob, "qcval"), &t);
        MSKint32t *kk = ivec0(qk, nq), *ii = ivec0(qi2, nq), *jj = ivec0(qj2, nq);
        check(MSK_putqcon(task, (MSKint32t)nq, kk, ii, jj, qv2), "putqcon");
        mxFree(kk); mxFree(ii); mxFree(jj); mxFree(qi2); mxFree(qj2); mxFree(qv2);
    }
    mxFree(qk);

    /* semidefinite variables (must exist before barf) */
    mwSize nb;
    double *bardim = dvec(field(prob, "bardim"), &nb);
    if (nb) {
        MSKint32t *dims = mxMalloc(nb * sizeof(MSKint32t));
        for (mwSize k = 0; k < nb; k++) dims[k] = (MSKint32t)bardim[k];
        check(MSK_appendbarvars(task, (MSKint32t)nb, dims), "appendbarvars");
        mxFree(dims);
        const mxArray *bc = field(prob, "barc"), *ba = field(prob, "bara");
        if (bc) {
            mwSize m;
            double *j = dvec(field(bc, "subj"), &m), *k = dvec(field(bc, "subk"), &t), *l = dvec(field(bc, "subl"), &t),
                   *v = dvec(field(bc, "val"), &t);
            MSKint32t *J = ivec0(j, m), *K = ivec0(k, m), *L = ivec0(l, m);
            if (m) check(MSK_putbarcblocktriplet(task, m, J, K, L, v), "putbarcblocktriplet");
            mxFree(j); mxFree(k); mxFree(l); mxFree(v); mxFree(J); mxFree(K); mxFree(L);
        }
        if (ba) {
            mwSize m;
            double *i = dvec(field(ba, "subi"), &m), *j = dvec(field(ba, "subj"), &t), *k = dvec(field(ba, "subk"), &t),
                   *l = dvec(field(ba, "subl"), &t), *v = dvec(field(ba, "val"), &t);
            MSKint32t *I = ivec0(i, m), *J = ivec0(j, m), *K = ivec0(k, m), *L = ivec0(l, m);
            if (m) check(MSK_putbarablocktriplet(task, m, I, J, K, L, v), "putbarablocktriplet");
            mxFree(i); mxFree(j); mxFree(k); mxFree(l); mxFree(v); mxFree(I); mxFree(J); mxFree(K); mxFree(L);
        }
    }
    mxFree(bardim);

    /* conic constraints: old-style cones first (their AFEs come first), then f/g/accs */
    load_cones(task, field(prob, "cones"), cm);
    load_accs(task, prob, numvar);

    /* integers */
    const mxArray *ints = field(prob, "ints");
    mwSize ni;
    double *isub = dvec(field(ints, "sub"), &ni);
    if (!ni) { mxFree(isub); isub = dvec(field(ints, "subs"), &ni); }
    if (ni) {
        MSKint32t *s = ivec0(isub, ni);
        MSKvariabletypee *ty = mxMalloc(ni * sizeof(MSKvariabletypee));
        for (mwSize k = 0; k < ni; k++) ty[k] = MSK_VAR_TYPE_INT;
        check(MSK_putvartypelist(task, (MSKint32t)ni, s, ty), "putvartypelist");
        mxFree(s); mxFree(ty);
    }
    mxFree(isub);

    load_names(task, field(prob, "names"), numvar, numcon);
    load_initial(task, field(prob, "sol"), numvar, numcon);
    *pnumvar = numvar; *pnumcon = numcon;
}

/* ======================================================================================
 * Results
 * ====================================================================================== */
static mxArray *keys_out(MSKtask_t task, const MSKstakeye *sk, MSKint32t n, int numeric) {
    if (numeric) {
        mxArray *a = mxCreateDoubleMatrix(n, 1, mxREAL);
        for (MSKint32t i = 0; i < n; i++) mxGetPr(a)[i] = sk[i];
        return a;
    }
    /* char matrix, one status key per row, as MATLAB's mosekopt returns */
    char **rows = mxMalloc((n + 1) * sizeof(char *)), buf[MSK_MAX_STR_LEN];
    for (MSKint32t i = 0; i < n; i++) {
        MSK_sktostr(task, sk[i], buf);
        rows[i] = mxMalloc(strlen(buf) + 1); strcpy(rows[i], buf);
    }
    mxArray *a = n ? mxCreateCharMatrixFromStrings(n, (const char **)rows) : mxCreateString("");
    for (MSKint32t i = 0; i < n; i++) mxFree(rows[i]);
    mxFree(rows);
    return a;
}

static mxArray *solution(MSKtask_t task, MSKsoltypee st, MSKint32t numvar, MSKint32t numcon,
                         const conemap *cm, int numeric_keys) {
    MSKbooleant def = 0;
    MSK_solutiondef(task, st, &def);
    if (!def) return NULL;
    mxArray *s = newstruct();
    MSKprostae ps; MSKsolstae ss;
    char buf[MSK_MAX_STR_LEN];
    MSK_getprosta(task, st, &ps);
    MSK_getsolsta(task, st, &ss);
    if (numeric_keys) {
        setf(s, "prosta", mxCreateDoubleScalar(ps));
        setf(s, "solsta", mxCreateDoubleScalar(ss));
    } else {
        MSK_prostatostr(task, ps, buf); setf(s, "prosta", mxCreateString(strip(buf, "MSK_PRO_STA_")));
        MSK_solstatostr(task, ss, buf); setf(s, "solsta", mxCreateString(strip(buf, "MSK_SOL_STA_")));
    }
    MSKstakeye *sk = mxCalloc((numvar > numcon ? numvar : numcon) + 1, sizeof(MSKstakeye));
    MSK_getskc(task, st, sk); setf(s, "skc", keys_out(task, sk, numcon, numeric_keys));
    MSK_getskx(task, st, sk); setf(s, "skx", keys_out(task, sk, numvar, numeric_keys));
    mxFree(sk);

    double *x = mxCalloc((numvar > numcon ? numvar : numcon) + 1, sizeof(double));
    MSK_getxc(task, st, x); setf(s, "xc", colvec(x, numcon));
    MSK_getxx(task, st, x); setf(s, "xx", colvec(x, numvar));
    double pobj = 0, dobj = 0;
    MSK_getprimalobj(task, st, &pobj);

    MSKint32t numbar = 0;
    MSK_getnumbarvar(task, &numbar);
    MSKint64t bartot = 0, len;
    for (MSKint32t j = 0; j < numbar; j++) { MSK_getlenbarvarj(task, j, &len); bartot += len; }
    if (numbar > 0 && st != MSK_SOL_BAS) {
        mxArray *bx = mxCreateDoubleMatrix(bartot, 1, mxREAL);
        for (MSKint32t j = 0, off = 0; j < numbar; j++) {
            MSK_getlenbarvarj(task, j, &len); MSK_getbarxj(task, st, j, mxGetPr(bx) + off); off += len;
        }
        setf(s, "barx", bx);
    }

    if (st != MSK_SOL_ITG) {
        MSK_gety(task, st, x);   setf(s, "y", colvec(x, numcon));
        MSK_getslc(task, st, x); setf(s, "slc", colvec(x, numcon));
        MSK_getsuc(task, st, x); setf(s, "suc", colvec(x, numcon));
        MSK_getslx(task, st, x); setf(s, "slx", colvec(x, numvar));
        MSK_getsux(task, st, x); setf(s, "sux", colvec(x, numvar));
        if (st != MSK_SOL_BAS) {
            MSKint64t numacc = 0, accn = 0;
            MSK_getnumacc(task, &numacc);
            MSK_getaccntot(task, &accn);
            double *snx = mxCalloc(numvar + 1, sizeof(double));
            if (numacc > 0) {
                double *doty = mxCalloc(accn + 1, sizeof(double));
                MSK_getaccdotys(task, st, doty);
                setf(s, "doty", colvec(doty, accn));
                for (MSKint64t k = 0; k < cm->n && k < accn; k++) snx[cm->var[k]] += doty[k];
                mxFree(doty);
            }
            setf(s, "snx", colvec(snx, numvar));
            mxFree(snx);
            if (numbar > 0) {
                mxArray *bs = mxCreateDoubleMatrix(bartot, 1, mxREAL);
                for (MSKint32t j = 0, off = 0; j < numbar; j++) {
                    MSK_getlenbarvarj(task, j, &len); MSK_getbarsj(task, st, j, mxGetPr(bs) + off); off += len;
                }
                setf(s, "bars", bs);
            }
        }
        MSK_getdualobj(task, st, &dobj);
    }
    setf(s, "pobjval", mxCreateDoubleScalar(pobj));
    if (st != MSK_SOL_ITG) setf(s, "dobjval", mxCreateDoubleScalar(dobj));
    mxFree(x);
    return s;
}

static mxArray *info_struct(MSKtask_t task) {
    mxArray *s = newstruct();
    char name[MSK_MAX_STR_LEN];
    for (int i = MSK_DINF_BEGIN; i < MSK_DINF_END; i++) {
        double v; MSK_getinfname(task, MSK_INF_DOU_TYPE, i, name);
        MSK_getdouinf(task, (MSKdinfiteme)i, &v); setf(s, name, mxCreateDoubleScalar(v));
    }
    for (int i = MSK_IINF_BEGIN; i < MSK_IINF_END; i++) {
        MSKint32t v; MSK_getinfname(task, MSK_INF_INT_TYPE, i, name);
        MSK_getintinf(task, (MSKiinfiteme)i, &v); setf(s, name, mxCreateDoubleScalar(v));
    }
    for (int i = MSK_LIINF_BEGIN; i < MSK_LIINF_END; i++) {
        MSKint64t v; MSK_getinfname(task, MSK_INF_LINT_TYPE, i, name);
        MSK_getlintinf(task, (MSKliinfiteme)i, &v); setf(s, name, mxCreateDoubleScalar((double)v));
    }
    return s;
}

static mxArray *param_struct(MSKtask_t task) {
    mxArray *s = newstruct();
    char name[MSK_MAX_STR_LEN], val[MSK_MAX_STR_LEN];
    for (int i = MSK_DPAR_BEGIN; i < MSK_DPAR_END; i++) {
        double v; MSK_getparamname(task, MSK_PAR_DOU_TYPE, i, name);
        MSK_getdouparam(task, (MSKdparame)i, &v); setf(s, name, mxCreateDoubleScalar(v));
    }
    for (int i = MSK_IPAR_BEGIN; i < MSK_IPAR_END; i++) {
        MSKint32t v; MSK_getparamname(task, MSK_PAR_INT_TYPE, i, name);
        MSK_getintparam(task, (MSKiparame)i, &v); setf(s, name, mxCreateDoubleScalar(v));
    }
    for (int i = MSK_SPAR_BEGIN; i < MSK_SPAR_END; i++) {
        MSKint32t len = 0; MSK_getparamname(task, MSK_PAR_STR_TYPE, i, name);
        val[0] = '\0'; MSK_getstrparam(task, (MSKsparame)i, sizeof val, &len, val);
        setf(s, name, mxCreateString(val));
    }
    return s;
}

static mxArray *symbcon_struct(void) {
    mxArray *s = newstruct();
    for (const symbcon_entry *e = symbcon_table; e->name; e++) setf(s, e->name, mxCreateDoubleScalar(e->value));
    return s;
}

/* res.prob from a task (after read) */
static mxArray *task_to_prob(MSKtask_t task) {
    mxArray *p = newstruct();
    MSKint32t numvar, numcon, numbar;
    MSK_getnumvar(task, &numvar); MSK_getnumcon(task, &numcon); MSK_getnumbarvar(task, &numbar);

    MSKint64t nnz; MSK_getnumanz64(task, &nnz);
    MSKint32t *si = mxMalloc((nnz + 1) * sizeof(MSKint32t)), *sj = mxMalloc((nnz + 1) * sizeof(MSKint32t));
    double *sv = mxMalloc((nnz + 1) * sizeof(double)), *di = mxMalloc((nnz + 1) * sizeof(double)), *dj = mxMalloc((nnz + 1) * sizeof(double));
    if (numvar > 0) MSK_getacolslicetrip(task, 0, numvar, nnz, si, sj, sv);
    for (MSKint64t k = 0; k < nnz; k++) { di[k] = si[k] + 1; dj[k] = sj[k] + 1; }
    setf(p, "a", make_sparse(di, dj, sv, nnz, numcon, numvar));
    mxFree(si); mxFree(sj); mxFree(sv); mxFree(di); mxFree(dj);

    double *v = mxCalloc((numvar > numcon ? numvar : numcon) + 1, sizeof(double)), cfix = 0;
    MSK_getc(task, v); setf(p, "c", colvec(v, numvar));
    MSK_getcfix(task, &cfix); if (cfix != 0) setf(p, "cfix", mxCreateDoubleScalar(cfix));
    mxFree(v);

    for (int which = 0; which < 2; which++) {
        MSKint32t n = which ? numvar : numcon;
        MSKboundkeye *b = mxCalloc(n + 1, sizeof(MSKboundkeye));
        mxArray *lo = mxCreateDoubleMatrix(n, 1, mxREAL), *up = mxCreateDoubleMatrix(n, 1, mxREAL);
        if (n) {
            if (which) MSK_getvarboundslice(task, 0, n, b, mxGetPr(lo), mxGetPr(up));
            else MSK_getconboundslice(task, 0, n, b, mxGetPr(lo), mxGetPr(up));
        }
        for (MSKint32t i = 0; i < n; i++) {
            if (b[i] == MSK_BK_FR || b[i] == MSK_BK_UP) mxGetPr(lo)[i] = -INFINITY;
            if (b[i] == MSK_BK_FR || b[i] == MSK_BK_LO) mxGetPr(up)[i] = INFINITY;
        }
        setf(p, which ? "blx" : "blc", lo); setf(p, which ? "bux" : "buc", up);
        mxFree(b);
    }

    MSKint64t nq; MSK_getnumqobjnz64(task, &nq);
    if (nq > 0) {
        MSKint32t *qi = mxMalloc(nq * sizeof(MSKint32t)), *qj = mxMalloc(nq * sizeof(MSKint32t));
        double *qv = mxMalloc(nq * sizeof(double));
        MSK_getqobj64(task, nq, &nq, qi, qj, qv);
        setf(p, "qosubi", colvec_i32(qi, nq, 1)); setf(p, "qosubj", colvec_i32(qj, nq, 1)); setf(p, "qoval", colvec(qv, nq));
        mxFree(qi); mxFree(qj); mxFree(qv);
    }
    { /* quadratic constraints */
        MSKint64t tot = 0, nk;
        for (MSKint32t k = 0; k < numcon; k++) { MSK_getnumqconknz64(task, k, &nk); tot += nk; }
        if (tot > 0) {
            double *K = mxMalloc(tot * sizeof(double)), *I = mxMalloc(tot * sizeof(double)), *J = mxMalloc(tot * sizeof(double)),
                   *V = mxMalloc(tot * sizeof(double));
            MSKint32t *qi = mxMalloc(tot * sizeof(MSKint32t)), *qj = mxMalloc(tot * sizeof(MSKint32t)), got;
            MSKint64t off = 0;
            for (MSKint32t k = 0; k < numcon; k++) {
                MSK_getnumqconknz64(task, k, &nk);
                if (!nk) continue;
                MSK_getqconk(task, k, (MSKint32t)nk, &got, qi, qj, V + off);
                for (MSKint32t t = 0; t < got; t++) { K[off + t] = k + 1; I[off + t] = qi[t] + 1; J[off + t] = qj[t] + 1; }
                off += got;
            }
            setf(p, "qcsubk", colvec(K, off)); setf(p, "qcsubi", colvec(I, off));
            setf(p, "qcsubj", colvec(J, off)); setf(p, "qcval", colvec(V, off));
            mxFree(K); mxFree(I); mxFree(J); mxFree(V); mxFree(qi); mxFree(qj);
        }
    }
    { /* integers */
        MSKint32t *sub = mxMalloc((numvar + 1) * sizeof(MSKint32t)), nint = 0;
        MSKvariabletypee *ty = mxMalloc((numvar + 1) * sizeof(MSKvariabletypee));
        for (MSKint32t j = 0; j < numvar; j++) sub[j] = j;
        if (numvar) MSK_getvartypelist(task, numvar, sub, ty);
        for (MSKint32t j = 0; j < numvar; j++) if (ty[j] == MSK_VAR_TYPE_INT) sub[nint++] = j;
        if (nint) { mxArray *ints = newstruct(); setf(ints, "sub", colvec_i32(sub, nint, 1)); setf(p, "ints", ints); }
        mxFree(sub); mxFree(ty);
    }
    if (numbar > 0) {
        mxArray *dims = mxCreateDoubleMatrix(numbar, 1, mxREAL);
        for (MSKint32t j = 0; j < numbar; j++) { MSKint32t d; MSK_getdimbarvarj(task, j, &d); mxGetPr(dims)[j] = d; }
        setf(p, "bardim", dims);
        MSKint64t n;
        MSK_getnumbarcblocktriplets(task, &n);
        if (n > 0) {
            MSKint32t *j = mxMalloc(n * sizeof(MSKint32t)), *k = mxMalloc(n * sizeof(MSKint32t)), *l = mxMalloc(n * sizeof(MSKint32t));
            double *val = mxMalloc(n * sizeof(double));
            MSK_getbarcblocktriplet(task, n, &n, j, k, l, val);
            mxArray *bc = newstruct();
            setf(bc, "subj", colvec_i32(j, n, 1)); setf(bc, "subk", colvec_i32(k, n, 1));
            setf(bc, "subl", colvec_i32(l, n, 1)); setf(bc, "val", colvec(val, n));
            setf(p, "barc", bc);
            mxFree(j); mxFree(k); mxFree(l); mxFree(val);
        }
        MSK_getnumbarablocktriplets(task, &n);
        if (n > 0) {
            MSKint32t *i = mxMalloc(n * sizeof(MSKint32t)), *j = mxMalloc(n * sizeof(MSKint32t)),
                      *k = mxMalloc(n * sizeof(MSKint32t)), *l = mxMalloc(n * sizeof(MSKint32t));
            double *val = mxMalloc(n * sizeof(double));
            MSK_getbarablocktriplet(task, n, &n, i, j, k, l, val);
            mxArray *ba = newstruct();
            setf(ba, "subi", colvec_i32(i, n, 1)); setf(ba, "subj", colvec_i32(j, n, 1));
            setf(ba, "subk", colvec_i32(k, n, 1)); setf(ba, "subl", colvec_i32(l, n, 1)); setf(ba, "val", colvec(val, n));
            setf(p, "bara", ba);
            mxFree(i); mxFree(j); mxFree(k); mxFree(l); mxFree(val);
        }
    }
    { /* affine conic constraints: rows of f/g follow the ACCs' AFE lists in order */
        MSKint64t numacc = 0, numafe = 0;
        MSK_getnumacc(task, &numacc); MSK_getnumafe(task, &numafe);
        if (numacc > 0) {
            MSKint64t rows = 0, accn;
            for (MSKint64t a = 0; a < numacc; a++) { MSK_getaccn(task, a, &accn); rows += accn; }
            MSKint64t *rowafe = mxMalloc((rows + 1) * sizeof(MSKint64t));
            double *g = mxCalloc(rows + 1, sizeof(double)), *afeg = mxCalloc(numafe + 1, sizeof(double));
            if (numafe) MSK_getafegslice(task, 0, numafe, afeg);
            mxArray *accs_list = mxCreateDoubleMatrix(0, 0, mxREAL);
            double *acc_desc = mxCalloc(4 * numacc + rows + 1, sizeof(double));
            MSKint64t nd = 0, r = 0;
            for (MSKint64t a = 0; a < numacc; a++) {
                MSKint64t dom, n, nleft = 0; MSKdomaintypee dt;
                MSK_getaccdomain(task, a, &dom); MSK_getdomaintype(task, dom, &dt); MSK_getaccn(task, a, &n);
                double *b = mxCalloc(n + 1, sizeof(double));
                MSK_getaccafeidxlist(task, a, rowafe + r);
                MSK_getaccb(task, a, b);
                for (MSKint64t k = 0; k < n; k++) g[r + k] = afeg[rowafe[r + k]] + b[k];
                mxFree(b);
                acc_desc[nd++] = dt; acc_desc[nd++] = (double)n;
                if (dt == MSK_DOMAIN_PRIMAL_POWER_CONE || dt == MSK_DOMAIN_DUAL_POWER_CONE) {
                    MSKint64t dn;
                    MSK_getpowerdomaininfo(task, dom, &dn, &nleft);
                    acc_desc = mxRealloc(acc_desc, (4 * numacc + rows + nd + nleft + 2) * sizeof(double));
                    acc_desc[nd++] = (double)nleft;
                    MSK_getpowerdomainalpha(task, dom, acc_desc + nd);
                    nd += nleft;
                }
                r += n;
            }
            mxDestroyArray(accs_list);
            setf(p, "accs", colvec(acc_desc, nd));
            setf(p, "g", colvec(g, rows));
            /* F entries: bucket by AFE, then emit one row per ACC position */
            MSKint64t fnz = 0; MSK_getafefnumnz(task, &fnz);
            MSKint64t *fa = mxMalloc((fnz + 1) * sizeof(MSKint64t)); MSKint32t *fv = mxMalloc((fnz + 1) * sizeof(MSKint32t));
            double *fx = mxMalloc((fnz + 1) * sizeof(double));
            if (fnz) MSK_getafeftrip(task, fa, fv, fx);
            MSKint64t *start = mxCalloc(numafe + 2, sizeof(MSKint64t)), *order = mxMalloc((fnz + 1) * sizeof(MSKint64t));
            for (MSKint64t k = 0; k < fnz; k++) start[fa[k] + 1]++;
            for (MSKint64t a = 0; a < numafe; a++) start[a + 1] += start[a];
            MSKint64t *fill = mxMalloc((numafe + 1) * sizeof(MSKint64t));
            memcpy(fill, start, (numafe + 1) * sizeof(MSKint64t));
            for (MSKint64t k = 0; k < fnz; k++) order[fill[fa[k]]++] = k;
            MSKint64t tot = 0;
            for (MSKint64t q = 0; q < rows; q++) tot += start[rowafe[q] + 1] - start[rowafe[q]];
            double *I = mxMalloc((tot + 1) * sizeof(double)), *J = mxMalloc((tot + 1) * sizeof(double)), *V = mxMalloc((tot + 1) * sizeof(double));
            MSKint64t t = 0;
            for (MSKint64t q = 0; q < rows; q++)
                for (MSKint64t s = start[rowafe[q]]; s < start[rowafe[q] + 1]; s++) {
                    MSKint64t k = order[s]; I[t] = q + 1; J[t] = fv[k] + 1; V[t] = fx[k]; t++;
                }
            setf(p, "f", make_sparse(I, J, V, tot, rows, numvar));
            mxFree(I); mxFree(J); mxFree(V); mxFree(fa); mxFree(fv); mxFree(fx); mxFree(start); mxFree(order); mxFree(fill);
            /* barf, re-indexed to the same rows */
            if (numbar > 0) {
                MSKint64t nb = 0, cap = 0;
                MSK_getafebarfnumblocktriplets(task, &cap);
                if (cap > 0) {
                    MSKint64t *ba = mxMalloc(cap * sizeof(MSKint64t));
                    MSKint32t *bj = mxMalloc(cap * sizeof(MSKint32t)), *bk2 = mxMalloc(cap * sizeof(MSKint32t)), *bl = mxMalloc(cap * sizeof(MSKint32t));
                    double *bv = mxMalloc(cap * sizeof(double));
                    MSK_getafebarfblocktriplet(task, cap, &nb, ba, bj, bk2, bl, bv);
                    mxArray *bf = newstruct();
                    double *I2 = mxMalloc((nb * rows + 1) * sizeof(double)), *J2 = mxMalloc((nb * rows + 1) * sizeof(double)),
                           *K2 = mxMalloc((nb * rows + 1) * sizeof(double)), *L2 = mxMalloc((nb * rows + 1) * sizeof(double)),
                           *V2 = mxMalloc((nb * rows + 1) * sizeof(double));
                    MSKint64t u = 0;
                    for (MSKint64t q = 0; q < rows; q++)
                        for (MSKint64t k = 0; k < nb; k++)
                            if (ba[k] == rowafe[q]) { I2[u] = q + 1; J2[u] = bj[k] + 1; K2[u] = bk2[k] + 1; L2[u] = bl[k] + 1; V2[u] = bv[k]; u++; }
                    setf(bf, "subi", colvec(I2, u)); setf(bf, "subj", colvec(J2, u)); setf(bf, "subk", colvec(K2, u));
                    setf(bf, "subl", colvec(L2, u)); setf(bf, "val", colvec(V2, u));
                    setf(p, "barf", bf);
                    mxFree(ba); mxFree(bj); mxFree(bk2); mxFree(bl); mxFree(bv); mxFree(I2); mxFree(J2); mxFree(K2); mxFree(L2); mxFree(V2);
                }
            }
            mxFree(rowafe); mxFree(g); mxFree(afeg); mxFree(acc_desc);
        }
    }
    { /* names (only those that are set) */
        mxArray *nm = newstruct();
        char buf[4096];
        int any = 0;
        buf[0] = '\0'; MSK_gettaskname(task, sizeof buf, buf); if (buf[0]) { setf(nm, "name", mxCreateString(buf)); any = 1; }
        buf[0] = '\0'; MSK_getobjname(task, sizeof buf, buf); if (buf[0]) { setf(nm, "obj", mxCreateString(buf)); any = 1; }
        for (int L = 0; L < 2; L++) {
            MSKint32t n = L ? numcon : numvar, set = 0;
            mxArray *c = mxCreateCellMatrix(n, 1);
            for (MSKint32t i = 0; i < n; i++) {
                buf[0] = '\0';
                if (L) MSK_getconname(task, i, sizeof buf, buf); else MSK_getvarname(task, i, sizeof buf, buf);
                mxSetCell(c, i, mxCreateString(buf));
                if (buf[0]) set = 1;
            }
            if (set) { setf(nm, L ? "con" : "var", c); any = 1; } else mxDestroyArray(c);
        }
        if (any) setf(p, "names", nm); else mxDestroyArray(nm);
    }
    return p;
}

/* Primal and dual sensitivity analysis (basic solution of an LP). */
static void sensitivity(MSKtask_t task, const mxArray *prob, mxArray *res) {
    const mxArray *ps = field(prob, "prisen"), *ds = field(prob, "duasen");
    if (ps) {
        mxArray *out = newstruct();
        const char *parts[] = {"cons", "vars"};
        for (int w = 0; w < 2; w++) {
            const mxArray *d = field(ps, parts[w]);
            if (!d) continue;
            mwSize nl, nu;
            double *subl = dvec(field(d, "subl"), &nl), *subu = dvec(field(d, "subu"), &nu);
            MSKint32t n = (MSKint32t)(nl + nu);
            MSKint32t *sub = mxMalloc((n + 1) * sizeof(MSKint32t));
            MSKmarke *mark = mxMalloc((n + 1) * sizeof(MSKmarke));
            for (mwSize k = 0; k < nl; k++) { sub[k] = (MSKint32t)subl[k] - 1; mark[k] = MSK_MARK_LO; }
            for (mwSize k = 0; k < nu; k++) { sub[nl + k] = (MSKint32t)subu[k] - 1; mark[nl + k] = MSK_MARK_UP; }
            double *lp = mxCalloc(n + 1, sizeof(double)), *rp = mxCalloc(n + 1, sizeof(double)),
                   *lr = mxCalloc(n + 1, sizeof(double)), *rr = mxCalloc(n + 1, sizeof(double));
            if (w == 0) check(MSK_primalsensitivity(task, n, sub, mark, 0, NULL, NULL, lp, rp, lr, rr, NULL, NULL, NULL, NULL), "primalsensitivity");
            else check(MSK_primalsensitivity(task, 0, NULL, NULL, n, sub, mark, NULL, NULL, NULL, NULL, lp, rp, lr, rr), "primalsensitivity");
            mxArray *o = newstruct();
            setf(o, "subl", colvec(subl, nl)); setf(o, "subu", colvec(subu, nu));
            setf(o, "lr_bl", colvec(lr, nl)); setf(o, "rr_bl", colvec(rr, nl));
            setf(o, "ls_bl", colvec(lp, nl)); setf(o, "rs_bl", colvec(rp, nl));
            setf(o, "lr_bu", colvec(lr + nl, nu)); setf(o, "rr_bu", colvec(rr + nl, nu));
            setf(o, "ls_bu", colvec(lp + nl, nu)); setf(o, "rs_bu", colvec(rp + nl, nu));
            setf(out, parts[w], o);
            mxFree(subl); mxFree(subu); mxFree(sub); mxFree(mark); mxFree(lp); mxFree(rp); mxFree(lr); mxFree(rr);
        }
        setf(res, "prisen", out);
    }
    if (ds) {
        mwSize n;
        double *s = dvec(field(ds, "sub"), &n);
        MSKint32t *sub = ivec0(s, n);
        double *lp = mxCalloc(n + 1, sizeof(double)), *rp = mxCalloc(n + 1, sizeof(double)),
               *lr = mxCalloc(n + 1, sizeof(double)), *rr = mxCalloc(n + 1, sizeof(double));
        check(MSK_dualsensitivity(task, (MSKint32t)n, sub, lp, rp, lr, rr), "dualsensitivity");
        mxArray *o = newstruct();
        setf(o, "sub", colvec(s, n));
        setf(o, "lr_c", colvec(lr, n)); setf(o, "rr_c", colvec(rr, n));
        setf(o, "ls_c", colvec(lp, n)); setf(o, "rs_c", colvec(rp, n));
        setf(res, "duasen", o);
        mxFree(s); mxFree(sub); mxFree(lp); mxFree(rp); mxFree(lr); mxFree(rr);
    }
}

/* ======================================================================================
 * Entry point
 * ====================================================================================== */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    char *cmd = nrhs > 0 ? mstr(prhs[0]) : NULL;
    if (!cmd) { cmd = mxMalloc(16); strcpy(cmd, "minimize"); }
    int has_lic = has_word(cmd, "lic");
    int nargs = has_lic ? nrhs - 1 : nrhs;  /* 'lic': license code is the last argument */
    const mxArray *prob = nargs > 1 && mxIsStruct(prhs[1]) ? prhs[1] : NULL;
    const mxArray *param = nargs > 2 && mxIsStruct(prhs[2]) ? prhs[2] : NULL;
    const mxArray *callback = nargs > 3 && mxIsStruct(prhs[3]) ? prhs[3] : NULL;
    const mxArray *optserver = nargs > 4 && mxIsStruct(prhs[4]) ? prhs[4] : NULL;

    int optimize_min = has_word(cmd, "minimize"), optimize_max = has_word(cmd, "maximize");
    int sense_min = optimize_min || has_word(cmd, "min"), sense_max = optimize_max || has_word(cmd, "max");
    int optimize = optimize_min || optimize_max;
    char buf[32] = "", wfile[4096], rfile[4096], lfile[4096];
    int echo = arg_of(cmd, "echo", buf, sizeof buf) ? atoi(buf) : 3;
    int numeric_keys = arg_of(cmd, "statuskeys", buf, sizeof buf) ? atoi(buf) != 0 : 0;
    int debug = arg_of(cmd, "debug", buf, sizeof buf) ? atoi(buf) : 0;
    int want_info = has_word(cmd, "info"), want_param = has_word(cmd, "param");
    int want_write = arg_of(cmd, "write", wfile, sizeof wfile);
    int want_read = arg_of(cmd, "read", rfile, sizeof rfile);
    int want_log = arg_of(cmd, "log", lfile, sizeof lfile);
    int want_anapro = has_word(cmd, "anapro"), want_repair = has_word(cmd, "primalrepair");

    mxArray *res = newstruct();
    if (has_word(cmd, "version")) {
        MSKint32t maj, min, rev;
        MSK_getversion(&maj, &min, &rev);
        mxArray *v = newstruct();
        setf(v, "major", mxCreateDoubleScalar(maj));
        setf(v, "minor", mxCreateDoubleScalar(min));
        setf(v, "revision", mxCreateDoubleScalar(rev));
        setf(res, "version", v);
    }
    if (has_word(cmd, "symbcon")) setf(res, "symbcon", symbcon_struct());

    MSKrescodee r = MSK_RES_OK;
    int need_task = prob || want_read || want_param || optimize || want_write || want_anapro || want_repair;
    if (need_task) {
        if (!env) {
            pin_mosek_library();
            check(MSK_makeenv(&env, NULL), "makeenv");
            mexAtExit(cleanup);
        }
        if (has_lic && nrhs > 0 && mxIsNumeric(prhs[nrhs - 1])) {
            mwSize n;
            double *code = dvec(prhs[nrhs - 1], &n);
            MSKint32t *ic = mxMalloc((n + 1) * sizeof(MSKint32t));
            for (mwSize k = 0; k < n; k++) ic[k] = (MSKint32t)code[k];
            check(MSK_putlicensecode(env, ic), "putlicensecode");
            mxFree(code); mxFree(ic);
        }
        MSKtask_t task = NULL;
        check(MSK_maketask(env, 0, 0, &task), "maketask");
        logcb lcb = {0}; itercb icb = {0};
        const mxArray *cbl = field(callback, "log"), *cbi = field(callback, "iter");
        if (echo > 0 || debug > 0) MSK_linkfunctotaskstream(task, MSK_STREAM_LOG, NULL, printstr);
        if (cbl) { lcb.func = cbl; lcb.handle = field(callback, "loghandle"); MSK_linkfunctotaskstream(task, MSK_STREAM_LOG, &lcb, user_log); }
        if (want_log) MSK_linkfiletotaskstream(task, MSK_STREAM_LOG, lfile, 0);
        if (debug > 0) MSK_putintparam(task, MSK_IPAR_LICENSE_DEBUG, MSK_ON);
        conemap cm = {0, NULL};
        MSKint32t numvar = 0, numcon = 0;

        if (want_read) {
            check(MSK_readdata(task, rfile), "read");
            MSK_getnumvar(task, &numvar); MSK_getnumcon(task, &numcon);
            setf(res, "prob", task_to_prob(task));
        } else if (prob) {
            load_problem(task, prob, &cm, &numvar, &numcon);
        }

        if (echo <= 0 && !cbl && !want_log && debug <= 0) MSK_putintparam(task, MSK_IPAR_LOG, 0);
        load_params(task, field(prob, "param"));
        load_params(task, param);

        if (sense_min || sense_max)
            check(MSK_putobjsense(task, sense_max && !optimize_min ? MSK_OBJECTIVE_SENSE_MAXIMIZE : MSK_OBJECTIVE_SENSE_MINIMIZE), "putobjsense");
        if (want_write) check(MSK_writedata(task, wfile), "write");
        if (want_anapro) MSK_analyzeproblem(task, MSK_STREAM_LOG);

        if (optimize || want_repair) {
            if (cbi) { icb.func = cbi; icb.handle = field(callback, "iterhandle"); icb.task = task; MSK_putcallbackfunc(task, user_iter, &icb); }
            MSKrescodee trm = MSK_RES_OK;
            if (want_repair) {
                const mxArray *pr = field(prob, "primalrepair");
                mwSize t;
                double *wlc = dvec(field(pr, "wlc"), &t), *wuc = dvec(field(pr, "wuc"), &t),
                       *wlx = dvec(field(pr, "wlx"), &t), *wux = dvec(field(pr, "wux"), &t);
                r = MSK_primalrepair(task, wlc, wuc, wlx, wux);
                mxFree(wlc); mxFree(wuc); mxFree(wlx); mxFree(wux);
            } else {
                char *host = mstr(field(optserver, "host"));
                r = host ? MSK_optimizermt(task, host, "", &trm) : MSK_optimizetrm(task, &trm);
                if (host) mxFree(host);
                if (r == MSK_RES_OK) r = trm;
            }
            if (echo > 0) MSK_solutionsummary(task, MSK_STREAM_LOG);

            mxArray *sol = newstruct(), *s;
            if ((s = solution(task, MSK_SOL_ITR, numvar, numcon, &cm, numeric_keys))) setf(sol, "itr", s);
            if ((s = solution(task, MSK_SOL_BAS, numvar, numcon, &cm, numeric_keys))) setf(sol, "bas", s);
            if ((s = solution(task, MSK_SOL_ITG, numvar, numcon, &cm, numeric_keys))) setf(sol, "int", s);
            setf(res, "sol", sol);
            MSKbooleant basdef = 0;
            MSK_solutiondef(task, MSK_SOL_BAS, &basdef);
            if (prob && basdef) sensitivity(task, prob, res);
        }
        if (want_info) setf(res, "info", info_struct(task));
        if (want_param) setf(res, "param", param_struct(task));
        mxFree(cm.var);
        MSK_deletetask(&task);
    }
    if (has_word(cmd, "nokeepenv") && env) { MSK_checkinall(env); cleanup(); }

    char sym[MSK_MAX_STR_LEN], desc[MSK_MAX_STR_LEN];
    MSK_getcodedesc(r, sym, desc);
    setf(res, "rcode", mxCreateDoubleScalar((double)r));
    setf(res, "rcodestr", mxCreateString(sym));
    setf(res, "rmsg", mxCreateString(desc));
    mxFree(cmd);

    plhs[0] = mxCreateDoubleScalar((double)r);
    if (nlhs > 1) plhs[1] = res; else mxDestroyArray(res);
}
