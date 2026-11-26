/*
 * Copyright (C) 2026 Richard Y. Zhang
 *
 * This file is part of mosekopt for GNU Octave.
 *
 * This program is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version, with the additional permission to link
 * with MOSEK given in LICENSE-EXCEPTION.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details. You should have received a copy of the
 * GNU General Public License along with this program (COPYING). If not, see
 * <https://www.gnu.org/licenses/>.
 */
/*
 * mosekopt.c -- a MEX implementation of MOSEK's MATLAB `mosekopt` for GNU Octave.
 *
 * MOSEK's own MATLAB toolbox does not run on Octave. This file implements the subset of the
 * `mosekopt` interface used by YALMIP and by hand-written MOSEK calls, on top of the MOSEK C API:
 *
 *   [r, res] = mosekopt(cmd, prob, param)
 *
 * cmd    : space-separated words: minimize|min, maximize|max, echo(n), info, write(file),
 *          version, symbcon. Without min/max nothing is optimized.
 * prob   : c, cfix, a, blc, buc, blx, bux,
 *          qosubi/qosubj/qoval            (quadratic objective, lower triangle, 1-based)
 *          cones                          (struct: type, sub, subptr, conepar;
 *                                          or cell array of structs with type/sub/conepar)
 *          f, g, accs                     (affine conic constraints, MOSEK >= 10 style)
 *          bardim, barc.{subj,subk,subl,val}, bara.{subi,subj,subk,subl,val}   (SDP)
 *          ints.sub, sol.int.xx, param
 * param  : struct of MOSEK parameters, e.g. param.MSK_IPAR_NUM_THREADS = 2,
 *          param.MSK_DPAR_INTPNT_CO_TOL_REL_GAP = 1e-9, param.MSK_IPAR_OPTIMIZER = 'MSK_OPTIMIZER_INTPNT'.
 *
 * res    : rcode, rcodestr, rmsg, sol.{itr,bas,int}.{prosta,solsta,xx,xc,y,slc,suc,slx,sux,snx,
 *          doty,barx,bars,pobjval,dobjval}, info (with 'info'), version, symbcon.
 *
 * Old-style cones (prob.cones) are converted to affine conic constraints; their duals are
 * reported in snx (snx = F' * doty), as MATLAB's mosekopt does.
 *
 * Build:  make -C src   (or pkg install; see README.md)
 */
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mex.h"
#include "mosek.h"

static MSKenv_t env = NULL;

static void cleanup(void) {
    if (env) { MSK_deleteenv(&env); env = NULL; }
}

static void MSKAPI printstr(void *handle, const char *str) {
    (void)handle;
    mexPrintf("%s", str);
    mexEvalString("fflush(stdout);");
}

/* ---------- small helpers ---------- */
static const mxArray *field(const mxArray *s, const char *name) {
    if (!s || !mxIsStruct(s)) return NULL;
    const mxArray *f = mxGetField(s, 0, name);
    return (f && !mxIsEmpty(f)) ? f : NULL;
}

static mwSize numel(const mxArray *a) { return a ? mxGetNumberOfElements(a) : 0; }

/* Copy a numeric array to a freshly allocated double vector (caller frees). */
static double *dvec(const mxArray *a, mwSize *n) {
    *n = numel(a);
    if (!a || *n == 0) return NULL;
    if (!mxIsDouble(a) || mxIsSparse(a)) {
        if (mxIsSparse(a)) {  /* densify a sparse vector */
            double *out = mxCalloc(*n, sizeof(double));
            mwIndex *ir = mxGetIr(a), *jc = mxGetJc(a);
            double *pr = mxGetPr(a);
            mwSize m = mxGetM(a), ncol = mxGetN(a);
            for (mwSize j = 0; j < ncol; j++)
                for (mwIndex k = jc[j]; k < jc[j + 1]; k++) out[j * m + ir[k]] = pr[k];
            return out;
        }
        mexErrMsgTxt("mosekopt: expected a double array.");
    }
    double *out = mxMalloc(*n * sizeof(double));
    memcpy(out, mxGetPr(a), *n * sizeof(double));
    return out;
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

static void setf(mxArray *s, const char *name, mxArray *v) {
    if (mxGetFieldNumber(s, name) < 0) mxAddField(s, name);
    mxSetField(s, 0, name, v);
}

static MSKboundkeye bk(double lo, double up) {
    int fl = isfinite(lo), fu = isfinite(up);
    if (fl && fu) return lo == up ? MSK_BK_FX : MSK_BK_RA;
    if (fl) return MSK_BK_LO;
    if (fu) return MSK_BK_UP;
    return MSK_BK_FR;
}

/* Strip a known prefix such as "MSK_PRO_STA_" from a status string, in place. */
static const char *strip(const char *s, const char *prefix) {
    size_t n = strlen(prefix);
    return strncmp(s, prefix, n) == 0 ? s + n : s;
}

/* Map a cone type given as number or string ('MSK_CT_QUAD', 'QUAD', ...) to MSK_CT_* */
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

/* ---------- conic constraints ---------- */
typedef struct {          /* AFE rows created for old-style cones: afe k <- variable var[k] */
    MSKint64t n;
    MSKint32t *var;
} conemap;

static MSKint64t append_domain(MSKtask_t task, int type, MSKint64t n, double par) {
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

/* Add one cone on 1-based variable indices sub[0..n-1] as an ACC with identity F rows. */
static void add_cone(MSKtask_t task, conemap *cm, int type, const double *sub, MSKint64t n, double par) {
    MSKint64t first;
    check(MSK_getnumafe(task, &first), "getnumafe");
    check(MSK_appendafes(task, n), "appendafes");
    MSKint64t *afe = mxMalloc(n * sizeof(MSKint64t));
    MSKint32t *var = mxMalloc(n * sizeof(MSKint32t));
    double *one = mxMalloc(n * sizeof(double));
    cm->var = mxRealloc(cm->var, (cm->n + n) * sizeof(MSKint32t));
    for (MSKint64t k = 0; k < n; k++) {
        afe[k] = first + k;
        var[k] = (MSKint32t)sub[k] - 1;
        one[k] = 1.0;
        cm->var[cm->n + k] = var[k];
    }
    cm->n += n;
    check(MSK_putafefentrylist(task, n, afe, var, one), "putafefentrylist");
    check(MSK_appendacc(task, append_domain(task, type, n, par), n, afe, NULL), "appendacc");
    mxFree(afe); mxFree(var); mxFree(one);
}

static void load_cones(MSKtask_t task, const mxArray *cones, conemap *cm) {
    if (!cones) return;
    if (mxIsCell(cones)) {  /* {struct('type',..,'sub',..,'conepar',..), ...} */
        for (mwIndex i = 0; i < numel(cones); i++) {
            const mxArray *c = mxGetCell(cones, i);
            mwSize n;
            double *sub = dvec(field(c, "sub"), &n);
            const mxArray *cp = field(c, "conepar");
            add_cone(task, cm, conetype(field(c, "type"), 0), sub, n, cp ? mxGetScalar(cp) : 0.0);
            mxFree(sub);
        }
        return;
    }
    const mxArray *type = field(cones, "type");
    if (!type) return;
    mwSize nt, ns, np, npar;
    double *sub = dvec(field(cones, "sub"), &ns);
    double *ptr = dvec(field(cones, "subptr"), &np);
    double *par = dvec(field(cones, "conepar"), &npar);
    nt = mxIsCell(type) ? numel(type) : numel(type);
    if (!ptr) {  /* single cone without subptr */
        add_cone(task, cm, conetype(type, 0), sub, ns, par ? par[0] : 0.0);
    } else {
        for (mwIndex i = 0; i < nt; i++) {
            mwIndex b = (mwIndex)ptr[i] - 1, e = (i + 1 < nt) ? (mwIndex)ptr[i + 1] - 1 : ns;
            add_cone(task, cm, conetype(type, i), sub + b, e - b, par && i < npar ? par[i] : 0.0);
        }
    }
    mxFree(sub); mxFree(ptr); mxFree(par);
}

/* New-style affine conic constraints: prob.f (sparse), prob.g, prob.accs. */
static void load_accs(MSKtask_t task, const mxArray *prob, MSKint32t numvar) {
    const mxArray *F = field(prob, "f"), *accs = field(prob, "accs");
    if (!F || !accs) return;
    if (!mxIsSparse(F)) mexErrMsgTxt("mosekopt: prob.f must be sparse.");
    MSKint64t m = mxGetM(F), base;
    if ((MSKint32t)mxGetN(F) != numvar) mexErrMsgTxt("mosekopt: prob.f must have one column per variable.");
    check(MSK_getnumafe(task, &base), "getnumafe");
    check(MSK_appendafes(task, m), "appendafes");
    mwIndex *ir = mxGetIr(F), *jc = mxGetJc(F);
    double *pr = mxGetPr(F);
    mwSize nnz = jc[numvar];
    MSKint64t *afe = mxMalloc((nnz + 1) * sizeof(MSKint64t));
    MSKint32t *var = mxMalloc((nnz + 1) * sizeof(MSKint32t));
    for (mwIndex j = 0, k = 0; j < (mwIndex)numvar; j++)
        for (mwIndex p = jc[j]; p < jc[j + 1]; p++, k++) { afe[k] = base + ir[p]; var[k] = (MSKint32t)j; }
    check(MSK_putafefentrylist(task, nnz, afe, var, pr), "putafefentrylist");
    mxFree(afe); mxFree(var);
    mwSize ng;
    double *g = dvec(field(prob, "g"), &ng);
    for (mwIndex i = 0; i < ng; i++)
        if (g[i] != 0.0) check(MSK_putafeg(task, base + i, g[i]), "putafeg");
    mxFree(g);
    mwSize na;
    double *a = dvec(accs, &na);
    MSKint64t next = base;
    for (mwIndex i = 0; i < na;) {
        int dt = (int)a[i++];
        MSKint64t n = (MSKint64t)a[i++], dom;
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
        case MSK_DOMAIN_PRIMAL_POWER_CONE:
        case MSK_DOMAIN_DUAL_POWER_CONE: {
            MSKint64t nleft = (MSKint64t)a[i++];
            if (dt == MSK_DOMAIN_PRIMAL_POWER_CONE)
                check(MSK_appendprimalpowerconedomain(task, n, nleft, a + i, &dom), "power cone");
            else
                check(MSK_appenddualpowerconedomain(task, n, nleft, a + i, &dom), "dual power cone");
            i += nleft;
            break;
        }
        default: mexErrMsgTxt("mosekopt: unsupported domain type in prob.accs.");
        }
        MSKint64t *idx = mxMalloc(n * sizeof(MSKint64t));
        for (MSKint64t k = 0; k < n; k++) idx[k] = next + k;
        check(MSK_appendacc(task, dom, n, idx, NULL), "appendacc");
        mxFree(idx);
        next += n;
    }
    mxFree(a);
}

/* ---------- parameters ---------- */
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

/* ---------- results ---------- */
static mxArray *solution(MSKtask_t task, MSKsoltypee st, MSKint32t numvar, MSKint32t numcon,
                         const conemap *cm) {
    MSKbooleant def = 0;
    MSK_solutiondef(task, st, &def);
    if (!def) return NULL;
    mxArray *s = mxCreateStructMatrix(1, 1, 0, NULL);
    MSKprostae ps; MSKsolstae ss;
    char buf[MSK_MAX_STR_LEN];
    MSK_getprosta(task, st, &ps);
    MSK_getsolsta(task, st, &ss);
    MSK_prostatostr(task, ps, buf); setf(s, "prosta", mxCreateString(strip(buf, "MSK_PRO_STA_")));
    MSK_solstatostr(task, ss, buf); setf(s, "solsta", mxCreateString(strip(buf, "MSK_SOL_STA_")));

    double *x = mxCalloc(numvar > numcon ? numvar + 1 : numcon + 1, sizeof(double));
    MSK_getxx(task, st, x);  setf(s, "xx", colvec(x, numvar));
    MSK_getxc(task, st, x);  setf(s, "xc", colvec(x, numcon));
    double pobj = 0, dobj = 0;
    MSK_getprimalobj(task, st, &pobj);
    setf(s, "pobjval", mxCreateDoubleScalar(pobj));

    if (st != MSK_SOL_ITG) {
        MSK_gety(task, st, x);   setf(s, "y", colvec(x, numcon));
        MSK_getslc(task, st, x); setf(s, "slc", colvec(x, numcon));
        MSK_getsuc(task, st, x); setf(s, "suc", colvec(x, numcon));
        MSK_getslx(task, st, x); setf(s, "slx", colvec(x, numvar));
        MSK_getsux(task, st, x); setf(s, "sux", colvec(x, numvar));
        MSK_getdualobj(task, st, &dobj);
        setf(s, "dobjval", mxCreateDoubleScalar(dobj));

        /* conic duals */
        MSKint64t numafe = 0, numacc = 0, accn = 0;
        MSK_getnumafe(task, &numafe);
        MSK_getnumacc(task, &numacc);
        MSK_getaccntot(task, &accn);
        double *snx = mxCalloc(numvar + 1, sizeof(double));
        if (numacc > 0) {
            double *doty = mxCalloc(accn + 1, sizeof(double));
            MSK_getaccdotys(task, st, doty);
            setf(s, "doty", colvec(doty, accn));
            /* Old-style cones come first and use identity F rows: snx = F' * doty. */
            for (MSKint64t k = 0; k < cm->n && k < accn; k++) snx[cm->var[k]] += doty[k];
            mxFree(doty);
        }
        setf(s, "snx", colvec(snx, numvar));
        mxFree(snx);
    }

    MSKint32t numbar = 0;
    MSK_getnumbarvar(task, &numbar);
    if (numbar > 0) {
        MSKint64t tot = 0, len;
        for (MSKint32t j = 0; j < numbar; j++) { MSK_getlenbarvarj(task, j, &len); tot += len; }
        mxArray *bx = mxCreateDoubleMatrix(tot, 1, mxREAL), *bs = NULL;
        if (st != MSK_SOL_ITG) bs = mxCreateDoubleMatrix(tot, 1, mxREAL);
        MSKint64t off = 0;
        for (MSKint32t j = 0; j < numbar; j++) {
            MSK_getlenbarvarj(task, j, &len);
            MSK_getbarxj(task, st, j, mxGetPr(bx) + off);
            if (bs) MSK_getbarsj(task, st, j, mxGetPr(bs) + off);
            off += len;
        }
        setf(s, "barx", bx);
        if (bs) setf(s, "bars", bs);
    }
    mxFree(x);
    return s;
}

static mxArray *info(MSKtask_t task) {
    mxArray *s = mxCreateStructMatrix(1, 1, 0, NULL);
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

static mxArray *symbcon(void) {
    mxArray *s = mxCreateStructMatrix(1, 1, 0, NULL);
#define SC(n) setf(s, #n, mxCreateDoubleScalar((double)(n)))
    SC(MSK_RES_OK); SC(MSK_RES_TRM_MAX_ITERATIONS); SC(MSK_RES_TRM_MAX_TIME); SC(MSK_RES_TRM_STALL);
    SC(MSK_CT_QUAD); SC(MSK_CT_RQUAD); SC(MSK_CT_PEXP); SC(MSK_CT_DEXP); SC(MSK_CT_PPOW); SC(MSK_CT_DPOW); SC(MSK_CT_ZERO);
    SC(MSK_DOMAIN_R); SC(MSK_DOMAIN_RZERO); SC(MSK_DOMAIN_RPLUS); SC(MSK_DOMAIN_RMINUS);
    SC(MSK_DOMAIN_QUADRATIC_CONE); SC(MSK_DOMAIN_RQUADRATIC_CONE); SC(MSK_DOMAIN_PRIMAL_EXP_CONE);
    SC(MSK_DOMAIN_DUAL_EXP_CONE); SC(MSK_DOMAIN_PRIMAL_POWER_CONE); SC(MSK_DOMAIN_DUAL_POWER_CONE);
    SC(MSK_DOMAIN_PRIMAL_GEO_MEAN_CONE); SC(MSK_DOMAIN_DUAL_GEO_MEAN_CONE); SC(MSK_DOMAIN_SVEC_PSD_CONE);
    SC(MSK_ON); SC(MSK_OFF); SC(MSK_OPTIMIZER_FREE); SC(MSK_OPTIMIZER_INTPNT); SC(MSK_OPTIMIZER_CONIC);
    SC(MSK_OPTIMIZER_PRIMAL_SIMPLEX); SC(MSK_OPTIMIZER_DUAL_SIMPLEX); SC(MSK_OPTIMIZER_FREE_SIMPLEX);
#undef SC
    return s;
}

/* ---------- entry point ---------- */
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
    const char *p = strstr(cmd, w);
    if (!p || p[strlen(w)] != '(') return 0;
    p += strlen(w) + 1;
    const char *e = strchr(p, ')');
    if (!e) return 0;
    size_t n = (size_t)(e - p) < cap - 1 ? (size_t)(e - p) : cap - 1;
    memcpy(out, p, n); out[n] = '\0';
    return 1;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    char *cmd = nrhs > 0 ? mstr(prhs[0]) : NULL;
    if (!cmd) cmd = mxArrayToString(mxCreateString("minimize"));
    const mxArray *prob = nrhs > 1 && mxIsStruct(prhs[1]) ? prhs[1] : NULL;
    const mxArray *param = nrhs > 2 && mxIsStruct(prhs[2]) ? prhs[2] : NULL;

    mxArray *res = mxCreateStructMatrix(1, 1, 0, NULL);
    MSKint32t maj, min, rev;
    MSK_getversion(&maj, &min, &rev);
    if (has_word(cmd, "version")) {
        mxArray *v = mxCreateStructMatrix(1, 1, 0, NULL);
        setf(v, "major", mxCreateDoubleScalar(maj));
        setf(v, "minor", mxCreateDoubleScalar(min));
        setf(v, "revision", mxCreateDoubleScalar(rev));
        setf(res, "version", v);
    }
    if (has_word(cmd, "symbcon")) setf(res, "symbcon", symbcon());

    int minimize = has_word(cmd, "minimize") || has_word(cmd, "min");
    int maximize = has_word(cmd, "maximize") || has_word(cmd, "max");
    char echo_s[32] = "3", wfile[1024];
    arg_of(cmd, "echo", echo_s, sizeof echo_s);
    int echo = atoi(echo_s);
    int want_info = has_word(cmd, "info");
    int want_write = arg_of(cmd, "write", wfile, sizeof wfile);

    MSKrescodee r = MSK_RES_OK;
    if (prob && (minimize || maximize || want_write)) {
        if (!env) {
            check(MSK_makeenv(&env, NULL), "makeenv");
            mexAtExit(cleanup);
        }
        MSKtask_t task = NULL;
        check(MSK_maketask(env, 0, 0, &task), "maketask");
        if (echo > 0) MSK_linkfunctotaskstream(task, MSK_STREAM_LOG, NULL, printstr);
        conemap cm = {0, NULL};

        /* sizes */
        /* prob.a may be an empty m-by-0 matrix (e.g. pure SDP): sizes still come from it */
        const mxArray *A = mxGetField(prob, 0, "a");
        mwSize nc;
        double *c = dvec(field(prob, "c"), &nc);
        MSKint32t numvar = (MSKint32t)(A ? mxGetN(A) : 0), numcon = (MSKint32t)(A ? mxGetM(A) : 0);
        if (nc > (mwSize)numvar) numvar = (MSKint32t)nc;
        if (numel(field(prob, "blc")) > (mwSize)numcon) numcon = (MSKint32t)numel(field(prob, "blc"));
        if (numel(field(prob, "buc")) > (mwSize)numcon) numcon = (MSKint32t)numel(field(prob, "buc"));
        if (A && mxIsEmpty(A)) A = NULL;
        check(MSK_appendvars(task, numvar), "appendvars");
        check(MSK_appendcons(task, numcon), "appendcons");

        /* objective */
        for (MSKint32t j = 0; j < (MSKint32t)nc; j++)
            if (c[j] != 0.0) check(MSK_putcj(task, j, c[j]), "putcj");
        if (field(prob, "cfix")) check(MSK_putcfix(task, mxGetScalar(field(prob, "cfix"))), "putcfix");
        mxFree(c);

        /* constraint matrix (columns) */
        if (A && numcon > 0) {
            mxArray *As = NULL;
            if (!mxIsSparse(A)) {  /* convert full to sparse via Octave */
                mxArray *in[1] = {(mxArray *)A};
                mexCallMATLAB(1, &As, 1, in, "sparse");
                A = As;
            }
            mwIndex *ir = mxGetIr(A), *jc = mxGetJc(A);
            double *pr = mxGetPr(A);
            MSKint32t *ptrb = mxMalloc((numvar + 1) * sizeof(MSKint32t));
            MSKint32t *ptre = mxMalloc((numvar + 1) * sizeof(MSKint32t));
            mwSize nnz = jc[mxGetN(A)];
            MSKint32t *sub = mxMalloc((nnz + 1) * sizeof(MSKint32t));
            for (MSKint32t j = 0; j < numvar; j++) {
                ptrb[j] = j < (MSKint32t)mxGetN(A) ? (MSKint32t)jc[j] : (MSKint32t)nnz;
                ptre[j] = j < (MSKint32t)mxGetN(A) ? (MSKint32t)jc[j + 1] : (MSKint32t)nnz;
            }
            for (mwSize k = 0; k < nnz; k++) sub[k] = (MSKint32t)ir[k];
            if (numvar > 0) check(MSK_putacolslice(task, 0, numvar, ptrb, ptre, sub, pr), "putacolslice");
            mxFree(ptrb); mxFree(ptre); mxFree(sub);
            if (As) mxDestroyArray(As);
        }

        /* bounds */
        mwSize n1, n2, n3, n4;
        double *blc = dvec(field(prob, "blc"), &n1), *buc = dvec(field(prob, "buc"), &n2);
        double *blx = dvec(field(prob, "blx"), &n3), *bux = dvec(field(prob, "bux"), &n4);
        for (MSKint32t i = 0; i < numcon; i++) {
            double lo = (blc && (mwSize)i < n1) ? blc[i] : -INFINITY, up = (buc && (mwSize)i < n2) ? buc[i] : INFINITY;
            check(MSK_putconbound(task, i, bk(lo, up), isfinite(lo) ? lo : -INFINITY, isfinite(up) ? up : INFINITY), "putconbound");
        }
        for (MSKint32t j = 0; j < numvar; j++) {
            double lo = (blx && (mwSize)j < n3) ? blx[j] : -INFINITY, up = (bux && (mwSize)j < n4) ? bux[j] : INFINITY;
            check(MSK_putvarbound(task, j, bk(lo, up), isfinite(lo) ? lo : -INFINITY, isfinite(up) ? up : INFINITY), "putvarbound");
        }
        mxFree(blc); mxFree(buc); mxFree(blx); mxFree(bux);

        /* quadratic objective */
        mwSize nq;
        double *qi = dvec(field(prob, "qosubi"), &nq), *qj = NULL, *qv = NULL;
        if (nq) {
            mwSize t;
            qj = dvec(field(prob, "qosubj"), &t);
            qv = dvec(field(prob, "qoval"), &t);
            MSKint32t *ii = mxMalloc(nq * sizeof(MSKint32t)), *jj = mxMalloc(nq * sizeof(MSKint32t));
            for (mwSize k = 0; k < nq; k++) { ii[k] = (MSKint32t)qi[k] - 1; jj[k] = (MSKint32t)qj[k] - 1; }
            check(MSK_putqobj(task, (MSKint32t)nq, ii, jj, qv), "putqobj");
            mxFree(ii); mxFree(jj); mxFree(qj); mxFree(qv);
        }
        mxFree(qi);

        /* cones */
        load_cones(task, field(prob, "cones"), &cm);
        load_accs(task, prob, numvar);

        /* semidefinite variables */
        mwSize nb;
        double *bardim = dvec(field(prob, "bardim"), &nb);
        if (nb) {
            MSKint32t *dims = mxMalloc(nb * sizeof(MSKint32t));
            for (mwSize k = 0; k < nb; k++) dims[k] = (MSKint32t)bardim[k];
            check(MSK_appendbarvars(task, (MSKint32t)nb, dims), "appendbarvars");
            mxFree(dims);
            const mxArray *bc = field(prob, "barc");
            if (bc) {
                mwSize m, t;
                double *j = dvec(field(bc, "subj"), &m), *k = dvec(field(bc, "subk"), &t),
                       *l = dvec(field(bc, "subl"), &t), *v = dvec(field(bc, "val"), &t);
                MSKint32t *J = mxMalloc((m + 1) * sizeof(MSKint32t)), *K = mxMalloc((m + 1) * sizeof(MSKint32t)),
                          *L = mxMalloc((m + 1) * sizeof(MSKint32t));
                for (mwSize p = 0; p < m; p++) { J[p] = (MSKint32t)j[p] - 1; K[p] = (MSKint32t)k[p] - 1; L[p] = (MSKint32t)l[p] - 1; }
                if (m) check(MSK_putbarcblocktriplet(task, m, J, K, L, v), "putbarcblocktriplet");
                mxFree(j); mxFree(k); mxFree(l); mxFree(v); mxFree(J); mxFree(K); mxFree(L);
            }
            const mxArray *ba = field(prob, "bara");
            if (ba) {
                mwSize m, t;
                double *i = dvec(field(ba, "subi"), &m), *j = dvec(field(ba, "subj"), &t),
                       *k = dvec(field(ba, "subk"), &t), *l = dvec(field(ba, "subl"), &t),
                       *v = dvec(field(ba, "val"), &t);
                MSKint32t *I = mxMalloc((m + 1) * sizeof(MSKint32t)), *J = mxMalloc((m + 1) * sizeof(MSKint32t)),
                          *K = mxMalloc((m + 1) * sizeof(MSKint32t)), *L = mxMalloc((m + 1) * sizeof(MSKint32t));
                for (mwSize p = 0; p < m; p++) {
                    I[p] = (MSKint32t)i[p] - 1; J[p] = (MSKint32t)j[p] - 1;
                    K[p] = (MSKint32t)k[p] - 1; L[p] = (MSKint32t)l[p] - 1;
                }
                if (m) check(MSK_putbarablocktriplet(task, m, I, J, K, L, v), "putbarablocktriplet");
                mxFree(i); mxFree(j); mxFree(k); mxFree(l); mxFree(v); mxFree(I); mxFree(J); mxFree(K); mxFree(L);
            }
        }
        mxFree(bardim);

        /* integers and initial integer solution */
        const mxArray *ints = field(prob, "ints");
        mwSize ni;
        double *isub = dvec(field(ints, "sub"), &ni);
        if (ni) {
            MSKint32t *s = mxMalloc(ni * sizeof(MSKint32t));
            MSKvariabletypee *t = mxMalloc(ni * sizeof(MSKvariabletypee));
            for (mwSize k = 0; k < ni; k++) { s[k] = (MSKint32t)isub[k] - 1; t[k] = MSK_VAR_TYPE_INT; }
            check(MSK_putvartypelist(task, (MSKint32t)ni, s, t), "putvartypelist");
            mxFree(s); mxFree(t);
            const mxArray *sol = field(prob, "sol"), *si = field(sol, "int");
            mwSize nx;
            double *xx = dvec(field(si, "xx"), &nx);
            if (nx == (mwSize)numvar) MSK_putxx(task, MSK_SOL_ITG, xx);
            mxFree(xx);
        }
        mxFree(isub);

        /* parameters: prob.param, then the param argument */
        if (echo <= 0) MSK_putintparam(task, MSK_IPAR_LOG, 0);
        load_params(task, field(prob, "param"));
        load_params(task, param);

        check(MSK_putobjsense(task, maximize ? MSK_OBJECTIVE_SENSE_MAXIMIZE : MSK_OBJECTIVE_SENSE_MINIMIZE), "putobjsense");
        if (want_write) check(MSK_writedata(task, wfile), "writedata");

        if (minimize || maximize) {
            MSKrescodee trm = MSK_RES_OK;
            r = MSK_optimizetrm(task, &trm);
            if (r == MSK_RES_OK) r = trm;
            if (echo > 0) MSK_solutionsummary(task, MSK_STREAM_LOG);

            mxArray *sol = mxCreateStructMatrix(1, 1, 0, NULL), *s;
            if ((s = solution(task, MSK_SOL_ITR, numvar, numcon, &cm))) setf(sol, "itr", s);
            if ((s = solution(task, MSK_SOL_BAS, numvar, numcon, &cm))) setf(sol, "bas", s);
            if ((s = solution(task, MSK_SOL_ITG, numvar, numcon, &cm))) setf(sol, "int", s);
            setf(res, "sol", sol);
            if (want_info) setf(res, "info", info(task));
        }
        mxFree(cm.var);
        MSK_deletetask(&task);
    }

    char sym[MSK_MAX_STR_LEN], desc[MSK_MAX_STR_LEN];
    MSK_getcodedesc(r, sym, desc);
    setf(res, "rcode", mxCreateDoubleScalar((double)r));
    setf(res, "rcodestr", mxCreateString(sym));
    setf(res, "rmsg", mxCreateString(desc));
    mxFree(cmd);

    plhs[0] = mxCreateDoubleScalar((double)r);
    if (nlhs > 1) plhs[1] = res; else mxDestroyArray(res);
}
