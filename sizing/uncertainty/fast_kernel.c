/* Compiled equivalent of sizing/uncertainty/model.py scalar reference.
   Constants are generated from the Python modules at compile time. */
#include <math.h>
#include <stdlib.h>
#include "constants.h"

typedef struct {
    const double *of, *pc, *tab;
    int no, np;
    int err;
} Table;

typedef struct { double mdot, p_man, dp, u, rho; } Fuel;
typedef struct { double mdot, p_man, dp, mach, u, rho, pr; int choked; } Ox;

static double line_dp(double mdot, double rho, double mu, double d, double k) {
    double a = 0.25 * M_PI * d * d;
    double u = mdot / (rho * a);
    double re = rho * u * d / mu;
    double f;
    if (re < 2300.0) f = 64.0 / re;
    else {
        double q = -1.8 * log10(pow((1.5e-6 / d) / 3.7, 1.11) + 6.9 / re);
        f = 1.0 / (q * q);
    }
    return (f * (6.0 * FT_TO_M / d) + k) * 0.5 * rho * u * u;
}

static double fuel_resid(double mdot, double cda, double rho, double mu, double preg, double pc, double avail) {
    if (mdot <= 0.0) return cda * sqrt(2.0 * rho * avail);
    double pm = preg - CHECK_CRACK_PA - line_dp(mdot, rho, mu, D_FUEL_LINE, K_FUEL_LINE);
    return cda * sqrt(2.0 * rho * fmax(pm - pc, 0.0)) - mdot;
}

static Fuel diesel(double pc, const double *x, double rho, double mu) {
    Fuel f = {0};
    double d = (D_DIESEL_IN + x[0]) * INCH;
    double cda = x[4] * N_DIESEL * 0.25 * M_PI * d * d;
    double avail = x[7] - CHECK_CRACK_PA - pc;
    f.rho = rho;
    if (avail <= 0.0) { f.p_man = pc; return f; }
    double hi = cda * sqrt(2.0 * rho * avail), lo = 0.0;
    double flo = hi;
    double fhi = fuel_resid(hi, cda, rho, mu, x[7], pc, avail);
    int side = 0;
    double m = 0.0;
    /* Illinois regula falsi: bracketed, same root as the scalar Brent solve. */
    for (int it = 0; it < 100; ++it) {
        if (it % 10 == 9 || fhi == flo) m = 0.5 * (lo + hi);
        else m = (lo * fhi - hi * flo) / (fhi - flo);
        if (!(m > lo && m < hi)) m = 0.5 * (lo + hi);
        double fm = fuel_resid(m, cda, rho, mu, x[7], pc, avail);
        if (fabs(fm) < 1e-14 || hi - lo < 1e-13) break;
        if (fm > 0.0) {
            lo = m; flo = fm;
            if (side == -1) fhi *= 0.5;
            side = -1;
        } else {
            hi = m; fhi = fm;
            if (side == 1) flo *= 0.5;
            side = 1;
        }
    }
    f.mdot = m;
    f.p_man = x[7] - CHECK_CRACK_PA - line_dp(m, rho, mu, D_FUEL_LINE, K_FUEL_LINE);
    f.dp = f.p_man - pc;
    f.u = sqrt(2.0 * fmax(f.dp, 0.0) / rho);
    return f;
}

static double gas_flux(double p0, double pb, double rc) {
    if (pb >= p0) return 0.0;
    double r = fmax(pb / p0, rc);
    return p0 * sqrt(2.0 * GAMMA_O / ((GAMMA_O - 1.0) * R_O * T_O) *
        (pow(r, 2.0 / GAMMA_O) - pow(r, (GAMMA_O + 1.0) / GAMMA_O)));
}

static Ox gox(double pc, const double *x) {
    Ox o = {0};
    double d = (D_GOX_IN + x[1]) * INCH;
    double cda = x[5] * N_GOX * 0.25 * M_PI * d * d;
    if (x[8] - CHECK_CRACK_PA <= pc) {
        o.p_man = pc; o.rho = pc / (R_O * T_O); return o;
    }
    double rc = pow(2.0 / (GAMMA_O + 1.0), GAMMA_O / (GAMMA_O - 1.0));
    double pm = x[8] - CHECK_CRACK_PA;
    for (int it = 0; it < 50; ++it) {
        double md = cda * gas_flux(pm, pc, rc);
        double pn = x[8] - CHECK_CRACK_PA - line_dp(md, pm / (R_O * T_O), MU_GOX, D_GOX_LINE, K_GOX_LINE);
        if (fabs(pn - pm) < 1e-3) { pm = pn; break; }
        pm = 0.5 * (pm + pn);
    }
    o.mdot = cda * gas_flux(pm, pc, rc);
    o.p_man = pm; o.dp = pm - pc; o.pr = pc / pm;
    o.choked = o.pr < rc;
    double r = fmax(o.pr, rc);
    double pe = r * pm;
    double te = T_O * pow(r, (GAMMA_O - 1.0) / GAMMA_O);
    o.mach = sqrt(fmax(2.0 / (GAMMA_O - 1.0) * (pow(r, -(GAMMA_O - 1.0) / GAMMA_O) - 1.0), 0.0));
    o.u = o.mach * sqrt(GAMMA_O * R_O * te);
    o.rho = pe / (R_O * te);
    return o;
}

static int locate(const double *g, int n, double v) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (g[mid] <= v) lo = mid + 1; else hi = mid;
    }
    int i = lo - 1;
    if (i > n - 2) i = n - 2;
    if (i < 0) i = 0;
    return i;
}

static double interp(Table *t, int k, double of, double pc) {
    if (!(of >= t->of[0] && of <= t->of[t->no - 1])) { t->err = 3; return NAN; }
    if (!(pc >= t->pc[0] && pc <= t->pc[t->np - 1])) { t->err = 4; return NAN; }
    int i = locate(t->of, t->no, of), j = locate(t->pc, t->np, pc);
    double a = (of - t->of[i]) / (t->of[i + 1] - t->of[i]);
    double b = (pc - t->pc[j]) / (t->pc[j + 1] - t->pc[j]);
    const double *v = t->tab + k * t->no * t->np;
    int n = t->np;
    return (1 - a) * ((1 - b) * v[i*n+j] + b * v[i*n+j+1])
         + a * ((1 - b) * v[(i+1)*n+j] + b * v[(i+1)*n+j+1]);
}

typedef struct {
    Table *t;
    const double *x;
    double rho, mu, at;
    Fuel f; Ox o;
} Ctx;

static double throat_pc(Ctx *c, double pc) {
    c->f = diesel(pc, c->x, c->rho, c->mu);
    c->o = gox(pc, c->x);
    double mt = c->f.mdot + c->o.mdot;
    if (mt <= 0.0) return 0.0;
    double of = c->f.mdot > 0.0 ? c->o.mdot / c->f.mdot : INFINITY;
    double cs = interp(c->t, 1, of, pc);
    return mt * c->x[10] * cs / (c->x[6] * c->at);
}

static double wall(const double *g, double pc, double cs, double dtm, double ri, double thick,
                   double ar, double mach, double rho, double cp, double kw, double dtrc) {
    enum { N = 25 };
    const double SB = 5.670374419e-8, tinit = 293.15, dt = 0.05;
    double r[N], rf[N+1], cap[N], G[N-1], T[N], diag[N], rhs[N], upper[N], dd[N];
    double t0 = g[0], gam = g[2];
    double rec = pow(g[8], 1.0 / 3.0), gm1 = gam - 1.0;
    double taw = t0 * (1.0 + 0.5 * rec * gm1 * mach * mach) / (1.0 + 0.5 * gm1 * mach * mach);
    double mt = 1.0 + 0.5 * gm1 * mach * mach;
    double base = (0.026 / pow(dtm, 0.2)) * (pow(g[6], 0.2) * g[9] / pow(g[8], 0.6))
                  * pow(pc / cs, 0.8) * pow(dtrc, 0.1) * pow(ar, 0.9);
    double dr = thick / (N - 1);
    for (int i = 0; i < N; ++i) { r[i] = ri + i * dr; T[i] = tinit; }
    r[N-1] = ri + thick;
    rf[0] = r[0]; rf[N] = r[N-1];
    for (int i = 1; i < N; ++i) rf[i] = 0.5 * (r[i-1] + r[i]);
    for (int i = 0; i < N; ++i) cap[i] = rho * cp * M_PI * (rf[i+1]*rf[i+1] - rf[i]*rf[i]);
    for (int i = 0; i < N-1; ++i) G[i] = 2.0 * M_PI * rf[i+1] * kw / dr;
    double ain = 2.0 * M_PI * r[0], aout = 2.0 * M_PI * r[N-1];
    double peak = tinit;
    for (int step = 0; step < 600; ++step) {
        double ti = T[0], to = T[N-1];
        double sig = pow(0.5 * (ti / t0) * mt + 0.5, -0.68) * pow(mt, -0.12);
        double hg = base * sig;
        double hri = 0.80 * SB * (t0*t0 + ti*ti) * (t0 + ti);
        double hro = 0.30 * SB * (to*to + tinit*tinit) * (to + tinit);
        for (int i = 0; i < N; ++i) {
            diag[i] = cap[i] / dt;
            if (i > 0) diag[i] += G[i-1];
            if (i < N-1) diag[i] += G[i];
            rhs[i] = (cap[i] / dt) * T[i];
        }
        diag[0] += ain * (hg + hri);
        rhs[0] += ain * (hg * taw + hri * t0);
        diag[N-1] += aout * (10.0 + hro);
        rhs[N-1] += aout * (10.0 + hro) * tinit;

        upper[0] = -G[0] / diag[0];
        dd[0] = rhs[0] / diag[0];
        for (int i = 1; i < N; ++i) {
            double den = diag[i] + G[i-1] * upper[i-1];
            upper[i] = i < N-1 ? -G[i] / den : 0.0;
            dd[i] = (rhs[i] + G[i-1] * dd[i-1]) / den;
        }
        T[N-1] = dd[N-1];
        for (int i = N-2; i >= 0; --i) T[i] = dd[i] - upper[i] * T[i+1];
        if (T[0] > peak) peak = T[0];
    }
    return peak;
}

static void solve_one(Table *t, const double *x, double *y, int walls) {
    double rho = x[11] + DRHO_DT * (x[9] - 15.0);
    double tc = fmin(fmax(x[9], 10.0), 40.0);
    int mi = (int)floor((tc - 10.0) / 10.0);
    if (mi > 2) mi = 2;
    double mu_vals[4] = {6.0326, 4.4306, 3.4037, 2.6904};
    double frac = (tc - (10.0 + 10.0 * mi)) / 10.0;
    double muv = mu_vals[mi] + frac * (mu_vals[mi+1] - mu_vals[mi]);
    double mu15 = 0.5 * (6.0326 + 4.4306);
    double mu = MU_DIESEL_NOM * exp(log(muv) - log(mu15));

    double dtm = (D_THROAT_IN + x[2]) * INCH + x[3] * 1e-3;
    Ctx c = {0};
    c.t = t; c.x = x; c.rho = rho; c.mu = mu;
    c.at = 0.25 * M_PI * dtm * dtm;

    double lo = 2.0e5, hi = 9.9e5;
    double flo = throat_pc(&c, lo) - lo;
    if (!t->err && flo <= 0.0) t->err = 1;
    double fhi = 0.0;
    if (!t->err) {
        fhi = throat_pc(&c, hi) - hi;
        if (!t->err && fhi >= 0.0) t->err = 2;
    }
    double pc = NAN;
    if (!t->err) {
        /* Safeguarded Illinois iteration on the pressure residual. */
        int side = 0;
        double a = lo, b = hi, fa = flo, fb = fhi;
        for (int it = 0; it < 200; ++it) {
            if (it % 10 == 9) pc = 0.5 * (a + b);
            else pc = (a * fb - b * fa) / (fb - fa);
            if (!(pc > a && pc < b)) pc = 0.5 * (a + b);
            double fp = throat_pc(&c, pc) - pc;
            if (t->err) break;
            if (fabs(fp) < 1e-5 || b - a < 1e-5) break;
            if (fp > 0.0) {
                a = pc; fa = fp;
                if (side == -1) fb *= 0.5;
                side = -1;
            } else {
                b = pc; fb = fp;
                if (side == 1) fa *= 0.5;
                side = 1;
            }
        }
    }
    if (!t->err) {
        throat_pc(&c, pc);
        for (int k = 0; k < 3; ++k) pc = throat_pc(&c, pc);
    }
    double g[10];
    double mf = c.f.mdot, mo = c.o.mdot, mt = mf + mo, of = mo / mf;
    if (!t->err) for (int k = 0; k < 10; ++k) g[k] = interp(t, k, of, pc);
    if (t->err) {
        for (int k = 0; k < NOUT; ++k) y[k] = NAN;
        y[NOUT-1] = t->err;
        return;
    }
    double rc = pow(2.0 / (GAMMA_O + 1.0), GAMMA_O / (GAMMA_O - 1.0));
    double cs = x[10] * g[1];
    double ac = 0.25 * M_PI * DC_RING * DC_RING;
    double q = mt * mt / (2.0 * g[5] * ac * ac);

    double gam = g[2];
    double dh = g[3] * g[0] * (1.0 - pow(1.0 / (pc / PATM), (gam - 1.0) / gam));
    double c0 = sqrt(2.0 * dh);
    double ub = M_PI * (5.75 * INCH) * 12500.0 / 60.0;
    double uc = ub / c0;
    double eta = fmax(0.0, 2.0 * (1.0 + 0.90) * uc * (0.95 * cos(18.0 * M_PI / 180.0) - uc));
    double pisen = mt * dh;

    y[0] = pc / 1e5;
    y[1] = of;
    y[2] = mf;
    y[3] = mo;
    y[4] = mt;
    y[5] = g[0];
    y[6] = c.f.dp / 1e5;
    y[7] = c.f.dp / pc;
    y[8] = c.f.p_man / 1e5;
    y[9] = c.o.dp / 1e5;
    y[10] = c.o.p_man / 1e5;
    y[11] = c.o.mach;
    y[12] = c.o.pr - rc;
    y[13] = c.o.choked;
    y[14] = (c.o.rho * c.o.u * c.o.u) / (c.f.rho * c.f.u * c.f.u);
    y[15] = K_RING * q / 1e5;
    y[16] = K_RING * q / pc;
    y[17] = pisen * eta * 0.85 / 1e3;
    y[18] = pisen / 1e3;
    y[19] = c.o.dp / pc;
    y[20] = g[5] * PIPE_AREA * CHAMBER_LENGTH / mt * 1e3;
    y[21] = PIPE_AREA * CHAMBER_LENGTH / c.at;

    if (walls) {
        double ar = c.at / PIPE_AREA;
        double ratio = PIPE_AREA / (x[6] * c.at);
        double a = 1e-6, b = 1.0 - 1e-9, mach = 1.0;
        if (ratio != 1.0) {
            for (int it = 0; it < 60; ++it) {
                mach = 0.5 * (a + b);
                double v = (1.0 / mach) * pow((2.0 / (gam + 1.0)) * (1.0 + 0.5 * (gam - 1.0) * mach * mach),
                                               (gam + 1.0) / (2.0 * (gam - 1.0))) - ratio;
                if (v > 0.0) a = mach; else b = mach;
            }
            mach = 0.5 * (a + b);
        }
        y[22] = wall(g, pc, cs, dtm, 0.5 * PIPE_ID, PIPE_WALL, ar, mach, RHO304, CP304, K304, 1.0);
        y[23] = wall(g, pc, cs, dtm, 0.5 * PIPE_ID, PIPE_WALL, ar, mach, RHO316, CP316, K316, 1.0);
        y[24] = wall(g, pc, cs, dtm, 0.5 * dtm, 0.25 * INCH, 1.0, 1.0, RHO304, CP304, K304, 4.0 / 3.0);
    } else {
        y[22] = y[23] = y[24] = NAN;
    }
    y[25] = PATM / pc <= pow(2.0 / (gam + 1.0), gam / (gam - 1.0)) ? 1.0 : 0.0;
    y[NOUT-1] = 0.0;
}

void solve_batch(int n, const double *x, double *y, const double *of, const double *pc,
                 const double *tab, int no, int np, int walls, int workers) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 16) num_threads(workers)
#endif
    for (int i = 0; i < n; ++i) {
        Table t = {of, pc, tab, no, np, 0};
        solve_one(&t, x + i * NIN, y + i * NOUT, walls);
    }
}
