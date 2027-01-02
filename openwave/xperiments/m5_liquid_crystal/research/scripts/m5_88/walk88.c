/* A charge that goes by steps with the speed of light, summed over all paths, in real time.

Each path has three factors and no other: light's phase, exp(-i int V dt + i q int A.dx); half a turn
of the line with every turn of its step, so that the part of the wave with sigma_a = +1 steps along
+a and the part with -1 along -a (right-handed; left-handed the opposite); and -i m dt for each
passage from one hand to the other. Cells of edge h, one step in time is h. The wave is psi[hand][spin].

Arrays: psi 4 n^3 complex floats (hand, spin, x, y, z); pot n^3 floats, V; ux, uy n^2 complex floats,
the phase of a step +x from (x, y) and of a step +y (a field along z); edge n^3 floats, 1 inside and
less near the walls, where the wave is taken out.
*/
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef float complex cf;

/* the clock: exp(-i m dt) takes each hand to the other */
static void tick(long n3, cf *p, double m, double dt)
{
    const float c = cos(m * dt);
    const cf s = -I * sin(m * dt);
#pragma omp parallel for schedule(static)
    for (long i = 0; i < n3; i++)
        for (int k = 0; k < 2; k++) {
            const cf r = p[k * n3 + i], l = p[(2 + k) * n3 + i];
            p[k * n3 + i] = c * r + s * l;
            p[(2 + k) * n3 + i] = c * l + s * r;
        }
}

/* light's phase exp(-i V dt) */
static void light(long n3, cf *p, const float *v, double dt)
{
#pragma omp parallel for schedule(static)
    for (long i = 0; i < n3; i++) {
        const float a = v[i] * dt;
        const cf w = cosf(a) - I * sinf(a);
        for (int k = 0; k < 4; k++) p[k * n3 + i] *= w;
    }
}

/* one step along the axis a for both hands: q is filled from p */
static void along(int n, const cf *p, cf *q, int a, const cf *ux, const cf *uy, int opposite)
{
    const long n3 = (long)n * n * n, d = a == 0 ? (long)n * n : a == 1 ? n : 1;
#pragma omp parallel for schedule(static)
    for (int x = 0; x < n; x++)
        for (int y = 0; y < n; y++) {
            const cf *u = a == 0 ? ux : uy;
            const int at = a == 0 ? x : y;
            const cf here = a == 2 ? 1 : u[x * n + y];
            const cf back = a == 2 ? 1 : at == 0 ? 0 : a == 0 ? u[(x - 1) * n + y] : u[x * n + y - 1];
            for (int hand = 0; hand < 2; hand++) {
                const cf *p0 = p + 2 * hand * n3, *p1 = p0 + n3;
                cf *q0 = q + 2 * hand * n3, *q1 = q0 + n3;
                for (int z = 0; z < n; z++) {
                    const long i = ((long)x * n + y) * n + z;
                    const int k = a == 2 ? z : at;
                    const cf f0 = k ? p0[i - d] * back : 0, f1 = k ? p1[i - d] * back : 0;
                    const cf g0 = k < n - 1 ? p0[i + d] * conjf(here) : 0;
                    const cf g1 = k < n - 1 ? p1[i + d] * conjf(here) : 0;
                    /* f comes from the cell before, by a step +; g from the one after, by a step - */
                    const cf *up0 = &f0, *up1 = &f1, *dn0 = &g0, *dn1 = &g1;
                    if (hand && opposite) { up0 = &g0; up1 = &g1; dn0 = &f0; dn1 = &f1; }
                    if (a == 0) {
                        const cf s = (*up0 + *up1) / 2, t = (*dn0 - *dn1) / 2;
                        q0[i] = s + t;
                        q1[i] = s - t;
                    } else if (a == 1) {
                        const cf s = (*up0 - I * *up1) / 2, t = (*dn0 + I * *dn1) / 2;
                        q0[i] = s + t;
                        q1[i] = I * (s - t);
                    } else {
                        q0[i] = *up0;
                        q1[i] = *dn1;
                    }
                }
            }
        }
}

/* what goes over in the step along a that is next: cur gets (up - down), o[0..2] half of r x cur,
   r in cells from the middle of the box */
static void flow(int n, const cf *p, int a, double *o, float *cur, int opposite)
{
    const long n3 = (long)n * n * n;
    double l0 = 0, l1 = 0, l2 = 0;
#pragma omp parallel for schedule(static) reduction(+ : l0, l1, l2)
    for (int x = 0; x < n; x++)
        for (int y = 0; y < n; y++)
            for (int z = 0; z < n; z++) {
                const long i = ((long)x * n + y) * n + z;
                const double X = x - (n - 1) / 2., Y = y - (n - 1) / 2., Z = z - (n - 1) / 2.;
                double c = 0;
                for (int hand = 0; hand < 2; hand++) {
                    const cf f = p[2 * hand * n3 + i], g = p[(2 * hand + 1) * n3 + i], w = conjf(f) * g;
                    const double s = a == 0 ? 2 * crealf(w) : a == 1 ? 2 * cimagf(w) : crealf(f * conjf(f) - g * conjf(g));
                    c += hand && opposite ? -s : s;
                }
                if (a == 0) { l1 += Z * c / 2; l2 -= Y * c / 2; }
                if (a == 1) { l0 -= Z * c / 2; l2 += X * c / 2; }
                if (a == 2) { l0 += Y * c / 2; l1 -= X * c / 2; }
                if (cur) cur[a * n3 + i] += c;
            }
    o[0] += l0; o[1] += l1; o[2] += l2;
}

/* steps first .. first+count-1. The order of the three axes alternates, xyz and zyx */
void walk(int n, cf *p, cf *q, const float *v, const cf *ux, const cf *uy, const float *edge, double m,
          double h, int opposite, long first, long count, double *area, float *cur)
{
    const long n3 = (long)n * n * n;
    for (long t = first; t < first + count; t++) {
        tick(n3, p, m, h / 2);
        for (int j = 0; j < 3; j++) { /* light's phase runs along, a third of it with each axis */
            if (v) light(n3, p, v, h / 6);
            const int a = t % 2 ? 2 - j : j;
            if (area) flow(n, p, a, area, cur, opposite);
            along(n, p, q, a, ux, uy, opposite);
            cf *w = p; p = q; q = w;
            if (v) light(n3, p, v, h / 6);
        }
        tick(n3, p, m, h / 2);
        if (edge)
#pragma omp parallel for schedule(static)
            for (long i = 0; i < n3; i++)
                for (int k = 0; k < 4; k++) p[k * n3 + i] *= edge[i];
        cf *w = p; p = q; q = w; /* three passes: the wave lies in the other array */
#pragma omp parallel for schedule(static)
        for (int k = 0; k < 4; k++) memcpy(p + k * n3, q + k * n3, n3 * sizeof(cf));
    }
}

/* <a|b>, the same with b mirrored at the middle of the box (hands change place), the sum |b|^2 */
void overlap(int n, const cf *a, const cf *b, double *o)
{
    const long n3 = (long)n * n * n;
    double r = 0, i = 0, mr = 0, mi = 0, w = 0;
#pragma omp parallel for schedule(static) reduction(+ : r, i, mr, mi, w)
    for (long x = 0; x < n3; x++)
        for (int k = 0; k < 4; k++) {
            const cf c = conjf(a[k * n3 + x]), d = b[k * n3 + x];
            const cf e = c * d, f = c * b[((k + 2) % 4) * n3 + n3 - 1 - x];
            r += crealf(e); i += cimagf(e); mr += crealf(f); mi += cimagf(f);
            w += crealf(d) * crealf(d) + cimagf(d) * cimagf(d);
        }
    o[0] = r; o[1] = i; o[2] = mr; o[3] = mi; o[4] = w;
}

/* the sum of psi+ sigma psi, and of |psi|^2 */
void spins(int n, const cf *p, double *o)
{
    const long n3 = (long)n * n * n;
    double s0 = 0, s1 = 0, s2 = 0, w = 0;
#pragma omp parallel for schedule(static) reduction(+ : s0, s1, s2, w)
    for (long i = 0; i < n3; i++)
        for (int hand = 0; hand < 2; hand++) {
            const cf a = p[2 * hand * n3 + i], b = p[(2 * hand + 1) * n3 + i], c = conjf(a) * b;
            const double na = crealf(a * conjf(a)), nb = crealf(b * conjf(b));
            s0 += 2 * crealf(c); s1 += 2 * cimagf(c); s2 += na - nb; w += na + nb;
        }
    o[0] = s0; o[1] = s1; o[2] = s2; o[3] = w;
}

/* the wave in spherical shells of `bins` equal widths w (in cells) round the middle: sums over the
   cells of a shell of the parts that turn like S1/2, P1/2 and P3/2. o[kind][spin][bin][re, im], then
   the number of cells of each shell, then the sum |psi|^2 of the whole box. In each kind the spin is
   the one that the part has far from every other kind: up and down
   kind 0: right + left                        (S1/2, even under a mirror)
   kind 1: right - left                        (the small part of P1/2, odd)
   kind 2: (x -+ iy)/r (right + left)          (P3/2 with its turn along or against z, odd) */
void shells(int n, const cf *p, int bins, double w, double *o)
{
    const long n3 = (long)n * n * n, m = 13L * bins + 1;
    for (long i = 0; i < m; i++) o[i] = 0;
#pragma omp parallel
    {
        double *a = calloc(m, sizeof(double));
#pragma omp for schedule(static)
        for (int x = 0; x < n; x++)
            for (int y = 0; y < n; y++)
                for (int z = 0; z < n; z++) {
                    const long i = ((long)x * n + y) * n + z;
                    const double X = x - (n - 1) / 2., Y = y - (n - 1) / 2., Z = z - (n - 1) / 2.;
                    const double r = sqrt(X * X + Y * Y + Z * Z);
                    for (int k = 0; k < 4; k++) a[m - 1] += crealf(p[k * n3 + i] * conjf(p[k * n3 + i]));
                    const int j = r / w;
                    if (j >= bins) continue;
                    a[12L * bins + j] += 1;
                    for (int s = 0; s < 2; s++) {
                        const double complex R = p[s * n3 + i], L = p[(2 + s) * n3 + i];
                        const double complex v[3] = {R + L, R - L, (R + L) * (X + (s ? I : -I) * Y) / r};
                        for (int k = 0; k < 3; k++) {
                            a[2 * ((2L * k + s) * bins + j)] += creal(v[k]);
                            a[2 * ((2L * k + s) * bins + j) + 1] += cimag(v[k]);
                        }
                    }
                }
#pragma omp critical
        for (long i = 0; i < m; i++) o[i] += a[i];
        free(a);
    }
}
