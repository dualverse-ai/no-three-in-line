/* Independent floating-point audit. Walk grid intersections in arclength,
   insert the two clock-level crossings, and classify each resulting segment
   by evaluating the original clock at its midpoint. */
#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>

#ifndef N
#define N 20
#endif

enum { ANGLES = 65536, SCREEN_POINTS = (4*N+1)*(4*N+2)/2,
       MAX_POINTS = SCREEN_POINTS > 4096 ? SCREEN_POINTS : 4096 };
static double rho[N][N], vx[ANGLES], vy[ANGLES];

static double norm2(double x, double y) {
    return (1-x)*(1-x) + (1-y)*(1-y);
}

static int cell(double x) {
    return (int)fmin(N-1, fmax(0, floor(N*x)));
}

static double ray(double x, double y, double dx, double dy) {
    if (dx == 0) {
        if (x < 0 || x > 1) return 0;
        /* On a vertical line the earlier segment lies below the pivot. */
        int i = cell(x);
        double mass = 0;
        for (int j = 0; j < N; ++j) {
            double start = (double)j/N;
            if (start >= y) break;
            double end = fmin(y, (double)(j+1)/N);
            mass += (end-start)*rho[i][j];
        }
        return mass;
    }
    double tx[] = {-x/dx, (1-x)/dx}, ty[] = {-y/dy, (1-y)/dy};
    double left = fmax(fmin(tx[0],tx[1]), fmin(ty[0],ty[1]));
    double right = fmin(fmax(tx[0],tx[1]), fmax(ty[0],ty[1]));
    if (right <= left) return 0;
    double t = left, level = norm2(x,y), total = 0;
    double second = 2*((1-x)*dx + (1-y)*dy)/(dx*dx + dy*dy);
    int i = cell(x+t*dx), j = cell(y+t*dy);
    int sx = dx > 0 ? 1 : -1, sy = dy > 0 ? 1 : -1;
    while (t < right && i >= 0 && i < N && j >= 0 && j < N) {
        double a = ((double)(i+(sx>0))/N-x)/dx;
        double b = ((double)(j+(sy>0))/N-y)/dy;
        double end = fmin(right, fmin(a,b));
        if (end > t) {
            double u = fmin(end,fmax(t,fmin(0,second)));
            double v = fmin(end,fmax(t,fmax(0,second)));
            double cuts[] = {t,u,v,end};
            for (int k = 0; k < 3; ++k) {
                double mid = (cuts[k]+cuts[k+1])/2;
                if (norm2(x+mid*dx, y+mid*dy) > level)
                    total += (cuts[k+1]-cuts[k])*rho[i][j];
            }
        }
        if (end >= right) break;
        if (a <= b) i += sx;
        if (b <= a) j += sy;
        t = fmax(t,end);
    }
    return total;
}

static int read_integer(intmax_t lo, intmax_t hi, intmax_t *out) {
    char token[sizeof(intmax_t) * CHAR_BIT + 2];
    size_t length = 0;
    int c;
    do c = getchar(); while (isspace(c));
    while (c != EOF && !isspace(c)) {
        if (c == '\0' || length == sizeof token - 1) return 0;
        token[length++] = (char)c;
        c = getchar();
    }
    token[length] = '\0';
    char *end;
    errno = 0;
    intmax_t value = strtoimax(token, &end, 10);
    if (errno == ERANGE || end == token || *end != '\0' || value < lo || value > hi)
        return 0;
    *out = value;
    return 1;
}

int main(void) {
    const double pi = acos(-1.0);
    intmax_t value;
    if (!read_integer(1, ANGLES, &value)) return 2;
    int angles = (int)value;
    for (int a = 0; a < angles; ++a) {
        if (2*a + 1 == angles) {
            vx[a] = 0;
            vy[a] = 1;
        } else {
            double angle = pi*(a+0.5)/angles;
            vx[a] = cos(angle);
            vy[a] = sin(angle);
        }
    }
    double denom;
    if (scanf("%lf", &denom) != 1 || denom <= 0) return 2;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            if (scanf("%lf", &rho[i][j]) != 1) return 2;
            rho[i][j] /= denom;
        }
    if (!read_integer(1, MAX_POINTS, &value)) return 2;
    int count = (int)value;
    double x[MAX_POINTS], y[MAX_POINTS], out[MAX_POINTS];
    for (int i = 0; i < count; ++i)
        if (scanf("%lf%lf", &x[i], &y[i]) != 2) return 2;
    #pragma omp parallel for schedule(dynamic, 4)
    for (int p = 0; p < count; ++p) {
        double sum = 0;
        for (int a = 0; a < angles; ++a) {
            double m = ray(x[p],y[p],vx[a],vy[a]);
            sum += m*m;
        }
        out[p] = 3*sum/(pi*angles);
    }
    for (int p = 0; p < count; ++p) printf("%.15g\n", out[p]);
    return 0;
}
