#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>

#ifndef N
#define N 20
#endif
_Static_assert(N == 20 || N == 24, "Only 20 and 24 cells per axis are supported");

enum { W = 1 << 22, Q = N * W, MAX_DENOM = 100000, MAX_NUM = 8 * MAX_DENOM,
       K_SCALE = 1000000000, POINT_STEPS = 8192, RECIP_BITS = 22,
       RECIP = 1 << RECIP_BITS, MASS_UNIT = 1024,
       START_DEPTH = 4, MAX_DEPTH = 18, TILES = 1 << START_DEPTH,
       TILE = Q / TILES, MAX_BOXES_PER_TILE = 25000 };
typedef int64_t Int;
typedef __int128 Wide;
typedef struct { Int x, y, X, Y; } Box;
typedef struct { Int lo[N+1], hi[N+1]; } Crossings;
typedef struct { Int constant, shift, height; } AffineMass;
typedef struct { Int leaves, boxes, bound; int deepest; } Cover;
static Int jump[2][N][N+1], density[2][N][N+2];
static Int denom, ceiling_mass;

/* The input gates and the slope/depth caps give these intermediate bounds.
   In each of two tails, a column has one baseline and at most N+1 jumps.
   Include constant, shift*x and height-shift*y together in the affine cap. */
_Static_assert((Wide)Q * POINT_STEPS * RECIP + Q + RECIP < INT64_MAX,
               "Crossing products fit int64");
_Static_assert((Wide)4 * Q * POINT_STEPS * POINT_STEPS < INT64_MAX,
               "Root products fit int64");
#define AFFINE_CAP ((Wide)8 * N * (N+2) * MAX_NUM * Q)
_Static_assert(AFFINE_CAP < INT64_MAX, "Affine coefficients fit int64");
#define MAX_MASS_TICKS ((Wide)MAX_NUM * Q / MASS_UNIT + 1)
_Static_assert((Wide)4 * POINT_STEPS * MAX_MASS_TICKS * MAX_MASS_TICKS * 303963570
               < ((Wide)1 << 124), "Kernel numerator fits int128");
_Static_assert((Wide)POINT_STEPS * (Q / MASS_UNIT) * MAX_DENOM
               * (Q / MASS_UNIT) * MAX_DENOM < ((Wide)1 << 124),
               "Kernel denominator fits int128");
_Static_assert(Q % MASS_UNIT == 0, "Exact mass rescaling denominator");
_Static_assert(Q % (1 << MAX_DEPTH) == 0, "Exact spatial bisection");

static inline Int min(Int a, Int b) { return a < b ? a : b; }
static inline Int max(Int a, Int b) { return a > b ? a : b; }
static inline Int clamp(Int a) { return min(Q, max(0, a)); }
static inline Int floor_div(Int a, Int b) { return a / b - (a % b < 0); }
static inline Int ceil_div(Int a, Int b) { return a / b + (a % b > 0); }

static void crossings(Crossings *c, Box b, Int k, Int steps, int negative) {
    /* Reflect the secondary coordinate for m < 0. Crossings are increasing
       in their grid-line index for any positive reflected slope. The bin
       at k=0 bounds all positive slopes arbitrarily close to zero. */
    Int y = negative ? Q-b.Y : b.y, Y = negative ? Q-b.y : b.Y;
    Int low = steps*RECIP/(k+1), high = k ? ceil_div(steps*RECIP,k) : 0;
    for (int j = 0; j <= N; ++j) {
        Int d = j*W-Y, D = j*W-y;
        c->lo[j] = k == 0 && d < 0 ? 0 :
                   clamp(b.x + floor_div(d * (d < 0 ? high : low), RECIP));
        c->hi[j] = k == 0 && D > 0 ? Q :
                   clamp(b.X + ceil_div(D * (D > 0 ? high : low), RECIP));
    }
}

/* In each column the reflected density is its baseline plus signed steps.
   A jump at c contributes its height times (right-max(left,c))_+.
   Retain fully contained crossings in a shared affine expression, so
   opposite-signed jumps see the same x0, reflected y0, and slope. */
static void accumulate(const Crossings *c, Int a, Int b, int negative,
                       int upper, AffineMass *total) {
    if (a >= b) return;
    int j = 0;
    for (int i = a/W; i < N && i*W < b; ++i) {
        Int left = max(a, i*W), right = min(b, (i+1)*W);
        while (j <= N && c->hi[j] <= left) ++j;
        total->constant += density[negative][i][j] * (right-left);
        for (int z = j; z <= N && c->lo[z] < right; ++z) {
            Int d = jump[negative][i][z];
            if (c->lo[z] > left && c->hi[z] <= right && c->hi[z] < Q) {
                total->constant += d * right;
                total->shift -= d;
                total->height -= d * z * W;
            } else {
                Int cross = ((d >= 0) == upper) ? c->lo[z] : c->hi[z];
                total->constant += d * max(0, right - max(left, cross));
            }
        }
    }
}

static Int line_mass(const Crossings *c, Box b, Int first, Int second,
                     Int k, Int steps, int negative, int upper) {
    AffineMass affine = {0,0,0};
    if (first >= second) accumulate(c, 0, Q, negative, upper, &affine);
    else {
        accumulate(c, 0, first, negative, upper, &affine);
        accumulate(c, second, Q, negative, upper, &affine);
    }
    Int y = negative ? Q-b.Y : b.y, Y = negative ? Q-b.y : b.Y;
    Int x = (affine.shift >= 0) == upper ? b.X : b.x;
    Int value = affine.constant + affine.shift*x;
    Int h = affine.height - affine.shift*((affine.shift <= 0) == upper ? Y : y);
    if (h != 0) {
        Int divisor = ((h > 0) == upper) ? k : k+1;
        if (divisor == 0) return upper ? ceiling_mass : 0;
        Wide product = (Wide)h*steps;
        Wide rounded = value + product/divisor;
        if (product % divisor != 0 && ((product > 0) == upper))
            rounded += upper ? 1 : -1;
        if (rounded <= 0) return 0;
        if (rounded >= ceiling_mass) return ceiling_mass;
        return (Int)rounded;
    }
    return min(ceiling_mass, max(value, 0));
}

/* For m=-s, x* = 1 + ((1-s*s)*(1-x0)-2*s*(1-y0))/(1+s*s).
   On [0,1] both (1-s*s)/(1+s*s) and -2*s/(1+s*s) decrease.
   Thus the root decreases with x0 and s, and increases with y0.
   Apply the floor or ceiling to the complete nonnegative-denominator
   rational, clipping in its numerator before division. */
static Int root_bound(Int x, Int y, Int k, Int steps, int upper) {
    Int squares = steps*steps, kk = k*k;
    Int divisor = squares + kk;
    Int value = Q*divisor + (squares-kk)*(Q-x) - 2*k*steps*(Q-y);
    value = max(0, min(Q*divisor, value));
    return upper ? ceil_div(value, divisor) : value/divisor;
}

static Wide chart(Box b, Int steps, int upper) {
    Wide sum = 0;
    for (Int k = 0; k < steps; ++k) {
        for (int negative = 0; negative <= 1; ++negative) {
            Crossings c;
            crossings(&c, b, k, steps, negative);
            /* For m>=0, x*>=1 because (1-m*m)*(1-x0)+2*m*(1-y0)>=0. */
            Int first = upper ? b.X : b.x, second = Q;
            if (negative) {
                Int lo = root_bound(b.X, b.y, k+1, steps, 0);
                Int hi = root_bound(b.x, b.Y, k, steps, 1);
                first = upper ? min(b.X, hi) : min(b.x, lo);
                second = upper ? max(b.x, lo) : max(b.X, hi);
            }
            Int mass = line_mass(&c, b, first, second, k, steps, negative, upper);
            mass = upper ? ceil_div(mass, MASS_UNIT) : mass/MASS_UNIT;
            sum += (Wide)mass*mass;
        }
    }
    return sum;
}

static Int kernel(Box b, Int steps, int upper) {
    Wide sum = chart(b, steps, upper) + chart((Box){b.y,b.x,b.Y,b.X}, steps, upper);
    /* Python verifies the Machin-derived bounds on 3/pi^2. */
    Wide numerator = sum * (upper ? 303963570 : 303963540);
    Wide scale = (Wide)(Q / MASS_UNIT) * denom;
    Wide denominator = steps * scale * scale;
    return (Int)((numerator + (upper ? denominator-1 : 0))/denominator);
}

static int cover(Box b, int depth, Cover *result) {
    /* Square boxes touching the diagonal only at a corner can be discarded.
       Every diagonal point belongs to a retained closed box on the diagonal. */
    if (b.X <= b.y) return 1;
    ++result->boxes;
    Int steps = 4LL << min(depth, 8);
    if (depth >= 11) steps <<= 1;
    if (depth >= 14) steps <<= 1;
    if (depth >= 16) steps <<= 1;
    Int upper = kernel(b, steps, 1);
    if (upper <= 998000000) {
        result->bound = max(result->bound, upper);
        result->deepest = max(result->deepest, depth);
        ++result->leaves;
        return 1;
    }
    if (depth == MAX_DEPTH || result->boxes >= MAX_BOXES_PER_TILE) {
        fprintf(stderr, "Unresolved [%lld,%lld]x[%lld,%lld] / %d, upper %lld / %d\n",
                (long long)b.x, (long long)b.X, (long long)b.y, (long long)b.Y, Q,
                (long long)upper, K_SCALE);
        return 0;
    }
    Int x = (b.x+b.X)/2, y = (b.y+b.Y)/2;
    return cover((Box){b.x,b.y,x,y}, depth+1, result) &&
           cover((Box){x,b.y,b.X,y}, depth+1, result) &&
           cover((Box){b.x,y,x,b.Y}, depth+1, result) &&
           cover((Box){x,y,b.X,b.Y}, depth+1, result);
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

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    intmax_t value;
    if (!read_integer(1, MAX_DENOM, &value)) return 2;
    denom = value;
    Int rho[N][N];
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (!read_integer(0, 8*denom, &value)) return 2;
            rho[i][j] = value;
            ceiling_mass = max(ceiling_mass, value*Q);
        }
    }
    for (int negative = 0; negative <= 1; ++negative) {
        for (int i = 0; i < N; ++i) {
            Int prev = 0;
            for (int j = 0; j < N; ++j) {
                Int current = rho[i][negative ? N-1-j : j];
                if (rho[i][j] != rho[j][i]) return 2;
                jump[negative][i][j] = current - prev;
                density[negative][i][j+1] = current;
                prev = current;
            }
            jump[negative][i][N] = -prev;
        }
    }
    if (strcmp(argv[1], "points") == 0) {
        if (!read_integer(1, 4096, &value)) return 2;
        int count = (int)value;
        Box points[4096];
        Int lower[4096], upper[4096];
        for (int i = 0; i < count; ++i) {
            intmax_t x, y;
            if (!read_integer(0, Q, &x) || !read_integer(0, Q, &y)) return 2;
            points[i] = (Box){x,y,x,y};
        }
        #pragma omp parallel for schedule(dynamic, 4)
        for (int i = 0; i < count; ++i) {
            lower[i] = kernel(points[i], POINT_STEPS, 0);
            upper[i] = kernel(points[i], POINT_STEPS, 1);
        }
        for (int i = 0; i < count; ++i)
            printf("%lld %lld\n", (long long)lower[i], (long long)upper[i]);
        return 0;
    }
    if (strcmp(argv[1], "cover") != 0) return 2;
    Int bound = 0, boxes = 0, leaves = 0, deepest = 0;
    int passed = 1;
    #pragma omp parallel for schedule(dynamic, 1) \
        reduction(min:passed) reduction(max:bound,deepest) reduction(+:boxes,leaves)
    for (int cell = 0; cell < TILES*TILES; ++cell) {
        Int i = cell/TILES, j = cell%TILES;
        Cover result = {0,0,0,0};
        Box tile = {i*TILE, j*TILE, (i+1)*TILE, (j+1)*TILE};
        passed &= cover(tile, START_DEPTH, &result);
        bound = max(bound, result.bound);
        deepest = max(deepest, result.deepest);
        boxes += result.boxes;
        leaves += result.leaves;
    }
    if (!passed) return 1;
    printf("%lld %lld %lld %lld\n", (long long)bound, (long long)boxes,
           (long long)leaves, (long long)deepest);
    return 0;
}
