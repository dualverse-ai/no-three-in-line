/*
 * GCC/Clang: cc -O3 -std=c11 -Wall -Wextra -Werror -fopenmp
 *            quad_kernel_replay.c -o quad_kernel_replay
 * Run: ./quad_kernel_replay rho_pillar1_quad.json
 *
 * Full-square certificate by transpose, exact line loads, and nonnegative
 * row integrals. No external constants, bin bounds, or receipts are parsed
 * other than the density table and its denominator.
 */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum {
    SIDE = 20, CELL = 1 << 24, UNIT = SIDE * CELL,
    reciprocal_bits = 20, reciprocal_unit = 1 << reciprocal_bits,
    mass_unit = 4096, max_bins = 16384, initial_tiles = 16, max_depth = 19
};
typedef int64_t I;
typedef __int128 W;
typedef struct { I xlo, xhi, ylo, yhi; } Box;
typedef struct { I floor, ceil; } Enclosure;
typedef struct { I v[SIDE], prefix[SIDE+1]; } Row;
typedef struct { I num, den; } Ratio;
typedef struct { I nodes, leaves, upper; int depth; } Stats;

static I density[SIDE][SIDE];
static Row rows[2][SIDE];
static I denominator, density_cap;

_Static_assert((W)UNIT * reciprocal_unit * max_bins < INT64_MAX,
               "Crossing arithmetic fits in int64");
_Static_assert((W)8 * UNIT * max_bins * max_bins < INT64_MAX,
               "Root arithmetic fits in int64");
#define MASS_LIMIT ((W)UNIT * 800000 / mass_unit + 1)
_Static_assert((W)4 * max_bins * MASS_LIMIT * MASS_LIMIT * 303964000
               < ((W)1 << 126), "Kernel accumulator fits in int128");
_Static_assert(UNIT % mass_unit == 0, "Exact mass-unit denominator");

static inline I min(I a, I b) { return a < b ? a : b; }
static inline I max(I a, I b) { return a > b ? a : b; }
static inline I clip(I x) { return min(UNIT, max(0, x)); }
static inline I floor_div(I a, I b) { return a / b - (a % b < 0); }
static inline I ceil_div(I a, I b) { return a / b + (a % b > 0); }
static I gcd(I a, I b)
{
    while (b != 0) {
        I remainder = a % b;
        a = b;
        b = remainder;
    }
    return a;
}

static int token(FILE *in)
{
    int c;
    do c = fgetc(in); while (c == ' ' || c == '\t' || c == '\n' || c == '\r');
    return c;
}

static void expect(FILE *in, int expected)
{
    if (token(in) != expected) {
        fputs("Unexpected JSON token\n", stderr);
        exit(2);
    }
}

static void key(FILE *in, const char *name)
{
    expect(in, '"');
    for (; *name; ++name) {
        if (fgetc(in) != *name) {
            fputs("Unexpected JSON key\n", stderr);
            exit(2);
        }
    }
    if (fgetc(in) != '"') exit(2);
    expect(in, ':');
}

static I number(FILE *in)
{
    int c = token(in);
    if (c < '0' || c > '9') exit(2);
    I value = c - '0';
    c = fgetc(in);
    if (value == 0 && c >= '0' && c <= '9') {
        fputs("Leading zero in JSON integer\n", stderr);
        exit(2);
    }
    while (c >= '0' && c <= '9') {
        value = 10 * value + c - '0';
        if (value > 800000) exit(2);
        c = fgetc(in);
    }
    if (c != EOF) ungetc(c, in);
    return value;
}

static void read_density(const char *path)
{
    FILE *in = fopen(path, "r");
    if (!in) {
        perror(path);
        exit(2);
    }
    expect(in, '{');
    key(in, "M");
    if (number(in) != SIDE) exit(2);
    expect(in, ',');
    key(in, "denominator");
    denominator = number(in);
    if (denominator < 1 || denominator > 100000) exit(2);
    expect(in, ',');
    key(in, "numerators");
    expect(in, '[');
    for (int x = 0; x < SIDE; ++x) {
        if (x) expect(in, ',');
        expect(in, '[');
        for (int y = 0; y < SIDE; ++y) {
            if (y) expect(in, ',');
            density[x][y] = number(in);
            density_cap = max(density_cap, density[x][y]);
        }
        expect(in, ']');
    }
    expect(in, ']');
    expect(in, '}');
    if (token(in) != EOF || ferror(in)) exit(2);
    fclose(in);
    if (density_cap > 8 * denominator) exit(2);
    for (int y = 0; y < SIDE; ++y) {
        for (int x = 0; x < SIDE; ++x) {
            if (density[x][y] != density[y][x]) exit(2);
            rows[0][y].v[x] = density[x][y];
            rows[1][SIDE-1-y].v[x] = density[x][y];
        }
    }
    for (int sign = 0; sign < 2; ++sign)
        for (int y = 0; y < SIDE; ++y)
            for (int x = 0; x < SIDE; ++x)
                rows[sign][y].prefix[x+1] = rows[sign][y].prefix[x] +
                                           CELL * rows[sign][y].v[x];
}

static int higher(Ratio a, Ratio b)
{
    return (W)a.num * b.den > (W)b.num * a.den;
}

static void print_ratio(const char *label, Ratio r)
{
    I d = gcd(r.num, r.den);
    printf("%s %" PRId64 "/%" PRId64 " (%.12f)\n",
           label, r.num / d, r.den / d, (double)r.num / (double)r.den);
}

static Ratio line_loads(void)
{
    I axis = 0;
    for (int y = 0; y < SIDE; ++y)
        axis = max(axis, rows[0][y].prefix[SIDE] / CELL);
    Ratio best = {axis, SIDE * denominator};
    for (I height = 1; height <= 10; ++height) {
        Ratio at_height = height == 1 ? best : (Ratio){0, 1};
        for (I b = -height; b <= height; ++b) {
            if (b == 0 || gcd(height, llabs(b)) != 1) continue;
            /* In SIDE-scaled coordinates Y=(bX+c)/height.
               X crossings are integers in units of 1/|b|. */
            I sign = b > 0 ? 1 : -1;
            for (I c = -SIDE * max(b, 0); c <= SIDE * (height - min(b, 0)); ++c) {
                I mass = 0;
                for (I y = 0; y < SIDE; ++y) {
                    I a = sign * (height * y - c);
                    I z = a + sign * height;
                    for (I x = 0; x < SIDE; ++x) {
                        I left = max(min(a, z), llabs(b) * x);
                        I right = min(max(a, z), llabs(b) * (x + 1));
                        mass += density[x][y] * max(0, right - left);
                    }
                }
                Ratio r = {mass, SIDE * llabs(b) * height * denominator};
                if (higher(r, at_height)) at_height = r;
            }
        }
        char label[24];
        snprintf(label, sizeof label, "height %" PRId64, height);
        print_ratio(label, at_height);
        if (higher(at_height, best)) best = at_height;
    }
    Ratio tail = {density_cap, 11 * denominator};
    print_ratio("height >= 11 cap", tail);
    if (higher(tail, best)) {
        fputs("Tail prevents an exact maximum claim\n", stderr);
        exit(1);
    }
    return best;
}

static inline I primitive(const Row *row, I x)
{
    if (x == UNIT) return row->prefix[SIDE];
    I column = x / CELL;
    return row->prefix[column] + row->v[column] * (x % CELL);
}

/* Range of x at an intersection with a reflected row boundary at y.
   The inverse slope is enclosed in fixed-point ticks. At zero the
   relevant extremum is a one-sided limit, clipped to the board. */
static inline Enclosure crossing(Box box, I y, I lower, I upper)
{
    I amin = y - box.yhi, amax = y - box.ylo;
    I l = (upper == 0 && amin < 0) ? 0 :
          clip(box.xlo + floor_div(amin * (amin < 0 ? upper : lower), reciprocal_unit));
    I u = (upper == 0 && amax > 0) ? UNIT :
          clip(box.xhi + ceil_div(amax * (amax > 0 ? upper : lower), reciprocal_unit));
    return (Enclosure){l, u};
}

/* Interval enclosure of the quadratic second intersection in the
   original, unreflected coordinates. Products use operand intervals
   directly. Denominator stays strictly positive on the entire bin. */
static inline Enclosure second_root(Box b, I k, I count)
{
    I c2 = count * count, k2 = k * k, j2 = (k+1) * (k+1);
    I l = (c2-j2)*(UNIT-b.xhi) - 2*(k+1)*count*(UNIT-b.ylo);
    I u = (c2-k2)*(UNIT-b.xlo) - 2*k*count*(UNIT-b.yhi);
    I dmin = c2+k2, dmax = c2+j2;
    return (Enclosure){clip(UNIT - ceil_div(-l, l < 0 ? dmin : dmax)),
                       clip(UNIT + ceil_div( u, u > 0 ? dmin : dmax))};
}

/* Clipped row primitives telescope at each row crossing. Keeping the
   linear pieces in a common affine expression avoids paying twice for
   the uncertainty in a crossing shared by two rows. */
static inline I boundary_primitive(const Row *before, const Row *after, I x)
{
    I a = before ? primitive(before, x) : 0;
    I b = after ? primitive(after, x) : 0;
    return a - b;
}

static inline I boundary_tails(const Row *before, const Row *after,
                               I x, I left, I right, I right_value)
{
    I value = boundary_primitive(before, after, min(x, left));
    if (x > right) value += boundary_primitive(before, after, x) - right_value;
    return value;
}

static I slab_mass(Box box, int negative, I k, I count)
{
    I left = box.xhi, right = UNIT;
    if (negative) {
        Enclosure root = second_root(box, k, count);
        left = min(left, root.ceil);
        right = max(box.xlo, root.floor);
        box = (Box){box.xlo, box.xhi, UNIT-box.yhi, UNIT-box.ylo};
    }
    if (left >= right) left = right = UNIT;

    I lower = count * reciprocal_unit / (k+1);
    I upper = k ? ceil_div(count * reciprocal_unit, k) : 0;
    I constant = 0, shift = 0, height = 0;
    for (int j = 0; j <= SIDE; ++j) {
        I y = j * (I)CELL;
        Enclosure c = crossing(box, y, lower, upper);
        const Row *before = j ? &rows[negative][j-1] : NULL;
        const Row *after = j < SIDE ? &rows[negative][j] : NULL;
        I right_value = right == UNIT ? 0 : boundary_primitive(before, after, right);
        I x = c.floor, z = c.ceil;
        I at_x = boundary_tails(before, after, x, left, right, right_value);
        if (x == z || (x >= left && z <= right)) {
            constant += at_x;
        } else if (x > 0 && z < UNIT && (z <= left || x >= right) && x / CELL == (z-1) / CELL) {
            I column = x / CELL;
            I slope = (before ? before->v[column] : 0) - (after ? after->v[column] : 0);
            constant += at_x - slope * x;
            shift += slope;
            height += slope * y;
        } else {
            I best = max(at_x, boundary_tails(before, after, z, left, right, right_value));
            if (x < left && left < z)
                best = max(best, boundary_primitive(before, after, left));
            /* The plateau at the right cutoff has the same value as
               at the left cutoff. Include it if reached by this interval. */
            if (x < right && right < z)
                best = max(best, boundary_primitive(before, after, left));
            for (I knot = (x / CELL + 1) * CELL; knot < z; knot += CELL) {
                if (knot <= left || knot >= right)
                    best = max(best, boundary_tails(before, after, knot, left, right, right_value));
            }
            constant += best;
        }
    }
    /* Trailing or leading clipping made the other terms constant.
       A shared affine term maximizes over the box and reciprocal
       interval by choosing the extremes according to coefficient signs. */
    I result = constant + shift * (shift >= 0 ? box.xhi : box.xlo);
    I h = height - shift * (shift >= 0 ? box.ylo : box.yhi);
    if (h > 0 && k == 0) return ceil_div(density_cap * UNIT, mass_unit);
    I divisor = h > 0 ? k : k+1;
    W numerator = (W)h * count;
    W bound = result + numerator / divisor + (numerator % divisor > 0);
    I capped = (I)(bound < 0 ? 0 : bound > density_cap * UNIT ? density_cap * UNIT : bound);
    return ceil_div(capped, mass_unit);
}

static I enclose(Box b, int count)
{
    W sum = 0;
    Box transposed = {b.ylo, b.yhi, b.xlo, b.xhi};
    for (I k = 0; k < count; ++k) {
        I a = slab_mass(b, 0, k, count);
        I c = slab_mass(b, 1, k, count);
        I d = slab_mass(transposed, 0, k, count);
        I e = slab_mass(transposed, 1, k, count);
        sum += (W)a*a + (W)c*c + (W)d*d + (W)e*e;
    }
    /* pi > 3.1415926 suffices for 3/pi^2 < 0.303964, which is
       checked exactly in main. The constant is rounded upwards. */
    W denom = (W)count * (UNIT / mass_unit) * (UNIT / mass_unit) * denominator * denominator;
    return (I)((sum * 303964000 + denom - 1) / denom);
}

static int cover(Box b, int depth, Stats *stats)
{
    /* Retained diagonal squares include their full shared edges. */
    if (b.xhi <= b.ylo) return 1;
    ++stats->nodes;
    int bins = 1 << (depth < 10 ? depth-2 : depth < 13 ? 9 : depth < 16 ? 11 : 14);
    I bound = enclose(b, bins);
    if (bound < 999999000) {
        ++stats->leaves;
        stats->depth = max(stats->depth, depth);
        stats->upper = max(stats->upper, bound);
        return 1;
    }
    if (depth == max_depth) {
        fprintf(stderr, "UNRESOLVED depth %d at %" PRId64 ",%" PRId64
                " / %d, upper %" PRId64 "/1000000000\n",
                depth, b.xlo, b.ylo, UNIT, bound);
        return 0;
    }
    I x = (b.xlo + b.xhi) / 2, y = (b.ylo + b.yhi) / 2;
    int ok = cover((Box){b.xlo, x, b.ylo, y}, depth+1, stats);
    ok &= cover((Box){x, b.xhi, b.ylo, y}, depth+1, stats);
    ok &= cover((Box){b.xlo, x, y, b.yhi}, depth+1, stats);
    ok &= cover((Box){x, b.xhi, y, b.yhi}, depth+1, stats);
    return ok;
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "Usage: %s rho_pillar1_quad.json\n", argv[0]);
        return 2;
    }
    if ((W)31415926 * 31415926 * 303964 <= (W)3 * 10000000 * 10000000 * 1000000)
        return 2;
    read_density(argv[1]);
    I sum = 0;
    for (int y = 0; y < SIDE; ++y) sum += rows[0][y].prefix[SIDE] / CELL;
    Ratio mass = {sum, SIDE * SIDE * denominator};
    print_ratio("mass", mass);
    Ratio load = line_loads();
    print_ratio("max primitive load", load);
    if (higher(mass, (Ratio){6120099, 4000000}) ||
        higher((Ratio){6120099, 4000000}, mass) ||
        higher(load, (Ratio){3966091, 2000000}) ||
        higher((Ratio){3966091, 2000000}, load)) {
        fputs("Exact mass or load differs from the claimed value\n", stderr);
        return 1;
    }
    fflush(stdout);

    I nodes = 0, leaves = 0, upper = 0, deepest = 0;
    int pass = 1;
    #pragma omp parallel for schedule(dynamic, 1) reduction(&:pass) \
        reduction(+:nodes,leaves) reduction(max:upper,deepest)
    for (int i = 0; i < initial_tiles * initial_tiles; ++i) {
        I x = (i / initial_tiles) * (UNIT / initial_tiles);
        I y = (i % initial_tiles) * (UNIT / initial_tiles);
        Stats stats = {0};
        pass &= cover((Box){x, x+UNIT/initial_tiles, y, y+UNIT/initial_tiles}, 4, &stats);
        nodes += stats.nodes;
        leaves += stats.leaves;
        upper = max(upper, stats.upper);
        deepest = max(deepest, stats.depth);
    }
    if (!pass) return 1;
    printf("PASS full square K <= %" PRId64 "/1000000000, nodes=%" PRId64
           ", leaves=%" PRId64 ", depth=%" PRId64 "\n", upper, nodes, leaves, deepest);
    return 0;
}
