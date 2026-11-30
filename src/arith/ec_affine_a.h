/*
 * Group law for y^2 = x^3 + a x + b with a != 0 (KSS16: a = 1, b = 0), included
 * from ec_tmpl.h when ELIPS_CURVE_A is defined. The BLS12/BN families have
 * a = 0 and use the Jacobian formulas in ec_jacobian.h instead.
 *
 * Every caller on this path keeps the affine invariant Z = 1, so the general
 * short-Weierstrass formulas reduce to the affine ones below. The addition is
 * complete: the equal and opposite cases are handled explicitly, so the formula
 * is correct for every input pair, including the identity.
 */

/* a-term of the curve, as a field element. ELIPS_CURVE_A is the constant a. */
static void PT(curve_a)(EC_FT out)
{
    F(set_zero)(out);
#if ELIPS_CURVE_A == 1
    F(set_one)(out);
#else
    limb_t v[FP_LIMBS];
    memset(v, 0, sizeof v);
    v[0] = (limb_t)ELIPS_CURVE_A;
    F(from_limbs)(out, v);
#endif
}

/* Addition, affine: lambda = (y2 - y1)/(x2 - x1). */
void PT(add)(PTT *r, const PTT *p, const PTT *q)
{
    if (PT(is_infinity)(p)) { PT(copy)(r, q); return; }
    if (PT(is_infinity)(q)) { PT(copy)(r, p); return; }

    EC_FT dx, dy, lam, x3, y3, t;
    F(sub)(dx, q->x, p->x);
    F(sub)(dy, q->y, p->y);
    if (F(is_zero)(dx)) {
        if (F(is_zero)(dy)) { PT(dbl)(r, p); return; }
        PT(set_infinity)(r);
        return;
    }
    F(inv)(t, dx);
    F(mul)(lam, dy, t);
    F(sqr)(x3, lam);
    F(sub)(x3, x3, p->x);
    F(sub)(x3, x3, q->x);
    F(sub)(y3, p->x, x3);
    F(mul)(y3, lam, y3);
    F(sub)(y3, y3, p->y);
    F(copy)(r->x, x3); F(copy)(r->y, y3); F(set_one)(r->z);
}

/* Doubling, affine: lambda = (3 x^2 + a) / (2 y). */
void PT(dbl)(PTT *r, const PTT *p)
{
    if (PT(is_infinity)(p) || F(is_zero)(p->y)) { PT(set_infinity)(r); return; }

    EC_FT num, den, lam, x2, x3, y3, t, a;
    PT(curve_a)(a);
    F(sqr)(x2, p->x);
    F(add)(num, x2, x2);
    F(add)(num, num, x2);
    F(add)(num, num, a);
    F(add)(den, p->y, p->y);
    F(inv)(t, den);
    F(mul)(lam, num, t);
    F(sqr)(x3, lam);
    F(sub)(x3, x3, p->x);
    F(sub)(x3, x3, p->x);
    F(sub)(y3, p->x, x3);
    F(mul)(y3, lam, y3);
    F(sub)(y3, y3, p->y);
    F(copy)(r->x, x3); F(copy)(r->y, y3); F(set_one)(r->z);
}

int PT(to_affine)(EC_FT x, EC_FT y, const PTT *p)
{
    if (PT(is_infinity)(p)) { F(set_zero)(x); F(set_zero)(y); return 0; }
    EC_FT zi;
    F(inv)(zi, p->z);
    F(mul)(x, p->x, zi);
    F(mul)(y, p->y, zi);
    return 1;
}

/* y^2 z == x^3 + a x z^2 + b z^3 */
int PT(on_curve)(const PTT *p)
{
    if (PT(is_infinity)(p)) return 1;
    EC_FT lhs, rhs, z3, b, a, xz2;
    PT(curve_b)(b);
    PT(curve_a)(a);
    F(mul)(lhs, p->y, p->y); F(mul)(lhs, lhs, p->z);
    F(mul)(rhs, p->x, p->x); F(mul)(rhs, rhs, p->x);
    F(mul)(z3, p->z, p->z);  F(mul)(z3, z3, p->z);
    F(mul)(z3, z3, b);
    F(add)(rhs, rhs, z3);
    F(mul)(xz2, p->x, p->z); F(mul)(xz2, xz2, p->z);
    F(mul)(xz2, xz2, a);
    F(add)(rhs, rhs, xz2);
    return F(eq)(lhs, rhs);
}

/* (X1:Y1:Z1) == (X2:Y2:Z2) iff X1*Z2 == X2*Z1 and Y1*Z2 == Y2*Z1.
 *
 * Two points at infinity have Z = 0 and satisfy both, as they should. An
 * infinity never compares equal to an affine point: with (0:Y1:0) the X test
 * is 0 == 0 and passes, but the Y test needs Y1*Z2 == 0 with Y1 and Z2 both
 * nonzero, so it fails. No inversion and no branch on coordinate values. */
int PT(eq)(const PTT *a, const PTT *b)
{
    EC_FT t0, t1;
    F(mul)(t0, a->x, b->z); F(mul)(t1, b->x, a->z);
    if (!F(eq)(t0, t1)) return 0;
    F(mul)(t0, a->y, b->z); F(mul)(t1, b->y, a->z);
    return F(eq)(t0, t1);
}
