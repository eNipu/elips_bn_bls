/*
 * Optimal ate Miller loop over homogeneous projective coordinates, multi-pairing
 * with shared squarings, Costello-Stebila fixed-argument G2 precomputation,
 * cyclotomic final exponentiation (BLS12 3*lambda and BN exact lambda), and
 * exact endomorphism subgroup membership tests.
 *
 * See MATHEMATICS.md Sections 4.4 and 5 for full proofs and progressive
 * comparisons against the textbook Python oracles in
 * tools/reference/{pairing_ref,subgroup_ref,karabina_ref}.py.
 *
 * Line functions
 * --------------
 * With the D-type twist the library uses (x = x'/w^2, y = y'/w^3, and
 * xi = w^6), the line through the untwisted T evaluated at P = (xP, yP) is
 *
 *     l(P) = yP - lambda*xP*w^-1 + (lambda*x_T - y_T)*w^-3
 *
 * and since w^-1 = w^5/xi and w^-3 = w^3/xi, that is
 *
 *     l(P) = yP + [(lambda*x_T - y_T)/xi]*w^3 + [-lambda*xP/xi]*w^5
 *
 * so only the w^0, w^3 and w^5 coefficients are non-zero. This is the same
 * (0,3,5) sparsity the legacy code produced, which is a useful cross-check that
 * the derivation matches the tower's conventions.
 *
 * Rather than divide by xi, the whole line is scaled by xi and by the common
 * denominator. Both factors live in Fp2, and any Fp2 factor is killed by the
 * final exponentiation because (p^2-1) divides (p^12-1)/r, so the pairing value
 * is unchanged. That removes every division from the loop.
 *
 * T = (X, Y, Z) is homogeneous projective: x_T = X/Z, y_T = Y/Z, and the twist
 * is Y^2 Z = X^3 + b' Z^3. Doubling gives lambda = 3X^2/(2YZ), so scaling the
 * line by xi*2YZ^2 clears every denominator and leaves
 *
 *     c0 = xi * yP * 2YZ^2
 *     c3 = 3X^3 - 2Y^2 Z
 *     c5 = -3X^2 * Z * xP
 *
 * and for mixed addition with affine Q, writing H = xQ*Z - X and
 * R = yQ*Z - Y, scaling by xi*H*Z leaves
 *
 *     c0 = xi * yP * H * Z
 *     c3 = R*X - Y*H
 *     c5 = -R * Z * xP
 *
 * dbl_line does not use the doubling form above as written; see the note on
 * the function, which divides it by one more factor of Z and then spends the
 * curve equation to remove the cubing.
 */
#include "elips/pairing.h"
#include <string.h>

/* T <- 2T, and f *= the tangent line at T evaluated at P.
 *
 * Two changes from the form derived in the file header, which together take
 * this from 11 Fp2 multiplications and 3 squarings to 4 and 6.
 *
 * First, the line is scaled by one more factor of Z, which is legitimate for
 * the same reason every other scaling here is: Z lies in Fp2 and dies in the
 * final exponentiation. That turns the header's
 *
 *     c0 = xi yP 2YZ^2,  c3 = 3X^3 - 2Y^2 Z,  c5 = -3X^2 Z xP
 *
 * into
 *
 *     c0 = xi yP (2YZ),  c3 = (3X^3 - 2Y^2 Z)/Z,  c5 = -3X^2 xP
 *
 * and c3 is then paid for with the curve equation rather than a cubing.
 * Y^2 Z = X^3 + b'Z^3 gives X^3 = Y^2 Z - b'Z^3, so
 *
 *     (3X^3 - 2Y^2 Z)/Z = (3(Y^2 Z - b'Z^3) - 2Y^2 Z)/Z = Y^2 - 3b'Z^2
 *
 * which costs one squaring already needed for the doubling and one
 * multiplication by the constant 3b'. The X^3 is gone, and with it the only
 * term that forced a multiplication chain.
 *
 * Second, the doubling drops the Renes-Costello-Batina complete formulas for
 * the dedicated ones for Y^2 Z = X^3 + b'Z^3:
 *
 *     X3 = 2XY(Y^2 - 9b'Z^2)
 *     Y3 = (Y^2 + 9b'Z^2)^2 - 108 b'^2 Z^4
 *     Z3 = 8 Y^3 Z
 *
 * Why that is safe here, and it is worth being precise because a wrong
 * argument fails silently. The dedicated formulas are undefined only at the
 * identity (Z = 0) and at 2-torsion (Y = 0). T is always [v]Q for v the value
 * of the processed prefix of ELIPS_LOOP, and Q has odd prime order r.
 *
 *   - T is never 2-torsion. [v]Q has order r/gcd(v,r), which is odd for every
 *     v, and a point of odd order is 2-torsion only if it is the identity.
 *   - T is never the identity. ELIPS_LOOP is a NAF: digits in {-1,0,1} with no
 *     two adjacent non-zero, leading digit +-1. For a prefix of length k+1 the
 *     value is bounded below by 2^k - (2^(k-2) + 2^(k-4) + ...) > 2^(k-1), so
 *     it is never zero, and above by the loop parameter, which is far smaller
 *     than r. So r never divides v.
 *
 * The same two facts are what make the extra division by Z legal: Z = 0 would
 * have made it a division by zero.
 *
 * Addition steps are untouched. add_line goes through homog_add below, the RCB
 * complete addition, whose completeness covers the cases this function no
 * longer does.
 *
 * The line and the doubled point are still computed together so that Y^2, Z^2
 * and 2YZ are each formed once; splitting them cost 11% of the Miller loop
 * when it was measured. */
/* RCB Algorithm 7, the complete addition, in homogeneous projective
 * coordinates, private to the Miller loop.
 *
 * This used to be a call to ep2_add. It is a copy rather than a call because
 * ep2_t is Jacobian now (x = X/Z^2), while T here is homogeneous (x = X/Z),
 * which is what dbl_line and add_line and the line derivation in this file's
 * header are all written for. The two conventions agree only when Z = 1, which
 * is how T starts and not how it stays.
 *
 * Converting the Miller loop to Jacobian was considered and rejected: it is at
 * 1.18x against blst on a doubling-and-line formula derived specifically for
 * homogeneous coordinates and measured at 4M + 6S, and there is nothing to win
 * there, only a tuned derivation to get wrong. The generic point arithmetic
 * went Jacobian because its doubling is 2M + 5S against 4M + 5S; this loop
 * does not use that doubling. See issue #50.
 *
 * Byte-identical to the ep2_add it replaced, deliberately: the pairing digest
 * over 3,000 inputs did not move on any of the three curves. */
static void homog_add(ep2_t *r, const ep2_t *p, const ep2_t *q)
{
    fp2_t t0, t1, t2, t3, t4, x3, y3, z3, b3, b;
    ep2_curve_b(b);
    fp2_add(b3, b, b); fp2_add(b3, b3, b);

    fp2_mul(t0, p->x, q->x);
    fp2_mul(t1, p->y, q->y);
    fp2_mul(t2, p->z, q->z);

    fp2_add(t3, p->x, p->y);
    fp2_add(t4, q->x, q->y);
    fp2_mul(t3, t3, t4);
    fp2_add(t4, t0, t1);
    fp2_sub(t3, t3, t4);

    fp2_add(t4, p->y, p->z);
    fp2_add(x3, q->y, q->z);
    fp2_mul(t4, t4, x3);
    fp2_add(x3, t1, t2);
    fp2_sub(t4, t4, x3);

    fp2_add(x3, p->x, p->z);
    fp2_add(y3, q->x, q->z);
    fp2_mul(x3, x3, y3);
    fp2_add(y3, t0, t2);
    fp2_sub(y3, x3, y3);

    fp2_add(x3, t0, t0);
    fp2_add(t0, x3, t0);
    fp2_mul(t2, b3, t2);

    fp2_add(z3, t1, t2);
    fp2_sub(t1, t1, t2);
    fp2_mul(y3, b3, y3);

    fp2_mul(x3, t4, y3);
    fp2_mul(t2, t3, t1);
    fp2_sub(x3, t2, x3);

    fp2_mul(y3, y3, t0);
    fp2_mul(t1, t1, z3);
    fp2_add(y3, t1, y3);

    fp2_mul(t0, t0, t3);
    fp2_mul(z3, z3, t4);
    fp2_add(z3, z3, t0);

    fp2_copy(r->x, x3); fp2_copy(r->y, y3); fp2_copy(r->z, z3);
}

static void dbl_line(ep2_line_t *L, ep2_t *T)
{
    fp2_t B, C, E, F, H, J, t, u, x3, y3, z3;

    fp2_sqr(B, T->y);                           /* B = Y^2      */
    fp2_sqr(C, T->z);                           /* C = Z^2      */
    fp2_sqr(J, T->x);                           /* J = X^2      */

    /* H = 2YZ from a squaring rather than a multiplication, which is the
     * trade the whole formula is built on: an Fp2 square is 2 Fp
     * multiplications against 3 for an Fp2 multiply. */
    fp2_add(t, T->y, T->z);
    fp2_sqr(H, t);
    fp2_sub(H, H, B);
    fp2_sub(H, H, C);

    ep2_curve_b(t);                             /* b'           */
    fp2_add(u, t, t); fp2_add(u, u, t);         /* 3b'          */
    fp2_mul(E, u, C);                           /* E = 3b'Z^2   */
    fp2_add(F, E, E); fp2_add(F, F, E);         /* F = 9b'Z^2   */

    /* ---- line: c0 = xi yP (2YZ), c3 = Y^2 - 3b'Z^2, c5 = -3X^2 xP ---- */
    fp2_mul_xi(L->a, H);
    fp2_add(t, J, J); fp2_add(t, t, J);         /* 3X^2         */
    fp2_neg(L->b, t);
    fp2_sub(L->c, B, E);

    /* ---- doubling ---- */
    fp2_mul(t, T->x, T->y);
    fp2_add(t, t, t);                           /* 2XY          */
    fp2_sub(u, B, F);                           /* Y^2 - 9b'Z^2 */
    fp2_mul(x3, t, u);

    fp2_add(t, B, F);                           /* Y^2 + 9b'Z^2 */
    fp2_sqr(y3, t);
    fp2_sqr(t, E);                              /* E^2          */
    fp2_add(u, t, t); fp2_add(u, u, t);         /* 3E^2         */
    fp2_add(u, u, u); fp2_add(u, u, u);         /* 12E^2 = 108b'^2 Z^4 */
    fp2_sub(y3, y3, u);

    fp2_mul(z3, B, H);                          /* 2Y^3 Z       */
    fp2_add(z3, z3, z3); fp2_add(z3, z3, z3);   /* 8Y^3 Z       */

    fp2_copy(T->x, x3); fp2_copy(T->y, y3); fp2_copy(T->z, z3);
}

/* T <- T + Q (Q affine), and f *= the chord line evaluated at P.
 *
 * With H = xQ*Z - X and R = yQ*Z - Y the slope is R/H, and scaling by xi*H*Z
 * leaves
 *
 *     c0 = xi * yP * H * Z
 *     c3 = R*X - Y*H
 *     c5 = -R * Z * xP
 */
static void add_line(ep2_line_t *L, ep2_t *T, const fp2_t qx, const fp2_t qy)
{
    fp2_t H, R, t, la, lb, c3;
    ep2_t Qp;

    fp2_mul(H, qx, T->z); fp2_sub(H, H, T->x);
    fp2_mul(R, qy, T->z); fp2_sub(R, R, T->y);

    fp2_mul(c3, R, T->x);
    fp2_mul(t, T->y, H);
    fp2_sub(c3, c3, t);

    fp2_mul(t, R, T->z);
    fp2_neg(lb, t);                             /* c5 = xP * lb */

    fp2_mul(t, H, T->z);
    fp2_mul_xi(la, t);                          /* c0 = yP * la */

    ep2_from_affine(&Qp, qx, qy);        /* Z = 1, so the two conventions agree */
    homog_add(T, T, &Qp);

    fp2_copy(L->a, la); fp2_copy(L->b, lb); fp2_copy(L->c, c3);
}

/* Apply one line to the accumulator. This is the only place P enters, which is
 * the whole point of the split: everything above depends on Q alone, so it can
 * be computed once for a fixed argument and replayed. */
static void line_mul(fp12_t f, const ep2_line_t *L, const fp_t px, const fp_t py)
{
    fp2_t c0, c5;
    fp2_mul_fp(c0, L->a, py);
    fp2_mul_fp(c5, L->b, px);
    fp12_mul_sparse035w(f[0], f[1], c0, L->c, c5);
}

/* Every line is applied scaled by w, because that is what makes the sparse
 * multiply 13 fp2 products instead of 15, and NOTHING PUTS IT BACK. The Miller
 * value this loop returns is the true one times some power of w.
 *
 * That is allowed for the same reason the file header's line scalings are,
 * only wider. w^6 = xi lies in Fp2, so the order of w divides 6(p^2 - 1),
 * while r divides p^12 - 1 and no smaller p^k - 1 because the embedding degree
 * is 12, and r is far larger than 6. So r divides neither factor, r cannot
 * divide the order of w, and w^((p^12 - 1)/r) = 1: every power of w dies in
 * the final exponentiation, exactly as every Fp2 factor does.
 *
 * pairing_test.c checks this rather than taking the argument on trust, by
 * scaling a Miller value by w^1 through w^5 and confirming the final
 * exponentiation is unmoved.
 *
 * The first version tracked the accumulated exponent and divided it out at the
 * end of each loop. That code was written and was correct, and it is gone:
 * sabotaging the fixup changed no answer, which is how the wider freedom was
 * noticed.
 */

/* The direct forms, unchanged in behaviour: line then apply. Splitting them
 * costs nothing -- the values are the same ones, just handed over instead of
 * consumed on the spot. */
static void dbl_step(fp12_t f, ep2_t *T, const fp_t px, const fp_t py)
{
    ep2_line_t L;
    dbl_line(&L, T);
    line_mul(f, &L, px, py);
}

static void add_step(fp12_t f, ep2_t *T, const fp2_t qx, const fp2_t qy,
                     const fp_t px, const fp_t py)
{
    ep2_line_t L;
    add_line(&L, T, qx, qy);
    line_mul(f, &L, px, py);
}

void pairing_miller(fp12_t f, const fp2_t qx, const fp2_t qy,
                    const fp_t px, const fp_t py)
{
    ep2_t T;
    fp2_t nqy;
    fp2_neg(nqy, qy);

    /* Seed the accumulator with the most significant digit, exactly as the
     * reference does: T = Q when it is +1, T = -Q when it is -1. */
    if (ELIPS_LOOP[ELIPS_LOOP_TOP] > 0) ep2_from_affine(&T, qx, qy);
    else                                ep2_from_affine(&T, qx, nqy);
    fp12_set_one(f);

    for (int i = ELIPS_LOOP_TOP - 1; i >= 0; i--) {
        fp12_sqr(f, f);
        dbl_step(f, &T, px, py);
        if (ELIPS_LOOP[i] > 0)      add_step(f, &T, qx, qy,  px, py);
        else if (ELIPS_LOOP[i] < 0) add_step(f, &T, qx, nqy, px, py);
    }
#ifdef ELIPS_FAMILY_BN
    /* BN's optimal ate needs two correction lines after the loop:
     *
     *     f *= l_{T, psi(Q)}(P),        T += psi(Q)
     *     f *= l_{T, -psi^2(Q)}(P),     T -= psi^2(Q)
     *
     * psi is the Frobenius carried through the untwisting map, so on affine
     * twist coordinates it is
     *     psi(x, y) = (conj(x) * gamma^-2, conj(y) * gamma^-3)
     * and psi^2 multiplies by the Fp2 norms of those, which are in Fp -- the
     * generator asserts their imaginary parts are zero. */
    {
        fp2_t q1x, q1y, q2x, q2y;
        fp2_conj(q1x, qx); fp2_mul(q1x, q1x, PSI_X);
        fp2_conj(q1y, qy); fp2_mul(q1y, q1y, PSI_Y);
        fp2_mul(q2x, qx, PSI2_X);
        fp2_mul(q2y, qy, PSI2_Y);
        fp2_neg(q2y, q2y);                 /* -psi^2(Q) */
        add_step(f, &T, q1x, q1y, px, py);
        add_step(f, &T, q2x, q2y, px, py);
    }
#endif
}

/* ------------------------------------------------------- multi-pairing ----
 *
 * A product of pairings needs only one Miller loop and one final
 * exponentiation. Every pair shares the running accumulator f, so the squaring
 * at the top of each iteration happens once rather than n times, and the whole
 * product is exponentiated once at the end instead of n times.
 *
 * The final exponentiation is the larger of the two savings and the one that
 * does not degrade: it is a fixed exponentiation, and x -> x^E is a
 * homomorphism, so
 *
 *     final_exp(f_1 * ... * f_n) == final_exp(f_1) * ... * final_exp(f_n)
 *
 * exactly. That identity is what test/pairing_test.c checks the result against,
 * and it holds bit for bit -- including the stray cube on BLS12, since both
 * sides carry it.
 *
 * The per-pair state is one ep2_t, so it is held in a fixed-size buffer and
 * long inputs are processed in chunks whose Miller values are multiplied
 * together. Chunking costs only the sharing of squarings across a chunk
 * boundary; the single final exponentiation is preserved for any n. At
 * ELIPS_MULTI_CHUNK = 8 a chunk already captures 7/8 of the available squaring
 * saving, and the common cases -- a two-term signature verification, a small
 * aggregate -- never reach a boundary at all. */

#define ELIPS_MULTI_CHUNK 8

/* One shared Miller loop over m <= ELIPS_MULTI_CHUNK pairs. */
static void miller_chunk(fp12_t f, const fp2_t *qx, const fp2_t *qy,
                         const fp_t *px, const fp_t *py, size_t m)
{
    ep2_t T[ELIPS_MULTI_CHUNK];
    fp2_t nqy[ELIPS_MULTI_CHUNK];

    for (size_t j = 0; j < m; j++) {
        fp2_neg(nqy[j], qy[j]);
        if (ELIPS_LOOP[ELIPS_LOOP_TOP] > 0) ep2_from_affine(&T[j], qx[j], qy[j]);
        else                                ep2_from_affine(&T[j], qx[j], nqy[j]);
    }
    fp12_set_one(f);

    for (int i = ELIPS_LOOP_TOP - 1; i >= 0; i--) {
        fp12_sqr(f, f);                     /* once, not once per pair */
        for (size_t j = 0; j < m; j++) {
            dbl_step(f, &T[j], px[j], py[j]);
            if (ELIPS_LOOP[i] > 0)
                add_step(f, &T[j], qx[j], qy[j],  px[j], py[j]);
            else if (ELIPS_LOOP[i] < 0)
                add_step(f, &T[j], qx[j], nqy[j], px[j], py[j]);
        }
    }
#ifdef ELIPS_FAMILY_BN
    /* BN's two correction lines are per pair, exactly as in pairing_miller. */
    for (size_t j = 0; j < m; j++) {
        fp2_t q1x, q1y, q2x, q2y;
        fp2_conj(q1x, qx[j]); fp2_mul(q1x, q1x, PSI_X);
        fp2_conj(q1y, qy[j]); fp2_mul(q1y, q1y, PSI_Y);
        fp2_mul(q2x, qx[j], PSI2_X);
        fp2_mul(q2y, qy[j], PSI2_Y);
        fp2_neg(q2y, q2y);
        add_step(f, &T[j], q1x, q1y, px[j], py[j]);
        add_step(f, &T[j], q2x, q2y, px[j], py[j]);
    }
#endif
}

void pairing_miller_multi(fp12_t f, const fp2_t *qx, const fp2_t *qy,
                          const fp_t *px, const fp_t *py, size_t n)
{
    fp12_set_one(f);                        /* n == 0 is the empty product */
    for (size_t base = 0; base < n; base += ELIPS_MULTI_CHUNK) {
        size_t m = n - base;
        if (m > ELIPS_MULTI_CHUNK) m = ELIPS_MULTI_CHUNK;
        fp12_t g;
        miller_chunk(g, qx + base, qy + base, px + base, py + base, m);
        fp12_mul(f, f, g);
    }
}

/* --------------------------------------------- fixed-argument pairing ----
 *
 * Costello and Stebila, "Fixed Argument Pairings" (ePrint 2010/342). When one
 * argument is reused -- the generator, or a long-lived public key, which is
 * every signature verification -- the whole G2 side of the Miller loop can be
 * computed once and replayed.
 *
 * What is saved is not the line evaluation, it is the point arithmetic. An
 * iteration currently doubles T and forms a chord, which is most of the work.
 * With the lines already in hand an iteration costs one squaring of the
 * accumulator, two fp2-by-fp scalings and one sparse fp12 multiply.
 *
 * The split is exact rather than an approximation of the direct path.
 * dbl_line and add_line produce the same field elements the direct path used
 * to compute inline, so a precomputed Miller loop returns bit-identical output
 * to pairing_miller. That is what test/pairing_test.c asserts, rather than the
 * weaker statement that the two agree after the final exponentiation. */

int ep2_precompute(ep2_prec_t *pc, const ep2_t *Q)
{
    /* Checked here because a table has no point left to check later: once the
     * lines are extracted the caller cannot tell whether Q was in G2. Doing it
     * at precompute time costs nothing that matters, since running once is the
     * entire purpose. */
    if (ep2_is_infinity(Q) || !ep2_in_subgroup(Q)) return 0;

    fp2_t qx, qy, nqy;
    if (!ep2_to_affine(qx, qy, Q)) return 0;
    fp2_neg(nqy, qy);

    ep2_t T;
    if (ELIPS_LOOP[ELIPS_LOOP_TOP] > 0) ep2_from_affine(&T, qx, qy);
    else                                ep2_from_affine(&T, qx, nqy);

    size_t k = 0;
    for (int i = ELIPS_LOOP_TOP - 1; i >= 0; i--) {
        dbl_line(&pc->l[k++], &T);
        if (ELIPS_LOOP[i] > 0)      add_line(&pc->l[k++], &T, qx, qy);
        else if (ELIPS_LOOP[i] < 0) add_line(&pc->l[k++], &T, qx, nqy);
    }
#ifdef ELIPS_FAMILY_BN
    {
        fp2_t q1x, q1y, q2x, q2y;
        fp2_conj(q1x, qx); fp2_mul(q1x, q1x, PSI_X);
        fp2_conj(q1y, qy); fp2_mul(q1y, q1y, PSI_Y);
        fp2_mul(q2x, qx, PSI2_X);
        fp2_mul(q2y, qy, PSI2_Y);
        fp2_neg(q2y, q2y);
        add_line(&pc->l[k++], &T, q1x, q1y);
        add_line(&pc->l[k++], &T, q2x, q2y);
    }
#endif
    /* The table is sized by ELIPS_MILLER_LINES, which the parameter generator
     * derives from the same digits this loop walks, so the two cannot disagree
     * unless the generator is wrong. edge_test.c counts the loop independently
     * and checks it, which catches that before anything is written here. */
    return k == (size_t)ELIPS_MILLER_LINES;
}

/* Replay the loop structure for m fixed arguments at once, consuming one line
 * per step from each table. The structure is walked rather than the array
 * flattened because the squaring belongs once per iteration, and an iteration
 * carries one line or two. */
static void miller_prec_chunk(fp12_t f, const ep2_prec_t *pc,
                              const fp_t *px, const fp_t *py, size_t m)
{
    size_t k = 0;
    fp12_set_one(f);
    for (int i = ELIPS_LOOP_TOP - 1; i >= 0; i--) {
        fp12_sqr(f, f);
        int two = (ELIPS_LOOP[i] != 0);
        for (size_t j = 0; j < m; j++) {
            line_mul(f, &pc[j].l[k], px[j], py[j]);
            if (two) line_mul(f, &pc[j].l[k + 1], px[j], py[j]);
        }
        k += 1 + (size_t)two;          /* once per iteration, not once per pair */
    }
#ifdef ELIPS_FAMILY_BN
    for (size_t j = 0; j < m; j++) {
        line_mul(f, &pc[j].l[k],     px[j], py[j]);
        line_mul(f, &pc[j].l[k + 1], px[j], py[j]);
    }
#endif
}

void pairing_miller_prec(fp12_t f, const ep2_prec_t *pc,
                         const fp_t px, const fp_t py)
{
    /* Copied into real arrays rather than passed as &px: an fp_t parameter has
     * already decayed to a pointer here, so &px would be a pointer-to-pointer
     * and miller_prec_chunk wants a pointer to the array. */
    fp_t x1, y1;
    fp_copy(x1, px);
    fp_copy(y1, py);
    miller_prec_chunk(f, pc, &x1, &y1, 1);
}

int elips_pairing_prec(fp12_t out, const ep_t *P, const ep2_prec_t *pc)
{
    return elips_pairing_multi_prec(out, P, pc, 1);
}

int elips_pairing_multi_prec(fp12_t out, const ep_t *P,
                             const ep2_prec_t *pc, size_t n)
{
    fp12_set_one(out);

    /* Validate everything before computing anything, as elips_pairing_multi
     * does. Only P is left to check: Q was checked when its table was built. */
    for (size_t j = 0; j < n; j++)
        if (ep_is_infinity(&P[j]) || !ep_in_subgroup(&P[j])) return 0;

    fp_t px[ELIPS_MULTI_CHUNK], py[ELIPS_MULTI_CHUNK];
    fp12_t f, g;
    fp12_set_one(f);

    size_t m = 0, base = 0;
    for (size_t j = 0; j < n; j++) {
        if (!ep_to_affine(px[m], py[m], &P[j])) return 0;
        if (++m == ELIPS_MULTI_CHUNK) {
            miller_prec_chunk(g, pc + base, px, py, m);
            fp12_mul(f, f, g);
            base = j + 1;
            m = 0;
        }
    }
    if (m) {
        miller_prec_chunk(g, pc + base, px, py, m);
        fp12_mul(f, f, g);
    }

    pairing_final_exp_fast(out, f);     /* once, whatever n is */
    return 1;
}

void pairing_final_exp_plain(fp12_t r, const fp12_t f)
{
    /* easy part: f^(p^6-1) then ^(p^2+1) */
    fp12_t t0, t1;
    fp12_conj(t0, f);
    fp12_inv(t1, f);
    fp12_mul(t0, t0, t1);
    fp12_frobenius(t1, t0, 2);
    fp12_mul(t0, t1, t0);

    /* hard part: raise to (p^4 - p^2 + 1)/r, computed directly.
     * Slow on purpose. This is the definition, and it is what the fast chain
     * gets validated against. */
    /* t0 is cyclotomic after the easy part, so the cheap squaring applies. */
    fp12_t acc;
    fp12_set_one(acc);
    for (int i = ELIPS_HARD_BITS - 1; i >= 0; i--) {
        fp12_sqr_cyc(acc, acc);
        if ((ELIPS_HARD_EXP[i / 64] >> (i % 64)) & 1) fp12_mul(acc, acc, t0);
    }
    fp12_copy(r, acc);
}

/* f^x over the signed digits of the MOTHER parameter x.
 *
 * Deliberately ELIPS_PARAM and not ELIPS_LOOP. They coincide on BLS12, but the
 * BN Miller loop runs over 6x+2 while its final exponentiation needs x, and
 * using the loop constant here silently computed the wrong exponent until the
 * test caught it.
 *
 * Only valid for f in the cyclotomic subgroup, where the conjugate is the
 * inverse -- which is what makes the negative digits free. Every element the
 * final exponentiation touches is cyclotomic, because the easy part put it
 * there. The digit pattern is a public curve constant, so branching on it
 * leaks nothing. */
void fp12_exp_param(fp12_t r, const fp12_t f)
{
    fp12_t acc, fi;
    fp12_conj(fi, f);
    if (ELIPS_PARAM[ELIPS_PARAM_TOP] > 0) fp12_copy(acc, f);
    else                                  fp12_copy(acc, fi);

    /* Walk the digits in runs rather than one at a time, so a long stretch of
     * squarings can be done in Karabina's compressed form.
     *
     * Compression is cheaper per squaring but costs one Fp2 inversion to undo,
     * and a multiply needs the element undone. So it only pays across a run
     * longer than ELIPS_KARABINA_MIN_RUN. The run lengths come from
     * ELIPS_PARAM, which is a public compile-time constant, so choosing between
     * the two paths reveals nothing about the operand. */
    int i = ELIPS_PARAM_TOP - 1;
    while (i >= 0) {
        int j = i;
        while (j >= 0 && ELIPS_PARAM[j] == 0) j--;
        int run = (j >= 0) ? (i - j + 1) : (i + 1);

        if (run >= ELIPS_KARABINA_MIN_RUN) fp12_sqr_cyc_run(acc, acc, run);
        else for (int k = 0; k < run; k++) fp12_sqr_cyc(acc, acc);

        if (j < 0) break;
        if (ELIPS_PARAM[j] > 0) fp12_mul(acc, acc, f);
        else                    fp12_mul(acc, acc, fi);
        i = j - 1;
    }
    fp12_copy(r, acc);
}

#ifdef ELIPS_FAMILY_BLS12
void pairing_final_exp_fast(fp12_t r, const fp12_t f)
{
    /* easy part: f^(p^6-1)(p^2+1), which lands in the cyclotomic subgroup */
    fp12_t m, t0, t1;
    fp12_conj(t0, f);
    fp12_inv(t1, f);
    fp12_mul(t0, t0, t1);          /* f^(p^6-1) */
    fp12_frobenius(t1, t0, 2);
    fp12_mul(m, t1, t0);           /* ^(p^2+1) */

    /* hard part, computing 3*lambda via
     *     3*lambda = (x-1)^2 (x+p) (x^2+p^2-1) + 3
     * From here on every inverse is a conjugation, since m is cyclotomic. */
    fp12_t a, b, c, d, e, mi;
    fp12_conj(mi, m);

    fp12_exp_param(a, m);          /* m^x            */
    fp12_mul(a, a, mi);            /* m^(x-1)        */

    fp12_exp_param(b, a);          /* a^x            */
    fp12_conj(t0, a);
    fp12_mul(b, b, t0);            /* a^(x-1) = m^((x-1)^2) */

    fp12_exp_param(c, b);          /* b^x            */
    fp12_frobenius(t0, b, 1);
    fp12_mul(c, c, t0);            /* b^(x+p)        */

    fp12_exp_param(d, c);          /* c^x            */
    fp12_exp_param(d, d);          /* c^(x^2)        */
    fp12_frobenius(t0, c, 2);
    fp12_mul(d, d, t0);            /* * c^(p^2)      */
    fp12_conj(t0, c);
    fp12_mul(d, d, t0);            /* * c^-1  => c^(x^2+p^2-1) */

    fp12_sqr_cyc(e, m);
    fp12_mul(e, e, m);             /* m^3            */
    fp12_mul(r, d, e);
}
#else
/* Fast final exponentiation for BN.
 *
 * Unlike BLS12, the BN hard part decomposes exactly, with no stray factor.
 * Derived symbolically and reproduced here:
 *
 *     lambda = d0 + d1*p + d2*p^2 + d3*p^3
 *     d0 = -36x^3 - 30x^2 - 18x - 2
 *     d1 = -36x^3 - 18x^2 - 12x + 1
 *     d2 =            6x^2      + 1
 *     d3 =                        1
 *
 * Regrouping by which power of x each term needs, with u1 = f^x, u2 = f^(x^2)
 * and u3 = f^(x^3):
 *
 *     f^lambda = u3^(-36 - 36p)
 *              * u2^(-30 - 18p + 6p^2)
 *              * u1^(-18 - 12p)
 *              * f ^( -2 +   p +  p^2 + p^3)
 *
 * so three parameter exponentiations plus a handful of small powers. Every
 * negative exponent is a conjugation, because the easy part already put f in
 * the cyclotomic subgroup.
 *
 * This yields e exactly. The legacy BN chain raised to roughly 12*X^3 times
 * this (issue #16), so the new path is not just faster but right. */

/* a^6, then the multiples the chain needs, sharing intermediates. */
static void small_powers(fp12_t a6, fp12_t a12, fp12_t a18,
                         fp12_t a30, fp12_t a36, const fp12_t a)
{
    fp12_t t2, t4;
    fp12_sqr_cyc(t2, a);        /* a^2  ; a is cyclotomic, so all of these are */
    fp12_sqr_cyc(t4, t2);       /* a^4  */
    fp12_mul(a6, t4, t2);       /* a^6  */
    fp12_sqr_cyc(a12, a6);      /* a^12 */
    fp12_mul(a18, a12, a6);     /* a^18 */
    fp12_mul(a30, a18, a12);    /* a^30 */
    fp12_sqr_cyc(a36, a18);     /* a^36 */
}

void pairing_final_exp_fast(fp12_t r, const fp12_t f)
{
    /* easy part */
    fp12_t m, t0, t1;
    fp12_conj(t0, f);
    fp12_inv(t1, f);
    fp12_mul(t0, t0, t1);
    fp12_frobenius(t1, t0, 2);
    fp12_mul(m, t1, t0);

    fp12_t u1, u2, u3;
    fp12_exp_param(u1, m);      /* m^x     */
    fp12_exp_param(u2, u1);     /* m^(x^2) */
    fp12_exp_param(u3, u2);     /* m^(x^3) */

    fp12_t a6, a12, a18, a30, a36, acc, tmp;

    /* u3^(-36 - 36p) */
    small_powers(a6, a12, a18, a30, a36, u3);
    fp12_conj(acc, a36);                       /* u3^-36        */
    fp12_frobenius(tmp, a36, 1);
    fp12_conj(tmp, tmp);
    fp12_mul(acc, acc, tmp);                   /* * u3^(-36p)   */

    /* u2^(-30 - 18p + 6p^2) */
    small_powers(a6, a12, a18, a30, a36, u2);
    fp12_conj(tmp, a30);         fp12_mul(acc, acc, tmp);
    fp12_frobenius(tmp, a18, 1); fp12_conj(tmp, tmp); fp12_mul(acc, acc, tmp);
    fp12_frobenius(tmp, a6, 2);  fp12_mul(acc, acc, tmp);

    /* u1^(-18 - 12p) */
    small_powers(a6, a12, a18, a30, a36, u1);
    fp12_conj(tmp, a18);         fp12_mul(acc, acc, tmp);
    fp12_frobenius(tmp, a12, 1); fp12_conj(tmp, tmp); fp12_mul(acc, acc, tmp);

    /* m^(-2 + p + p^2 + p^3) */
    fp12_sqr_cyc(tmp, m); fp12_conj(tmp, tmp); /* m^-2 */
    fp12_mul(acc, acc, tmp);
    fp12_frobenius(tmp, m, 1); fp12_mul(acc, acc, tmp);
    fp12_frobenius(tmp, m, 2); fp12_mul(acc, acc, tmp);
    fp12_frobenius(tmp, m, 3); fp12_mul(acc, acc, tmp);

    fp12_copy(r, acc);
}

/* Note for anyone comparing families: the identity the BLS12 chain rests on,
 *     3*lambda = (x-1)^2 (x+p) (x^2+p^2-1) + 3,
 * is specific to BLS12. Applying it to BN gives a wrong exponent, which the
 * test suite caught the moment BN was wired in. BN's own decomposition above
 * is exact, so BN returns e while BLS12 returns e^3. */
#endif

/* ---------------------------------------------------------- public API ---- */

void ep_generator(ep_t *g)
{
    fp_copy(g->x, EP_GEN_X);
    fp_copy(g->y, EP_GEN_Y);
    fp_set_one(g->z);
}

void ep2_generator(ep2_t *g)
{
    fp2_copy(g->x, EP2_GEN_X);
    fp2_copy(g->y, EP2_GEN_Y);
    fp2_set_one(g->z);
}

/* ------------------------------------------------- subgroup membership ----
 *
 * These used to be [r]P, a full-length ladder, and they dominated the cost of
 * elips_pairing. They are now endomorphism tests, following Scott (ePrint
 * 2021/1130) as corrected by El Housni, Guillevic and Piellard (ePrint
 * 2022/352) for G2, and Dai, Lin, Zhao and Zhou (ePrint 2022/348) for the
 * generalisation BN needs.
 *
 * A test that is too permissive does not fail loudly -- it accepts
 * attacker-chosen points of small order, which is the hole the test exists to
 * close. So neither the relation nor its exactness is recalled here.
 * tools/reference/subgroup_ref.py derives both per curve, and gen_params.py
 * re-asserts the exactness conditions every time it regenerates fp_params.h.
 *
 * The argument, in short. Each test asks whether E(P) == [m]P for an
 * endomorphism E satisfying a known quadratic. A point of prime order l
 * satisfying it forces m to be a root of that quadratic mod l:
 *
 *     G1 (BLS12)   phi^2 + phi + 1 = 0    needs  m^2 + m + 1 == 0 mod l
 *     G2 (both)    psi^2 - t psi + p = 0  needs  m^2 - t m + p == 0 mod l
 *
 * so the test is exact when no prime dividing the cofactor divides the
 * corresponding integer. For G1 with m = -x^2 that integer is x^4 - x^2 + 1,
 * which is r itself, so BLS12 G1 is exact for every seed. G2 has no such
 * identity and is checked per curve by a gcd. */

int ep_in_subgroup(const ep_t *p)
{
#ifdef ELIPS_FAMILY_BN
    /* #E(Fp) = r exactly on a BN curve, so the cofactor is 1 and being on the
     * curve is already the whole condition. The generator asserts h1 == 1. */
    return ep_is_infinity(p) || ep_on_curve(p);
#else
    if (ep_is_infinity(p)) return 1;
    if (!ep_on_curve(p))   return 0;

    /* phi(P) == [-x^2]P. Squaring the parameter makes the sign irrelevant, so
     * this is two ladders over |x| rather than one over r: 128 bits against
     * 255 on BLS12-381. */
    ep_t lhs, rhs;
    ep_phi(&lhs, p);
    ep_mul_pubconst(&rhs, p,    ELIPS_ABSX, ELIPS_ABSX_BITS);
    ep_mul_pubconst(&rhs, &rhs, ELIPS_ABSX, ELIPS_ABSX_BITS);
    ep_neg(&rhs, &rhs);
    return ep_eq(&lhs, &rhs);
#endif
}

int ep2_in_subgroup(const ep2_t *q)
{
    if (ep2_is_infinity(q)) return 1;
    if (!ep2_on_curve(q))   return 0;

    /* psi(Q) == [p mod r]Q. That multiplier is x on BLS12 and 6x^2 on BN. */
    ep2_t lhs, rhs;
    ep2_psi(&lhs, q);
#ifdef ELIPS_FAMILY_BLS12
    ep2_mul_pubconst(&rhs, q, ELIPS_ABSX, ELIPS_ABSX_BITS);
#if ELIPS_X_NEGATIVE
    ep2_neg(&rhs, &rhs);
#endif
#else
    ep2_mul_pubconst(&rhs, q, ELIPS_6XSQ, ELIPS_6XSQ_BITS);
#endif
    return ep2_eq(&lhs, &rhs);
}

int elips_pairing(fp12_t out, const ep_t *P, const ep2_t *Q)
{
    fp12_set_one(out);
    if (ep_is_infinity(P) || ep2_is_infinity(Q)) return 0;
    if (!ep_in_subgroup(P) || !ep2_in_subgroup(Q)) return 0;

    fp_t px, py;
    fp2_t qx, qy;
    if (!ep_to_affine(px, py, P))  return 0;
    if (!ep2_to_affine(qx, qy, Q)) return 0;

    fp12_t f;
    pairing_miller(f, qx, qy, px, py);
    pairing_final_exp_fast(out, f);
    return 1;
}

int elips_pairing_multi(fp12_t out, const ep_t *P, const ep2_t *Q, size_t n)
{
    fp12_set_one(out);

    /* Validate everything before computing anything. A caller that ignores the
     * return value then gets one, not a product over the pairs that happened to
     * be checked before the bad one. The contract matches elips_pairing: the
     * identity is rejected rather than treated as a factor of one. */
    for (size_t j = 0; j < n; j++) {
        if (ep_is_infinity(&P[j]) || ep2_is_infinity(&Q[j])) return 0;
        if (!ep_in_subgroup(&P[j]) || !ep2_in_subgroup(&Q[j])) return 0;
    }

    fp_t  px[ELIPS_MULTI_CHUNK], py[ELIPS_MULTI_CHUNK];
    fp2_t qx[ELIPS_MULTI_CHUNK], qy[ELIPS_MULTI_CHUNK];
    fp12_t f, g;
    fp12_set_one(f);

    size_t m = 0;
    for (size_t j = 0; j < n; j++) {
        ep_to_affine(px[m], py[m], &P[j]);
        ep2_to_affine(qx[m], qy[m], &Q[j]);
        if (++m == ELIPS_MULTI_CHUNK) {
            miller_chunk(g, qx, qy, px, py, m);
            fp12_mul(f, f, g);
            m = 0;
        }
    }
    if (m) {
        miller_chunk(g, qx, qy, px, py, m);
        fp12_mul(f, f, g);
    }

    pairing_final_exp_fast(out, f);         /* once, whatever n is */
    return 1;
}
