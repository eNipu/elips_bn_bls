/*
 * Raw 384x384 -> 768 product and standalone 768 -> 384 Montgomery reduction
 * for AArch64: the two base-field primitives of the lazy extension tower.
 *
 *   void elips_fp_mulw_6_aarch64 (limb_t w[12], const limb_t a[6],
 *                                 const limb_t b[6]);
 *   void elips_fp_redcw_6_aarch64(limb_t r[6], const limb_t w[12],
 *                                 const limb_t p[6], limb_t n0);
 *
 * These are the two halves of ROUND6 in fp_mul_aarch64.S separated, using the
 * same flag-preserving mul/umulh interleaving and register rotation.
 *
 * Split Montgomery reduction: for w = lo + hi*R with w < p*R (so hi < p),
 *
 *     REDC(w) = w * R^-1 = lo * R^-1 + hi   (mod p).
 *
 * Reducing lo through six rounds of "m = t0*n0; T += m*p" yields a value <= p
 * (requiring p < 2^383 so the 7-word round accumulator T + m*p < 2^448 never
 * overflows). Adding hi <= p - 1 gives a sum <= 2p - 1, so one conditional
 * subtraction lands in [0, p).
 *
 * Constant time by construction: zero branches, zero data-dependent memory
 * addresses, x18 untouched.
 */

#if defined(__aarch64__) || defined(__arm64__)

#if defined(__APPLE__)
#  define SYM(x)         _##x
#  define FUNC_HIDDEN(x)
#  define FUNC_TYPE(x)
#  define FUNC_SIZE(x)
#else
#  define SYM(x)         x
#  define FUNC_HIDDEN(x) .hidden x
#  define FUNC_TYPE(x)   .type x,@function
#  define FUNC_SIZE(x)   .size x, .-x
#endif

.text

/* ------------------------------------------------ raw 384x384 -> 768 ----
 *
 * x0=w, x1=a, x2=b. a0..a5 in x3..x8; 7-word rotating accumulator in x9..x15.
 * Before each round, t6 == 0 and T_in <= 2^384 - 1, so
 *     T_in + a * b[i] <= (2^384 - 1) + (2^384 - 1)(2^64 - 1) = 2^448 - 2^64,
 * fitting 7 words cleanly with zero carry out of t6.
 */
.macro MULROUND6 t0,t1,t2,t3,t4,t5,t6, off
    ldr     x16, [x2, #\off]            /* b[i] */

    mul     x17, x3, x16
    mul     x19, x4, x16
    mul     x20, x5, x16
    adds    \t0, \t0, x17
    mul     x17, x6, x16
    adcs    \t1, \t1, x19
    mul     x19, x7, x16
    adcs    \t2, \t2, x20
    mul     x20, x8, x16
    adcs    \t3, \t3, x17
    adcs    \t4, \t4, x19
    adcs    \t5, \t5, x20
    adc     \t6, xzr, xzr

    umulh   x17, x3, x16
    umulh   x19, x4, x16
    umulh   x20, x5, x16
    adds    \t1, \t1, x17
    umulh   x17, x6, x16
    adcs    \t2, \t2, x19
    umulh   x19, x7, x16
    adcs    \t3, \t3, x20
    umulh   x20, x8, x16
    adcs    \t4, \t4, x17
    adcs    \t5, \t5, x19
    adc     \t6, \t6, x20

    str     \t0, [x0, #\off]            /* w[i] is settled */
    mov     \t0, xzr                    /* rotates into t6 = 0 next round */
.endm

    .globl SYM(elips_fp_mulw_6_aarch64)
    FUNC_HIDDEN(elips_fp_mulw_6_aarch64)
    FUNC_TYPE(elips_fp_mulw_6_aarch64)
    .p2align 4
SYM(elips_fp_mulw_6_aarch64):
    stp     x19, x20, [sp, #-16]!

    ldp     x3,  x4,  [x1, #0]
    ldp     x5,  x6,  [x1, #16]
    ldp     x7,  x8,  [x1, #32]

    mov     x9,  xzr
    mov     x10, xzr
    mov     x11, xzr
    mov     x12, xzr
    mov     x13, xzr
    mov     x14, xzr
    mov     x15, xzr

    MULROUND6  x9,  x10, x11, x12, x13, x14, x15,  0
    MULROUND6  x10, x11, x12, x13, x14, x15, x9,   8
    MULROUND6  x11, x12, x13, x14, x15, x9,  x10,  16
    MULROUND6  x12, x13, x14, x15, x9,  x10, x11,  24
    MULROUND6  x13, x14, x15, x9,  x10, x11, x12,  32
    MULROUND6  x14, x15, x9,  x10, x11, x12, x13,  40

    stp     x15, x9,  [x0, #48]
    stp     x10, x11, [x0, #64]
    stp     x12, x13, [x0, #80]

    ldp     x19, x20, [sp], #16
    ret
    FUNC_SIZE(elips_fp_mulw_6_aarch64)


/* --------------------------------------------- 768 -> 384 reduction ----
 *
 * x0=r, x1=w, x2=p, x3=n0. p0..p5 in x4..x9; T in x10..x16 (x16 = 0 initially).
 * At each round adds \t0, \t0, m*p0 zeroes \t0 by definition of n0, so \t0
 * rotates cleanly into the top zero word of the next round.
 */
.macro REDCROUND6 t0,t1,t2,t3,t4,t5,t6
    mul     x17, \t0, x3                /* m = t0 * n0 mod 2^64 */

    mul     x19, x4, x17
    mul     x20, x5, x17
    mul     x21, x6, x17
    adds    \t0, \t0, x19               /* t0 becomes 0 */
    mul     x19, x7, x17
    adcs    \t1, \t1, x20
    mul     x20, x8, x17
    adcs    \t2, \t2, x21
    mul     x21, x9, x17
    adcs    \t3, \t3, x19
    adcs    \t4, \t4, x20
    adcs    \t5, \t5, x21
    adc     \t6, xzr, xzr

    umulh   x19, x4, x17
    umulh   x20, x5, x17
    umulh   x21, x6, x17
    adds    \t1, \t1, x19
    umulh   x19, x7, x17
    adcs    \t2, \t2, x20
    umulh   x20, x8, x17
    adcs    \t3, \t3, x21
    umulh   x21, x9, x17
    adcs    \t4, \t4, x19
    adcs    \t5, \t5, x20
    adc     \t6, \t6, x21
.endm

    .globl SYM(elips_fp_redcw_6_aarch64)
    FUNC_HIDDEN(elips_fp_redcw_6_aarch64)
    FUNC_TYPE(elips_fp_redcw_6_aarch64)
    .p2align 4
SYM(elips_fp_redcw_6_aarch64):
    stp     x19, x20, [sp, #-32]!
    stp     x21, x22, [sp, #16]

    ldp     x4,  x5,  [x2, #0]          /* p */
    ldp     x6,  x7,  [x2, #16]
    ldp     x8,  x9,  [x2, #32]

    ldp     x10, x11, [x1, #0]          /* w_lo */
    ldp     x12, x13, [x1, #16]
    ldp     x14, x15, [x1, #32]
    mov     x16, xzr

    REDCROUND6  x10, x11, x12, x13, x14, x15, x16
    REDCROUND6  x11, x12, x13, x14, x15, x16, x10
    REDCROUND6  x12, x13, x14, x15, x16, x10, x11
    REDCROUND6  x13, x14, x15, x16, x10, x11, x12
    REDCROUND6  x14, x15, x16, x10, x11, x12, x13
    REDCROUND6  x15, x16, x10, x11, x12, x13, x14

    /* lo * R^-1 is (x16, x10, x11, x12, x13, x14); add w_hi */
    ldp     x15, x17, [x1, #48]
    ldp     x19, x20, [x1, #64]
    ldp     x21, x22, [x1, #80]

    adds    x16, x16, x15
    adcs    x10, x10, x17
    adcs    x11, x11, x19
    adcs    x12, x12, x20
    adcs    x13, x13, x21
    adcs    x14, x14, x22
    adc     x3,  xzr, xzr               /* carry out */

    subs    x15, x16, x4
    sbcs    x17, x10, x5
    sbcs    x19, x11, x6
    sbcs    x20, x12, x7
    sbcs    x21, x13, x8
    sbcs    x22, x14, x9
    sbcs    xzr, x3,  xzr               /* C = 0 (cc) iff x3 == 0 and sum < p */

    csel    x16, x16, x15, cc
    csel    x10, x10, x17, cc
    csel    x11, x11, x19, cc
    csel    x12, x12, x20, cc
    csel    x13, x13, x21, cc
    csel    x14, x14, x22, cc

    stp     x16, x10, [x0, #0]
    stp     x11, x12, [x0, #16]
    stp     x13, x14, [x0, #32]

    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #32
    ret
    FUNC_SIZE(elips_fp_redcw_6_aarch64)

#endif /* __aarch64__ || __arm64__ */

#if defined(__linux__)
.section .note.GNU-stack,"",%progbits
#endif
