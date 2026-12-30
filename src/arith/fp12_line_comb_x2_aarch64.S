/*
 * The rotated Miller line multiply's 768-bit combination for AArch64.
 *
 *   void elips_fp12_line_comb_x2_6_aarch64(limb_t out[12][12],
 *                                          const limb_t prod[26][12],
 *                                          const limb_t p[6]);
 *
 * AAPCS64: x0=out, x1=prod, x2=p.
 *
 * Component-major layout matching elips_fp12_line_comb_x2_6_x86_64:
 *   t0 = f0 * (A, 0, B)          0,1 = P1   2,3 = P2   4,5 = P3
 *                                6,7 = P4   8,9 = P5
 *   s  = (f0+f1) * (E, 0, B)   10,11 = R1 12,13 = R2 14,15 = R3
 *                              16,17 = R4 18,19 = R5
 *   t1 = f1 * (C, 0, 0)        20,21 = Q0 22,23 = Q1 24,25 = Q2
 *
 *   out[0..5]  = f0' = t0 + v*t1,   v*t1 = (xi(Q2), Q0, Q1)
 *   out[6..11] = f1' = s - t0 - t1
 *
 * Forty-four wide mod-(p*R) additions/subtractions under a single prologue,
 * with p kept permanently in x23..x28 and zero per-op stack spills.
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

/* scratch: 14 wide slots = 1344 bytes (84 * 16) */
#define TA0      0
#define TA1     96
#define TA2    192
#define TA3    288
#define TA4    384
#define TA5    480
#define SB0    576
#define SB1    672
#define SB2    768
#define SB3    864
#define SB4    960
#define SB5   1056
#define WK0   1152
#define WK1   1248
#define FRAME 1344

.text

#include "arith/wide_aarch64.h"

/* prod offsets */
#define P1_0     0
#define P1_1    96
#define P2_0   192
#define P2_1   288
#define P3_0   384
#define P3_1   480
#define P4_0   576
#define P4_1   672
#define P5_0   768
#define P5_1   864
#define R1_0   960
#define R1_1  1056
#define R2_0  1152
#define R2_1  1248
#define R3_0  1344
#define R3_1  1440
#define R4_0  1536
#define R4_1  1632
#define R5_0  1728
#define R5_1  1824
#define Q0_0  1920
#define Q0_1  2016
#define Q1_0  2112
#define Q1_1  2208
#define Q2_0  2304
#define Q2_1  2400

/* out offsets: f0 then f1 */
#define F0_0     0
#define F0_1    96
#define F0_2   192
#define F0_3   288
#define F0_4   384
#define F0_5   480
#define F1_0   576
#define F1_1   672
#define F1_2   768
#define F1_3   864
#define F1_4   960
#define F1_5  1056

    .globl SYM(elips_fp12_line_comb_x2_6_aarch64)
    FUNC_HIDDEN(elips_fp12_line_comb_x2_6_aarch64)
    FUNC_TYPE(elips_fp12_line_comb_x2_6_aarch64)
    .p2align 4
SYM(elips_fp12_line_comb_x2_6_aarch64):
    stp     x19, x20, [sp, #-80]!
    stp     x21, x22, [sp, #16]
    stp     x23, x24, [sp, #32]
    stp     x25, x26, [sp, #48]
    stp     x27, x28, [sp, #64]
    sub     sp,  sp,  #FRAME

    ldp     x23, x24, [x2, #0]          /* p stays in x23..x28 */
    ldp     x25, x26, [x2, #16]
    ldp     x27, x28, [x2, #32]

    /* ---- t0_0 = P1 + xi(P2) ---- */
    WSUB sp, WK0, x1, P2_0, x1, P2_1
    WADD sp, WK1, x1, P2_0, x1, P2_1
    WADD sp, TA0, x1, P1_0, sp, WK0
    WADD sp, TA1, x1, P1_1, sp, WK1
    /* ---- t0_1 = P3 + xi(P4) ---- */
    WSUB sp, WK0, x1, P4_0, x1, P4_1
    WADD sp, WK1, x1, P4_0, x1, P4_1
    WADD sp, TA2, x1, P3_0, sp, WK0
    WADD sp, TA3, x1, P3_1, sp, WK1
    /* ---- t0_2 = P5 - P1 - P4 ---- */
    WSUB sp, WK0, x1, P5_0, x1, P1_0
    WSUB sp, TA4, sp, WK0,  x1, P4_0
    WSUB sp, WK0, x1, P5_1, x1, P1_1
    WSUB sp, TA5, sp, WK0,  x1, P4_1

    /* ---- s_0 = R1 + xi(R2) ---- */
    WSUB sp, WK0, x1, R2_0, x1, R2_1
    WADD sp, WK1, x1, R2_0, x1, R2_1
    WADD sp, SB0, x1, R1_0, sp, WK0
    WADD sp, SB1, x1, R1_1, sp, WK1
    /* ---- s_1 = R3 + xi(R4) ---- */
    WSUB sp, WK0, x1, R4_0, x1, R4_1
    WADD sp, WK1, x1, R4_0, x1, R4_1
    WADD sp, SB2, x1, R3_0, sp, WK0
    WADD sp, SB3, x1, R3_1, sp, WK1
    /* ---- s_2 = R5 - R1 - R4 ---- */
    WSUB sp, WK0, x1, R5_0, x1, R1_0
    WSUB sp, SB4, sp, WK0,  x1, R4_0
    WSUB sp, WK0, x1, R5_1, x1, R1_1
    WSUB sp, SB5, sp, WK0,  x1, R4_1

    /* ---- f1 = s - t0 - t1,  t1 = (Q0, Q1, Q2) ---- */
    WSUB sp, WK0,  sp, SB0, sp, TA0
    WSUB x0, F1_0, sp, WK0, x1, Q0_0
    WSUB sp, WK0,  sp, SB1, sp, TA1
    WSUB x0, F1_1, sp, WK0, x1, Q0_1
    WSUB sp, WK0,  sp, SB2, sp, TA2
    WSUB x0, F1_2, sp, WK0, x1, Q1_0
    WSUB sp, WK0,  sp, SB3, sp, TA3
    WSUB x0, F1_3, sp, WK0, x1, Q1_1
    WSUB sp, WK0,  sp, SB4, sp, TA4
    WSUB x0, F1_4, sp, WK0, x1, Q2_0
    WSUB sp, WK0,  sp, SB5, sp, TA5
    WSUB x0, F1_5, sp, WK0, x1, Q2_1

    /* ---- f0 = t0 + (xi(Q2), Q0, Q1) ---- */
    WSUB sp, WK0,  x1, Q2_0, x1, Q2_1
    WADD sp, WK1,  x1, Q2_0, x1, Q2_1
    WADD x0, F0_0, sp, TA0,  sp, WK0
    WADD x0, F0_1, sp, TA1,  sp, WK1
    WADD x0, F0_2, sp, TA2,  x1, Q0_0
    WADD x0, F0_3, sp, TA3,  x1, Q0_1
    WADD x0, F0_4, sp, TA4,  x1, Q1_0
    WADD x0, F0_5, sp, TA5,  x1, Q1_1

    add     sp,  sp,  #FRAME
    ldp     x27, x28, [sp, #64]
    ldp     x25, x26, [sp, #48]
    ldp     x23, x24, [sp, #32]
    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #80
    ret
    FUNC_SIZE(elips_fp12_line_comb_x2_6_aarch64)

#endif /* __aarch64__ || __arm64__ */

#if defined(__linux__)
.section .note.GNU-stack,"",%progbits
#endif
