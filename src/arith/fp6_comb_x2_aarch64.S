/*
 * The Fp6 Karatsuba combination at 768 bits for AArch64, in one routine.
 *
 *   void elips_fp6_comb_x2_6_aarch64(limb_t out[6][12],
 *                                    const limb_t prod[12][12],
 *                                    const limb_t p[6]);
 *
 * AAPCS64: x0=out, x1=prod, x2=p.
 *
 * prod holds the six wide Fp2 products from elips_fp2_mulx2, component-major:
 *   0,1 = v0   2,3 = v1   4,5 = v2   6,7 = w01   8,9 = w02   10,11 = w12
 * out receives the three wide Fp2 coefficients, ready for redcw:
 *   c0 = v0 + xi(w12 - v1 - v2)
 *   c1 = (w01 - v0 - v1) + xi(v2)
 *   c2 = (w02 - v0 - v2) + v1        with xi(x0, x1) = (x0 - x1, x0 + x1)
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

/* scratch: 4 wide slots = 384 bytes (24 * 16) */
#define T0      0
#define T1     96
#define U0    192
#define U1    288
#define FRAME 384

.text

#include "arith/wide_aarch64.h"

/* prod offsets, component-major */
#define V0_0     0
#define V0_1    96
#define V1_0   192
#define V1_1   288
#define V2_0   384
#define V2_1   480
#define W01_0  576
#define W01_1  672
#define W02_0  768
#define W02_1  864
#define W12_0  960
#define W12_1 1056

/* out offsets */
#define O0_0     0
#define O0_1    96
#define O1_0   192
#define O1_1   288
#define O2_0   384
#define O2_1   480

    .globl SYM(elips_fp6_comb_x2_6_aarch64)
    FUNC_HIDDEN(elips_fp6_comb_x2_6_aarch64)
    FUNC_TYPE(elips_fp6_comb_x2_6_aarch64)
    .p2align 4
SYM(elips_fp6_comb_x2_6_aarch64):
    stp     x19, x20, [sp, #-80]!
    stp     x21, x22, [sp, #16]
    stp     x23, x24, [sp, #32]
    stp     x25, x26, [sp, #48]
    stp     x27, x28, [sp, #64]
    sub     sp,  sp,  #FRAME

    ldp     x23, x24, [x2, #0]          /* p stays in x23..x28 */
    ldp     x25, x26, [x2, #16]
    ldp     x27, x28, [x2, #32]

    /* ---- c0 = v0 + xi(w12 - v1 - v2) ---- */
    WSUB sp, T0,   x1, W12_0, x1, V1_0
    WSUB sp, T0,   sp, T0,    x1, V2_0
    WSUB sp, T1,   x1, W12_1, x1, V1_1
    WSUB sp, T1,   sp, T1,    x1, V2_1
    WSUB sp, U0,   sp, T0,    sp, T1
    WADD sp, U1,   sp, T0,    sp, T1
    WADD x0, O0_0, sp, U0,    x1, V0_0
    WADD x0, O0_1, sp, U1,    x1, V0_1

    /* ---- c1 = (w01 - v0 - v1) + xi(v2) ---- */
    WSUB sp, T0,   x1, W01_0, x1, V0_0
    WSUB sp, T0,   sp, T0,    x1, V1_0
    WSUB sp, T1,   x1, W01_1, x1, V0_1
    WSUB sp, T1,   sp, T1,    x1, V1_1
    WSUB sp, U0,   x1, V2_0,  x1, V2_1
    WADD sp, U1,   x1, V2_0,  x1, V2_1
    WADD x0, O1_0, sp, T0,    sp, U0
    WADD x0, O1_1, sp, T1,    sp, U1

    /* ---- c2 = (w02 - v0 - v2) + v1 ---- */
    WSUB sp, T0,   x1, W02_0, x1, V0_0
    WSUB sp, T0,   sp, T0,    x1, V2_0
    WSUB sp, T1,   x1, W02_1, x1, V0_1
    WSUB sp, T1,   sp, T1,    x1, V2_1
    WADD x0, O2_0, sp, T0,    x1, V1_0
    WADD x0, O2_1, sp, T1,    x1, V1_1

    add     sp,  sp,  #FRAME
    ldp     x27, x28, [sp, #64]
    ldp     x25, x26, [sp, #48]
    ldp     x23, x24, [sp, #32]
    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #80
    ret
    FUNC_SIZE(elips_fp6_comb_x2_6_aarch64)

#endif /* __aarch64__ || __arm64__ */

#if defined(__linux__)
.section .note.GNU-stack,"",%progbits
#endif
