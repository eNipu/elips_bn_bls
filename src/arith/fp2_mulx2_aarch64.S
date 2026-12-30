/*
 * Fp2 multiply into double width for AArch64: c0, c1 each 768 bits, unreduced
 * modulo p*R.
 *
 *   void elips_fp2_mulx2_6_aarch64(limb_t c0[12], limb_t c1[12],
 *                                  const limb_t a[2][6], const limb_t b[2][6],
 *                                  const limb_t p[6]);
 *
 * AAPCS64: x0=c0, x1=c1, x2=a, x3=b, x4=p.
 *
 * Karatsuba with reduced sums:
 *     as = (a0 + a1) mod p,  bs = (b0 + b1) mod p
 *     t0 = a0 * b0,  t1 = a1 * b1,  s = as * bs
 *     c0 = (t0 - t1) mod p*R
 *     c1 = (s - t0 - t1) mod p*R
 *
 * Computing s = as * bs first keeps `as` in registers x3..x8 without spilling
 * it to stack memory, and p stays in x23..x28 throughout the entire routine.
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

/* stack layout (352 bytes = 22 * 16): T0(96), T1(96), S(96), BS(48), STASH(16) */
#define T0      0
#define T1     96
#define S     192
#define BS    288
#define STASH 336
#define FRAME 352

.text

/* One round of 384x384 -> 768 product: T += a * b[i], store low word.
 * x3..x8 = a0..a5, x2 = b_ptr, x0 = out_ptr. Clobbers x1, x16, x17, x20. */
.macro PROD6 t0,t1,t2,t3,t4,t5,t6, off
    ldr     x1,  [x2, #\off]

    mul     x16, x3, x1
    mul     x17, x4, x1
    mul     x20, x5, x1
    adds    \t0, \t0, x16
    mul     x16, x6, x1
    adcs    \t1, \t1, x17
    mul     x17, x7, x1
    adcs    \t2, \t2, x20
    mul     x20, x8, x1
    adcs    \t3, \t3, x16
    adcs    \t4, \t4, x17
    adcs    \t5, \t5, x20
    adc     \t6, xzr, xzr

    umulh   x16, x3, x1
    umulh   x17, x4, x1
    umulh   x20, x5, x1
    adds    \t1, \t1, x16
    umulh   x16, x6, x1
    adcs    \t2, \t2, x17
    umulh   x17, x7, x1
    adcs    \t3, \t3, x20
    umulh   x20, x8, x1
    adcs    \t4, \t4, x16
    adcs    \t5, \t5, x17
    adc     \t6, \t6, x20

    str     \t0, [x0, #\off]
    mov     \t0, xzr
.endm

/* Full 384x384 -> 768 product, with a already in x3..x8, x2=b_ptr, x0=out_ptr */
.macro PRODUCT
    mov     x9,  xzr
    mov     x10, xzr
    mov     x11, xzr
    mov     x12, xzr
    mov     x13, xzr
    mov     x14, xzr
    mov     x15, xzr
    PROD6   x9,  x10, x11, x12, x13, x14, x15,  0
    PROD6   x10, x11, x12, x13, x14, x15, x9,   8
    PROD6   x11, x12, x13, x14, x15, x9,  x10,  16
    PROD6   x12, x13, x14, x15, x9,  x10, x11,  24
    PROD6   x13, x14, x15, x9,  x10, x11, x12,  32
    PROD6   x14, x15, x9,  x10, x11, x12, x13,  40
    stp     x15, x9,  [x0, #48]
    stp     x10, x11, [x0, #64]
    stp     x12, x13, [x0, #80]
.endm

/* dst = sp[srcA] - sp[srcB] mod p*R, 12 limbs. p in x23..x28. */
.macro SUBPR dst, srcA, srcB
    add     x1,  sp, #\srcA
    add     x2,  sp, #\srcB

    ldp     x4,  x5,  [x1, #0]
    ldp     x6,  x7,  [x1, #16]
    ldp     x8,  x9,  [x1, #32]
    ldp     x10, x11, [x2, #0]
    ldp     x12, x13, [x2, #16]
    ldp     x14, x15, [x2, #32]

    subs    x4,  x4,  x10
    sbcs    x5,  x5,  x11
    sbcs    x6,  x6,  x12
    sbcs    x7,  x7,  x13
    sbcs    x8,  x8,  x14
    sbcs    x9,  x9,  x15

    stp     x4,  x5,  [\dst, #0]
    stp     x6,  x7,  [\dst, #16]
    stp     x8,  x9,  [\dst, #32]

    ldp     x4,  x5,  [x1, #48]
    ldp     x6,  x7,  [x1, #64]
    ldp     x8,  x9,  [x1, #80]
    ldp     x10, x11, [x2, #48]
    ldp     x12, x13, [x2, #64]
    ldp     x14, x15, [x2, #80]

    sbcs    x4,  x4,  x10
    sbcs    x5,  x5,  x11
    sbcs    x6,  x6,  x12
    sbcs    x7,  x7,  x13
    sbcs    x8,  x8,  x14
    sbcs    x9,  x9,  x15
    csetm   x16, cc

    and     x10, x23, x16
    and     x11, x24, x16
    and     x12, x25, x16
    and     x13, x26, x16
    and     x14, x27, x16
    and     x15, x28, x16

    adds    x4,  x4,  x10
    adcs    x5,  x5,  x11
    adcs    x6,  x6,  x12
    adcs    x7,  x7,  x13
    adcs    x8,  x8,  x14
    adc     x9,  x9,  x15

    stp     x4,  x5,  [\dst, #48]
    stp     x6,  x7,  [\dst, #64]
    stp     x8,  x9,  [\dst, #80]
.endm

    .globl SYM(elips_fp2_mulx2_6_aarch64)
    FUNC_HIDDEN(elips_fp2_mulx2_6_aarch64)
    FUNC_TYPE(elips_fp2_mulx2_6_aarch64)
    .p2align 4
SYM(elips_fp2_mulx2_6_aarch64):
    stp     x19, x20, [sp, #-80]!
    stp     x21, x22, [sp, #16]
    stp     x23, x24, [sp, #32]
    stp     x25, x26, [sp, #48]
    stp     x27, x28, [sp, #64]
    sub     sp,  sp,  #FRAME

    mov     x19, x0                     /* c0 */
    str     x1,  [sp, #STASH]           /* stash c1 so x20 is free in PROD6 */
    mov     x21, x2                     /* a */
    mov     x22, x3                     /* b */

    ldp     x23, x24, [x4, #0]          /* p */
    ldp     x25, x26, [x4, #16]
    ldp     x27, x28, [x4, #32]

    /* bs = (b0 + b1) mod p -> sp[BS] */
    ldp     x3,  x4,  [x22, #0]
    ldp     x5,  x6,  [x22, #16]
    ldp     x7,  x8,  [x22, #32]
    ldp     x10, x11, [x22, #48]
    ldp     x12, x13, [x22, #64]
    ldp     x14, x15, [x22, #80]
    adds    x3,  x3,  x10
    adcs    x4,  x4,  x11
    adcs    x5,  x5,  x12
    adcs    x6,  x6,  x13
    adcs    x7,  x7,  x14
    adcs    x8,  x8,  x15
    adc     x16, xzr, xzr
    subs    x10, x3,  x23
    sbcs    x11, x4,  x24
    sbcs    x12, x5,  x25
    sbcs    x13, x6,  x26
    sbcs    x14, x7,  x27
    sbcs    x15, x8,  x28
    sbcs    xzr, x16, xzr
    csel    x3,  x3,  x10, cc
    csel    x4,  x4,  x11, cc
    csel    x5,  x5,  x12, cc
    csel    x6,  x6,  x13, cc
    csel    x7,  x7,  x14, cc
    csel    x8,  x8,  x15, cc
    stp     x3,  x4,  [sp, #BS+0]
    stp     x5,  x6,  [sp, #BS+16]
    stp     x7,  x8,  [sp, #BS+32]

    /* as = (a0 + a1) mod p -> stays directly in x3..x8 */
    ldp     x3,  x4,  [x21, #0]
    ldp     x5,  x6,  [x21, #16]
    ldp     x7,  x8,  [x21, #32]
    ldp     x10, x11, [x21, #48]
    ldp     x12, x13, [x21, #64]
    ldp     x14, x15, [x21, #80]
    adds    x3,  x3,  x10
    adcs    x4,  x4,  x11
    adcs    x5,  x5,  x12
    adcs    x6,  x6,  x13
    adcs    x7,  x7,  x14
    adcs    x8,  x8,  x15
    adc     x16, xzr, xzr
    subs    x10, x3,  x23
    sbcs    x11, x4,  x24
    sbcs    x12, x5,  x25
    sbcs    x13, x6,  x26
    sbcs    x14, x7,  x27
    sbcs    x15, x8,  x28
    sbcs    xzr, x16, xzr
    csel    x3,  x3,  x10, cc
    csel    x4,  x4,  x11, cc
    csel    x5,  x5,  x12, cc
    csel    x6,  x6,  x13, cc
    csel    x7,  x7,  x14, cc
    csel    x8,  x8,  x15, cc

    /* s = as * bs -> sp[S] */
    add     x2,  sp,  #BS
    add     x0,  sp,  #S
    PRODUCT

    /* t0 = a0 * b0 -> sp[T0] */
    ldp     x3,  x4,  [x21, #0]
    ldp     x5,  x6,  [x21, #16]
    ldp     x7,  x8,  [x21, #32]
    mov     x2,  x22
    add     x0,  sp,  #T0
    PRODUCT

    /* t1 = a1 * b1 -> sp[T1] */
    ldp     x3,  x4,  [x21, #48]
    ldp     x5,  x6,  [x21, #64]
    ldp     x7,  x8,  [x21, #80]
    add     x2,  x22, #48
    add     x0,  sp,  #T1
    PRODUCT

    /* c0 = (t0 - t1) mod p*R ; s = (s - t0) mod p*R ; c1 = (s - t1) mod p*R */
    SUBPR   x19, T0, T1
    add     x17, sp, #S
    SUBPR   x17, S,  T0
    ldr     x20, [sp, #STASH]
    SUBPR   x20, S,  T1

    add     sp,  sp,  #FRAME
    ldp     x27, x28, [sp, #64]
    ldp     x25, x26, [sp, #48]
    ldp     x23, x24, [sp, #32]
    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #80
    ret
    FUNC_SIZE(elips_fp2_mulx2_6_aarch64)

#endif /* __aarch64__ || __arm64__ */

#if defined(__linux__)
.section .note.GNU-stack,"",%progbits
#endif
