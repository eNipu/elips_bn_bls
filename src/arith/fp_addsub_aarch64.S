/*
 * Modular addition and subtraction for AArch64 (6-limb and 8-limb fields).
 *
 *   void elips_fp_add_6_aarch64(limb_t r[6], const limb_t a[6],
 *                               const limb_t b[6], const limb_t p[6]);
 *   void elips_fp_sub_6_aarch64(...);   and the 8-limb pair.
 *
 * AAPCS64: x0=r, x1=a, x2=b, x3=p.
 *
 * WHY THIS EXISTS. Portable C (fp_add_portable / fp_sub_portable) has no access
 * to hardware carry/borrow flags, so it synthesises carries out of scalar
 * comparisons across three passes over the limbs. A pairing spends roughly half
 * its arithmetic instructions in modular add/sub inside the Karatsuba tower and
 * Miller line combinations.
 *
 * BASELINE ARMv8-A. Uses only ldp/stp, adds/adcs, subs/sbcs, csel, csetm and
 * and -- all mandatory baseline AArch64 instructions, so no runtime feature
 * probe is needed.
 *
 * CARRY / BORROW CONVENTION ON AARCH64. Unlike x86-64 sbb, AArch64 subs/sbcs
 * uses an INVERTED borrow flag: C = 1 means NO borrow (lhs >= rhs), C = 0
 * means BORROW occurred (lhs < rhs).
 *   - In fp_add: after s = a + b (with top carry bit c in {0, 1}), we compute
 *     d = s - p and then `sbcs xzr, c, xzr`. That final step borrows (C = 0,
 *     condition `cc`) iff c == 0 AND s < p -- the exact case where the
 *     unreduced sum s is already in [0, p) and must be kept.
 *   - In fp_sub: after d = a - b, `csetm mask, cc` sets mask = ~0 iff a < b
 *     (C = 0) and 0 otherwise; adding (p & mask) restores [0, p).
 *
 * CONSTANT TIME & ALIASING. Zero branches, zero data-dependent memory addresses,
 * and every input limb is read into registers before any output limb is stored
 * (so r == a, r == b and r == a == b are all safe). x18 (platform register on
 * Apple/Windows) is never touched.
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

/* ----------------------------------------------------------- 6 limbs ----
 *
 * Fits entirely in caller-saved registers x4..x16: zero stack frame, zero
 * callee-saved saves/restores.
 */

    .globl SYM(elips_fp_add_6_aarch64)
    FUNC_HIDDEN(elips_fp_add_6_aarch64)
    FUNC_TYPE(elips_fp_add_6_aarch64)
    .p2align 4
SYM(elips_fp_add_6_aarch64):
    ldp     x4,  x5,  [x1, #0]
    ldp     x6,  x7,  [x1, #16]
    ldp     x8,  x9,  [x1, #32]

    ldp     x10, x11, [x2, #0]
    ldp     x12, x13, [x2, #16]
    ldp     x14, x15, [x2, #32]

    adds    x4,  x4,  x10
    adcs    x5,  x5,  x11
    adcs    x6,  x6,  x12
    adcs    x7,  x7,  x13
    adcs    x8,  x8,  x14
    adcs    x9,  x9,  x15
    adc     x16, xzr, xzr               /* x16 = carry out (0 or 1) */

    ldp     x10, x11, [x3, #0]
    ldp     x12, x13, [x3, #16]
    ldp     x14, x15, [x3, #32]

    subs    x10, x4,  x10
    sbcs    x11, x5,  x11
    sbcs    x12, x6,  x12
    sbcs    x13, x7,  x13
    sbcs    x14, x8,  x14
    sbcs    x15, x9,  x15
    sbcs    xzr, x16, xzr               /* C = 0 (cc) iff x16 == 0 and s < p */

    csel    x4,  x4,  x10, cc
    csel    x5,  x5,  x11, cc
    csel    x6,  x6,  x12, cc
    csel    x7,  x7,  x13, cc
    csel    x8,  x8,  x14, cc
    csel    x9,  x9,  x15, cc

    stp     x4,  x5,  [x0, #0]
    stp     x6,  x7,  [x0, #16]
    stp     x8,  x9,  [x0, #32]
    ret
    FUNC_SIZE(elips_fp_add_6_aarch64)

    .globl SYM(elips_fp_sub_6_aarch64)
    FUNC_HIDDEN(elips_fp_sub_6_aarch64)
    FUNC_TYPE(elips_fp_sub_6_aarch64)
    .p2align 4
SYM(elips_fp_sub_6_aarch64):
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
    csetm   x16, cc                     /* x16 = ~0 if borrow (a < b), else 0 */

    ldp     x10, x11, [x3, #0]
    ldp     x12, x13, [x3, #16]
    ldp     x14, x15, [x3, #32]

    and     x10, x10, x16
    and     x11, x11, x16
    and     x12, x12, x16
    and     x13, x13, x16
    and     x14, x14, x16
    and     x15, x15, x16

    adds    x4,  x4,  x10
    adcs    x5,  x5,  x11
    adcs    x6,  x6,  x12
    adcs    x7,  x7,  x13
    adcs    x8,  x8,  x14
    adc     x9,  x9,  x15

    stp     x4,  x5,  [x0, #0]
    stp     x6,  x7,  [x0, #16]
    stp     x8,  x9,  [x0, #32]
    ret
    FUNC_SIZE(elips_fp_sub_6_aarch64)


/* ----------------------------------------------------------- 8 limbs ----
 *
 * Keeps both the 8-limb sum (x4..x11) and the 8-limb reduced candidate
 * (x13..x17, x19..x21) in registers simultaneously -- no scratch stores to r[].
 */

    .globl SYM(elips_fp_add_8_aarch64)
    FUNC_HIDDEN(elips_fp_add_8_aarch64)
    FUNC_TYPE(elips_fp_add_8_aarch64)
    .p2align 4
SYM(elips_fp_add_8_aarch64):
    stp     x19, x20, [sp, #-32]!
    stp     x21, x22, [sp, #16]

    ldp     x4,  x5,  [x1, #0]
    ldp     x6,  x7,  [x1, #16]
    ldp     x8,  x9,  [x1, #32]
    ldp     x10, x11, [x1, #48]

    ldp     x13, x14, [x2, #0]
    ldp     x15, x16, [x2, #16]
    ldp     x17, x19, [x2, #32]
    ldp     x20, x21, [x2, #48]

    adds    x4,  x4,  x13
    adcs    x5,  x5,  x14
    adcs    x6,  x6,  x15
    adcs    x7,  x7,  x16
    adcs    x8,  x8,  x17
    adcs    x9,  x9,  x19
    adcs    x10, x10, x20
    adcs    x11, x11, x21
    adc     x12, xzr, xzr               /* x12 = carry out (0 or 1) */

    ldp     x13, x14, [x3, #0]
    ldp     x15, x16, [x3, #16]
    ldp     x17, x19, [x3, #32]
    ldp     x20, x21, [x3, #48]

    subs    x13, x4,  x13
    sbcs    x14, x5,  x14
    sbcs    x15, x6,  x15
    sbcs    x16, x7,  x16
    sbcs    x17, x8,  x17
    sbcs    x19, x9,  x19
    sbcs    x20, x10, x20
    sbcs    x21, x11, x21
    sbcs    xzr, x12, xzr               /* C = 0 (cc) iff x12 == 0 and s < p */

    csel    x4,  x4,  x13, cc
    csel    x5,  x5,  x14, cc
    csel    x6,  x6,  x15, cc
    csel    x7,  x7,  x16, cc
    csel    x8,  x8,  x17, cc
    csel    x9,  x9,  x19, cc
    csel    x10, x10, x20, cc
    csel    x11, x11, x21, cc

    stp     x4,  x5,  [x0, #0]
    stp     x6,  x7,  [x0, #16]
    stp     x8,  x9,  [x0, #32]
    stp     x10, x11, [x0, #48]

    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #32
    ret
    FUNC_SIZE(elips_fp_add_8_aarch64)

    .globl SYM(elips_fp_sub_8_aarch64)
    FUNC_HIDDEN(elips_fp_sub_8_aarch64)
    FUNC_TYPE(elips_fp_sub_8_aarch64)
    .p2align 4
SYM(elips_fp_sub_8_aarch64):
    stp     x19, x20, [sp, #-32]!
    stp     x21, x22, [sp, #16]

    ldp     x4,  x5,  [x1, #0]
    ldp     x6,  x7,  [x1, #16]
    ldp     x8,  x9,  [x1, #32]
    ldp     x10, x11, [x1, #48]

    ldp     x13, x14, [x2, #0]
    ldp     x15, x16, [x2, #16]
    ldp     x17, x19, [x2, #32]
    ldp     x20, x21, [x2, #48]

    subs    x4,  x4,  x13
    sbcs    x5,  x5,  x14
    sbcs    x6,  x6,  x15
    sbcs    x7,  x7,  x16
    sbcs    x8,  x8,  x17
    sbcs    x9,  x9,  x19
    sbcs    x10, x10, x20
    sbcs    x11, x11, x21
    csetm   x12, cc                     /* x12 = ~0 if borrow (a < b), else 0 */

    ldp     x13, x14, [x3, #0]
    ldp     x15, x16, [x3, #16]
    ldp     x17, x19, [x3, #32]
    ldp     x20, x21, [x3, #48]

    and     x13, x13, x12
    and     x14, x14, x12
    and     x15, x15, x12
    and     x16, x16, x12
    and     x17, x17, x12
    and     x19, x19, x12
    and     x20, x20, x12
    and     x21, x21, x12

    adds    x4,  x4,  x13
    adcs    x5,  x5,  x14
    adcs    x6,  x6,  x15
    adcs    x7,  x7,  x16
    adcs    x8,  x8,  x17
    adcs    x9,  x9,  x19
    adcs    x10, x10, x20
    adc     x11, x11, x21

    stp     x4,  x5,  [x0, #0]
    stp     x6,  x7,  [x0, #16]
    stp     x8,  x9,  [x0, #32]
    stp     x10, x11, [x0, #48]

    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #32
    ret
    FUNC_SIZE(elips_fp_sub_8_aarch64)

#endif /* __aarch64__ || __arm64__ */

#if defined(__linux__)
.section .note.GNU-stack,"",%progbits
#endif
