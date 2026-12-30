/*
 * Addition and subtraction on 768-bit values modulo p*R for AArch64, shared by
 * the wide Karatsuba combination routines of the extension tower.
 *
 * Included from .S sources after the C preprocessor runs.
 *
 * Contract for the includer:
 *   - x23..x28 hold p[0..5], the six-limb modulus (loaded once in prologue).
 *   - x4..x17, x19, x20 are clobbered (x18 is the reserved platform register
 *     and is never touched).
 *
 * Because AArch64 provides 30 usable general-purpose registers, both the
 * unreduced high half (x4..x9) and the reduced candidate (x10..x15) stay in
 * registers simultaneously -- zero scratch stack spills per wide operation.
 *
 * Everything stays mod p*R (R = 2^384). Since p*R has six zero low limbs,
 * a < p*R iff a_hi < p: a borrow can never leave the low half, so the low six
 * limbs are a plain 384-bit add/subtract and only the high six limbs take the
 * conditional subtract/add of p.
 */

/* dst = a - b  mod p*R */
.macro WSUB dbase, doff, abase, aoff, bbase, boff
    add     x17, \abase, #\aoff
    add     x19, \bbase, #\boff
    add     x20, \dbase, #\doff

    ldp     x4,  x5,  [x17, #0]
    ldp     x6,  x7,  [x17, #16]
    ldp     x8,  x9,  [x17, #32]
    ldp     x10, x11, [x19, #0]
    ldp     x12, x13, [x19, #16]
    ldp     x14, x15, [x19, #32]

    subs    x4,  x4,  x10
    sbcs    x5,  x5,  x11
    sbcs    x6,  x6,  x12
    sbcs    x7,  x7,  x13
    sbcs    x8,  x8,  x14
    sbcs    x9,  x9,  x15

    stp     x4,  x5,  [x20, #0]
    stp     x6,  x7,  [x20, #16]
    stp     x8,  x9,  [x20, #32]

    ldp     x4,  x5,  [x17, #48]
    ldp     x6,  x7,  [x17, #64]
    ldp     x8,  x9,  [x17, #80]
    ldp     x10, x11, [x19, #48]
    ldp     x12, x13, [x19, #64]
    ldp     x14, x15, [x19, #80]

    sbcs    x4,  x4,  x10
    sbcs    x5,  x5,  x11
    sbcs    x6,  x6,  x12
    sbcs    x7,  x7,  x13
    sbcs    x8,  x8,  x14
    sbcs    x9,  x9,  x15
    csetm   x16, cc                     /* x16 = ~0 if borrow (a < b), else 0 */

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

    stp     x4,  x5,  [x20, #48]
    stp     x6,  x7,  [x20, #64]
    stp     x8,  x9,  [x20, #80]
.endm

/* dst = a + b  mod p*R */
.macro WADD dbase, doff, abase, aoff, bbase, boff
    add     x17, \abase, #\aoff
    add     x19, \bbase, #\boff
    add     x20, \dbase, #\doff

    ldp     x4,  x5,  [x17, #0]
    ldp     x6,  x7,  [x17, #16]
    ldp     x8,  x9,  [x17, #32]
    ldp     x10, x11, [x19, #0]
    ldp     x12, x13, [x19, #16]
    ldp     x14, x15, [x19, #32]

    adds    x4,  x4,  x10
    adcs    x5,  x5,  x11
    adcs    x6,  x6,  x12
    adcs    x7,  x7,  x13
    adcs    x8,  x8,  x14
    adcs    x9,  x9,  x15

    stp     x4,  x5,  [x20, #0]
    stp     x6,  x7,  [x20, #16]
    stp     x8,  x9,  [x20, #32]

    ldp     x4,  x5,  [x17, #48]
    ldp     x6,  x7,  [x17, #64]
    ldp     x8,  x9,  [x17, #80]
    ldp     x10, x11, [x19, #48]
    ldp     x12, x13, [x19, #64]
    ldp     x14, x15, [x19, #80]

    adcs    x4,  x4,  x10
    adcs    x5,  x5,  x11
    adcs    x6,  x6,  x12
    adcs    x7,  x7,  x13
    adcs    x8,  x8,  x14
    adcs    x9,  x9,  x15
    adc     x16, xzr, xzr               /* carry out of limb 11 */

    subs    x10, x4,  x23
    sbcs    x11, x5,  x24
    sbcs    x12, x6,  x25
    sbcs    x13, x7,  x26
    sbcs    x14, x8,  x27
    sbcs    x15, x9,  x28
    sbcs    xzr, x16, xzr               /* C = 0 (cc) iff x16 == 0 and hi < p */

    csel    x4,  x4,  x10, cc
    csel    x5,  x5,  x11, cc
    csel    x6,  x6,  x12, cc
    csel    x7,  x7,  x13, cc
    csel    x8,  x8,  x14, cc
    csel    x9,  x9,  x15, cc

    stp     x4,  x5,  [x20, #48]
    stp     x6,  x7,  [x20, #64]
    stp     x8,  x9,  [x20, #80]
.endm
