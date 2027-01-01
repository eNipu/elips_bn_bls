# ELiPS

**E**fficient **Li**brary for **P**airing-based **S**ystems — pairing-based
cryptography over BLS12, BN and KSS16 curves, in C, with no runtime
dependencies.

[![CI](https://github.com/eNipu/elips_bn_bls/actions/workflows/ci.yml/badge.svg)](https://github.com/eNipu/elips_bn_bls/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-LGPL-green.svg)](COPYING.LESSER)
[![Language](https://img.shields.io/badge/language-C11-blue.svg)]()

> **Research and study purposes only.** This library has **not undergone any
> security audit** and no formal cryptographic review has happened.
> **Do not use it in production** or to protect anything that matters.
> See [What this is, and what it is not](#what-this-is-and-what-it-is-not).

If you are here to **verify a BLS signature**, start at [Quick start](#quick-start).
If you are here for **the pairing itself**, skip to [The C library](#the-c-library).

**[Try it in your browser](https://enipu.github.io/elips_bn_bls/demo/)** — many
signatures collapsing into one, computed in the page, no backend.

## Contents

- [Features](#features)
- [Quick start](#quick-start) — [Python](#python) · [JavaScript](#javascript-and-the-browser) · [C](#signatures-in-c)
- [What this is, and what it is not](#what-this-is-and-what-it-is-not)
- [Curves and parameters](#curves-and-parameters)
- [The C library](#the-c-library) — [Build](#build) · [Install and consume](#install-and-consume) · [Examples](#examples)
- [Testing and verification](#testing-and-verification)
- [Performance](#performance)
- [Repository layout](#repository-layout)
- [Documentation](#documentation)
- [Contributing](#contributing) · [Licence](#licence) · [Contact](#contact)

## Features

- **BLS signatures** on BLS12-381 (32-byte keys, 48-byte public keys, 96-byte
  signatures, arbitrary aggregation) implementing
  `draft-irtf-cfrg-bls-signature`, proof-of-possession, minimal-pubkey-size —
  the variant Ethereum uses. C API in [`include/elips/bls.h`](include/elips/bls.h),
  with Python and JavaScript/WebAssembly bindings in [`bindings/`](bindings/).
- **The pairing itself** on four curves — BLS12-381, BLS12-461, BN-462 and the
  original KSS16 — with the optimal ate pairing, GLV-accelerated scalar
  multiplication, and constant-time field arithmetic with assembly backends
  on x86-64 and AArch64.
- **RFC 9380 hash-to-curve** on the BLS/BN curves, byte-exact against the
  published specification vectors for BLS12-381.
- **No runtime dependencies**: C11 + CMake 3.16, nothing else. The installed
  library links nothing but libc, which is what makes the WebAssembly, Python
  wheel and npm builds possible.
- **Tested, not just implemented**: known-answer vectors checked against an
  independent Python oracle and against GMP, bilinearity identities checked
  numerically on every curve, statistical timing-leakage tests with a negative
  control, and sanitizer builds — all green in CI on Linux and macOS.

## Quick start

BLS signatures on BLS12-381: 32-byte secret keys, 48-byte public keys, 96-byte
signatures, and any number of signatures aggregate into one that is still 96
bytes.

> The `elips` packages are **not on PyPI or npm yet**. Until they are, install
> from a clone. Everything below is a command you can paste.

### Python

```bash
git clone https://github.com/eNipu/elips_bn_bls
pip install ./elips_bn_bls/bindings/python
```

A C compiler is the only requirement. There is no system library to install.

```python
import elips

sk  = elips.keygen()
pk  = elips.sk_to_pk(sk)
sig = elips.sign(sk, b"hello")

elips.verify(pk, b"hello", sig)          # returns None, or raises
```

**Verification raises; it does not return a boolean.** A verify that returns a
value invites `if verify(...): accept()`, which is wrong in the direction that
matters. Returning `None` makes that branch never fire, so the mistake shows up
on the first *valid* signature rather than on the first forged one.

```python
try:
    elips.verify(pk, msg, sig)
except elips.ElipsError:
    reject()
```

Aggregation, which is the reason to choose BLS at all:

```python
agg = elips.aggregate([elips.sign(sk, m) for sk, m in zip(sks, msgs)])
len(agg)                                 # 96, whatever the number of signers
elips.aggregate_verify(pks, msgs, agg)
```

Full reference: [`bindings/python/README.md`](bindings/python/README.md).

### JavaScript and the browser

```bash
cd elips_bn_bls/bindings/js
. /path/to/emsdk/emsdk_env.sh && ./build.sh
```

```js
import { load } from "./elips.mjs";
const elips = await load();

const sk  = elips.keygen();
const pk  = elips.skToPk(sk);
const msg = new TextEncoder().encode("hello");
const sig = elips.sign(sk, msg);

elips.verify(pk, msg, sig);              // returns undefined, or throws
```

One 68 KB file with the WebAssembly embedded, so there is no `.wasm` path to
configure and it works the same from a `<script type="module">` tag, a bundler
and node.

Full reference: [`bindings/js/README.md`](bindings/js/README.md).

## What this is, and what it is not

**It is** an implementation of `draft-irtf-cfrg-bls-signature` on BLS12-381,
proof-of-possession scheme, minimal-pubkey-size — the variant Ethereum uses.
Every operation is checked against
[py_ecc](https://github.com/ethereum/py_ecc), an independent implementation, on
every build, in both directions, because an implementation can be
self-consistently wrong and pass a one-way check. The field arithmetic,
hash-to-curve and pairing underneath are pinned against RFC 9380's published
vectors and against a Python oracle written from the defining equations.

The parts that handle a secret key are constant time, and that is tested rather
than asserted: a statistical timing test and a scan of the generated object
code both run on every build. See
[Constant time](CONTRIBUTING.md#constant-time) for what each one catches and
why both are needed.

**It is not audited.** Implementing the draft and agreeing with another
implementation is a different claim from having been reviewed by a
cryptographer. No formal review has happened. This repository is provided **for
research and study purposes only — do not use it in production**, and do not use
it to protect anything that matters yet.

## Curves and parameters

The library is compiled for one curve at a time, chosen with `-DELIPS_CURVE`
(the field width must be a compile-time constant for the loops to unroll and
for the assembly to target a known width):

```bash
cmake -B build -DELIPS_CURVE=BLS12_381    # default, and the only standardised one
cmake -B build -DELIPS_CURVE=BLS12_461
cmake -B build -DELIPS_CURVE=BN_462
cmake -B build -DELIPS_CURVE=KSS16        # original KSS16 (k = 16, y^2 = x^3 + x)
```

**Use BLS12-381 unless you have a reason not to**: it is the only one with a
specification, so it is the only one that interoperates. The signature layer is
BLS12-381 only, because the others have no registered ciphersuite.

What the parameters mean, and what this library compiles in for each curve:

| parameter | meaning |
|---|---|
| `p` | the base field prime — all G1 arithmetic is in Fp |
| `r` | the prime order of the subgroup the protocol actually uses |
| equation | the short-Weierstrass curve `y² = x³ + a x + b` over Fp |
| `k` | the embedding degree — the pairing lands in the r-th roots of unity in Fp^k |
| G2 | where the second argument of the pairing lives |

| curve | equation over Fp | p | r | k | G2 | pairing value |
|---|---|---|---|---|---|---|
| BLS12-381 | y² = x³ + 4 | 381 bits | 255 bits | 12 | sextic twist in Fp² | `e³` (see below) |
| BLS12-461 | y² = x³ + 4 | 461 bits | 308 bits | 12 | sextic twist in Fp² | `e³` |
| BN-462 | y² = x³ − 4 | 462 bits | 462 bits | 12 | sextic twist in Fp² | `e` exactly |
| KSS16 | y² = x³ + x | 339 bits | 263 bits | 16 | quartic twist E′(Fp⁴), y² = x³ + v⁻¹ x, embedded into E(Fp16) | `e` exactly (ate over t−1, plus 35-bit optimal ate) |

**On BLS12 the pairing returns `e³`, not `e`.** That is a property of the
standard final-exponentiation chain, which RELIC and the original library also
use, and not a defect: since `gcd(3, r) = 1` it is still bilinear and
non-degenerate, so any protocol that only compares pairings is unaffected. Raw
values will not match an implementation that outputs `e`; use
`pairing_final_exp_plain` when the exact value is needed.

KSS16 (Kachisa–Schaefer–Scott, embedding degree 16) has no *sextic* twist — 6
does not divide 16 — so the Fp2 twist API used by BLS12/BN does not apply.
It does have a quartic twist over Fp⁴ = Fp[v]/(v⁴ − 2) (v = w⁴, since
16/4 = 4): E′: y² = x³ + v⁻¹ x (v⁻¹ = ½ v³) embeds into E(Fp16) by
ψ(x, y) = (x·w², y·w³) onto G2 = ker(π − [p]) ⊂ E(Fp16)[r], where G2 points
are currently stored. Both the plain ate pairing (`kss16_pairing`, loop t − 1)
and Vercauteren's 35-bit optimal ate pairing (`kss16_opt_ate_pairing`, via
x + p − 2p⁵ ≡ 0 mod r) execute their Miller loops and 35-bit + 2-descent G2
subgroup checks in homogeneous projective coordinates on E′(Fp⁴) with sparse
line evaluation, in
[`include/elips/kss16_pairing.h`](include/elips/kss16_pairing.h), with the Fp16
4-level Karatsuba tower in [`include/elips/fp16.h`](include/elips/fp16.h);
`elips/pairing.h` includes it transparently. The final exponentiation
(p¹⁶ − 1)/r splits as (p⁸ − 1) times an 8-stream base-p Frobenius Shamir
multi-exponentiation with 36-multiply cyclotomic squarings. All curve constants
live in
[`include/elips/kss16_params.h`](include/elips/kss16_params.h) and were
verified against an independent Python oracle.

The test suite always builds all four curves, because the vectors have to
cover all of them. Generators, encodings, sizes and hash-to-curve suites per
curve: [`CURVES.md`](CURVES.md). Why the pairing is bilinear, non-degenerate
and lands in the r-th roots of unity — and where the tests prove each of those
numerically on every curve: [`BILINEARITY.md`](BILINEARITY.md).

---

# The C library

The layer the bindings are built on. Two headers matter:
[`include/elips/bls.h`](include/elips/bls.h) for signatures, and
[`include/elips/pairing.h`](include/elips/pairing.h) with its neighbours for
the pairing itself.

## Build

Requirements are CMake 3.16 or newer and a C11 compiler. That is all: **the
library has no runtime dependencies**. Nothing under `src/` includes a
third-party header, and the installed library links nothing but libc.

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Building the test suite additionally needs GMP, which is used as an
independent oracle rather than by the library. See
[CONTRIBUTING.md](CONTRIBUTING.md).

## Signatures, in C

```c
#include "elips/bls.h"

uint8_t sk[ELIPS_BLS_SK_BYTES], pk[ELIPS_BLS_PK_BYTES];
uint8_t sig[ELIPS_BLS_SIG_BYTES];

elips_bls_keygen_random(sk);
elips_bls_sk_to_pk(pk, sk);
elips_bls_sign(sig, sk, msg, msg_len);

if (elips_bls_verify(pk, msg, msg_len, sig) == ELIPS_BLS_OK) {
    /* good */
}
```

Nothing returns a boolean; every function returns `ELIPS_BLS_OK`, which is
zero, or a negative code. `if (elips_bls_verify(...))` is therefore true on
*failure*, which is the safe way round. Link against `ELiPS::bls`.

`elips_bls` is a separate CMake target that consumes only the public headers of
the core, so a project that wants the pairing and not the protocol can ignore
it entirely.

## Install and consume

```bash
cmake --install build --prefix /usr/local
```

```cmake
find_package(ELiPS REQUIRED)
target_link_libraries(app PRIVATE ELiPS::arith)   # or ELiPS::bls
```

`ELiPS_CURVE` is set in the package config so a consumer can read back which
curve was installed. No dependency is imposed on the consumer.

## Examples

Three runnable programs under `examples/`, built for the selected curve and run
by CTest so they cannot rot:

```bash
./build/examples/elips_example_pairing   # bilinearity, validation, timing
./build/examples/elips_example_hash      # hash-to-curve, encodings, what the
                                         # deserializer refuses and why
./build/examples/elips_example_bls       # the pairing identity behind BLS,
                                         # built from the low-level API
```

The BLS example predates `elips/bls.h` and builds a signature scheme out of the
primitives by hand. It is useful for seeing what the pairing is doing and is
explicitly not a scheme to deploy: it uses its own domain separation tag rather
than the IETF ciphersuite and has no proof of possession. **Use
`elips/bls.h`**, which has both.

---

## Testing and verification

```bash
ctest --test-dir build --output-on-failure
```

The suite runs known-answer vectors for all four curves (field, curve, pairing
and RFC 9380 hash-to-curve), property tests including subgroup order checks,
edge cases and aliasing contracts, timing-leakage tests with a negative
control, the examples, and negative controls that confirm the vector runners
actually detect corrupted input. Bilinearity itself is tested explicitly on
every curve — e([a]P, Q) == e(P,Q)^a, e(P, [b]Q) == e(P,Q)^b,
e([a]P, [b]Q) == e(P,Q)^(ab), e(P1+P2, Q) == e(P1,Q)·e(P2,Q), e^r == 1 and
e(G1,G2) != 1 — see `test/edge_test.c` (BLS12/BN) and `test/kss16_pairing_test.c`
(KSS16), and [`BILINEARITY.md`](BILINEARITY.md) for the mathematical
explanation. CI runs the suite on Release, AddressSanitizer and
UndefinedBehaviorSanitizer, on Ubuntu x86-64 and macOS AArch64, with
`-DELIPS_WERROR=ON`, and re-runs it with the assembly disabled
(`ELIPS_NO_ASM=1`) so the portable path is tested too.

Build and test details, the sanitizer builds, the constant-time checks and the
Python reference oracle: [CONTRIBUTING.md](CONTRIBUTING.md).

## Performance

Intel(R) Xeon(R) Processor @ 2.10GHz, both columns on that one machine, medians
over 21 interleaved reps. Reproduce with `bench_BLS12_381` and
`bindings/js/bench.mjs`, which measure the same two operations the same way;
the full record is in [`bench/baseline.json`](bench/baseline.json).

| | native | WebAssembly | |
|---|---|---|---|
| sign | 0.88 ms | 5.76 ms | 6.6x |
| verify | 2.21 ms | 15.28 ms | 6.9x |
| pairing | 0.97 ms | | |

Read the medians, not the spreads. Individual rows swing 5% to 40% on this
machine, but the medians agree across independent runs to within 1%, which is
the check that matters. The one exception is `ep2_in_subgroup`, which is small
enough that 2% of it is noise.

These are on a **slower machine than the previous table**, which was recorded
at 2.80GHz. Comparing the two directly understates the change: signing is 32%
faster and verification 25% faster on a host running 25% slower. The
WebAssembly column moved further still, because most of the recent work is
portable C that reaches both columns, while the x86-64 assembly reaches only
one.

The browser is slower for a structural reason rather than a missing
optimisation: `wasm32` has no 64×64 → 128 bit multiply, so every field
multiplication goes through a software helper and a pairing is tens of
thousands of them. Native x86-64 and AArch64 do it in one instruction.

The gap moves with whichever column a change reaches. x86-64 assembly for
`fp_add` and `fp_sub` sped up the native column by 1.58x and did nothing for
WebAssembly, which cannot use it, widening it to roughly 8x. Signing through
GLV then narrowed it again — that one is portable C, so it took 16.9% off
native signing and 18.5% off WebAssembly. Jacobian coordinates for G2 are the
same kind of change and narrowed it again, from 7.5x to 6.9x on verification.

---

## Repository layout

```
├── include/elips/    public headers: fp.h, fpx.h, ec.h, pairing.h, bls.h, ...
│                     (fp16.h, kss16_pairing.h, kss16_params.h for KSS16)
├── src/              the library: arith/, pairing/, hash/, bls/, util/
├── bindings/         Python and JavaScript/WebAssembly bindings
├── examples/         three runnable demos, also run by CTest
├── test/             CTest suite + test/kat/ known-answer vectors
├── tools/            reference oracle (Python), generators, verification
├── bench/            benchmark harness and recorded baselines
├── docs site         built by Doxygen from the sources (see .github/workflows)
└── *.md              MATHEMATICS.md, MATHEMATICS-PART-2.md, ARCHITECTURE.md, CURVES.md, BILINEARITY.md, ...
```

Module layout, the layering and why the boundaries are where they are:
[ARCHITECTURE.md](ARCHITECTURE.md).

## Documentation

- [MATHEMATICS.md](MATHEMATICS.md) and [Part 2](MATHEMATICS-PART-2.md) — progressive mathematical & implementation monograph (textbook definitions → algebraic optimizations → Python reference oracles → constant-time C11 & x86-64/AArch64 assembly)
- [ARCHITECTURE.md](ARCHITECTURE.md) — module layout and layering
- [CURVES.md](CURVES.md) — per-curve parameters, sizes, encodings, hash-to-curve
- [BILINEARITY.md](BILINEARITY.md) — why the pairing is bilinear, and the tests that prove it
- [CONTRIBUTING.md](CONTRIBUTING.md) — building, testing, sanitizers, constant-time checks, the oracle
- [PAIRING-PERFORMANCE.md](PAIRING-PERFORMANCE.md) — pairing benchmark record
- [Doxygen API site](https://enipu.github.io/elips_bn_bls/) — generated from the headers

The internal development documents (the modernization plan, the development
log, the API PRD) are deliberately **not tracked** here — they are working
notes, not public documentation. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Contributing

Build and test instructions, the sanitizer builds, the constant-time checks and
the Python reference oracle: [CONTRIBUTING.md](CONTRIBUTING.md).

## Licence

LGPL. See [`COPYING.LESSER`](COPYING.LESSER).

## Contact

khandaker@s.okayama-u.ac.jp
