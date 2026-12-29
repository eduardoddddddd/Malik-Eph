# Malik-Eph C ABI

Build with `cargo build --release -p malik-eph-ffi`. Distribute the shared
library or link the static library for the target architecture. The interface
is [malik_eph.h](include/malik_eph.h). The [C integration test](tests/client.c)
exercises the interface, including star lookup, apparent positions and sidereal offsets.

## Lifetime and errors

A handle owns the archive. For a cascade, pass paths in descending priority.
Each lookup takes the first pack covering both body and time. The first pack
does not override the Earth/Moon mass ratio of a later pack serving the Moon.
Readers can share a handle without locks.
Give each call independent output storage and wait for every reader before
closing. Keep the default Rust panic strategy (`unwind`) for panic translation.
Invalid memory, double close and use after close are caller errors.

```c
#include "malik_eph.h"
#include <stdio.h>

int mars(const char *path, MalikJd ut) {
    char err[256];
    MalikEphHandle *h = NULL;
    int32_t rc = malik_eph_open_paths(&path, 1, &h, err, sizeof err);
    if (rc == MALIK_OK) {
        MalikPosition pos;
        rc = malik_eph_calc_ut(h, MALIK_MARS, ut, MALIK_TROPICAL,
                               &pos, err, sizeof err);
        if (rc == MALIK_OK) printf("%.9f degrees\n", pos.lon_deg);
        malik_eph_close(h, NULL, 0);
    }
    if (rc != MALIK_OK) fprintf(stderr, "%s\n", err);
    return rc;
}
```

For lists, query with a null output and capacity zero, then allocate the
reported number of **elements**. For crossings and local eclipses check
`MALIK_NOT_FOUND` before using the output. A local eclipse may exist and still
have `visible == 0`.

## Binding notes

- **Swift / Xcode** — Use `include/` as the headers directory for each static
  library slice when creating an XCFramework. It includes a module map for
  `import MalikEph`. Build device and simulator libraries separately.
- **Go** — Include the header in the cgo preamble and link the library with
  the target C toolchain. The byte constructor copies input during the call.
- **C#** — Use Cdecl P/Invoke, sequential layout, `nuint` for `size_t`,
  fixed inline cusp arrays and a SafeHandle for the owner.
- **Kotlin / JNI** — Include the header in the native bridge. Keep the
  handle alive until concurrent native calls finish. Paths require UTF-8.
- **Python** — Use `ctypes.CDLL`, declare `argtypes` and `c_int32` return
  types, model the opaque pointer as `c_void_p`, and pass records such as
  `MalikJd` by value. Use `c_size_t` for capacities and counts.

## Verification

`cargo test -p malik-eph -p malik-eph-ffi` runs the Rust and C tests with a
synthetic in-memory sky. The C test also builds the native shared library
offline and needs a C11 compiler (`clang` on MSVC, `cc` elsewhere, or a
GCC-compatible compiler selected via `CC`). These tests verify integration,
including concurrent reads. They do not measure accuracy against JPL data.
