# DIVA (MATH77) in Tudat: notice file

DIVA is the variable-order Adams integrator of the MATH77 library. Author: F. T. Krogh (Jet Propulsion Laboratory),
with the MATH77 team. The licence file asks that a citation names the authors. Reference: MATH77 Chapter 14.1,
"Variable Order Adams Method for Ordinary Differential Equations", F. T. Krogh, July 11, 2015
(`https://netlib.org/math/docpdf/ch14-01.pdf`); Krogh, F. T. (1974), Changing stepsize in the integration of
differential equations using modified divided differences, Lecture Notes in Mathematics 362, pp. 22-71, Springer,
DOI 10.1007/BFb0066584.

## Source of the netlib files

- Archive: `https://netlib.org/math/mathc90.tgz` (the C version of MATH77), downloaded 2026-12-11.
- SHA-256 of the archive: `52c157d717ddb2bd0d824f300f962b5cab8ad29e97a2423f385f5681187622e4`.
- The 9 files below are copies of the archive files, with no change.

| File | SHA-256 | Contents |
| --- | --- | --- |
| `diva.c` | `cac3c75330e7af8c03024e730128244bcfa2e1ee8c7b1ad6d01b9347e530de52` | DIVA, DIVAA, DIVABU, DIVACO, DIVACR, DIVAHC, DIVAIN, DIVAOP, DIVAPR |
| `dmess.c` | `f2adcc0bbe2e254b839b8e91027f10857501c563d89ef5ef2f5479321770033b` | DMESS (messages with floating-point data) |
| `mess.c` | `3cafa3b39eb9e80bfee70655aae4358ba09aa126eff18eb5fa1c5ec9b9d2168a` | MESS, MESSFT, MESSFI, MESSPR (message processing) |
| `optchk.c` | `5ac67819cce145b8ca02320384891552a8bcddf2143148cf4f977ac78ce2fe47` | OPTCHK (storage check of options) |
| `diva.h` | `bd529b72460ae54736578a6263b40c88578d46b9697d93564eb405641e0b3b19` | prototypes |
| `dmess.h` | `4eab51dfa753fa03c6dc98ef799e58bdb8257c3ea8672f400145c053bd499989` | prototypes |
| `mess.h` | `4b7e1f98f6aee4a794cad5930435beb1706d2a2ddde258d9213599418bb67a93` | prototypes |
| `optchk.h` | `4c5ed0363eda698206a22030561b947e1f2dd907b9166ea5075abf6a74a0ac41` | prototypes |
| `license` | `997917e181b1f271b6e25a309fd7ce5ae66bd62ccf9f8420e550b4ea00090771` | the licence of the archive |

## Licence

The 4 C files (`diva.c`, `dmess.c`, `mess.c`, `optchk.c`) have the notice "Copyright (c) 1996 California Institute
of Technology, Pasadena, CA. ALL RIGHTS RESERVED. Based on Government Sponsored Research NAS7-03001." The 4 headers
have no notice. The conditions and the disclaimer are in the file
`license` of this folder (a BSD 3-Clause form). Keep `license` with these files, in source form and with a binary.

## The new files `fcrt.h` and `fhelp.c`

`fcrt.h` and `fhelp.c` are not from netlib. They are new work for this fork (owner's ruling of 2026-12-11). They
were written from the calling needs of the 8 files above and from a specification of these needs. They have only
the names that DIVA uses: the type names, constants and macros of the translated Fortran code in `fcrt.h`, and
the functions `powi`, `f_strncpy`, `istrstr` and the variables `f_d_`, `f_l_` in `fhelp.c`. They have the licence
of this fork (the file `LICENSE` at the top of the repository).

Rules of the new files that can change results:

- `powi(x, n)` with `n < 0` gives `1/(x**|n|)` (the division is the last operation). This is the rule of gfortran,
  so that the C build gives the same bits as the Fortran DIVA compiled with gfortran.
- `fmax(a, b)` and `fmin(a, b)` give the second argument if the comparison is false (equal values or a NaN).
- `sign(a, b)` gives `+|a|` if `b` is `-0.0` (the Fortran 77 rule).

## Build facts

1. `dmess.c` and `mess.c` both define the common blocks `messcc`, `cmessi` and `cmessc` as C tentative
   definitions. GCC 10 and later and Clang 11 and later need `-fcommon` for the link. `CMakeLists.txt` sets it.
2. The files compile as C11 (`C_STANDARD 11`). The new `fhelp.c` has no K&R function definition.
3. `fcrt.h` defines the macros `max`, `min`, `fmax`, `fmin`, `sign` and `SQ`. C++ code must not include `fcrt.h`,
   `diva.h`, `dmess.h`, `mess.h` or `optchk.h`. C++ code declares the C functions with its own `extern "C"`
   prototypes.
4. The files are not in a unity build (`UNITY_BUILD OFF`).
5. `mess.c` calls `exit(0)` after a message with a stop level above the MESS stop level. The new `fhelp.c` does not
   call `exit`.
6. DIVA keeps its state in global C variables and static local variables. Only one DIVA integration can be active
   in a process at a time. DIVA is not safe for threads.
7. Do not compile these files with `-ffast-math` or `-funsafe-math-optimizations`.
