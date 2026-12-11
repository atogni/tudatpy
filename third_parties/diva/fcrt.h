/*
 * fcrt.h: helper types and macros for the C files of DIVA (MATH77).
 *
 * This file is new work for this fork of Tudat (2026). It is not the file
 * with the same name from netlib. It was written from the calling needs of
 * diva.c, dmess.c, mess.c and optchk.c (netlib mathc90) and from the
 * specification reports/tudat/wu-679-helpers-spec.md of atogni/lagrangia.
 * It has only the names that these four files use.
 *
 * Licence: the same licence as this fork. See the file LICENSE at the top of
 * the repository.
 *
 * Do not include this file in C++ code. It defines the macros max, min,
 * fmax, fmin, sign, SQ, TRUE and FALSE.
 */
#ifndef TUDAT_DIVA_FCRT_H
#define TUDAT_DIVA_FCRT_H

/* All standard headers come first. Thus no standard header is read after
   the macros below are defined. */
#include <math.h>
#include <float.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Types of the translated Fortran code. */
typedef long LOGICAL32;  /* Fortran LOGICAL: one storage unit, as INTEGER */
typedef char byte;       /* one character */
typedef char *STRING;    /* a character string argument */

/* Fortran logical constants .TRUE. and .FALSE. */
#define TRUE 1
#define FALSE 0

/* A Fortran CHARACTER argument: a pointer and the length of one element. */
#define CHAR_INT char*, int

/* Scratch values of ARITHIF and IARITHIF (defined in fhelp.c). */
extern double f_d_;
extern long f_l_;

/* Functions of fhelp.c. */
double powi(double x, long n);
char *f_strncpy(char *dest, char *src, int count);
int istrstr(char *text, char *part);

#ifdef max
#undef max
#endif
#ifdef min
#undef min
#endif
#ifdef fmax
#undef fmax
#endif
#ifdef fmin
#undef fmin
#endif

/* X**2 for an argument of each arithmetic type. */
#define SQ(x) ((x) * (x))

/* Fortran MAX0 and MIN0: the result is long. */
#define max(a, b) ((long)((a) > (b) ? (a) : (b)))
#define min(a, b) ((long)((a) < (b) ? (a) : (b)))

/* Fortran DMAX1 and DMIN1. If the comparison is false (equal values or a
   NaN), the result is the second argument. This is not the rule of the C
   library functions fmax and fmin. */
#define fmax(a, b) ((double)((a) > (b) ? (a) : (b)))
#define fmin(a, b) ((double)((a) < (b) ? (a) : (b)))

/* Fortran DSIGN: |a| with the sign of b. b = -0.0 gives +|a|. */
#define sign(a, b) ((b) < 0 ? -fabs(a) : fabs(a))

/* The branch of a Fortran arithmetic IF: -1, 0 or +1. The argument is
   evaluated one time. A NaN gives 0. */
#define ARITHIF(x) \
    (f_d_ = (double)(x), (f_d_ > 0.0 ? 1 : (f_d_ < 0.0 ? -1 : 0)))
#define IARITHIF(x) \
    (f_l_ = (long)(x), (f_l_ > 0L ? 1 : (f_l_ < 0L ? -1 : 0)))

/* The iteration count of a Fortran DO loop with start i, end t and
   increment n: MAX( (t - i + n)/n, 0 ). The function that uses it declares
   the long variables _d_l and _d_m. n is evaluated one time. */
#define DOCNT(i, t, n) \
    (_d_l = (n), _d_m = ((t) - (i) + _d_l) / _d_l, (_d_m > 0 ? _d_m : 0L))

/* A C string of one character c in the char buffer t[2]. The value is t. */
#define STR1(t, c) ((t)[0] = (c), (t)[1] = '\0', (t))

#endif /* TUDAT_DIVA_FCRT_H */
