/*
 * fhelp.c: helper functions for the C files of DIVA (MATH77).
 *
 * This file is new work for this fork of Tudat (2026). It is not the file
 * with the same name from netlib. It was written from the calling needs of
 * diva.c, dmess.c and mess.c (netlib mathc90) and from the specification
 * reports/tudat/wu-679-helpers-spec.md of atogni/lagrangia. It has only the
 * names that these files use: powi, f_strncpy, istrstr, f_d_ and f_l_.
 *
 * Licence: the same licence as this fork. See the file LICENSE at the top of
 * the repository.
 */
#include "fcrt.h"

/* Scratch values of the macros ARITHIF and IARITHIF of fcrt.h. */
double f_d_ = 0.0;
long f_l_ = 0L;

/*
 * x to the integer power n (Fortran X**N with an INTEGER N).
 * Binary method from right to left. For n < 0 the result is 1/(x**|n|):
 * the division is the last operation (rule P2 of the specification, the
 * same rule as gfortran). x = 0 gives +0.0 for each n.
 */
double powi(double x, long n)
{
    unsigned long m;
    double b;
    double r;

    if (x == 0.0) {
        return 0.0;
    }
    m = (n < 0) ? 0UL - (unsigned long)n : (unsigned long)n;
    b = x;
    r = (m & 1UL) ? b : 1.0;
    m >>= 1;
    while (m != 0UL) {
        b = b * b;
        if (m & 1UL) {
            r = r * b;
        }
        m >>= 1;
    }
    return (n < 0) ? 1.0 / r : r;
}

/*
 * Fortran character assignment of the C string src to dest, which has the
 * Fortran length count. A short value is filled with blanks to the right.
 * A long value is cut at count characters. A null character goes into
 * dest[count], thus dest must have count + 1 characters.
 */
char *f_strncpy(char *dest, char *src, int count)
{
    int k = 0;

    if (dest == NULL || src == NULL || count <= 0) {
        return NULL;
    }
    while (k < count && src[k] != '\0') {
        dest[k] = src[k];
        k++;
    }
    while (k < count) {
        dest[k] = ' ';
        k++;
    }
    dest[count] = '\0';
    return dest;
}

/*
 * Fortran INDEX: the position (from 1) of the first occurrence of part in
 * text, or 0 if part does not occur. An empty part gives 1.
 */
int istrstr(char *text, char *part)
{
    const char *p = strstr(text, part);

    return (p == NULL) ? 0 : (int)(p - text) + 1;
}
