/*
 * Trigonometry that gives the same bits on every platform: ported from
 * fdlibm (Sun Microsystems, freely redistributable; see NOTICE), using only
 * IEEE-754 +, -, *, / and sqrt, compiled without contraction into FMA.
 */
#ifndef SB_DMATH_H
#define SB_DMATH_H

/* For |x| <= 2*pi. */
double sbi_sin(double x);
double sbi_cos(double x);
/* For |x| <= 1. */
double sbi_asin(double x);

#endif
