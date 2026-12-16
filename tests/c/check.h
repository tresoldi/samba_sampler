/* A minimal test harness: CHECK counts failures; main returns their number. */
#ifndef SB_CHECK_H
#define SB_CHECK_H

#include <stdio.h>
#include <string.h>

static int failures = 0;

#define CHECK(cond)                                                                                                    \
    do {                                                                                                               \
        if (!(cond)) {                                                                                                 \
            fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond);                                  \
            failures++;                                                                                                \
        }                                                                                                              \
    } while (0)

#define CHECK_OK(expr)                                                                                                 \
    do {                                                                                                               \
        sb_error e_;                                                                                                   \
        sb_status s_;                                                                                                  \
        e_.message[0] = '\0';                                                                                          \
        s_ = (expr);                                                                                                   \
        (void)e_;                                                                                                      \
        if (s_ != SB_OK) {                                                                                             \
            fprintf(stderr, "%s:%d: %s returned %s\n", __FILE__, __LINE__, #expr, sb_status_string(s_));             \
            failures++;                                                                                                \
        }                                                                                                              \
    } while (0)

#define CHECK_NEAR(a, b, tol) CHECK(fabs((a) - (b)) <= (tol))

#define DONE()                                                                                                         \
    do {                                                                                                               \
        if (failures) fprintf(stderr, "%d failure(s)\n", failures);                                                   \
        return failures ? 1 : 0;                                                                                       \
    } while (0)

#endif
