/* Used in place of the compiler's own <omp.h> when it has no OpenMP: one thread. */
#pragma once
static inline int omp_get_max_threads(void) { return 1; }
static inline int omp_get_num_threads(void) { return 1; }
static inline int omp_get_thread_num(void) { return 0; }
