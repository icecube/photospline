
#ifndef PHOTOSPLINE_CFITTER_CHOLESKY_SOLVE_H
#define PHOTOSPLINE_CFITTER_CHOLESKY_SOLVE_H

#ifdef __cplusplus
extern "C" {
#endif

#include <cholmod.h>
#include <stdbool.h>
#include <pthread.h>
#include <stdint.h>
#include <inttypes.h>

#if CHOLMOD_MAIN_VERSION < 4
typedef SuiteSparse_long cholmod_long;
#define PRI_cholmod_long "ld"
#else
typedef int64_t cholmod_long;
#define PRI_cholmod_long PRId64
#endif

cholmod_dense *
cholesky_solve(cholmod_sparse *AtA, cholmod_dense *Atb, cholmod_common *c, int verbose, int n_resolves);

cholmod_sparse *
get_column(cholmod_sparse *A, cholmod_long k, cholmod_long *iPerm, 
    cholmod_long *Fset, cholmod_long nF, cholmod_common *c);

cholmod_sparse *
submatrix_symm(cholmod_sparse *A, cholmod_long *rows, cholmod_long nrows,
    cholmod_long *cols, cholmod_long ncols, cholmod_common *c);

cholmod_factor * 
modify_factor(cholmod_sparse* A, cholmod_factor *L,
    cholmod_long *F, cholmod_long *nF, cholmod_long *G, cholmod_long *nG, cholmod_long *H1, cholmod_long *nH1,
    cholmod_long *H2, cholmod_long *nH2, int verbose, cholmod_common *c);

cholmod_factor * 
modify_factor_p(cholmod_sparse *A, cholmod_factor *L,
    cholmod_long *F, cholmod_long *nF_, cholmod_long *G, cholmod_long *nG_, cholmod_long *H1, cholmod_long *nH1_,
    cholmod_long *H2, cholmod_long *nH2_, bool update, bool verbose, cholmod_common *c);

cholmod_factor * 
recompute_factor(cholmod_sparse *A, cholmod_factor *L, cholmod_long *iPerm,
    cholmod_long *F, cholmod_long nF, cholmod_common *c);

double
calc_residual(cholmod_sparse *AtA, cholmod_dense *Atb, cholmod_dense *x,
    cholmod_common *c);

#define FACTOR_INFO(L) printf(#L " is_ll: %d, is_super: %d, is_monotonic: %d, xtype: %d, ordering: %d\n",L->is_ll,L->is_super,L->is_monotonic,L->xtype,L->ordering)

#define DPRINT(vec,size,format)\
	{\
	int i;\
	printf(#vec":");\
	for (i = 0; i < size; i++) printf(format,vec[i]);\
	printf("\n");\
	}

/*
 * Get the number of threads to use from the environment variables
 * GOTO_NUM_THREADS or OMP_NUM_THREADS. Defaults to 1.
 */
int
get_nthreads(void);

typedef struct {
	
	cholmod_dense *x;   /* current solution */
	cholmod_dense *x_F; /* unconstrained local minimum */

	cholmod_sparse *AtA_F;
	cholmod_dense *Atb_F;
	cholmod_common *c; /* Caution to the wind. */

	const cholmod_long *F;
	cholmod_long nF;

	const double *alpha;   /* Descent scale to use */

	cholmod_dense *x_c; /* scaled descent, projected into feasible space */
	double residual; /* Resulting residual after orthogonal projection */

	cholmod_long *H1; /* Infeasible coefficients for this scaled descent */
	cholmod_long nH1;

	pthread_cond_t *cv;
	pthread_mutex_t *mutex;
	int state;
	int id;

} descent_trial;

enum worker_thread_state { WAIT, RUN, TERMINATE };

void
evaluate_descent(void *trial_);

int
walk_descents(cholmod_sparse *AtA_F, 
    cholmod_dense *Atb_F, cholmod_dense *x, 
    cholmod_dense *x_F, cholmod_long *F, cholmod_long *nF_, cholmod_long *H1, cholmod_long *nH1_,
    double *residual, int *residual_calcs, int verbose, cholmod_common *c);

#ifdef __cplusplus
}
#endif

#endif /* PHOTOSPLINE_CFITTER_CHOLESKY_SOLVE_H */

