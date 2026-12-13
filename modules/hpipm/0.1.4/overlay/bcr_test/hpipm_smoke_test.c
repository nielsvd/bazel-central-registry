#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "hpipm_d_dense_qp.h"
#include "hpipm_d_dense_qp_dim.h"
#include "hpipm_d_dense_qp_ipm.h"
#include "hpipm_d_dense_qp_sol.h"
#include "hpipm_d_ocp_qcqp_red.h"
#include "hpipm_d_ocp_qp.h"
#include "hpipm_d_ocp_qp_dim.h"
#include "hpipm_d_ocp_qp_ipm.h"
#include "hpipm_d_ocp_qp_sol.h"
#include "hpipm_d_sim_rk.h"
#include "hpipm_target.h"

static int test_dense_qp(void) {
    /* Minimize 0.5*(v0^2 + v1^2) - (2*v0 + 3*v1) s.t. -10 <= v0 <= 1 -> v* = (1, 3). */
    struct d_dense_qp_dim dim;
    void *dim_mem = calloc(1, (size_t)d_dense_qp_dim_memsize());
    d_dense_qp_dim_create(&dim, dim_mem);
    d_dense_qp_dim_set_nv(2, &dim);
    d_dense_qp_dim_set_nb(1, &dim);

    struct d_dense_qp qp;
    void *qp_mem = calloc(1, (size_t)d_dense_qp_memsize(&dim));
    d_dense_qp_create(&dim, &qp, qp_mem);

    double H[4] = {1.0, 0.0, 0.0, 1.0};
    double g[2] = {-2.0, -3.0};
    int idxb[1] = {0};
    double lb[1] = {-10.0};
    double ub[1] = {1.0};
    d_dense_qp_set_H(H, &qp);
    d_dense_qp_set_g(g, &qp);
    d_dense_qp_set_idxb(idxb, &qp);
    d_dense_qp_set_lb(lb, &qp);
    d_dense_qp_set_ub(ub, &qp);

    struct d_dense_qp_sol sol;
    void *sol_mem = calloc(1, (size_t)d_dense_qp_sol_memsize(&dim));
    d_dense_qp_sol_create(&dim, &sol, sol_mem);

    struct d_dense_qp_ipm_arg arg;
    void *arg_mem = calloc(1, (size_t)d_dense_qp_ipm_arg_memsize(&dim));
    d_dense_qp_ipm_arg_create(&dim, &arg, arg_mem);
    d_dense_qp_ipm_arg_set_default(BALANCE, &arg);

    struct d_dense_qp_ipm_ws ws;
    void *ws_mem = calloc(1, (size_t)d_dense_qp_ipm_ws_memsize(&dim, &arg));
    d_dense_qp_ipm_ws_create(&dim, &arg, &ws, ws_mem);

    d_dense_qp_ipm_solve(&qp, &sol, &arg, &ws);

    int status = -1;
    d_dense_qp_ipm_get_status(&ws, &status);
    double v[2] = {0.0, 0.0};
    d_dense_qp_sol_get_v(&sol, v);

    free(ws_mem);
    free(arg_mem);
    free(sol_mem);
    free(qp_mem);
    free(dim_mem);

    if (status != 0 || fabs(v[0] - 1.0) > 1e-8 || fabs(v[1] - 3.0) > 1e-8) {
        fprintf(stderr, "dense_qp failed: status=%d v=(%.12g, %.12g)\n", status, v[0], v[1]);
        return 1;
    }
    return 0;
}

static int test_ocp_qp(void) {
    /* 1-step scalar LQR: x1 = x0 + u0, x0 = 2, min 0.5*(u0^2 + x1^2) -> u0 = -1, x1 = 1. */
    const int N = 1;
    int nx[2] = {1, 1};
    int nu[2] = {1, 0};
    int nbx[2] = {1, 0};
    int nbu[2] = {0, 0};
    int ng[2] = {0, 0};
    int ns[2] = {0, 0};

    struct d_ocp_qp_dim dim;
    void *dim_mem = calloc(1, (size_t)d_ocp_qp_dim_memsize(N));
    d_ocp_qp_dim_create(N, &dim, dim_mem);
    d_ocp_qp_dim_set_all(nx, nu, nbx, nbu, ng, ns, &dim);

    struct d_ocp_qp qp;
    void *qp_mem = calloc(1, (size_t)d_ocp_qp_memsize(&dim));
    d_ocp_qp_create(&dim, &qp, qp_mem);

    double A[1] = {1.0};
    double B[1] = {1.0};
    double Q0[1] = {0.0};
    double R0[1] = {1.0};
    double Q1[1] = {1.0};
    int idxbx0[1] = {0};
    double x0[1] = {2.0};

    d_ocp_qp_set_A(0, A, &qp);
    d_ocp_qp_set_B(0, B, &qp);
    d_ocp_qp_set_Q(0, Q0, &qp);
    d_ocp_qp_set_R(0, R0, &qp);
    d_ocp_qp_set_Q(1, Q1, &qp);
    d_ocp_qp_set_idxbx(0, idxbx0, &qp);
    d_ocp_qp_set_lbx(0, x0, &qp);
    d_ocp_qp_set_ubx(0, x0, &qp);

    struct d_ocp_qp_sol sol;
    void *sol_mem = calloc(1, (size_t)d_ocp_qp_sol_memsize(&dim));
    d_ocp_qp_sol_create(&dim, &sol, sol_mem);

    struct d_ocp_qp_ipm_arg arg;
    void *arg_mem = calloc(1, (size_t)d_ocp_qp_ipm_arg_memsize(&dim));
    d_ocp_qp_ipm_arg_create(&dim, &arg, arg_mem);
    d_ocp_qp_ipm_arg_set_default(BALANCE, &arg);

    struct d_ocp_qp_ipm_ws ws;
    void *ws_mem = calloc(1, (size_t)d_ocp_qp_ipm_ws_memsize(&dim, &arg));
    d_ocp_qp_ipm_ws_create(&dim, &arg, &ws, ws_mem);

    d_ocp_qp_ipm_solve(&qp, &sol, &arg, &ws);

    int status = -1;
    d_ocp_qp_ipm_get_status(&ws, &status);
    double u0[1] = {0.0};
    double x1[1] = {0.0};
    d_ocp_qp_sol_get_u(0, &sol, u0);
    d_ocp_qp_sol_get_x(1, &sol, x1);

    free(ws_mem);
    free(arg_mem);
    free(sol_mem);
    free(qp_mem);
    free(dim_mem);

    if (status != 0 || fabs(u0[0] - (-1.0)) > 1e-8 || fabs(x1[0] - 1.0) > 1e-8) {
        fprintf(stderr, "ocp_qp failed: status=%d u0=%.12g x1=%.12g\n", status, u0[0], x1[0]);
        return 1;
    }
    return 0;
}

static int test_makefile_extras_linked(void) {
    /* Verify symbols from ocp_qp/d_ocp_qcqp_red.c and sim_core/d_sim_rk.c are linked. */
    struct d_ocp_qcqp_reduce_eq_dof_arg red_arg;
    d_ocp_qcqp_reduce_eq_dof_arg_create(&red_arg, NULL);
    d_ocp_qcqp_reduce_eq_dof_arg_set_default(&red_arg);
    if (d_sim_rk_data_memsize(4) == 0) {
        fprintf(stderr, "d_sim_rk_data_memsize(4) returned 0\n");
        return 1;
    }
    return 0;
}

int main(void) {
    if (test_dense_qp() != 0) return 1;
    if (test_ocp_qp() != 0) return 1;
    if (test_makefile_extras_linked() != 0) return 1;
    return 0;
}
