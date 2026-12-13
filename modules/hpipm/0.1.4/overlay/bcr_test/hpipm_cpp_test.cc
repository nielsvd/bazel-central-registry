#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "hpipm_d_dense_qp.h"
#include "hpipm_d_dense_qp_dim.h"
#include "hpipm_d_dense_qp_ipm.h"
#include "hpipm_d_dense_qp_sol.h"
#include "hpipm_target.h"
#include "hpipm_timing.h"

int main() {
    hpipm_timer timer;
    hpipm_tic(&timer);

    d_dense_qp_dim dim;
    void *dim_mem = std::calloc(1, static_cast<size_t>(d_dense_qp_dim_memsize()));
    d_dense_qp_dim_create(&dim, dim_mem);
    d_dense_qp_dim_set_nv(2, &dim);
    d_dense_qp_dim_set_nb(1, &dim);

    d_dense_qp qp;
    void *qp_mem = std::calloc(1, static_cast<size_t>(d_dense_qp_memsize(&dim)));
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

    d_dense_qp_sol sol;
    void *sol_mem = std::calloc(1, static_cast<size_t>(d_dense_qp_sol_memsize(&dim)));
    d_dense_qp_sol_create(&dim, &sol, sol_mem);

    d_dense_qp_ipm_arg arg;
    void *arg_mem = std::calloc(1, static_cast<size_t>(d_dense_qp_ipm_arg_memsize(&dim)));
    d_dense_qp_ipm_arg_create(&dim, &arg, arg_mem);
    d_dense_qp_ipm_arg_set_default(BALANCE, &arg);

    d_dense_qp_ipm_ws ws;
    void *ws_mem = std::calloc(1, static_cast<size_t>(d_dense_qp_ipm_ws_memsize(&dim, &arg)));
    d_dense_qp_ipm_ws_create(&dim, &arg, &ws, ws_mem);

    d_dense_qp_ipm_solve(&qp, &sol, &arg, &ws);

    int status = -1;
    d_dense_qp_ipm_get_status(&ws, &status);
    double v[2] = {0.0, 0.0};
    d_dense_qp_sol_get_v(&sol, v);

    std::free(ws_mem);
    std::free(arg_mem);
    std::free(sol_mem);
    std::free(qp_mem);
    std::free(dim_mem);

    double elapsed = hpipm_toc(&timer);
    if (elapsed < 0.0 || status != 0 || std::fabs(v[0] - 1.0) > 1e-8 || std::fabs(v[1] - 3.0) > 1e-8) {
        std::fprintf(stderr, "hpipm_cpp_test failed: elapsed=%g status=%d v=(%.12g, %.12g)\n",
                     elapsed, status, v[0], v[1]);
        return 1;
    }
    return 0;
}
