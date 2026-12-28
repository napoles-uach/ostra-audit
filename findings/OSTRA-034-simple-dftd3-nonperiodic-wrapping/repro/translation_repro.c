// cc -std=c11 translation_repro.c -ls-dftd3 -lm -o translation_repro
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <s-dftd3.h>

static void check(dftd3_error err) {
    if (dftd3_check_error(err)) {
        char msg[512] = {0};
        const int len = sizeof msg;
        dftd3_get_error(err, msg, &len);
        fprintf(stderr, "%s\n", msg);
        exit(2);
    }
}

int main(void) {
    const int z[] = {6,6};
    const bool pbc[] = {true,true,false};
    const double cell[] = {100,0,0, 0,100,0, 0,0,100};
    const double center[] = {50,50,47.5, 50,50,52.5};
    const double cross[] = {50,50,-2.5, 50,50,2.5};
    const char *path[] = {"centered","update","new"};
    dftd3_error err = dftd3_new_error();
    dftd3_param par = dftd3_load_rational_damping(err,"pbe0",false);
    check(err);
    dftd3_structure mol = NULL;
    dftd3_model model = NULL;
    double ref = 0, grad[6] = {0};
    int failed = 0;
    puts("path E_Eh g1z_Eh_per_bohr g2z_Eh_per_bohr");
    for (int i=0; i<3; ++i) {
        if (i == 1) {
            dftd3_update_structure(err,mol,cross,NULL);
            check(err);
        } else {
            mol = dftd3_new_structure(err,2,z,i==0 ? center : cross,cell,pbc);
            check(err);
            model = dftd3_new_d3_model(err,mol);
            check(err);
        }
        double e = 0, g[6] = {0}, vir[9] = {0};
        dftd3_get_dispersion(err,mol,model,par,&e,g,vir);
        check(err);
        printf("%s %.17g %.17g %.17g\n",path[i],e,g[2],g[5]);
        if (!isfinite(e)) return 2;
        if (!i) ref = e;
        if (fabs(e-ref)>1e-12 || fabs(e+0.000598674057547129)>1e-12) failed = 1;
        for (int j=0; j<6; ++j) {
            if (!isfinite(g[j])) return 2;
            if (!i) grad[j] = g[j];
            if (fabs(g[j]-grad[j])>1e-12) failed = 1;
        }
        if (i) {
            dftd3_delete_model(&model);
            dftd3_delete_structure(&mol);
        }
    }
    dftd3_delete_param(&par);
    dftd3_delete_error(&err);
    return failed;
}
