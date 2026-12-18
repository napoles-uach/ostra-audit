// Evaluate a stream of pairs in the 120-bohr box from the blind review.
#include <stdbool.h>
#include <stdio.h>
#include <s-dftd3.h>

int main(void) {
    const int z[2] = {6,6};
    const double cell[9] = {120,0,0,0,120,0,0,0,120};
    dftd3_error err = dftd3_new_error();
    dftd3_param par = dftd3_load_rational_damping(err,"pbe0",false);
    if (dftd3_check_error(err)) return 2;
    int x,y,zp,update;
    while (scanf("%d%d%d%d",&x,&y,&zp,&update)==4) {
        const bool pbc[] = {x,y,zp};
        double start[6], target[6], e=0, g[6]={0}, vir[9]={0};
        for (int i=0; i<6; ++i)
            if (scanf("%lf%lf",&start[i],&target[i])!=2) return 2;
        dftd3_structure mol = dftd3_new_structure(err,2,z,update ? start : target,cell,pbc);
        if (dftd3_check_error(err)) return 2;
        if (update) {
            dftd3_update_structure(err,mol,target,cell);
            if (dftd3_check_error(err)) return 2;
        }
        dftd3_model model = dftd3_new_d3_model(err,mol);
        if (dftd3_check_error(err)) return 2;
        dftd3_get_dispersion(err,mol,model,par,&e,g,vir);
        if (dftd3_check_error(err)) return 2;
        printf("%.17g", e);
        for (int i=0; i<6; ++i) printf(" %.17g",g[i]);
        putchar('\n');
        dftd3_delete_model(&model);
        dftd3_delete_structure(&mol);
    }
    dftd3_delete_param(&par);
    dftd3_delete_error(&err);
    return 0;
}
