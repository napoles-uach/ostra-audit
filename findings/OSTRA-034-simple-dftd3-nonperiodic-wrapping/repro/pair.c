// PBE0-D3(BJ), no ATM. All lengths in bohr. Each lattice vector has length 100.
#include <s-dftd3.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static void check(dftd3_error err) {
    if (dftd3_check_error(err)) {
        char msg[512] = {0};
        const int len = sizeof msg;
        dftd3_get_error(err, msg, &len);
        fprintf(stderr,"%s\n",msg);
        exit(2);
    }
}

int main(void) {
    const double cell[9] = {100,0,0, 0,100,0, 0,0,100};
    const int z[2] = {6,6};
    const char *path[3] = {"new","update","update_lattice"};
    dftd3_error err = dftd3_new_error();
    dftd3_param par = dftd3_load_rational_damping(err,"pbe0",false);
    check(err);
    puts("mask,axis,path,center_bohr,E_Eh,g1_axis,g2_axis");
    for (int mask=0; mask<8; ++mask) {
        const bool pbc[3] = {mask&4, mask&2, mask&1};
        for (int axis=0; axis<3; ++axis) {
            double center[6] = {50,50,50,50,50,50};
            center[axis] -= 2.5;
            center[axis+3] += 2.5;
            for (int method=0; method<3; ++method) {
                for (int offset=0; offset<=50; offset+=50) {
                    double target[6];
                    for (int j=0; j<6; ++j)
                        target[j] = center[j] - ((j%3==axis) ? offset : 0);
                    dftd3_structure mol = dftd3_new_structure(
                        err,2,z,method ? center : target,cell,pbc);
                    check(err);
                    dftd3_model model = dftd3_new_d3_model(err,mol);
                    check(err);
                    if (method) {
                        dftd3_update_structure(err,mol,target,method==1 ? NULL : cell);
                        check(err);
                    }
                    double e=0, g[6]={0}, v[9]={0};
                    dftd3_get_dispersion(err,mol,model,par,&e,g,v);
                    check(err);
                    if (!isfinite(e)) return 2;
                    for (int j=0; j<6; ++j)
                        if (!isfinite(g[j]) || (j%3!=axis && fabs(g[j])>1e-12)) return 2;
                    printf("%d%d%d,%c,%s,%d,%.17g,%.17g,%.17g\n",
                        pbc[0],pbc[1],pbc[2],"xyz"[axis],path[method],
                        50-offset,e,g[axis],g[axis+3]);
                    dftd3_delete_model(&model);
                    dftd3_delete_structure(&mol);
                }
            }
        }
    }
    dftd3_delete_param(&par);
    dftd3_delete_error(&err);
    return 0;
}
