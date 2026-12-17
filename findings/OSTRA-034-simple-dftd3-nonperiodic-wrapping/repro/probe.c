// Run one stream of geometries through the public D3 C API.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>
#include "s-dftd3.h"

static void check(dftd3_error e) {
    if (dftd3_check_error(e)) {
        const int size = 512;
        char msg[512] = {0};
        dftd3_get_error(e,msg,&size);
        fprintf(stderr,"%s\n",msg);
        exit(1);
    }
}

int main(int argc, char **argv) {
    bool virial = argc==2 && strcmp(argv[1], "--virial")==0;
    if (argc>1 && !virial) return 2;
    dftd3_error err = dftd3_new_error();
    dftd3_param par = dftd3_load_rational_damping(err,"pbe0",false);
    check(err);
    int n, mask;
    while (scanf("%d%d",&n,&mask)==2) {
        if (n<1 || n>128) return 2;
        int z[128];
        double xyz[384], cell[9], e=0, grad[384]={0}, vir[9]={0};
        bool pbc[] = {mask/100, (mask/10)%10, mask%10};
        for (int i=0; i<9; ++i)
            if (scanf("%lf",&cell[i])!=1) return 2;
        for (int i=0; i<n; ++i)
            if (scanf("%d%lf%lf%lf",&z[i],&xyz[3*i],&xyz[3*i+1],&xyz[3*i+2])!=4) return 2;
        dftd3_structure mol = dftd3_new_structure(err,n,z,xyz,cell,pbc);
        check(err);
        dftd3_model model = dftd3_new_d3_model(err,mol);
        check(err);
        dftd3_get_dispersion(err,mol,model,par,&e,grad,vir);
        check(err);
        printf("%.17g",e);
        for (int j=0; j<3*n; ++j) printf(" %.17g",grad[j]);
        if (virial) {
            for (int j=0; j<9; ++j) printf(" %.17g",vir[j]);
        }
        printf("\n");
        dftd3_delete_model(&model);
        dftd3_delete_structure(&mol);
    }
    dftd3_delete_param(&par);
    dftd3_delete_error(&err);
    return 0;
}
