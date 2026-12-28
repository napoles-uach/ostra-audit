TITLE: C API: dftd4_get_dispersion segfaults with gradient = NULL and sigma != NULL

## Summary
`dftd4_get_dispersion` accepts a gradient without sigma: the wrapper allocates a local `sigma` in that case
(src/dftd4/api.f90:731-740, "Still needs to be passed into dispersion subroutines, just won't be returned through
the API"). The opposite request, sigma without gradient, has no such branch, so `get_dispersion` receives an absent
gradient and writes to it:

```c
dftd4_get_dispersion(error, mol, disp, param, &energy, NULL, sigma);   /* segmentation fault */
```

Checked on main 4a5bbf0 and with the released 4.3.1 shared library. The Python API and the CLI always pass both
arrays and are not affected.

## Reproducer and results
NH3, PBE0-D4 (program attached below):

| Call | main |
|---|---|
| `(..., gradient, sigma)` | correct |
| `(..., gradient, NULL)` | correct |
| `(..., NULL, sigma)` | segmentation fault (exit 139) |
| `(..., NULL, NULL)` | correct (energy only) |

## Suggested fix
Mirror the existing branch for the gradient, so the Fortran routines keep receiving both arrays:

```diff
diff --git a/src/dftd4/api.f90 b/src/dftd4/api.f90
index 27d06b7..523f0e2 100644
--- a/src/dftd4/api.f90
+++ b/src/dftd4/api.f90
@@ -738,6 +738,10 @@ subroutine get_dispersion_api(verror, vmol, vdisp, vparam, &
    else if (has_grad) then
       allocate(sigma(3,3))
    end if
+   ! Same for the gradient when only sigma is requested
+   if (has_sigma .and. .not.has_grad) then
+      allocate(gradient(3, mol%ptr%nat))
+   end if
 
    ! Evaluate energy, gradient (optional), and sigma (optional) analytically
    call get_dispersion(mol%ptr, disp%ptr, param%ptr, disp%cutoff, &
```

| Test | Unpatched | Patched |
|---|---|---|
| `(..., NULL, sigma)` | segmentation fault | sigma identical to the call with both (difference 0.0) |
| Other three combinations | — | unchanged |
| `meson test` | 76 OK, 1 expected fail | 76 OK, 1 expected fail |

Returning an error for this combination would also be fine; the point is that the C entry point should not crash.

<details><summary>test_capi_sigma.c</summary>

```c
#include <stdio.h>
#include <math.h>
#include "dftd4.h"
static double md(double*a,double*b,int n){double m=0;for(int i=0;i<n;i++){double d=fabs(a[i]-b[i]);if(d>m)m=d;}return m;}
int main(void){
  int num[4]={7,1,1,1};
  double xyz[12]={0,0,0.22, 0,1.77,-0.51, 1.53,-0.885,-0.51, -1.53,-0.885,-0.51};
  dftd4_error err=dftd4_new_error();
  dftd4_structure mol=dftd4_new_structure(err,4,num,xyz,NULL,NULL,NULL);
  dftd4_model disp=dftd4_new_d4_model(err,mol);
  dftd4_param par=dftd4_load_rational_damping(err,"pbe0",true);
  double e0,e2,g0[12],s0[9],s2[9];
  dftd4_get_dispersion(err,mol,disp,par,&e0,g0,s0);
  for(int i=0;i<9;i++) s2[i]=999.0;
  dftd4_get_dispersion(err,mol,disp,par,&e2,NULL,s2);
  printf("NH3: max|sigma|(both)=%.3e  max|sigma(sigma only)-sigma(both)|=%.3e  dE=%.1e\n",md(s0,(double[9]){0},9),md(s2,s0,9),e2-e0);
  return 0;}
```
</details>

---
Found and verified as part of OSTRA (Open-Source elecTRonic-structure Audit), a physics-based audit of electronic-structure libraries. Analysis assisted by AI models (Claude, Anthropic; Gemini, Google); all results were checked and the report reviewed by a human before submission.
