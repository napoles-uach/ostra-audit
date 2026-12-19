TITLE: No error for elements without EEQ parameters (Z > 103): EEQ2019 returns charges with the wrong sign

## Summary
The EEQ2019 and EEQBC2025 parameter tables stop at Z = 103 (src/multicharge/param/eeq2019.f90:56, `max_elem = 103`).
Beyond that the getters return -1, and `new_eeq2019_model` / `new_eeqbc2025_model` do not check. For Rf-Og:

- EEQ2019 returns charges without any error, with the superheavy atom negative against oxygen.
- EEQBC2025 fails later with "Bunch-Kaufman factorization failed", which does not point to the cause.

dftd4 rejects only Z = 104-111 (dftd4 src/dftd4/model/d4.f90:106), so Cn-Og reach this path through dftd4: with dftd4
4.3.1 (Python), Cn-O gives q(Cn) = -0.89 and a dispersion energy is returned.

Checked on main aa2daad.

## Reproducer and results
Diatomic Z-O at 3.8 bohr (program attached below):

| Z | EEQ2019 on main | EEQBC2025 on main |
|---|---|---|
| 80 (Hg), 103 (Lr) | q(Z) = +0.47, +0.43 | q(Z) = +0.48, +0.59 |
| 104 (Rf) | q(Z) = -0.88, no error | "Bunch-Kaufman factorization failed" |
| 112 (Cn) | q(Z) = -0.89, no error | same |
| 118 (Og) | q(Z) = -0.88, no error | same |

## Suggested fix
Check the parameters in the two constructors and return an error naming the element:

```diff
diff --git a/src/multicharge/param.f90 b/src/multicharge/param.f90
index 605e3cd..eccd583 100644
--- a/src/multicharge/param.f90
+++ b/src/multicharge/param.f90
@@ -15,7 +15,7 @@
 
 module multicharge_param
    use mctc_data, only: get_covalent_rad, get_pauling_en, get_vdw_rad
-   use mctc_env, only: error_type, wp
+   use mctc_env, only: error_type, fatal_error, wp
    use mctc_io, only: structure_type
    use mctc_io_convert, only: autoaa
    use multicharge_model, only: mchrg_model_type, &
@@ -64,6 +64,12 @@ subroutine new_eeq2019_model(mol, model, error)
    rad = get_eeq_rad(mol%num)
    rcov = get_covalent_rad(mol%num)
 
+   if (any(rad <= 0.0_wp)) then
+      call fatal_error(error, "EEQ2019 parameters are not available for element '"// &
+         & trim(mol%sym(minloc(rad, 1)))//"'")
+      return
+   end if
+
    allocate(eeq)
    call new_eeq_model(eeq, mol=mol, error=error, chi=chi, &
       & rad=rad, eta=eta, kcnchi=kcnchi, cutoff=cutoff, &
@@ -102,6 +108,11 @@ subroutine new_eeqbc2025_model(mol, model, error)
    cap = get_eeqbc_cap(mol%num)
    rcov = get_eeqbc_cov_radii(mol%num)
    avg_cn = get_eeqbc_avg_cn(mol%num)
+   if (any(rad <= 0.0_wp)) then
+      call fatal_error(error, "EEQBC2025 parameters are not available for element '"// &
+         & trim(mol%sym(minloc(rad, 1)))//"'")
+      return
+   end if
    ! Electronegativities normalized to Fluorine
    ! with actinides (Th-Lr) set to average of 1.30
    en = get_pauling_en(mol%num)
```

| Test | Unpatched | Patched |
|---|---|---|
| Rf, Cn, Og with either model | see above | `EEQ2019 (EEQBC2025) parameters are not available for element 'Rf'` etc. |
| Hg, Lr | — | charges unchanged |
| `meson test` | 50 OK | 50 OK, 0 fail |

dftd4 may also want to extend its element check to Z > 111 or pass this error through.

<details><summary>test_superheavy.f90</summary>

```fortran
program t21
   use mctc_env, only : wp, error_type
   use mctc_io, only : structure_type, new
   use multicharge, only : mchrg_model_type, new_eeq2019_model, new_eeqbc2025_model, get_charges
   implicit none
   integer :: k
   integer, parameter :: zs(5) = [80, 103, 104, 112, 118]
   do k = 1, size(zs)
      call run(zs(k), .false.)
   end do
   do k = 1, size(zs)
      call run(zs(k), .true.)
   end do
contains
   subroutine run(zz, bc)
      integer, intent(in) :: zz
      logical, intent(in) :: bc
      type(structure_type) :: mol
      real(wp) :: xyz(3,2), q(2)
      class(mchrg_model_type), allocatable :: model
      type(error_type), allocatable :: err
      character(len=9) :: name
      xyz = reshape([0.0_wp,0.0_wp,0.0_wp, 0.0_wp,0.0_wp,3.8_wp],[3,2])
      call new(mol, [zz, 8], xyz)
      if (bc) then
         name = "EEQBC2025"; call new_eeqbc2025_model(mol, model, err)
      else
         name = "EEQ2019"; call new_eeq2019_model(mol, model, err)
      end if
      if (.not.allocated(err)) call get_charges(model, mol, err, q)
      if (allocated(err)) then
         print '(a,1x,a,i4,2a)', name, "Z =", zz, "-O   error: ", err%message
      else
         print '(a,1x,a,i4,a,2f9.4)', name, "Z =", zz, "-O   q(Z), q(O) = ", q
      end if
   end subroutine run
end program t21
```
</details>

---
Found and verified as part of OSTRA (Open-Source elecTRonic-structure Audit), a physics-based audit of electronic-structure libraries. Analysis assisted by AI models (Claude, Anthropic; Gemini, Google); all results were checked and the report reviewed by a human before submission.
