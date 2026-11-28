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
