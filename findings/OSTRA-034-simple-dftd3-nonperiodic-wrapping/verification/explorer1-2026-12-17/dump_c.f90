program dump_c
  use mctc_env, only: wp, error_type
  use mctc_io, only: structure_type, new
  use dftd3, only: d3_model, new_d3_model, d3_param, get_rational_damping, realspace_cutoff
  implicit none
  type(structure_type) :: mol
  type(d3_model) :: d3
  type(d3_param) :: p
  type(error_type), allocatable :: err
  type(realspace_cutoff) :: cut
  integer :: i, j, nr
  call new(mol, [6], reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1]))
  call new_d3_model(d3, mol)
  call get_rational_damping(p, "pbe0", err, s9=0.0_wp)
  nr = d3%ref(1)
  print '(a,es24.16)', 'rcov ', d3%rcov(1)
  print '(a,es24.16)', 'r4r2 ', d3%r4r2(1)
  print '(a,es24.16)', 'wf ', d3%wf
  print '(a,i3)', 'nref ', nr
  print '(a,*(es24.16))', 'cnref ', d3%cn(:nr, 1)
  do i = 1, nr
    print '(a,*(es24.16))', 'c6row ', (d3%c6(i, j, 1, 1), j = 1, nr)
  end do
  print '(a,4es24.16)', 's6 s8 a1 a2 ', p%s6, p%s8, p%a1, p%a2
  print '(a,4es24.16)', 'cut cn disp2 disp3 ', cut%cn, cut%disp2, cut%disp3
end program
