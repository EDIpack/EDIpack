! Run in separate clean directories with the same inputED.in.
! Write a reference on one rank with "serial /path/to/reference".
! Read it on every rank with "balanced" and the same
! path. Compile with -D_CMPLX_NORMAL for a complex normal library.
! Define REFERENCE to write the serial result with master.
program solver_normal
  USE EDIPACK
  USE ED_INPUT_VARS, only: rdm_flag,chispin_flag,chidens_flag,chipair_flag,chiexct_flag,&
       lanc_dim_threshold,lanc_tolerance
  USE SF_MPI, only: init_MPI,finalize_MPI
  USE MPI
  implicit none
  character(32)          :: mode
  character(512)         :: path
  integer                :: unit,n,np,ierr,i
  logical                :: reference
  real(8)                :: dens(2),docc(2),energy(4),corr(4),error
  real(8),allocatable    :: bath(:),eval(:),lambda(:,:)
  complex(8)             :: h(1,1,2,2),rdm(16,16),basis(1,1,2,2,2)
  complex(8),allocatable :: values(:,:,:,:,:),chi(:,:,:),den(:,:),exct(:,:,:,:)
  !
  call get_command_argument(1,mode)
  call get_command_argument(2,path)
  reference = mode=="serial"
  np = 1
  if(.not.reference)then
     call init_MPI()
     call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  endif
  if(reference.and.np/=1)error stop "solver_normal: serial reference needs one rank"
  if(.not.reference.and.mode/="balanced")error stop "solver_normal: invalid mode"
  if(len_trim(path)==0)error stop "solver_normal: missing reference path"
  call ed_read_input("inputED.in")
  if(ed_mode/="normal".or.Norb/=2.or.Nspin/=1.or.Nph/=0.or.Nbath<2)&
       error stop "solver_normal: expected two orbitals and at least two bath entries"
#ifdef REFERENCE
  if(.not.reference)error stop "solver_normal: master writes the serial reference only"
  ed_sparse_H = .true.
#else
  if(reference)ed_hxv = "sparse"
#endif
  lanc_dim_threshold = 4
  lanc_tolerance = 1d-12
  rdm_flag = .true.
  chispin_flag = .true.
  chidens_flag = .true.
  chipair_flag = .true.
  chiexct_flag = .true.
  !
  ! Break orbital degeneracy and test both off-diagonal components.
  h = 0d0
  h(1,1,1,1) = 0.37d0
  h(1,1,2,2) = -0.42d0
  if(bath_type/="normal")then
#ifdef _CMPLX_NORMAL
     h(1,1,1,2) = (0.09d0,0.07d0)
#else
     h(1,1,1,2) = 0.09d0
#endif
     h(1,1,2,1) = conjg(h(1,1,1,2))
  endif
  n = 2*(Nbath+1)
  if(bath_type=="hybrid")n = 2+Nbath
  allocate(den(n,n))
  if(bath_type=="replica".or.bath_type=="general")then
     basis = 0d0
     basis(1,1,1,1,1) = 1d0
     basis(1,1,2,2,1) = 1d0
     basis(1,1,1,2,2) = 1d0
     basis(1,1,2,1,2) = 1d0
     allocate(lambda(Nbath,2))
     do i=1,Nbath
        lambda(i,1) = -1d0+2d0*(i-1)/(Nbath-1)
     enddo
     lambda(:,2) = 0.1d0
     if(bath_type=="replica")call ed_set_Hreplica(basis,lambda)
     if(bath_type=="general")call ed_set_Hgeneral(basis,lambda)
     allocate(bath(ed_get_bath_dimension(2)))
  else
     allocate(bath(ed_get_bath_dimension()))
  endif
  call ed_init_solver(bath)
  call ed_set_Hloc(h)
  call ed_solve(bath,flag_mpi=.not.reference)
  !
  ! Compare on every rank, including ranks excluded from some sectors.
  if(reference)then
     open(newunit=unit,file=path,form="unformatted",status="new",action="write")
  else
     open(newunit=unit,file=path,form="unformatted",status="old",action="read")
  endif
  error = 0d0
  call ed_get_evals(eval)
  call ed_get_dens(dens)
  call ed_get_docc(docc)
  call ed_get_eimp(energy)
  call ed_get_doubles(corr)
  call compare("static",cmplx([eval(1),dens,docc,energy,corr],0d0,8))
  call ed_get_impurity_rdm(rdm)
  call compare("RDM",reshape(rdm,[size(rdm)]))
  call ed_get_denmat(den)
  call compare("denmat",reshape(den,[size(den)]))
  allocate(values(1,1,2,2,Lmats),chi(2,2,Lmats),exct(3,2,2,Lmats))
  call ed_get_gimp(values,axis="m",type="n")
  call compare("G",reshape(values,[size(values)]))
  call ed_get_sigma(values,axis="m",type="n")
  call compare("Sigma",reshape(values,[size(values)]))
  call ed_get_spinChi(chi,axis="m")
  call compare("spin",reshape(chi,[size(chi)]))
  call ed_get_densChi(chi,axis="m")
  call compare("density",reshape(chi,[size(chi)]))
  call ed_get_pairChi(chi,axis="m")
  call compare("pair",reshape(chi,[size(chi)]))
  call ed_get_exctChi(exct,axis="m")
  call compare("exciton",reshape(exct,[size(exct)]))
  close(unit)
  call ed_finalize_solver()
  if(.not.reference)call finalize_MPI()
  print *,trim(mode)," maximum absolute error ",error
contains
  subroutine compare(label,x)
    use ieee_arithmetic, only: ieee_is_finite
    character(*),intent(in) :: label
    complex(8),intent(in)   :: x(:)
    complex(8)              :: expected(size(x))
    real(8)                 :: diff
    !
    if(.not.all(ieee_is_finite(abs(x))))error stop "solver_normal: nonfinite result"
    if(reference)then
       write(unit)x
    else
       read(unit)expected
       diff = maxval(abs(x-expected))
       print *,trim(label),diff
       if(.not.(diff<1d-8))error stop "solver_normal: reference mismatch"
       error = max(error,diff)
    endif
  end subroutine compare
end program solver_normal
