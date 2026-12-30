! Compare all distributed products to serial Fock rows on each rank.
! Use Norb=3, Nspin=1, ED_TOTAL_UD=T and Ns=6 for every bath.
! Set Nbath=3 for hybrid or Nbath=1 for normal, replica and general.
! Run with NPH=0 and NPH=2. Define _CMPLX_NORMAL for complex builds.
program normal_spin_mpi
  use EDIPACK, only: ed_init_solver,ed_read_input,ed_get_bath_dimension,ed_set_hloc,ed_hxv
  use EDIPACK, only: ed_set_Hreplica,ed_set_Hgeneral
  use ED_INPUT_VARS, only: Norb,Nbath,Nspin,ed_total_ud,bath_type,g_ph
  use ED_VARS_GLOBAL, only: ed_set_mpicomm,spHtimesV_p,MpiFock,Jx_internal,Jp_internal,&
       mpiIshift,DimPh,coulomb_sundry,coulomb_matrix_element
  use ED_BATH, only: allocate_dmft_bath,set_dmft_bath
  use ED_PARSE_UMATRIX, only: set_umatrix
  use ED_SECTOR, only: get_sector
  use ED_HAMILTONIAN_NORMAL
  use ED_HAMILTONIAN_NORMAL_COMMON, only: DimUp,DimDw
  use ED_HAMILTONIAN_NORMAL_DIRECT_HxV, only: directMatVec_normal_main
  use SF_MPI, only: init_MPI,finalize_MPI
  use MPI
  implicit none
  integer              :: i,n,sec,k,rank,ierr,j,trial,method,p,m,lo,ng
  real(8),allocatable  :: bath(:)
  real(8)              :: err,globalerr
  complex(8)           :: h(1,1,3,3),basis(1,1,3,3,2)
  real(8)              :: lambda(1,2)
#ifdef _CMPLX_NORMAL
  complex(8),allocatable :: x(:),y(:),ref(:),full(:)
#else
  real(8),allocatable    :: x(:),y(:),ref(:),full(:)
#endif
  !
  call init_MPI()
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  if(ierr/=MPI_SUCCESS)error stop "normal_spin_mpi: rank"
  call ed_read_input("inputED.in")
  if(Norb/=3.or.Nspin/=1.or..not.ed_total_ud.or.Nbath/=merge(3,1,bath_type=="hybrid"))&
       error stop "normal_spin_mpi: invalid geometry"
  if(bath_type=="replica".or.bath_type=="general")then
     basis = 0d0
     do i=1,3
        basis(1,1,i,i,1) = 1d0
     enddo
     basis(1,1,1,3,2) = 1d0
     basis(1,1,3,1,2) = 1d0
     lambda(1,:) = [-0.31d0,0.12d0]
     if(bath_type=="replica")call ed_set_Hreplica(basis,lambda)
     if(bath_type=="general")call ed_set_Hgeneral(basis,lambda)
     allocate(bath(ed_get_bath_dimension(2)))
  else
     allocate(bath(ed_get_bath_dimension()))
  endif
  call ed_init_solver(bath)
  h = 0d0
  do i=1,3
     h(1,1,i,i) = 0.11d0*i
  enddo
  call ed_set_hloc(h)
  call ed_set_MpiComm()
  call allocate_dmft_bath()
  call set_dmft_bath(bath)
  call set_umatrix()
  !
  ! Exercise both directions of an orbital hop across oscillator slices.
  if(DimPh>1)then
     g_ph(1,1) = 0.17d0
     g_ph(1,3) = 0.23d0
#ifdef _CMPLX_NORMAL
     g_ph(1,3) = (0.23d0,0.12d0)
#endif
     g_ph(3,1) = conjg(g_ph(1,3))
  endif
  do trial=1,5
     Jx_internal = 0d0
     Jp_internal = 0d0
     do j=1,3
        do i=1,3
           if(i==j)cycle
           if(trial/=2.and.trial/=4)Jx_internal(i,j) = 0.04d0*(i+j)
           if(trial/=1.and.trial/=4)Jp_internal(i,j) = -0.03d0*i*j
        enddo
     enddo
     !
     ! Include same-spin, crossed, repeated-index and mixed strings.
     if(trial==4)then
        if(allocated(coulomb_sundry))deallocate(coulomb_sundry)
        coulomb_sundry = [ &
             coulomb_matrix_element([1,1],[2,1],[2,1],[3,1],0.13d0),&
             coulomb_matrix_element([2,2],[3,2],[3,2],[1,2],-0.21d0),&
             coulomb_matrix_element([2,2],[1,1],[3,1],[2,2],0.31d0),&
             coulomb_matrix_element([2,1],[3,2],[1,1],[1,2],0.19d0)]
     endif
     do method=1,3
        if(method==1)ed_hxv = "direct"
        if(method==2)ed_hxv = "sparse"
        if(method==3)ed_hxv = "halo"
        err = 0d0
        ! Six ranks split the last impurity triplet over three owners.
        do k=0,4
           if(k<4)then
              call get_sector([k,3],6,sec)
           else
              call get_sector([2,1],6,sec)
           endif
           call build_Hv_sector_normal(sec)
           if(allocated(MpiFock%dvec).or.allocated(MpiFock%cvec))&
                error stop "normal_spin_mpi: replicated vector"
           n = vecDim_Hv_sector_normal(sec)
           m = n/DimPh
           ng = DimUp*DimDw*DimPh
           allocate(full(ng),ref(ng),x(n),y(n))
           do i=1,ng
              full(i) = sin(0.41d0*i)
#ifdef _CMPLX_NORMAL
              full(i) = full(i)+cmplx(0d0,cos(0.73d0*i),8)
#endif
           enddo
           call directMatVec_normal_main(ng,full,ref)
           do p=0,DimPh-1
              lo = p*DimUp*DimDw+mpiIshift
              x(p*m+1:(p+1)*m) = full(lo+1:lo+m)
           enddo
           call spHtimesV_p(n,x,y)
           do p=0,DimPh-1
              lo = p*DimUp*DimDw+mpiIshift
              if(.not.all(abs(y(p*m+1:(p+1)*m)-ref(lo+1:lo+m))<1d-12))&
                   error stop "normal_spin_mpi: product mismatch"
              err = max(err,maxval(abs(y(p*m+1:(p+1)*m)-ref(lo+1:lo+m))))
           enddo
           call delete_Hv_sector_normal()
           deallocate(full,x,y,ref)
        enddo
        call MPI_Allreduce(err,globalerr,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
        if(ierr/=MPI_SUCCESS)error stop "normal_spin_mpi: reduction"
        if(rank==0)print *,trim(ed_hxv),trial,globalerr
     enddo
  enddo
  call finalize_MPI()
end program normal_spin_mpi
