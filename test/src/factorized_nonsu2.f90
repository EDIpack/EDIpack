program factorized_nonsu2
  USE ED_HAMILTONIAN_NONSU2_COMMON, only: Hsector,build_sector,delete_sector,&
       ed_mode,Nph,Norb,Nbath,Nspin,Nnambu,Nlevels,Ns,DimPh,bath_type,dmft_bath,&
       MpiStatus,MpiIstart,MpiIend,MpiIshift,spH0,sp_delete_matrix,&
       getN,getDim,get_normal_sector_dimension,xmu,hfmode,exc_field,&
       impHloc,mfHloc,spin_field,Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_HAMILTONIAN_NONSU2_STORED_HxV, only: ed_buildH_nonsu2_main,spMatVec_nonsu2_main
  USE ED_BATH_REPLICA, only: Hb,allocate_Hreplica,deallocate_Hreplica
  USE ED_VARS_GLOBAL, only: getBathStride
  USE ED_FACTORIZED_HxV
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: ed_mpi_cut
  USE ED_BLOCKS
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_NONSU2
#ifdef _MPI
  USE MPI
  USE ED_VARS_GLOBAL, only: MpiComm,MpiComm_Global,MpiSize,MpiRank,MpiMaster,spHtimesV_cc
  USE ED_INPUT_VARS, only: lanc_ngfiter,ed_verbose
  USE ED_HAMILTONIAN_NONSU2, only: build_Hv_sector_nonsu2,delete_Hv_sector_nonsu2,&
       vecDim_Hv_sector_nonsu2,nonsu2_comm,tridiag_Hv_sector_nonsu2
#endif
  implicit none
  character(8),parameter  :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter  :: cuts(*)=[character(8)::"imp_bath","balanced"]
  real(8),parameter       :: tol=1d-12
  type(block),allocatable :: blocks(:)
  integer                 :: ib,ic,isector,nl,nr,checks,p,a,n
  real(8)                 :: err(2)
  complex(8),parameter    :: gap=(-0.2d0,0.17d0)
  logical                 :: replicated
  !
#ifdef _MPI
  integer :: ierr
  real(8) :: mpi_err(2),callback_err(2),moment_err
  call MPI_Init(ierr)
  MpiComm = MPI_COMM_WORLD
  MpiComm_Global = MpiComm
  call MPI_Comm_rank(MpiComm,MpiRank,ierr)
  call MPI_Comm_size(MpiComm,MpiSize,ierr)
  MpiMaster = MpiRank==0
  mpi_err = 0d0
  callback_err = 0d0
  moment_err = 0d0
  lanc_ngfiter = 4
  ed_verbose = 0
#endif
  ed_mode = "nonsu2"
  Nph = 0
  DimPh = 1
  Norb = 2
  Nspin = 2
  Nnambu = 1
  MpiStatus = .false.
  MpiIshift = 0
  MpiIstart = 1
  allocate(impHloc(2,2,2,2),spin_field(2,3),mfHloc(2,2,2,2))
  allocate(Uloc_internal(2),Ust_internal(2,2),Jh_internal(2,2),Jx_internal(2,2),Jp_internal(2,2))
  xmu = 0.13d0
  exc_field = 0d0
  spin_field = 0.035d0
  impHloc = 0d0
  impHloc(1,1,1,1) = -0.5d0
  impHloc(2,2,2,2) = 0.2d0
  impHloc(1,2,1,2) = gap
  impHloc(2,1,2,1) = conjg(gap)
  mfHloc = 0d0
  mfHloc(2,2,1,1) = 0.12d0
  Uloc_internal = [2d0,3d0]
  Ust_internal = 1.4d0
  Jh_internal = 0.3d0
  Jx_internal = 0.21d0
  Jp_internal = 0.19d0
  !
  hfmode = .true.
  checks = 0
  do ib=1,size(baths)
     bath_type = baths(ib)
     replicated = ib>=3
     Nbath = merge(4,3,bath_type=="hybrid")
     Ns = Norb+merge(1,Norb,bath_type=="hybrid")*Nbath
     Nlevels = 2*Ns
     allocate(getN(2*Ns+1),getDim(2*Ns+1),getBathStride(Norb,Nbath))
     call prepare_bath()
     call set_links(Ns)
     err = 0d0
     do isector=1,2*Ns+1
        getN(isector) = isector-1
        n = get_normal_sector_dimension(2*Ns,isector-1)
        getDim(isector) = n
        MpiIend = n
        call build_sector(isector,Hsector)
        a = isector
        call ed_buildH_nonsu2_main(a)
        do ic=1,size(cuts)
           ed_mpi_cut = cuts(ic)
           call get_cut(nl,nr)
           call check_product()
           checks = checks+1
        enddo
        call sp_delete_matrix(spH0)
        call delete_sector(Hsector)
     enddo
#ifndef _MPI
     print *,bath_type,err
#endif
     if(.not.all(err<=tol))error stop "factorization"
     deallocate(getN,getDim,getBathStride)
     if(replicated)then
        deallocate(dmft_bath%item)
        call deallocate_Hreplica()
     else
        deallocate(dmft_bath%e,dmft_bath%u,dmft_bath%v)
     endif
  enddo
#ifdef _MPI
  if(MpiMaster)print *,MpiSize,checks,mpi_err,callback_err,moment_err
  call MPI_Finalize(ierr)
#else
  print *, "sector/cut checks",checks
#endif
contains
  subroutine check_product()
    complex(8)          :: v(n),w(n),x(n),y(n)
    integer,allocatable :: perm(:)
    integer             :: i,j
    !
#ifdef _MPI
    complex(8),allocatable :: local(:),result(:),global(:)
#endif
    call build_blocks(isector,nl,nr,blocks)
    call build_block_permutation(Hsector,blocks,nl,nr,perm)
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_nonsu2(blocks,nl,nr)
    call build_hybridization_operators_nonsu2(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex=.true.)
#ifdef _MPI
    call init_blocks_MPI(blocks,MpiComm)
    call init_factorized_HxV_MPI(blocks,is_complex=.true.)
    allocate(local(mpiVecDim),result(mpiVecDim),global(merge(n,0,MpiMaster)))
#endif
    do j=1,2
       v = [(cmplx(sin(dble(i*j)),cos(dble(i+3*j)),8),i=1,n)]
       call spMatVec_nonsu2_main(n,v,w)
       call fock_to_blocks(perm,v,x)
       call apply_factorized_HxV(x,y)
#ifdef _MPI
       if(MpiMaster)global = x
       call scatter_blocks_MPI(global,local)
       call apply_factorized_HxV_MPI(local,result)
       call gather_blocks_MPI(result,global)
       if(MpiMaster)then
          if(.not.all(abs(global-y)<=tol))error stop "MPI versus serial"
          call blocks_to_fock(perm,global,x)
          if(.not.all(abs(x-w)<=tol))error stop "MPI versus stored"
          mpi_err(ic) = max(mpi_err(ic),maxval(abs(x-w)))
       endif
#endif
       call blocks_to_fock(perm,y,x)
       ! A stale hopping in the longitudinal field can give a
       ! complex diagonal even if both builders share the same bug.
       if(abs(aimag(dot_product(v,x)))>tol*max(1d0,norm2(abs(v))*norm2(abs(x))))&
            error stop "non-real expectation value"
       if(.not.all(abs(x-w)<=tol))error stop "stored product"
       err(ic) = max(err(ic),maxval(abs(x-w)))
    enddo
#ifdef _MPI
    call delete_factorized_HxV_MPI()
    call delete_blocks_MPI()
#endif
    call delete_factorized_HxV()
    call delete_operators()
    call delete_blocks(blocks)
#ifdef _MPI
    call check_sector(perm,v,w)
#endif
  end subroutine check_product

#ifdef _MPI
  subroutine check_sector(perm,v,w)
    integer,intent(in)     :: perm(:)
    complex(8),intent(in)  :: v(:),w(:)
    complex(8),allocatable :: local(:),result(:),global(:),seed(:)
    real(8),allocatable    :: alpha(:),beta(:)
    integer                :: layout(2),nloc,ng
    real(8)                :: weight,delta
    !
    ! Keep the serial stored matrix for the next cut.
    MpiStatus = .true.
    ed_mpi_cut = cuts(ic)
    ng = merge(n,0,MpiMaster)
    call build_Hv_sector_nonsu2(isector,min_local=min(n,4),layout=layout)
    nloc = vecDim_Hv_sector_nonsu2(isector)
    if(layout(1)/=nl.or.layout(2)<1)error stop "sector layout"
    if(nonsu2_comm/=MPI_COMM_NULL)then
       if(nloc<min(n,4))error stop "active size"
       allocate(local(nloc),result(nloc),global(ng))
       call scatter_fock_MPI(perm(:ng),v(:ng),local)
       call spHtimesV_cc(nloc,local,result)
       call gather_fock_MPI(perm(:ng),result,global)
       if(MpiMaster)then
          if(.not.all(abs(global-w)<=tol))error stop "sector product"
          callback_err(ic) = max(callback_err(ic),maxval(abs(global-w)))
       endif
    else
       if(nloc/=0.or.associated(spHtimesV_cc))error stop "inactive rank"
    endif
    call delete_Hv_sector_nonsu2()
    if(associated(spHtimesV_cc).or.nonsu2_comm/=MPI_COMM_NULL)error stop "sector cleanup"
    !
    ! The first Lanczos coefficient must equal the Fock expectation.
    seed = v(:ng)
    call tridiag_Hv_sector_nonsu2(isector,seed,alpha,beta,weight)
    delta = abs(alpha(1)-real(dot_product(v,w),8)/weight)
    if(.not.(delta<=tol))error stop "first moment"
    moment_err = max(moment_err,delta)
    MpiStatus = .false.
    call build_sector(isector,Hsector)
  end subroutine check_sector
#endif

  subroutine set_links(last)
    integer,intent(in) :: last
    integer            :: j,t,site
    real(8)            :: v
    !
    do t=1,Nbath
       do j=1,Norb
          select case(bath_type)
          case("normal")
             site = Norb+(j-1)*Nbath+t
          case("hybrid")
             site = Norb+t
          case default
             site = Norb*t+j
          end select
          v = (-1)**(t+j)*(10*t+j)/32d0
          if(site>last.or.(j==2.and.t==2))v = 0d0
          select case(bath_type)
          case("normal","hybrid")
             dmft_bath%v(:,j,t) = [v,-v]
             dmft_bath%u(:,j,t) = [v/3,v/7]
          case("replica")
             if(j==1)dmft_bath%item(t)%v = v
          case("general")
             dmft_bath%item(t)%vg(j) = v
             dmft_bath%item(t)%vg(j+Norb) = -v
          end select
       enddo
    enddo
  end subroutine set_links

  subroutine prepare_bath()
    integer :: m
    if(replicated)then
       call allocate_Hreplica(1)
       Hb%basis(1)%O = 0d0
       Hb%basis(1)%O(1,1,1,1) = 1d0
       Hb%basis(1)%O(1,1,2,2) = 2d0
       Hb%basis(1)%O(1,2,:,:) = gap
       Hb%basis(1)%O(2,1,:,:) = conjg(gap)
       allocate(dmft_bath%item(Nbath))
       do p=1,Nbath
          getBathStride(:,p) = 2*p+[1,2]
          dmft_bath%item(p)%lambda = [dble(p)]
          dmft_bath%item(p)%v = 0d0
          dmft_bath%item(p)%vg = [0d0,0d0,0d0,0d0]
       enddo
    else
       m = merge(1,Norb,bath_type=="hybrid")
       allocate(dmft_bath%e(2,m,Nbath),dmft_bath%u(2,Norb,Nbath),dmft_bath%v(2,Norb,Nbath))
       dmft_bath%v = 0d0
       do p=1,Nbath
          do a=1,Norb
             getBathStride(a,p) = Norb+mod(a-1,m)*Nbath+p
          enddo
          do a=1,m
             dmft_bath%e(1,a,p) = 0.25d0*(10*a+p)
             dmft_bath%e(2,a,p) = -0.125d0*(a+p)
          enddo
       enddo
    endif
  end subroutine prepare_bath

end program factorized_nonsu2
