! Build with -DREFERENCE against master on one rank. Pass the
! same reference file to the candidate on one or more ranks.
program gf_nonsu2
  USE MPI
  USE SF_LINALG, only: eigh
  USE ED_DIAG_NONSU2, only: diagonalize_impurity_nonsu2
  USE ED_EIGENSPACE, only: state_list,es_return_energy,es_return_cvector,es_delete_espace
  USE ED_EIGENSPACE, only: es_init_espace,es_add_state
  USE ED_INPUT_VARS, only: lanc_method,lanc_ncv_factor,lanc_ncv_add,lanc_niter,lanc_tolerance,&
       lanc_nstates_sector,lanc_nstates_total,lanc_nstates_step,lanc_dim_threshold,finiteT,ed_twin,&
       ed_sectors,print_sector_eigenvalues,beta,cutoff,gs_threshold,ed_sparse_H,SectorFile,logfile,ed_verbose,lanc_ngfiter
#ifndef REFERENCE
  USE ED_INPUT_VARS, only: ed_mpi_cut
#endif
  USE ED_VARS_GLOBAL, only: MpiComm,MpiComm_Global,MpiSize,MpiRank,MpiMaster,Nsectors,&
       twin_mask,sectors_mask,neigen_sector
  USE ED_HAMILTONIAN_NONSU2_COMMON, only: Hsector,build_sector,delete_sector,&
       ed_mode,Nph,Norb,Nbath,Nspin,Nnambu,Nlevels,Ns,DimPh,bath_type,dmft_bath,&
       MpiStatus,MpiIstart,MpiIend,MpiIshift,spH0,sp_delete_matrix,&
       getN,getDim,get_normal_sector_dimension,xmu,hfmode,exc_field,&
       impHloc,mfHloc,spin_field,Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_HAMILTONIAN_NONSU2_STORED_HxV, only: ed_buildH_nonsu2_main
  USE ED_BATH_REPLICA, only: Hb,allocate_Hreplica,deallocate_Hreplica
  USE ED_VARS_GLOBAL, only: getBathStride
  USE ED_SECTOR, only: apply_op_C,apply_op_CDG
  USE ED_INPUT_VARS, only: ed_all_g,ed_total_ud
  USE ED_VARS_GLOBAL, only: offdiag_gf_flag,impGmatrix,getCsector,getCDGsector,Ns_Ud,Ns_Orb
  USE ED_GF_NONSU2, only: build_impG_nonsu2,get_impG_nonsu2
#ifdef REFERENCE
  USE ED_HAMILTONIAN_NONSU2, only: chain=>tridiag_Hv_sector_nonsu2
#else
  USE ED_KRYLOV_NONSU2, only: chain=>KSC_Krylov_Basis_nonsu2
#endif
  implicit none
  character(8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter :: cuts(*)=[character(8)::"imp_bath","balanced"]
  complex(8),parameter   :: gap=(-0.2d0,0.17d0)
  integer                :: ierr,ib,ic,p,a,j
  complex(8),parameter   :: z(*)=[(0d0,1d0),(0d0,2d0),(-0.7d0,1.1d0),(1.3d0,1.2d0)]
  real(8)                :: errors(10),peak
  complex(8),allocatable :: gs(:)
  character(512)         :: path
  integer                :: refunit
  logical                :: replicated
  !
  call MPI_Init(ierr)
  MpiComm = MPI_COMM_WORLD
  MpiComm_Global = MpiComm
  call MPI_Comm_rank(MpiComm,MpiRank,ierr)
  call MPI_Comm_size(MpiComm,MpiSize,ierr)
  MpiMaster = MpiRank==0
  logfile = 6
  write(SectorFile,"(a,i0)")"diag_sectors_",MpiRank
  ed_verbose = 0
  lanc_ngfiter = 4
  ed_twin = .false.
  ed_sectors = .false.
  ed_sparse_H = .true.
  print_sector_eigenvalues = .false.
  beta = 1d0
  cutoff = 0d0
  gs_threshold = 1d-9
  lanc_nstates_step = 1
  lanc_ncv_add = 0
  lanc_niter = 500
  lanc_tolerance = 1d-13
  lanc_dim_threshold = 1
  call get_command_argument(1,path)
  if(len_trim(path)==0)error stop "missing reference path"
  if(MpiMaster)then
#ifdef REFERENCE
     open(newunit=refunit,file=path,form="unformatted",status="replace",action="write")
#else
     open(newunit=refunit,file=path,form="unformatted",status="old",action="read")
#endif
  endif
  errors = 0d0
  peak = 0d0
  offdiag_gf_flag = .true.
  ed_all_g = .true.
  ed_total_ud = .true.
  Ns_Ud = 1
  finiteT = .false.
  lanc_method = "arpack"
  lanc_nstates_sector = 1
  lanc_ncv_factor = 16
  lanc_nstates_total = 1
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
  spin_field = 0d0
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
  do ib=1,size(baths)
     bath_type = baths(ib)
     replicated = ib>=3
     Nbath = merge(4,3,bath_type=="hybrid")
     Ns = Norb+merge(1,Norb,bath_type=="hybrid")*Nbath
     Nlevels = 2*Ns
     allocate(getN(2*Ns+1),getDim(2*Ns+1),getBathStride(Norb,Nbath))
     call prepare_bath()
     call set_links(Ns)
     Nsectors = 2*Ns+1
     allocate(twin_mask(Nsectors),sectors_mask(Nsectors),neigen_sector(Nsectors))
     do j=1,Nsectors
        getN(j) = j-1
        getDim(j) = get_normal_sector_dimension(2*Ns,j-1)
     enddo
     Ns_Orb = Ns
     allocate(getCsector(1,2,Nsectors),getCDGsector(1,2,Nsectors))
     getCsector = 0
     getCDGsector = 0
     getCsector(1,:,3) = 2
     getCDGsector(1,:,3) = 4
     twin_mask = .false.
     twin_mask(3) = .true.
     neigen_sector = 1
     do ic=1,2
#ifndef REFERENCE
        ed_mpi_cut = cuts(ic)
#endif
        MpiStatus = .true.
        call diagonalize_impurity_nonsu2()
        if(allocated(gs))deallocate(gs)
        call es_return_cvector(MpiComm,state_list,1,gs)
        call check_green()
        call es_delete_espace(state_list)
     enddo
     deallocate(getCsector,getCDGsector)
     deallocate(twin_mask,sectors_mask,neigen_sector)
     deallocate(getN,getDim,getBathStride)
     if(replicated)then
        deallocate(dmft_bath%item)
        call deallocate_Hreplica()
     else
        deallocate(dmft_bath%e,dmft_bath%u,dmft_bath%v)
     endif
  enddo
  if(MpiMaster)then
     close(refunit)
     print *, "Order: master weight alpha beta G, Lehmann G spin-flip, stored weight alpha beta G, peak"
     print *, "RESULT",MpiSize,errors,peak
     if(.not.all(errors(:3)<1d-8))error stop "master chains"
     if(.not.all(errors(4:)<1d-10).or.peak<1d-5)error stop "Green regression"
  endif
  call MPI_Finalize(ierr)
contains
  subroutine check_green()
    complex(8) :: g(2,2,2,2,size(z)),ref(2,2,2,2,size(z)),exact(2,2,2,2,size(z))
    integer    :: sec,s,t,l,r,np
    real(8)    :: d,energy
    !
    exact = 0d0
    lanc_ngfiter = 6
    do sec=2,4,2
       call check_channel(sec,exact)
    enddo
    lanc_ngfiter = 64
    allocate(impGmatrix(2,2,2,2))
    call build_impG_nonsu2()
    g = get_impG_nonsu2(z)
    deallocate(impGmatrix)
    if(.not.MpiMaster)return
#ifdef REFERENCE
    write(refunit)g
    ref = g
#else
    read(refunit)ref
    ! Repeat the full Green construction with serial stored H*v.
    energy = es_return_energy(state_list,1)
    call es_delete_espace(state_list)
    state_list = es_init_espace()
    call es_add_state(state_list,energy,gs,3)
    np = MpiSize
    MpiSize = 1
    MpiStatus = .false.
    allocate(impGmatrix(2,2,2,2))
    call build_impG_nonsu2()
    errors(10) = max(errors(10),maxval(abs(g-get_impG_nonsu2(z))))
    deallocate(impGmatrix)
    MpiStatus = .true.
    MpiSize = np
#endif
    do l=1,2
       do r=1,2
          do s=1,2
             do t=1,2
                ! Original normal baths omit interorbital channels.
                if(ib/=1.or.l==r)then
                   d = maxval(abs(g(s,t,l,r,:)-ref(s,t,l,r,:)))
                   errors(4) = max(errors(4),d)
#ifdef REFERENCE
                else
                   cycle
#endif
                endif
                d = maxval(abs(g(s,t,l,r,:)-exact(s,t,l,r,:)))
                errors(5) = max(errors(5),d)
                if(s/=t)then
                   errors(6) = max(errors(6),d)
                   peak = max(peak,maxval(abs(g(s,t,l,r,:))))
                endif
             enddo
          enddo
       enddo
    enddo
  end subroutine check_green

  subroutine check_channel(sec,exact)
    integer,intent(in)       :: sec
    complex(8),intent(inout) :: exact(:,:,:,:,:)
    complex(8),allocatable   :: h(:,:),seed(:),v(:,:),u(:,:)
    real(8),allocatable      :: e(:)
    real(8)                  :: sgn
    integer                  :: n,i,m,s,t,l,r,idx,other,target,iw
    !
    n = getDim(sec)
    allocate(v(n,4))
    do i=1,4
       s = (i-1)/2+1
       l = mod(i-1,2)+1
       target = sec
       if(sec==4)then
          seed = apply_op_CDG(gs,l,s,3,target)
       else
          seed = apply_op_C(gs,l,s,3,target)
       endif
       if(MpiMaster)v(:,i) = seed
       call compare_chain(target,seed)
    enddo
    !
    ! The two polarization identities require real and imaginary
    ! combinations, with the opposite phase for hole excitations.
    do i=1,4
       do m=1,4
          if(i==m)cycle
          if(MpiMaster)seed = v(:,i)+v(:,m)
          call compare_chain(target,seed)
          if(MpiMaster)seed = v(:,i)+cmplx(0d0,merge(1d0,-1d0,sec==4),8)*v(:,m)
          call compare_chain(target,seed)
       enddo
    enddo
    if(.not.MpiMaster)return
    !
    ! Independent spectral sum using the dense stored eigenbasis.
    MpiStatus = .false.
    MpiIstart = 1
    MpiIend = n
    MpiIshift = 0
    allocate(h(n,n),e(n))
    h = 0d0
    call build_sector(target,Hsector)
    call ed_buildH_nonsu2_main(target,h)
    call eigh(h,e)
    call sp_delete_matrix(spH0)
    call delete_sector(Hsector)
    MpiStatus = .true.
    u = matmul(conjg(transpose(h)),v)
    sgn = merge(1d0,-1d0,sec==4)
    e = sgn*(e-es_return_energy(state_list,1))
    do i=1,4
       s = (i-1)/2+1
       l = mod(i-1,2)+1
       do m=1,4
          t = (m-1)/2+1
          r = mod(m-1,2)+1
          idx = merge(i,m,sec==4)
          other = merge(m,i,sec==4)
          do iw=1,size(z)
             exact(s,t,l,r,iw) = exact(s,t,l,r,iw)+dot_product(u(:,idx),u(:,other)/(z(iw)-e))
          enddo
       enddo
    enddo
  end subroutine check_channel
  subroutine compare_chain(target,seed)
    integer,intent(inout)    :: target
    complex(8),intent(inout) :: seed(:)
    complex(8),allocatable   :: copy(:)
    real(8),allocatable      :: al(:),bl(:),as(:),bs(:)
    real(8)                  :: weight,wr,ar(6),br(6)
    integer                  :: np
    !
    if(MpiMaster)copy = seed
    call chain(target,seed,al,bl,weight)
    if(.not.MpiMaster)return
#ifdef REFERENCE
    write(refunit)weight,al,bl
#else
    read(refunit)wr,ar,br
    errors(1) = max(errors(1),abs(weight-wr))
    errors(2) = max(errors(2),maxval(abs(al-ar)))
    errors(3) = max(errors(3),maxval(abs(bl-br)))
#endif
    ! Reuse the identical unnormalized Fock seed in serial stored mode.
    np = MpiSize
    MpiSize = 1
    MpiStatus = .false.
    call chain(target,copy,as,bs,wr)
    MpiStatus = .true.
    MpiSize = np
    errors(7) = max(errors(7),abs(weight-wr))
    errors(8) = max(errors(8),maxval(abs(al-as)))
    errors(9) = max(errors(9),maxval(abs(bl-bs)))
  end subroutine compare_chain
  include "nonsu2_bath.f90"
end program gf_nonsu2
