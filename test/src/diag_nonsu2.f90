! Run in a scratch directory. The production diagonalizer writes
! state lists and histograms. Compile with -DREFERENCE for master.
! Optional first argument names the binary Fock reference. Write
! with master on one rank, then read with each candidate rank count.
program diag_nonsu2
  USE MPI
  USE SF_LINALG, only: eigh
  USE ED_DIAG_NONSU2, only: diagonalize_impurity_nonsu2
  USE ED_EIGENSPACE, only: state_list,es_return_energy,es_return_sector,es_return_cvector,es_delete_espace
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
  USE ED_HAMILTONIAN_NONSU2_STORED_HxV, only: ed_buildH_nonsu2_main,spMatVec_nonsu2_main
  USE ED_BATH_REPLICA, only: Hb,allocate_Hreplica,deallocate_Hreplica
  USE ED_VARS_GLOBAL, only: getBathStride
  implicit none
  character(8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter :: cuts(*)=[character(8)::"imp_bath","balanced"]
  complex(8),parameter   :: gap=(-0.2d0,0.17d0)
  integer                :: ierr,ib,ic,p,a,j,k,method,checks
  real(8)                :: errors(4),ref_errors(3,2)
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
  lanc_ncv_factor = 6
  lanc_ncv_add = 0
  lanc_niter = 500
  lanc_tolerance = 1d-13
  lanc_dim_threshold = 1
  call get_command_argument(1,path)
  if(MpiMaster.and.len_trim(path)>0)then
#ifdef REFERENCE
     open(newunit=refunit,file=path,form="unformatted",status="replace",action="write")
#else
     open(newunit=refunit,file=path,form="unformatted",status="old",action="read")
#endif
  endif
  ref_errors = 0d0
  errors = 0d0
  checks = 0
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
     do ic=1,2
        do method=1,2
           ! Mix dense and iterative sectors in one list, then test
           ! ground-state insertion separately with simple Lanczos.
           finiteT = method==1
           lanc_method = merge("arpack ","lanczos",finiteT)
           lanc_nstates_sector = merge(2,1,finiteT)
           lanc_nstates_total = merge(5,1,finiteT)
           neigen_sector = lanc_nstates_sector
           twin_mask = .false.
           twin_mask(3) = .true.
           if(finiteT)twin_mask(:2) = .true.
#ifndef REFERENCE
           ed_mpi_cut = cuts(ic)
#endif
           MpiStatus = .true.
           call diagonalize_impurity_nonsu2()
#ifndef REFERENCE
           ed_mpi_cut = cuts(3-ic)
#endif
           if(state_list%size/=merge(5,1,finiteT))error stop "state count"
           do k=1,state_list%size
              call verify_state(k)
           enddo
           call es_delete_espace(state_list)
        enddo
     enddo
     deallocate(twin_mask,sectors_mask,neigen_sector)
     deallocate(getN,getDim,getBathStride)
     if(replicated)then
        deallocate(dmft_bath%item)
        call deallocate_Hreplica()
     else
        deallocate(dmft_bath%e,dmft_bath%u,dmft_bath%v)
     endif
  enddo
  if(MpiMaster)print *, "RESULT",MpiSize,checks,errors
  if(MpiMaster.and.len_trim(path)>0)then
     close(refunit)
#ifndef REFERENCE
     print *, "REFERENCE",ref_errors
#endif
  endif
  call MPI_Finalize(ierr)
contains
  subroutine verify_state(pos)
    integer,intent(in)     :: pos
    integer                :: sec,n,idx,i
    complex(8),allocatable :: v(:),h(:,:),w(:)
    real(8),allocatable    :: e(:)
    real(8)                :: energy,delta(4),eref,diff(3)
    complex(8),allocatable :: ref(:)
    complex(8)             :: overlap
    integer                :: key(6)
    !
    sec = es_return_sector(state_list,pos)
    energy = es_return_energy(state_list,pos)
    call es_return_cvector(MpiComm,state_list,pos,v)
    if(.not.MpiMaster)return
    !
    ! Compare the recovered vector in Fock order with stored LAPACK.
    MpiStatus = .false.
    n = getDim(sec)
    MpiIstart = 1
    MpiIend = n
    MpiIshift = 0
    allocate(h(n,n),e(n),w(n))
    h = 0d0
    call build_sector(sec,Hsector)
    call ed_buildH_nonsu2_main(sec,h)
    call spMatVec_nonsu2_main(n,v,w)
    if(len_trim(path)>0)then
#ifdef REFERENCE
       write(refunit)[ib,ic,method,sec,pos,n],energy,v,w
#else
       allocate(ref(n))
       read(refunit)key,eref,ref,w
       if(any(key/=[ib,ic,method,sec,pos,n]))error stop "reference order"
       overlap = dot_product(ref,v)
       if(abs(overlap)==0d0)error stop "orthogonal states"
       diff(1) = abs(energy-eref)
       diff(2) = norm2(abs(v-ref*(overlap/abs(overlap))))
       diff(3) = norm2(abs(w-eref*ref))/max(1d0,abs(eref))
       if(.not.all(diff<[1d-10,merge(1d-9,1d-6,finiteT),merge(1d-10,1d-6,finiteT)]))&
            error stop "master comparison"
       ref_errors(:,method) = max(ref_errors(:,method),diff)
       call spMatVec_nonsu2_main(n,v,w)
#endif
    endif
    call eigh(h,e)
    idx = 1
    do i=1,pos-1
       if(es_return_sector(state_list,i)==sec)idx = idx+1
    enddo
    delta(1) = abs(energy-e(idx))
    delta(2) = norm2(abs(w-energy*v))/max(1d0,abs(energy))
    delta(3) = abs(norm2(abs(v))-1d0)
    delta(4) = abs(1d0-abs(dot_product(h(:,idx),v)))
    print '(a,5i4,5es24.15)',"STATE",ib,ic,method,sec,idx,energy,delta
    ! Simple Lanczos stops on energy changes, not vector residuals.
    if(.not.all(delta<[1d-10,merge(1d-10,1d-6,finiteT),1d-10,1d-10]))error stop "Fock recovery"
    errors = max(errors,delta)
    checks = checks+1
    call sp_delete_matrix(spH0)
    call delete_sector(Hsector)
    MpiStatus = .true.
  end subroutine verify_state

  include "nonsu2_bath.f90"
end program diag_nonsu2
