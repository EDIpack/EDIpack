! Build with -DREFERENCE against master on one rank. Pass the
! same reference file to the candidate on one or more ranks.
program obs_nonsu2
  USE MPI
  USE ED_DIAG_NONSU2, only: diagonalize_impurity_nonsu2
  USE ED_EIGENSPACE, only: state_list,es_return_energy,es_return_cvector,es_delete_espace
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
  USE ED_INPUT_VARS, only: Lpos,ed_read_umatrix,ed_obs_all,ed_total_ud
  USE ED_VARS_GLOBAL, only: getCsector,getCDGsector,Ns_Ud,Ns_Orb,zeta_function,&
       ed_dens,ed_dens_up,ed_dens_dw,ed_docc,ed_mag,ed_exct,ed_imp_info,&
       ed_Epot,ed_Eknot,ed_Ehartree,ed_Dust,ed_Dund,ed_Dse,ed_Dph,&
       full_denmat,single_particle_density_matrix,impurity_density_matrix
  USE ED_OBSERVABLES_NONSU2, only: observables_nonsu2,local_energy_nonsu2
  USE ED_RDM_NONSU2, only: imp_rdm_nonsu2
  implicit none
  character(8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter :: cuts(*)=[character(8)::"imp_bath","balanced"]
  complex(8),parameter   :: gap=(-0.2d0,0.17d0)
  integer                :: ierr,ib,ic,p,a,j
  real(8)                :: errors(8),obs(39),refobs(39),legacy
  complex(8)             :: rdm(16,16),rho(2,2,2,2)
  complex(8),allocatable :: den(:,:,:,:)
  integer                :: nt,np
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
  legacy = 0d0
  ed_read_umatrix = .true.
  ed_obs_all = .false.
  Lpos = 4
  allocate(ed_dens(2),ed_dens_up(2),ed_dens_dw(2),ed_docc(2),ed_mag(3,2),ed_exct(4,2,2),ed_imp_info(2))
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
  impHloc(1,2,1,1) = (0.12d0,0.15d0)
  impHloc(2,1,1,1) = conjg(impHloc(1,2,1,1))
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
        allocate(den(2,2,Ns,Ns))
        do nt=1,2
           call measure(.true.)
           if(MpiMaster)then
#ifdef REFERENCE
              write(refunit) obs,impurity_density_matrix,single_particle_density_matrix,full_denmat
#else
              read(refunit) refobs,rdm,rho,den
              legacy = max(legacy,maxval(abs(rho-single_particle_density_matrix)))
              call compare(1)
              refobs = obs
              rdm = impurity_density_matrix
              den = full_denmat
              np = MpiSize
              MpiSize = 1
              call measure(.false.)
              MpiSize = np
              MpiStatus = .true.
              call compare(4)
#endif
           endif
        enddo
        deallocate(den)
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
     ! Max errors for master and stored (observables, RDM, one-body),
     ! direct partial trace and RDM contraction. Report the old master
     ! impurity restriction separately as it used the wrong spin stride.
     print *, "RESULT",MpiSize,errors,legacy
     if(.not.all(errors<1d-10))error stop "obs_nonsu2: regression"
  endif
  call MPI_Finalize(ierr)
contains
  subroutine compare(first)
    integer,intent(in) :: first
    errors(first) = max(errors(first),maxval(abs(obs-refobs)))
    errors(first+1) = max(errors(first+1),maxval(abs(rdm-impurity_density_matrix)))
    errors(first+2) = max(errors(first+2),maxval(abs(den-full_denmat)),&
         maxval(abs(den(:,:,:2,:2)-single_particle_density_matrix)))
  end subroutine compare
  !
  subroutine measure(distributed)
    logical,intent(in) :: distributed
    MpiStatus = distributed
    finiteT = nt==2
    lanc_nstates_total = nt
    lanc_nstates_sector = nt
    neigen_sector = nt
    lanc_dim_threshold = merge(1,1000,distributed)
    call diagonalize_impurity_nonsu2()
    if(state_list%size/=nt)error stop "measure: state count"
    call observables_nonsu2()
    call local_energy_nonsu2()
    call imp_rdm_nonsu2()
    obs = [ed_dens,ed_dens_up,ed_dens_dw,ed_docc,reshape(ed_mag,[6]),reshape(ed_exct,[16]),&
         ed_imp_info,ed_Epot,ed_Eknot,ed_Ehartree,ed_Dust,ed_Dund,ed_Dse,ed_Dph]
    if(abs(sum([(impurity_density_matrix(j,j),j=1,16)])-1d0)>1d-10)error stop "measure: trace"
    if(.not.distributed)call check_trace()
    call es_delete_espace(state_list)
  end subroutine measure
  !
  subroutine check_trace()
    complex(8),allocatable :: v(:),coef(:,:)
    complex(8)             :: expected(16,16),one(4,4)
    integer                :: i,k,m,l,t,u,d,b,c
    real(8)                :: weight
    !
    call build_sector(3,Hsector)
    allocate(coef(16,4**(Ns-2)))
    expected = 0d0
    do l=1,nt
       call es_return_cvector(state_list,l,v)
       coef = 0d0
       do i=1,size(v)
          k = Hsector%H(1)%map(i)
          u = ibits(k,0,2)
          d = ibits(k,Ns,2)
          b = ibits(k,2,Ns-2)
          c = ibits(k,Ns+2,Ns-2)
          coef(1+u+4*d,1+b+shiftl(c,Ns-2)) = (-1)**(popcnt(b)*popcnt(d))*v(i)
       enddo
       weight = exp(-beta*(es_return_energy(state_list,l)-state_list%emin))/zeta_function
       expected = expected + weight*matmul(coef,conjg(transpose(coef)))
       deallocate(v)
    enddo
    call delete_sector(Hsector)
    errors(7) = max(errors(7),maxval(abs(expected-impurity_density_matrix)))
    !
    ! Contract the impurity RDM with every c_i^dag c_j.
    one = 0d0
    do k=0,15
       do j=0,3
          if(.not.btest(k,j))cycle
          t = ibclr(k,j)
          do i=0,3
             if(btest(t,i))cycle
             m = ibset(t,i)
             one(i+1,j+1) = one(i+1,j+1)+impurity_density_matrix(k+1,m+1)*&
                  (-1)**(popcnt(ibits(t,0,j))+popcnt(ibits(t,0,i)))
          enddo
       enddo
    enddo
    do i=0,3
       do j=0,3
          errors(8) = max(errors(8),abs(one(i+1,j+1)-&
               single_particle_density_matrix(1+i/2,1+j/2,1+mod(i,2),1+mod(j,2))))
       enddo
    enddo
  end subroutine check_trace
  include "nonsu2_bath.f90"
end program obs_nonsu2
