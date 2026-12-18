MODULE ED_HAMILTONIAN_SUPERC
  !:synopsis: Routines for Hamiltonian construction, :code:`SUPERC` case
  USE ED_HAMILTONIAN_SUPERC_COMMON
  USE ED_HAMILTONIAN_SUPERC_STORED_HxV
  USE ED_HAMILTONIAN_SUPERC_DIRECT_HxV
  !
#ifdef _MPI
  USE ED_CUT, only: get_cut
  USE ED_BLOCKS, only: block,build_blocks,delete_blocks,build_block_permutation
  USE ED_BLOCKS_MPI, only: plan_blocks_MPI,init_blocks_MPI,delete_blocks_MPI,mpiVecDim,scatter_fock_MPI
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_SUPERC, only: build_local_operators_superc,build_hybridization_operators_superc
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV_MPI,delete_factorized_HxV_MPI,spMatVec_factorized_MPI_c
#endif
  implicit none
  private

  !>Build sparse hamiltonian of the sector
  public  :: build_Hv_sector_superc
  public  :: delete_Hv_sector_superc
  public  :: vecDim_Hv_sector_superc


  public :: tridiag_Hv_sector_superc
#ifdef _MPI
  ! The first active ranks solve the sector. The global communicator
  ! stays available for eigenstate recovery and broadcasts.
  integer,protected,public :: superc_comm=MPI_COMM_NULL
  type(block),allocatable  :: blocks(:)
  integer                  :: nl,nr
  logical                  :: own_comm=.false.
#endif

contains

#ifdef _MPI
  subroutine setup_sector_MPI(isector,required,layout)
    integer,intent(in)  :: isector,required
    integer,intent(out) :: layout(2)
    integer             :: active,dmin,dmax,color,ierr
    !
    call get_cut(Ns,Norb,bath_type,ed_mpi_cut,nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    call plan_blocks_MPI(blocks,MpiSize,required,active,dmin,dmax)
    if(active==0)error stop "setup_sector_MPI: insufficient sector dimension"
    layout = [nl,active]
    mpiAllThreads = active==MpiSize
    if(MpiMaster.and.ed_verbose>3)write(LOGfile,*) &
         "SUPERC cut, active ranks, min/max local size ",ed_mpi_cut,active,dmin,dmax
    !
    superc_comm = MpiComm
    own_comm = .not.mpiAllThreads
    if(own_comm)then
       color = merge(0,MPI_UNDEFINED,MpiRank<active)
       call MPI_Comm_split(MpiComm,color,MpiRank,superc_comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "setup_sector_MPI: MPI_Comm_split"
    endif
    nullify(spHtimesV_cc)
    if(superc_comm==MPI_COMM_NULL)return
    !
    call init_blocks_MPI(blocks,superc_comm)
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_superc(blocks,nl,nr)
    call build_hybridization_operators_superc(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex=.true.)
    spHtimesV_cc => spMatVec_factorized_MPI_c
  end subroutine setup_sector_MPI
#endif

  subroutine build_Hv_sector_superc(isector,Hmat,min_local,layout)
    ! Hmat requests the dense sector in Fock order. Otherwise use
    ! serial stored/direct or the collective MPI block product.
    ! min_local defaults to one. Infeasible sizes stop. Optional
    ! layout returns [Nleft,active ranks] or zero for Fock vectors.
    integer,optional,intent(in)        :: min_local
    integer,optional,intent(out)       :: layout(2)
    integer                            :: required,info(2)
    integer                            :: isector !Index of the actual sector to be analyzed
    complex(8),dimension(:,:),optional :: Hmat    !Dense matrix to store the sector Hamiltonian is dim < :f:var:`lanc_dim_threshold`
    integer                            :: irank
    integer                            :: i,j,Dim,DimEl
    !
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")&
         "DEBUG build_Hv_sector_SUPERC: build H*v info. present(Hmat):"//str(present(Hmat))//&
         ", using sparse H:"//str(ed_sparse_H)
#endif
    !
    if(present(layout))layout = 0
    call build_sector(isector,Hsector)
#ifdef _MPI
    if(MpiStatus.and..not.present(Hmat))then
       required = 1
       if(present(min_local))required = min_local
       call setup_sector_MPI(isector,required,info)
       if(present(layout))layout = info
       return
    endif
#endif
    !
    Dim    = Hsector%Dim
    DimEl  = Hsector%DimEl
    !
    !#################################
    !          MPI SETUP
    !#################################
    mpiAllThreads=.true.
    MpiR = 0
    ! if(ed_sparse_h .or. present(Hmat))then
    !    MpiQ = DimEl/MpiSize
    !    if(MpiRank==(MpiSize-1))MpiR=mod(DimEl,MpiSize)
    ! else
    MpiQ = Dim/MpiSize
    if(MpiRank==(MpiSize-1))MpiR=mod(Dim,MpiSize)       
    !endif
    !
    MpiIshift = MpiRank*mpiQ
    MpiIstart = MpiRank*mpiQ + 1
    MpiIend   = (MpiRank+1)*mpiQ + mpiR
    !
#ifdef _MPI
#ifdef _DEBUG
    if(MpiStatus.AND.ed_verbose>4)then
       write(LOGfile,*)&
            "         mpiRank,   mpi_Q,   mpi_R,   mpi_Istart,   mpi_Iend,   mpi_Iend-mpi_Istart"
       do irank=0,MpiSize-1
          call Barrier_MPI(MpiComm)
          if(MpiRank==irank)then
             write(LOGfile,*)MpiRank,MpiQ,MpiR,MpiIstart,MpiIend,MpiIend-MpiIstart+1
          endif
       enddo
       call Barrier_MPI(MpiComm)
    endif
#endif
#endif
    !
    !
    !#################################
    !          HxV SETUP
    !#################################
    if(present(Hmat))then
       spHtimesV_cc => null()
       call ed_buildh_superc_main(isector,Hmat)
       return
    endif
    !
    select case (ed_sparse_H)
    case (.true.)
       spHtimesV_cc => spMatVec_superc_main
       call ed_buildh_superc_main(isector)
       !
       !
    case (.false.)
#ifdef _DEBUG
       if(ed_verbose>2)write(Logfile,"(A)")"DEBUG ed_build_Hv_sector SUPERC: direct H*v product, no further debug info..."
#endif
       spHtimesV_cc => directMatVec_superc_main
    end select
    !
  end subroutine build_Hv_sector_superc





  
  subroutine delete_Hv_sector_superc()
    !
    ! Delete the all the memory used to construct the sector Hamiltonian and the corresponding matrix vector products.
    ! The sector is deleted, all the dimensions and MPI splitting variables are reset to zero. All the sparse matrices are deallocated having gone out of scope. The abstract interface pointer :f:var:`spHtimesV_p` for the matrix-vector product is nullified. 
    !
    integer :: ierr
    !
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")"DEBUG delete_Hv_sector_SUPERC: delete H*v info"
#endif
    !
    nullify(spHtimesV_cc)
    call delete_sector(Hsector)
    Dim    = 0
    DimEl  = 0
#ifdef _MPI
    if(allocated(blocks))then
       if(superc_comm/=MPI_COMM_NULL)then
          call delete_factorized_HxV_MPI()
          call delete_operators()
          call delete_blocks_MPI()
          if(own_comm)then
             call MPI_Comm_free(superc_comm,ierr)
             if(ierr/=MPI_SUCCESS)error stop "delete_Hv_sector_superc: MPI_Comm_free"
          endif
       endif
       call delete_blocks(blocks)
       own_comm = .false.
       superc_comm = MPI_COMM_NULL
       return
    else if(MpiStatus)then
       call sp_delete_matrix(MpiComm,spH0)
       !if(DimPh>1)call sp_delete_matrix(MpiComm,spH0e_eph)
    else
       call sp_delete_matrix(spH0)
       !call sp_delete_matrix(spH0e_eph)
    endif
#else
    call sp_delete_matrix(spH0)
    if(DimPh>1)then
       call sp_delete_matrix(spH0e_eph)
       call sp_delete_matrix(spH0_ph)
       call sp_delete_matrix(spH0ph_eph)
    endif
#endif
    !
    spHtimesV_cc => null()
    !
#ifdef _MPI
    if(MpiStatus)then
       MpiComm = MpiComm_Global
       MpiSize = get_Size_MPI(MpiComm_Global)
       MpiRank = get_Rank_MPI(MpiComm_Global)
       mpiQ=0
       mpiR=0
       mpiIstart=0
       mpiIend=0
       mpiIshift=0
    endif
#endif
    !
  end subroutine delete_Hv_sector_superc






  

  function vecDim_Hv_sector_superc(isector) result(vecDim)
    !
    ! Returns the dimensions :f:var:`vecdim` of the vectors used in the Arpack/Lanczos produces given the current sector index :f:var:`isector` . If parallel mode is active the returned dimension corresponds to the correct chunk for each thread.
    !
    integer :: isector          !current sector index
    integer :: vecDim           !vector or vector chunck dimension  
    integer :: Dim
    !
#ifdef _MPI
    if(allocated(blocks))then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_superc: wrong sector"
       vecDim = 0
       if(superc_comm/=MPI_COMM_NULL)vecDim = mpiVecDim
       return
    endif
#endif
    Dim  = getdim(isector)
    MpiQ = Dim
    MpiR = 0
    !
#ifdef _MPI
    if(MpiStatus)then
       MpiQ = Dim/MpiSize
       MpiR = 0
       if(MpiRank==(MpiSize-1))MpiR=mod(Dim,MpiSize)
    end if
#endif
    !
    vecDim = MpiQ + MpiR
    !
  end function vecDim_Hv_sector_superc






  
  subroutine tridiag_Hv_sector_superc(isector,vvinit,alanc,blanc,norm2)
    !
    ! Returns the parameters :math:`\vec{\alpha}` and :math:`\vec{\beta}` , respectively :f:var:`alanc` and :f:var:`blanc` , of the partial tridiagonalization of the sector Hamiltonian on a Krylov basis with starting vector :f:var:`vvinit`.
    !
    integer                             :: isector !Current sector index
    complex(8),dimension(:)             :: vvinit  !Input vector for the construction of the tridiagonal or Krylov basis
    real(8),dimension(:),allocatable    :: alanc !:math:`\vec{\alpha}` or diagonal parameters of the tridiagonal basis
    real(8),dimension(:),allocatable    :: blanc !:math:`\vec{\beta}` or sub-/over-diagonal parameters of the tridiagonal basis
    real(8)                             :: norm2 !Norm of the input vector  :math:`\langle {\rm vvinit}|{\rm vvinit}\rangle`
    complex(8),dimension(:),allocatable :: vvloc
    integer                             :: vecDim,ng
    integer,allocatable                 :: perm(:)
    !
#ifdef _DEBUG
    if(ed_verbose>4)write(Logfile,"(A)")&
         "DEBUG tridiag_Hv_sector SUPERC: start tridiag of H sector:"//str(isector)
#endif
    !
    !
    if(MpiMaster)then
       norm2=dot_product(vvinit,vvinit)
       if(norm2>0d0)vvinit=vvinit/sqrt(norm2)
    endif
#ifdef _MPI
    if(MpiStatus)call bcast_MPI(MpiComm,norm2)
#endif
    call build_Hv_sector_superc(isector)
    allocate(alanc(Hsector%Nlanc),blanc(Hsector%Nlanc))
    alanc=0d0 ; blanc=0d0
    !
    !
    if(norm2/=0d0)then
#ifdef _MPI
       if(MpiStatus)then
          ! vvinit is in the target sector's Fock basis on rank zero.
          if(superc_comm/=MPI_COMM_NULL)then
             ng = 0
             if(MpiMaster)then
                call build_block_permutation(Hsector,blocks,nl,nr,perm)
                ng = Hsector%Dim
                if(size(vvinit)/=ng)error stop "tridiag_Hv_sector_superc: wrong seed size"
             else
                allocate(perm(0))
             endif
             vecDim = vecDim_Hv_sector_superc(isector)
             allocate(vvloc(vecDim))
             call scatter_fock_MPI(perm,vvinit(:ng),vvloc)
             call sp_lanc_tridiag(superc_comm,spHtimesV_cc,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiComm,alanc)
             call bcast_MPI(MpiComm,blanc)
          endif
       else
          call sp_lanc_tridiag(spHtimesV_cc,vvinit,alanc,blanc)
       endif
#else
       call sp_lanc_tridiag(spHtimesV_cc,vvinit,alanc,blanc)
#endif
    endif
    call delete_Hv_sector_superc()
  end subroutine tridiag_Hv_sector_superc


end MODULE ED_HAMILTONIAN_SUPERC
