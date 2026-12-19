MODULE ED_HAMILTONIAN_NORMAL
  !:synopsis: Routines for Hamiltonian construction, :code:`NORMAL` case
  !Setup and build the sector Hamiltonian, returns the correct dimension of the vectors in the Arpack/Lanczos procedure in each thread and provides an interface to Tri-Diagonalize the Hamiltonian on a Krylov basis given a starting vector.
  !
  USE ED_HAMILTONIAN_NORMAL_COMMON
  USE ED_HAMILTONIAN_NORMAL_STORED_HxV
  USE ED_HAMILTONIAN_NORMAL_DIRECT_HxV
  !
#ifdef _MPI
  USE ED_CUT, only: get_cut
  USE ED_BLOCKS, only: block,build_blocks,delete_blocks,build_block_permutation
  USE ED_BLOCKS_MPI, only: plan_blocks_MPI,init_blocks_MPI,delete_blocks_MPI,mpiVecDim,scatter_fock_MPI
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_NORMAL, only: build_local_operators_normal,build_hybridization_operators_normal,real_operators_normal
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV_MPI,delete_factorized_HxV_MPI,spMatVec_factorized_MPI_c,spMatVec_factorized_MPI_d
#endif
  implicit none
  private


  ! Collective sector setup. Hmat requests the dense Fock matrix.
  ! For block MPI, min_local defaults to one coefficient per active
  ! rank. Return layout=[Nleft,active] or zero for Fock order.
  ! Only normal_comm members call the block product. Excluded ranks
  ! have vecDim=0. Delete collectively before changing sectors.
  public  :: build_Hv_sector_normal
  public  :: delete_Hv_sector_normal
  public  :: vecDim_Hv_sector_normal

  ! Collectively tridiagonalize from the master Fock seed vvinit.
  ! Return its squared norm and the Lanczos coefficients alanc,blanc.
  ! Block MPI distributes the signed seed over the active ranks and
  ! broadcasts the coefficients to excluded ranks. Zero seeds give zeros.
  public  :: tridiag_Hv_sector_normal



  ! Use a spatial cut for electronic MPI sectors with exchange,
  ! pair hopping or general Coulomb terms. Dense requests and
  ! orbital-resolved sectors retain the original Fock layout.
  public :: use_normal_blocks
#ifdef _MPI
  ! The first active ranks solve the sector. The global communicator
  ! stays available for eigenstate recovery and broadcasts.
  integer,protected,public :: normal_comm=MPI_COMM_NULL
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
         "NORMAL cut, active ranks, min/max local size ",ed_mpi_cut,active,dmin,dmax
    !
    normal_comm = MpiComm
    own_comm = .not.mpiAllThreads
    if(own_comm)then
       color = merge(0,MPI_UNDEFINED,MpiRank<active)
       call MPI_Comm_split(MpiComm,color,MpiRank,normal_comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "setup_sector_MPI: MPI_Comm_split"
    endif
    nullify(spHtimesV_p)
    if(normal_comm==MPI_COMM_NULL)return
    !
    call init_blocks_MPI(blocks,normal_comm)
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_normal(blocks,nl,nr)
    call build_hybridization_operators_normal(blocks,nl,nr)
#ifdef _CMPLX_NORMAL
    call init_factorized_HxV_MPI(blocks,is_complex=.true.)
    spHtimesV_p => spMatVec_factorized_MPI_c
#else
    call real_operators_normal()
    call init_factorized_HxV_MPI(blocks,is_complex=.false.)
    spHtimesV_p => spMatVec_factorized_MPI_d
#endif
  end subroutine setup_sector_MPI
#endif


  logical function use_normal_blocks() result(active)
    active = .false.
#ifdef _MPI
    if(.not.MpiStatus.or..not.ed_total_ud.or.Nph/=0)return
    active = allocated(coulomb_sundry)
    if(Norb>1)active = active.or.any(Jx_internal/=0d0).or.any(Jp_internal/=0d0)
#endif
  end function use_normal_blocks




  !####################################################################
  !                 MAIN ROUTINES: BUILD/DELETE SECTOR
  !####################################################################
  subroutine build_Hv_sector_normal(isector,Hmat,min_local,layout)
    integer,optional,intent(in)        :: min_local
    integer,optional,intent(out)       :: layout(2)
    integer                            :: required,info(2)
    !
    ! Builds the matrix-vector product :math:`H\times \vec{v}` in the current sector.
    !
    !   #. Building the sector through :f:func:`build_sector` for :f:var:`isector`
    !   #. Retrieve all dimensions of the sectors, setup the MPI split in parallel mode.
    !   #. If total sector dimension is < :f:var:`lanc_dim_threshold` then Hamiltonian is stored into dense matrix for Lapack diagonalization
    !   #. For electronic MPI sectors with total Up/Dw and nonlocal
    !      interactions in spin order, use ED_MPI_CUT and replicated
    !      CSR factors for either value of ED_SPARSE_H.
    !   #. Otherwise select the conventional product below.
    !
    !.. list-table:: Build Hamiltonian, :math:`H\times\vec{v}` products.
    !    :widths: auto
    !    :header-rows: 1
    !    :stub-columns: 1
    !
    !    * - 
    !      - :f:var:`ed_sparse_H` = :code:`T`
    !      - :f:var:`ed_sparse_H` = :code:`F`
    !
    !    * - :f:var:`ed_total_ud` = :code:`T`
    !      - | call :f:func:`ed_buildh_normal_main`
    !        | serial: :f:func:`sphtimesv_p` :code:`=>` :f:func:`spmatvec_normal_main` 
    !        | MPI:    :f:func:`sphtimesv_p` :code:`=>` :f:func:`spmatvec_mpi_normal_main`
    !      - | serial: :f:func:`sphtimesv_p` :code:`=>` :f:func:`directmatvec_normal_main` 
    !        | MPI:    :f:func:`sphtimesv_p` :code:`=>` :f:func:`directmatvec_mpi_normal_main`
    !
    !    * - :f:var:`ed_total_ud` = :code:`F`
    !      - | call :f:func:`ed_buildh_normal_orbs`
    !        | serial: :f:func:`sphtimesv_p` :code:`=>` :f:func:`spmatvec_normal_orbs` 
    !        | MPI:    :f:func:`sphtimesv_p` :code:`=>` :f:func:`spmatvec_mpi_normal_orbs`
    !      - | serial: :f:func:`sphtimesv_p` :code:`=>` :f:func:`directmatvec_normal_orbs` 
    !        | MPI:    :f:func:`sphtimesv_p` :code:`=>` :f:func:`directmatvec_mpi_normal_orbs`
    !
    !
    integer                            :: isector !Index of the actual sector to be analyzed
#ifdef _CMPLX_NORMAL
    complex(8),dimension(:,:),optional :: Hmat    !Dense matrix to store the sector Hamiltonian is dim < :f:var:`lanc_dim_threshold`
#else
    real(8),dimension(:,:),optional    :: Hmat    !Dense matrix to store the sector Hamiltonian is dim < :f:var:`lanc_dim_threshold`
#endif
    integer                            :: SectorDim
    integer                            :: irank,ierr
    integer                            :: i,iup,idw
    integer                            :: j,jup,jdw
    !
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")&
         "DEBUG build_Hv_sector_NORMAL: build H*v info. present(Hmat):"//str(present(Hmat))//&
         ", using sparse H:"//str(ed_sparse_H)
#endif
    !
    if(present(layout))layout = 0
    call build_sector(isector,Hsector)
#ifdef _MPI
    if(.not.present(Hmat).and.use_normal_blocks())then
       required = 1
       if(present(min_local))required = min_local
       if(required<1)error stop "build_Hv_sector_normal: invalid min_local"
       call setup_sector_MPI(isector,required,info)
       if(present(layout))layout = info
       return
    endif
#endif
    !
    !This is not really needed but it eases the writing:
    allocate(DimUps(Ns_Ud))
    allocate(DimDws(Ns_Ud))
    Dim    = Hsector%Dim
    DimUp  = Hsector%DimUp
    DimDw  = Hsector%DimDw
    DimUps = Hsector%DimUps
    DimDws = Hsector%DimDws
    !
    !
    !#################################
    !          MPI SETUP
    !#################################
    mpiAllThreads=.true.
    !>PREAMBLE: check that split of the DW is performed with the minimum #cpu: no idle cpus allowed (with zero elements)
#ifdef _MPI
    if(MpiStatus)then
       if(DimDw < MpiSize)then
          if(MpiMaster.AND.ed_verbose>4)write(*,*)"Reducing N_cpu to DimDw:",DimDw,MpiSize-DimDw
          allocate(MpiMembers(0:DimDw-1))
          forall(irank=0:DimDw-1)MpiMembers(irank)=irank       
          call Mpi_Group_Incl(MpiGroup_Global,DimDw,MpiMembers,MpiGroup,ierr)
          call Mpi_Comm_create(MpiComm_Global,MpiGroup,MpiComm,ierr)
          deallocate(MpiMembers)
          mpiAllThreads=.false.
          call Barrier_MPI(MpiComm_Global)
#ifdef _DEBUG
          if(ed_verbose>4)then
             if(MpiMaster)write(LOGfile,*)&
                  "       mpiRank,   MpiComm, Comm_Global, Comm_World, Comm_Null, Undefined"
             do i=0,MpiSize-1
                call Barrier_MPI(MpiComm_Global)
                if(MpiRank==i)write(*,*)i,MpiComm,MpiComm_Global,Mpi_Comm_World,Mpi_comm_null,Mpi_Undefined
             enddo
             call Barrier_MPI(MpiComm_Global)
          endif
#endif
       endif
       if( MpiComm /= MPI_COMM_NULL )then
          MpiRank = Get_Rank_MPI(MpiComm)
          MpiSize = Get_Size_MPI(MpiComm)
       endif
    endif
#endif
    !
    !Dw split:    
    mpiQdw = DimDw/MpiSize
    mpiRdw = mod(DimDw,MpiSize)
    if(MpiRank < mod(DimDw,MpiSize))then
       !Total split: split DW \times UP 
       mpiRdw = 0
       MpiQdw = MpiQdw+1
    endif
    !
    !Total split: split DW \times UP
    mpiQ = DimUp*mpiQdw
    mpiR = DimUp*mpiRdw
    mpiIstart = 1 + MpiRank*mpiQ+mpiR
    mpiIend   = (MpiRank+1)*mpiQ+mpiR
    mpiIshift = MpiRank*mpiQ+mpiR
    !
    !
#ifdef _MPI
#ifdef _DEBUG
    if(MpiStatus.AND.ed_verbose>4.AND.(MpiComm/=Mpi_Comm_Null).AND.MpiSize>=1)then
       if(MpiMaster)write(LOGfile,*)&
            "         mpiRank,   mpi_Q,   mpi_R,      mpi_Qdw,      mpiR_dw,  mpi_Istart,  mpi_Iend,  Iend-Istart,  Comm, Comm_Global"
       do irank=0,MpiSize-1
          call Barrier_MPI(MpiComm)
          if(MpiRank==irank)write(*,*)MpiRank,MpiQ,MpiR,mpiQdw,MpiRdw,MpiIstart,MpiIend,MpiIend-MpiIstart+1,MpiComm,MpiComm_Global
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
       if(ed_total_ud)then
          spHtimesV_p => null()
          call ed_buildh_normal_main(Hmat)          
       else
          spHtimesV_p => null()
          call ed_buildh_normal_orbs(Hmat)
       end if
       return
    endif
    !
    select case (ed_sparse_H)
    case (.true.)
       if(ed_total_ud)then
          spHtimesV_p => spMatVec_normal_main
#ifdef _MPI
          if(MpiStatus)spHtimesV_p => spMatVec_MPI_normal_main
#endif
          call ed_buildh_normal_main()
       else
          spHtimesV_p => spMatVec_normal_orbs
#ifdef _MPI
          if(MpiStatus)spHtimesV_p => spMatVec_MPI_normal_orbs
#endif
          call ed_buildh_normal_orbs()
       endif
    case (.false.)
#ifdef _DEBUG
       if(ed_verbose>2)write(Logfile,"(A)")"DEBUG ed_build_Hv_sector NORMAL: direct H*v product, no further debug info..."
#endif
       if(ed_total_ud)then
          spHtimesV_p => directMatVec_normal_main
#ifdef _MPI
          if(MpiStatus)spHtimesV_p => directMatVec_MPI_normal_main
#endif
       else
          spHtimesV_p => directMatVec_normal_orbs
#ifdef _MPI
          if(MpiStatus)spHtimesV_p => directMatVec_MPI_normal_orbs
#endif
       endif
    end select
    !
  end subroutine build_Hv_sector_normal





  subroutine delete_Hv_sector_normal()
    !
    ! Delete the all the memory used to construct the sector Hamiltonian and the corresponding matrix vector products.
    ! The sector is deleted, all the dimensions and MPI splitting variables are reset to zero. All the sparse matrices are deallocated having gone out of scope. The abstract interface pointer :f:var:`spHtimesV_p` for the matrix-vector product is nullified. 
    !
    integer :: iud,ierr,i
    logical :: nonloc_condition
    
    nonloc_condition = (Norb>1 .AND. ( any((Jx_internal/=0d0)) .OR. any((Jp_internal/=0d0)) ) ) .OR. allocated(coulomb_sundry)
    
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")"DEBUG delete_Hv_sector_NORMAL: delete H*v info"
#endif
    call delete_sector(Hsector)
#ifdef _MPI
    if(allocated(blocks))then
       ! Release the layout before freeing its borrowed communicator.
       nullify(spHtimesV_p)
       if(normal_comm/=MPI_COMM_NULL)then
          call delete_factorized_HxV_MPI()
          call delete_operators()
          call delete_blocks_MPI()
          if(own_comm)then
             call MPI_Comm_free(normal_comm,ierr)
             if(ierr/=MPI_SUCCESS)error stop "delete_Hv_sector_normal: MPI_Comm_free"
          endif
       endif
       call delete_blocks(blocks)
       own_comm = .false.
       normal_comm = MPI_COMM_NULL
       return
    endif
#endif
    deallocate(DimUps)
    deallocate(DimDws)
    Dim    = 0
    DimUp  = 0
    DimDw  = 0
    !
    !There is no difference here between Mpi and serial version, as Local part was removed.
#ifdef _MPI
    if(MpiStatus)then
       call sp_delete_matrix(MpiComm,spH0d)
       if(DimPh>1)call sp_delete_matrix(MpiComm,spH0e_eph)
       if(nonloc_condition)call sp_delete_matrix(MpiComm,spH0nd)
    else
       call sp_delete_matrix(spH0d)
       if(DimPh>1)call sp_delete_matrix(spH0e_eph)
       if(nonloc_condition)call sp_delete_matrix(spH0nd)
    endif
#else
    call sp_delete_matrix(spH0d)
    if(DimPh>1)call sp_delete_matrix(spH0e_eph)
    if(nonloc_condition)call sp_delete_matrix(spH0nd)
#endif
    do iud=1,Ns_Ud
       call sp_delete_matrix(spH0ups(iud))
       call sp_delete_matrix(spH0dws(iud))
    enddo
    if(DimPh>1) then
       call sp_delete_matrix(spH0_ph)
       call sp_delete_matrix(spH0ph_eph)
    endif
    !
    spHtimesV_p => null()
    !
#ifdef _MPI
    if(MpiStatus)then
       if(MpiGroup/=Mpi_Group_Null)call Mpi_Group_free(MpiGroup,ierr)
       if(MpiComm/=Mpi_Comm_Null.AND.MpiComm/=Mpi_Comm_World)call Mpi_Comm_Free(MpiComm,ierr)
       MpiComm = MpiComm_Global
       MpiSize = get_Size_MPI(MpiComm_Global)
       MpiRank = get_Rank_MPI(MpiComm_Global)
       mpiQup=0
       mpiRup=0
       mpiQdw=0
       mpiRdw=0
       mpiQ=0
       mpiR=0
       mpiIstart=0
       mpiIend=0
       mpiIshift=0
    endif
#endif
    iter=0
    !
  end subroutine delete_Hv_sector_normal






  function vecDim_Hv_sector_normal(isector) result(vecDim)
    !
    ! Returns the dimensions :f:var:`vecdim` of the vectors used in the Arpack/Lanczos produces given the current sector index :f:var:`isector` . If parallel mode is active the returned dimension corresponds to the correct chunk for each thread. 
    !
    integer :: isector          !current sector index
    integer :: vecDim           !vector or vector chunck dimension  
    integer :: mpiQdw
    integer :: DimUps(Ns_Ud),DimUp
    integer :: DimDws(Ns_Ud),DimDw
    !
#ifdef _MPI
    if(allocated(blocks))then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_normal: wrong sector"
       vecDim = 0
       if(normal_comm/=MPI_COMM_NULL)vecDim = mpiVecDim
       return
    endif
#endif
    call get_DimUp(isector,DimUps) ; DimUp = product(DimUps)
    call get_DimDw(isector,DimDws) ; DimDw = product(DimDws)
    !
#ifdef _MPI
    if(MpiStatus)then
       !Dw split:
       mpiQdw = DimDw/MpiSize
       if(MpiRank < mod(DimDw,MpiSize) ) MpiQdw = MpiQdw+1
    else
       mpiQdw = DimDw
    endif
#else
    mpiQdw = DimDw
#endif
    !
    vecDim=DimUp*mpiQdw*DimPh
    !
  end function vecDim_Hv_sector_normal







  subroutine tridiag_Hv_sector_normal(isector,vvinit,alanc,blanc,norm2)
    !
    ! Returns the parameters :math:`\vec{\alpha}` and :math:`\vec{\beta}` , respectively :f:var:`alanc` and :f:var:`blanc` , of the partial tridiagonalization of the sector Hamiltonian on a Krylov basis with starting vector :f:var:`vvinit`.
    !
    integer                            :: isector !Current sector index
#ifdef _CMPLX_NORMAL
    complex(8),dimension(:)             :: vvinit  !Input vector for the construction of the tridiagonal or Krylov basis
    complex(8),dimension(:),allocatable :: vvloc
#else
    real(8),dimension(:)                :: vvinit  !Input vector for the construction of the tridiagonal or Krylov basis
    real(8),dimension(:),allocatable    :: vvloc
#endif
    real(8),dimension(:),allocatable   :: alanc !:math:`\vec{\alpha}` or diagonal parameters of the tridiagonal basis
    real(8),dimension(:),allocatable   :: blanc !:math:`\vec{\beta}` or sub-/over-diagonal parameters of the tridiagonal basis
    real(8)                            :: norm2 !Norm of the input vector  :math:`\langle {\rm vvinit}|{\rm vvinit}\rangle`
    !
    integer                            :: vecDim,ng,layout(2)
    integer,allocatable                :: perm(:)
    !
#ifdef _DEBUG
    if(ed_verbose>4)write(Logfile,"(A)")&
         "DEBUG tridiag_Hv_sector NORMAL: start tridiag of H sector:"//str(isector)
#endif
    !
    if(MpiMaster)then
       norm2=dot_product(vvinit,vvinit)
       if(norm2>0d0)vvinit=vvinit/sqrt(norm2)
    endif
#ifdef _MPI
    if(MpiStatus)call bcast_MPI(MpiComm,norm2)
#endif
    call build_Hv_sector_normal(isector,layout=layout)
    allocate(alanc(Hsector%Nlanc),blanc(Hsector%Nlanc))
    alanc = 0d0
    blanc = 0d0
    if(norm2/=0d0)then
#ifdef _MPI
       ! Convert from Fock order only on the active communicator.
       if(MpiStatus.and.layout(2)>0)then
          ! vvinit is in the target sector's Fock basis on rank zero.
          if(normal_comm/=MPI_COMM_NULL)then
             ng = 0
             if(MpiMaster)then
                call build_block_permutation(Hsector,blocks,nl,nr,perm)
                ng = Hsector%Dim
                if(size(vvinit)/=ng)error stop "tridiag_Hv_sector_normal: wrong seed size"
             else
                allocate(perm(0))
             endif
             vecDim = vecDim_Hv_sector_normal(isector)
             allocate(vvloc(vecDim))
             call scatter_fock_MPI(perm,vvinit(:ng),vvloc)
             call sp_lanc_tridiag(normal_comm,spHtimesV_p,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiComm,alanc)
             call bcast_MPI(MpiComm,blanc)
          endif
       else if(MpiStatus)then
          vecDim = vecDim_Hv_sector_normal(isector)
          allocate(vvloc(vecDim))
          call scatter_vector_MPI(MpiComm,vvinit,vvloc)
          call sp_lanc_tridiag(MpiComm,spHtimesV_p,vvloc,alanc,blanc)
       else
          call sp_lanc_tridiag(spHtimesV_p,vvinit,alanc,blanc)
       endif
#else
       call sp_lanc_tridiag(spHtimesV_p,vvinit,alanc,blanc)
#endif
    endif
    call delete_Hv_sector_normal()
  end subroutine tridiag_Hv_sector_normal

end MODULE ED_HAMILTONIAN_NORMAL
