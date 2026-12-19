MODULE ED_HAMILTONIAN_NONSU2
!:synopsis: Routines for Hamiltonian construction, :code:`NONSU2` case
  USE ED_HAMILTONIAN_NONSU2_COMMON
  USE ED_HAMILTONIAN_NONSU2_STORED_HxV
  USE ED_HAMILTONIAN_NONSU2_DIRECT_HxV
  !
#ifdef _MPI
  USE ED_MPI_NONSU2, only: open_nonsu2_MPI,close_nonsu2_MPI
  USE ED_BLOCKS, only: block,build_block_permutation,scatter_fock_MPI
  USE ED_HAMILTONIAN_NONSU2_FACTORIZED_HxV
#endif
  implicit none
  private

  ! Hmat requests the dense Fock matrix. MPI block products return
  ! optional layout(2) = [left levels, active ranks].
  ! min_local defaults to one coefficient per active rank. Stop if
  ! no such distribution exists. Only nonsu2_comm ranks call H*v,
  ! with vecDim local entries (zero on excluded ranks).
  ! Omitting layout does not change the distribution. Serial,
  ! dense and phonon sectors return layout=0. Delete collectively.
  public  :: build_Hv_sector_nonsu2
  public  :: delete_Hv_sector_nonsu2
  public  :: vecDim_Hv_sector_nonsu2

  !> Tridiag sparse Hamiltonian of the sector
  public  :: tridiag_Hv_sector_nonsu2
#ifdef _MPI
  ! The first active ranks solve the sector. The global communicator
  ! stays available for eigenstate recovery and broadcasts.
  integer,protected,public :: nonsu2_comm=MPI_COMM_NULL
  type(block),allocatable  :: blocks(:)
  integer                  :: nl,nr
  logical                  :: phonon_sector=.false.
#endif

contains

  subroutine build_Hv_sector_nonsu2(isector,Hmat,min_local,layout)
    integer,optional,intent(in)        :: min_local
    integer,optional,intent(out)       :: layout(2)
    integer                            :: method,required,info(2)
    integer                            :: isector !Index of the actual sector to be analyzed
    complex(8),dimension(:,:),optional :: Hmat    !Dense matrix to store the sector Hamiltonian is dim < :f:var:`lanc_dim_threshold`
    integer                            :: SectorDim
    integer                            :: irank
    integer                            :: i,j,Dim
    !
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")&
         "DEBUG build_Hv_sector_NONSU2: build H*v info. present(Hmat):"//str(present(Hmat))//&
         ", using sparse H:"//str(ed_sparse_H)
#endif
    if(present(layout))layout = 0
    call build_sector(isector,Hsector)
    !
    ! Dense requests retain the original Fock basis.
    method = merge(HXV_STORED,HXV_DIRECT,ed_sparse_H)
#ifdef _MPI
    ! Only sectors previously routed to blocks may change backend.
    if(.not.present(Hmat).and.MpiStatus.and.Nph==0)then
       required = 1
       if(present(min_local))required = min_local
       select case(ed_hxv_method)
       case("auto","factorized")
          method = HXV_FACTORIZED
       case("direct")
          method = HXV_DIRECT
       case("stored")
          method = HXV_STORED
       case default
          error stop "build_Hv_sector_nonsu2: invalid ed_hxv_method"
       end select
       if(method/=HXV_FACTORIZED)then
          call open_nonsu2_MPI(method,required,nonsu2_comm)
          return
       endif
       nullify(spHtimesV_cc)
       call ed_buildH_factorized_nonsu2(isector,blocks,nl,nr,nonsu2_comm,required,info)
       if(nonsu2_comm/=MPI_COMM_NULL)spHtimesV_cc => factorizedMatVec_MPI_nonsu2_main
       if(present(layout))layout = info
       return
    else if(MpiStatus.and..not.present(Hmat))then
       ! Phonons have no electronic block layout. Keep the full
       ! Fock vector on rank zero and use the serial kernels there.
       phonon_sector = .true.
       mpiAllThreads = MpiSize==1
       nullify(spHtimesV_cc)
       if(.not.MpiMaster)return
       nonsu2_comm = MPI_COMM_SELF
       MpiIshift = 0
       MpiIstart = 1
       MpiIend = Hsector%Dim
       spHtimesV_cc => directMatVec_nonsu2_main
       if(ed_sparse_H)then
          MpiStatus = .false.
          call ed_buildh_nonsu2_main(isector)
          MpiStatus = .true.
          spHtimesV_cc => spMatVec_nonsu2_main
       endif
       return
    endif
#endif
    !
    Dim    = Hsector%Dim
    !
    !#################################
    !          MPI SETUP
    !#################################
    mpiAllThreads=.true.
    MpiQ = Dim/MpiSize
    MpiR = 0
    if(MpiRank==(MpiSize-1))MpiR=mod(Dim,MpiSize)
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
    !
    !
    !#################################
    !          HxV SETUP
    !#################################
    if(present(Hmat))then
       spHtimesV_cc => null()
       call ed_buildh_nonsu2_main(isector,Hmat)
       return
    endif
    !
    select case(method)
    case(HXV_STORED)
       spHtimesV_cc => spMatVec_nonsu2_main
       call ed_buildh_nonsu2_main(isector)
       !
       !
    case(HXV_DIRECT)
#ifdef _DEBUG
       if(ed_verbose>2)write(Logfile,"(A)")"DEBUG ed_build_Hv_sector NONSU2: direct H*v product, no further debug info..."
#endif
       spHtimesV_cc => directMatVec_nonsu2_main
    end select
    !
  end subroutine build_Hv_sector_nonsu2



  

  subroutine delete_Hv_sector_nonsu2()
    !
    ! Delete the all the memory used to construct the sector Hamiltonian and the corresponding matrix vector products.
    ! The sector is deleted, all the dimensions and MPI splitting variables are reset to zero. All the sparse matrices are deallocated having gone out of scope. The abstract interface pointer :f:var:`spHtimesV_p` for the matrix-vector product is nullified. 
    !
    integer :: ierr
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")"DEBUG delete_Hv_sector_NONSU2: delete H*v info"
#endif
    !
    call delete_sector(Hsector)
    Dim = 0
#ifdef _MPI
    if(phonon_sector)then
       if(MpiMaster.and.ed_sparse_H)call sp_delete_matrix(spH0)
       nullify(spHtimesV_cc)
       nonsu2_comm = MPI_COMM_NULL
       phonon_sector = .false.
       return
    endif
    if(MpiFock%parent/=MPI_COMM_NULL)then
       call close_nonsu2_MPI(nonsu2_comm)
       return
    endif
    if(allocated(blocks))then
       nullify(spHtimesV_cc)
       call ed_deleteH_factorized_nonsu2(blocks,nonsu2_comm)
       return
    else if(MpiStatus)then
       call sp_delete_matrix(MpiComm,spH0)
    else
       call sp_delete_matrix(spH0)
    endif
#else
    call sp_delete_matrix(spH0)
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
  end subroutine delete_Hv_sector_nonsu2


  function vecDim_Hv_sector_nonsu2(isector) result(vecDim)
    !
    !
    ! Returns the dimensions :f:var:`vecdim` of the vectors used in the Arpack/Lanczos produces given the current sector index :f:var:`isector` . If parallel mode is active the returned dimension corresponds to the correct chunk for each thread.
    !
    integer :: isector          !current sector index
    integer :: vecDim           !vector or vector chunck dimension  
    integer :: Dim
    !
#ifdef _MPI
    if(phonon_sector)then
       vecDim = merge(getDim(isector),0,MpiMaster)
       return
    endif
    if(MpiFock%parent/=MPI_COMM_NULL)then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_nonsu2: wrong sector"
       vecDim = MpiFock%nlocal
       return
    endif
    if(allocated(blocks))then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_nonsu2: wrong sector"
       vecDim = 0
       if(nonsu2_comm/=MPI_COMM_NULL)vecDim = mpiVecDim
       return
    endif
#endif
    Dim  = getdim(isector)
    MpiQ = Dim
    MpiR = 0

#ifdef _MPI
    if(MpiStatus)then
       ! Dense vectors are scattered independently for each phonon
       ! slice. Each local length must be a multiple of DimPh.
       MpiQ = (Dim/DimPh/MpiSize)*DimPh
       MpiR = 0
       if(MpiRank==MpiSize-1)MpiR = mod(Dim/DimPh,MpiSize)*DimPh
    endif
#endif
    !
    vecDim=MpiQ + MpiR
    !
  end function vecDim_Hv_sector_nonsu2




  subroutine tridiag_Hv_sector_nonsu2(isector,vvinit,alanc,blanc,norm2)
    !
    ! Returns the parameters :math:`\vec{\alpha}` and :math:`\vec{\beta}` , respectively :f:var:`alanc` and :f:var:`blanc` , of the partial tridiagonalization of the sector Hamiltonian on a Krylov basis with starting vector :f:var:`vvinit`.
    !
    integer                             :: isector !Current sector index
    complex(8),dimension(:)             :: vvinit !Input vector for the construction of the tridiagonal or Krylov basis
    real(8),dimension(:),allocatable    :: alanc !:math:`\vec{\alpha}` or diagonal parameters of the tridiagonal basis
    real(8),dimension(:),allocatable    :: blanc !:math:`\vec{\beta}` or sub-/over-diagonal parameters of the tridiagonal basis
    real(8)                             :: norm2 !Norm of the input vector  :math:`\langle {\rm vvinit}|{\rm vvinit}\rangle`
    complex(8),dimension(:),allocatable :: vvloc
    integer                             :: vecDim,ng,layout(2)
    integer,allocatable                 :: perm(:)
    !
#ifdef _DEBUG
    if(ed_verbose>4)write(Logfile,"(A)")&
         "DEBUG tridiag_Hv_sector NONSU2: start tridiag of H sector:"//str(isector)
#endif
    !
    if(MpiMaster)then
       norm2=dot_product(vvinit,vvinit)
       if(norm2>0d0)vvinit=vvinit/sqrt(norm2)
    endif
#ifdef _MPI
    if(MpiStatus)call bcast_MPI(MpiComm,norm2)
#endif
    call build_Hv_sector_nonsu2(isector,layout=layout)
    allocate(alanc(Hsector%Nlanc),blanc(Hsector%Nlanc))
    alanc = 0d0
    blanc = 0d0
    if(norm2/=0d0)then
#ifdef _MPI
       if(MpiFock%parent/=MPI_COMM_NULL)then
          if(nonsu2_comm/=MPI_COMM_NULL)then
             allocate(vvloc(MpiFock%nlocal))
             call scatter_vector_MPI(nonsu2_comm,vvinit,vvloc)
             call sp_lanc_tridiag(nonsu2_comm,spHtimesV_cc,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiFock%parent,alanc)
             call bcast_MPI(MpiFock%parent,blanc)
          endif
       else if(MpiStatus.and.layout(2)>0)then
          ! vvinit is in the target sector's Fock basis on rank zero.
          if(nonsu2_comm/=MPI_COMM_NULL)then
             ng = 0
             if(MpiMaster)then
                call build_block_permutation(Hsector,blocks,nl,nr,perm)
                ng = Hsector%Dim
                if(size(vvinit)/=ng)error stop "tridiag_Hv_sector_nonsu2: wrong seed size"
             else
                allocate(perm(0))
             endif
             vecDim = vecDim_Hv_sector_nonsu2(isector)
             allocate(vvloc(vecDim))
             call scatter_fock_MPI(perm,vvinit(:ng),vvloc)
             call sp_lanc_tridiag(nonsu2_comm,spHtimesV_cc,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiComm,alanc)
             call bcast_MPI(MpiComm,blanc)
          endif
       else if(MpiStatus)then
          if(MpiMaster)call sp_lanc_tridiag(spHtimesV_cc,vvinit,alanc,blanc)
          call bcast_MPI(MpiComm,alanc)
          call bcast_MPI(MpiComm,blanc)
       else
          call sp_lanc_tridiag(spHtimesV_cc,vvinit,alanc,blanc)
       endif
#else
       call sp_lanc_tridiag(spHtimesV_cc,vvinit,alanc,blanc)
#endif
    endif
    call delete_Hv_sector_nonsu2()
  end subroutine tridiag_Hv_sector_nonsu2


end MODULE ED_HAMILTONIAN_NONSU2
