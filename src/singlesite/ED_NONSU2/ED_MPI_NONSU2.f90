MODULE ED_MPI_NONSU2
#ifdef _MPI
  USE ED_HAMILTONIAN_NONSU2_COMMON
  USE ED_HAMILTONIAN_NONSU2_DIRECT_HxV, only: directMatVec_MPI_nonsu2_main
  USE ED_HAMILTONIAN_NONSU2_STORED_HxV, only: spMatVec_MPI_nonsu2_main,ed_buildH_nonsu2_main
  USE ED_MPI, only: open_fock_MPI,close_fock_MPI
  implicit none
  private
  !
  ! Bind the electronic Fock product on the first active solver ranks.
  ! Each owns at least required coefficients. Excluded ranks return
  ! MPI_COMM_NULL, zero local length and a null callback. Close on all
  ! ranks to restore the parent before collecting the eigenvectors.
  public :: open_nonsu2_MPI,close_nonsu2_MPI

contains

  subroutine open_nonsu2_MPI(method,required,comm)
    integer,intent(in)  :: method,required
    integer,intent(out) :: comm
    integer             :: isector
    !
    if(.not.Hsector%status.or.DimPh/=1)error stop "open_nonsu2_MPI: invalid sector"
    isector = Hsector%index
    ! A Fock row is indivisible. No signed block permutation is needed.
    call open_fock_MPI(MpiFock,MpiComm,Hsector%Dim,1,required,.true.)
    comm = MpiFock%comm
    mpiAllThreads = comm==MpiFock%parent
    nullify(spHtimesV_cc)
    MpiComm = comm
    if(comm==MPI_COMM_NULL)return
    !
    ! Sparse constructors use one-based global row bounds.
    MpiSize = get_size_MPI(comm)
    MpiQ = MpiFock%nlocal
    MpiR = 0
    MpiIshift = MpiFock%shift
    MpiIstart = MpiIshift+1
    MpiIend = MpiIshift+MpiQ
    !
    select case(method)
    case(HXV_DIRECT)
       spHtimesV_cc => directMatVec_MPI_nonsu2_main
    case(HXV_STORED)
       call ed_buildh_nonsu2_main(isector)
       spHtimesV_cc => spMatVec_MPI_nonsu2_main
    case default
       error stop "open_nonsu2_MPI: invalid method"
    end select
  end subroutine open_nonsu2_MPI


  subroutine close_nonsu2_MPI(comm)
    integer,intent(inout) :: comm
    !
    if(associated(spHtimesV_cc,spMatVec_MPI_nonsu2_main))then
       call sp_delete_matrix(comm,spH0)
    endif
    nullify(spHtimesV_cc)
    DimEl = 0
    Dim = 0
    !
    MpiComm = MpiFock%parent
    MpiSize = get_size_MPI(MpiComm)
    call close_fock_MPI(MpiFock)
    comm = MPI_COMM_NULL
    mpiAllThreads = .true.
    MpiQ = 0
    MpiR = 0
    MpiIstart = 0
    MpiIend = 0
    MpiIshift = 0
  end subroutine close_nonsu2_MPI
#endif
END MODULE ED_MPI_NONSU2
