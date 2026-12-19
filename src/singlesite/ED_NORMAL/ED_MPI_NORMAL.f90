MODULE ED_MPI_NORMAL
#ifdef _MPI
  USE ED_HAMILTONIAN_NORMAL_COMMON
  USE ED_HAMILTONIAN_NORMAL_DIRECT_HxV, only: directMatVec_MPI_normal_main
  USE ED_HAMILTONIAN_NORMAL_STORED_HxV, only: spMatVec_MPI_normal_main,ed_buildH_normal_main
  USE ED_MPI, only: open_fock_MPI,close_fock_MPI,delete_transpose_MPI
  implicit none
  private
  !
  ! Bind the electronic Fock product on the first active solver ranks.
  ! Each owns at least required coefficients. Excluded ranks return
  ! MPI_COMM_NULL, zero local length and a null callback. Close on all
  ! ranks to restore the parent before collecting the eigenvectors.
  public :: open_normal_MPI,close_normal_MPI

contains

  subroutine open_normal_MPI(method,required,comm)
    integer,intent(in)  :: method,required
    integer,intent(out) :: comm
    integer             :: isector
    !
    if(.not.Hsector%status.or.DimPh/=1)error stop "open_normal_MPI: invalid sector"
    isector = Hsector%index
    ! Preserve the spin tensor product. Only H_nd needs the full vector.
#ifdef _CMPLX_NORMAL
    call open_fock_MPI(MpiFock,MpiComm,DimDw,DimUp,required,.true.)
#else
    call open_fock_MPI(MpiFock,MpiComm,DimDw,DimUp,required,.false.)
#endif
    comm = MpiFock%comm
    mpiAllThreads = comm==MpiFock%parent
    nullify(spHtimesV_p)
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
    mpiQdw = mpiQ/DimUp
    mpiRdw = mod(DimDw,MpiSize)
    if(MpiRank<mpiRdw)mpiRdw = 0
    mpiR = DimUp*mpiRdw
    !
    select case(method)
    case(HXV_DIRECT)
       spHtimesV_p => directMatVec_MPI_normal_main
    case(HXV_STORED)
       call ed_buildh_normal_main()
       spHtimesV_p => spMatVec_MPI_normal_main
    case default
       error stop "open_normal_MPI: invalid method"
    end select
  end subroutine open_normal_MPI


  subroutine close_normal_MPI(comm)
    integer,intent(inout) :: comm
    !
    if(associated(spHtimesV_p,spMatVec_MPI_normal_main))then
       call sp_delete_matrix(comm,spH0d)
       call sp_delete_matrix(comm,spH0nd)
       call sp_delete_matrix(spH0ups(1))
       call sp_delete_matrix(spH0dws(1))
    endif
    nullify(spHtimesV_p)
    call delete_transpose_MPI()
    deallocate(DimUps,DimDws)
    DimUp = 0
    DimDw = 0
    mpiQup = 0
    mpiQdw = 0
    mpiRup = 0
    mpiRdw = 0
    iter = 0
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
  end subroutine close_normal_MPI
#endif
END MODULE ED_MPI_NORMAL
