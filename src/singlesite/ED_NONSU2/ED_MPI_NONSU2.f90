MODULE ED_MPI_NONSU2
  USE ED_HAMILTONIAN_NONSU2_COMMON
#ifdef _MPI
  USE ED_MPI, only: open_fock_MPI,close_fock_MPI
  USE ED_BLOCKS, only: block,build_blocks,open_blocks_MPI,close_blocks_MPI,delete_blocks
#endif
  implicit none
  private
  integer,parameter,public :: HXV_DENSE=0
  public :: nonsu2_HxV_method
  !
  ! Open collectively after build_sector. The minimum local length
  ! required applies to electronic MPI products. layout returns
  ! [nl,active] for MPI blocks and zero otherwise. Excluded ranks
  ! receive MPI_COMM_NULL. Close collectively after product cleanup.
  public :: open_nonsu2_MPI,close_nonsu2_MPI
#ifdef _MPI
  integer,protected,public :: nonsu2_comm=MPI_COMM_NULL
  type(block),allocatable,protected,public :: blocks(:)
  integer,protected,public :: nl,nr
  logical,protected,public :: phonon_sector=.false.
#endif

contains

  ! Dense matrices retain Fock order. Serial auto and phonon sectors
  ! follow ed_sparse_H. Electronic MPI auto uses block factorization.
  integer function nonsu2_HxV_method(dense) result(method)
    logical,intent(in) :: dense
    !
    method = HXV_DENSE
    if(dense)return
    method = merge(HXV_STORED,HXV_DIRECT,ed_sparse_H)
    if(Nph/=0)return
    select case(ed_hxv_method)
    case("auto")
       if(MpiStatus)method = HXV_FACTORIZED
    case("factorized")
       method = HXV_FACTORIZED
    case("direct")
       method = HXV_DIRECT
    case("stored")
       method = HXV_STORED
    case default
       error stop "nonsu2_HxV_method: invalid ed_hxv_method"
    end select
  end function nonsu2_HxV_method


  subroutine open_nonsu2_MPI(method,required,layout)
    integer,intent(in)  :: method,required
    integer,intent(out) :: layout(2)
    !
    layout = 0
    mpiAllThreads = .true.
#ifdef _MPI
    nonsu2_comm = MpiComm
    if(MpiStatus.and.method/=HXV_DENSE)then
       if(Nph/=0)then
          ! The serial phonon kernel owns the full vector on rank zero.
          phonon_sector = .true.
          mpiAllThreads = MpiSize==1
          nonsu2_comm = merge(MPI_COMM_SELF,MPI_COMM_NULL,MpiMaster)
          MpiQ = merge(Dim,0,MpiMaster)
          MpiR = 0
          MpiIshift = 0
          MpiIstart = 1
          MpiIend = MpiQ
       else if(method==HXV_FACTORIZED)then
          call get_cut(nl,nr)
          call build_blocks(Hsector%index,nl,nr,blocks)
          call open_blocks_MPI(blocks,nl,required,nonsu2_comm,layout)
       else
          call split_fock_MPI(required,nonsu2_comm)
       endif
    else
#endif
       ! Serial vectors and dense Fock rows use the original bounds.
       MpiQ = Dim/MpiSize
       MpiR = 0
       if(MpiRank==MpiSize-1)MpiR = mod(Dim,MpiSize)
       MpiIshift = MpiRank*MpiQ
       MpiIstart = MpiIshift+1
       MpiIend = MpiIshift+MpiQ+MpiR
#ifdef _MPI
    endif
#ifdef _DEBUG
    if(MpiStatus.and.ed_verbose>4)call print_nonsu2_MPI()
#endif
#endif
  end subroutine open_nonsu2_MPI

#ifdef _MPI
  subroutine split_fock_MPI(required,comm)
    integer,intent(in)  :: required
    integer,intent(out) :: comm
    !
    ! A Fock row is indivisible. No signed block permutation is needed.
    call open_fock_MPI(MpiFock,MpiComm,Hsector%Dim,1,required,.true.)
    comm = MpiFock%comm
    mpiAllThreads = comm==MpiFock%parent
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
  end subroutine split_fock_MPI

#ifdef _DEBUG
  subroutine print_nonsu2_MPI()
    if(nonsu2_comm==MPI_COMM_NULL)return
    if(allocated(blocks))then
       write(LOGfile,*) "NONSU2 blocks: rank, nl, nr, local size",MpiRank,nl,nr,mpiVecDim
    else
       write(LOGfile,*) "NONSU2 Fock: rank, first, last, local size",MpiRank,MpiIstart,MpiIend,MpiQ+MpiR
    endif
  end subroutine print_nonsu2_MPI
#endif
#endif

  subroutine close_nonsu2_MPI()
#ifdef _MPI
    if(.not.MpiStatus)return
    if(allocated(blocks))then
       if(nonsu2_comm/=MPI_COMM_NULL)call close_blocks_MPI(nonsu2_comm)
       call delete_blocks(blocks)
    else if(MpiFock%parent/=MPI_COMM_NULL)then
       MpiComm = MpiFock%parent
       MpiSize = get_size_MPI(MpiComm)
       call close_fock_MPI(MpiFock)
       mpiAllThreads = .true.
    endif
    phonon_sector = .false.
    nonsu2_comm = MPI_COMM_NULL
    MpiQ = 0
    MpiR = 0
    MpiIstart = 0
    MpiIend = 0
    MpiIshift = 0
#endif
  end subroutine close_nonsu2_MPI
END MODULE ED_MPI_NONSU2
