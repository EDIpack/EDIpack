MODULE ED_MPI_NORMAL
  USE ED_HAMILTONIAN_NORMAL_COMMON
  USE ED_MPI, only: open_fock_MPI,close_fock_MPI,delete_transpose_MPI
  USE ED_BLOCKS, only: block,build_blocks,open_blocks_MPI,close_blocks_MPI,delete_blocks
  implicit none
  private
  !
  ! Return the distribution for electronic iterative products.
  ! Dense matrices always use the original Up/Dw distribution.
  integer,parameter :: NORMAL_UPDW=1,NORMAL_FOCK=2,NORMAL_BLOCKS=3
  integer :: distribution
  integer,parameter,public :: HXV_DENSE=0
  public :: normal_min_local,normal_HxV_method
  public :: open_normal_MPI,close_normal_MPI
  integer,protected,public :: normal_comm=MPI_COMM_NULL
  type(block),allocatable,protected,public :: blocks(:)
  integer,protected,public :: nl,nr
  !
  ! Open collectively after build_sector. required is the minimum
  ! local Krylov length for Fock and block layouts. Return [nl,active]
  ! for blocks or zeros otherwise. Excluded ranks have a null solver
  ! communicator. Close collectively after releasing the product.
contains

  logical function nonlocal_sector_normal() result(active)
    active = .false.
    if(.not.ed_total_ud.or.Nph/=0)return
    active = allocated(coulomb_sundry)
    if(Norb>1)active = active.or.any(Jx_internal/=0d0).or.any(Jp_internal/=0d0)
  end function nonlocal_sector_normal


  ! Apply the PARPACK minimum only where the distribution supports it.
  integer function normal_min_local(requested) result(required)
    integer,intent(in) :: requested
    !
    required = merge(requested,1,MpiStatus.and.(nonlocal_sector_normal().or.&
         normal_HxV_method(.false.)==HXV_FACTORIZED))
  end function normal_min_local


  ! Resolve the requested product. Keep ed_sparse_H for the original
  ! Up/Dw path and for automatic serial selection.
  integer function normal_HxV_method(dense) result(method)
    logical,intent(in) :: dense
    !
    method = HXV_DENSE
    if(dense)return
    method = merge(HXV_STORED,HXV_DIRECT,ed_sparse_H)
    ! Orbital charges already separate the hopping matrices.
    ! Map explicit FACTORIZED to STORED in serial and MPI.
    if(.not.ed_total_ud)then
       select case(ed_hxv_method)
       case("factorized","stored")
          method = HXV_STORED
       case("direct")
          method = HXV_DIRECT
       end select
       return
    endif
    ! Explicit phonon products retain the electronic cut for all slices.
    if(Nph>0.and.ed_total_ud.and.ed_hxv_method=="factorized")then
       method = HXV_FACTORIZED
       return
    endif
    if(Nph>0.and.ed_total_ud.and.MpiSize==1)then
       select case(ed_hxv_method)
       case("direct")
          method = HXV_DIRECT
       case("stored")
          method = HXV_STORED
       end select
       return
    endif
    if(.not.nonlocal_sector_normal())return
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
       error stop "normal_HxV_method: invalid ed_hxv_method"
    end select
  end function normal_HxV_method


  subroutine open_normal_MPI(method,required,layout)
    integer,intent(in)  :: method,required
    integer,intent(out) :: layout(2)
    !
    layout = 0
    distribution = NORMAL_UPDW
    if(MpiStatus.and.method==HXV_FACTORIZED.and.Nph>0.and.MpiSize>1)then
       distribution = NORMAL_BLOCKS
    else if(MpiStatus.and.method/=HXV_DENSE.and.nonlocal_sector_normal())then
       distribution = merge(NORMAL_BLOCKS,NORMAL_FOCK,method==HXV_FACTORIZED)
    endif
    select case(distribution)
    case(NORMAL_UPDW)
       call split_updw_MPI()
       normal_comm = MpiComm
    case(NORMAL_FOCK)
       call split_fock_MPI(required,normal_comm)
    case(NORMAL_BLOCKS)
       call get_cut(nl,nr)
       call build_blocks(Hsector%index,nl,nr,blocks)
       call open_blocks_MPI(blocks,nl,required,normal_comm,layout)
    case default
       error stop "open_normal_MPI: invalid distribution"
    end select
    if(MpiStatus.and.ed_verbose>4)call print_normal_MPI(distribution)
  end subroutine open_normal_MPI


  subroutine split_updw_MPI()
    integer :: irank,ierr,i
    !
    mpiAllThreads=.true.
    ! Keep at most one rank per down-spin state.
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

  end subroutine split_updw_MPI

  subroutine split_fock_MPI(required,comm)
    integer,intent(in)  :: required
    integer,intent(out) :: comm
    !
    ! Preserve the spin tensor product. Only H_nd needs the full vector.
#ifdef _CMPLX_NORMAL
    call open_fock_MPI(MpiFock,MpiComm,DimDw,DimUp,required,.true.)
#else
    call open_fock_MPI(MpiFock,MpiComm,DimDw,DimUp,required,.false.)
#endif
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
    mpiQdw = mpiQ/DimUp
    mpiRdw = mod(DimDw,MpiSize)
    if(MpiRank<mpiRdw)mpiRdw = 0
    mpiR = DimUp*mpiRdw
  end subroutine split_fock_MPI

  subroutine print_normal_MPI(distribution)
    integer,intent(in) :: distribution
    integer            :: irank
    !
    if(normal_comm==MPI_COMM_NULL)return
    if(distribution==NORMAL_BLOCKS)then
       write(LOGfile,*) "NORMAL blocks: rank, nl, nr, local size",MpiRank,nl,nr,mpiVecDim*DimPh
       return
    endif
    if(MpiMaster)write(LOGfile,*) "NORMAL distribution: ",merge("Fock ","Up/Dw",distribution==NORMAL_FOCK)
    if(MpiStatus.AND.ed_verbose>4.AND.(MpiComm/=Mpi_Comm_Null).AND.MpiSize>=1)then
       if(MpiMaster)write(LOGfile,*)&
            "         mpiRank,   mpi_Q,   mpi_R,      mpi_Qdw,      mpiR_dw,  mpi_Istart,  mpi_Iend,  Iend-Istart,  Comm, Comm_Global"
       do irank=0,MpiSize-1
          call Barrier_MPI(MpiComm)
          if(MpiRank==irank)write(*,*)MpiRank,MpiQ,MpiR,mpiQdw,MpiRdw,MpiIstart,MpiIend,MpiIend-MpiIstart+1,MpiComm,MpiComm_Global
       enddo
       call Barrier_MPI(MpiComm)
    endif
  end subroutine print_normal_MPI

  subroutine close_normal_MPI()
    integer            :: ierr
    !
    if(.not.MpiStatus)return
    select case(distribution)
    case(NORMAL_BLOCKS)
       if(normal_comm/=MPI_COMM_NULL)call close_blocks_MPI(normal_comm)
       call delete_blocks(blocks)
    case(NORMAL_FOCK)
       call delete_transpose_MPI()
       MpiComm = MpiFock%parent
       MpiSize = get_size_MPI(MpiComm)
       call close_fock_MPI(MpiFock)
       mpiAllThreads = .true.
    case(NORMAL_UPDW)
       call delete_transpose_MPI()
       if(MpiGroup/=Mpi_Group_Null)call Mpi_Group_free(MpiGroup,ierr)
       if(MpiComm/=Mpi_Comm_Null.AND.MpiComm/=Mpi_Comm_World)call Mpi_Comm_Free(MpiComm,ierr)
       MpiComm = MpiComm_Global
       MpiSize = get_Size_MPI(MpiComm_Global)
       MpiRank = get_Rank_MPI(MpiComm_Global)
    end select
    normal_comm = MPI_COMM_NULL
    mpiQup = 0
    mpiRup = 0
    mpiQdw = 0
    mpiRdw = 0
    mpiQ = 0
    mpiR = 0
    mpiIstart = 0
    mpiIend = 0
    mpiIshift = 0
  end subroutine close_normal_MPI
END MODULE ED_MPI_NORMAL
