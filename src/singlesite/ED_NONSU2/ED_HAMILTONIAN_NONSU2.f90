MODULE ED_HAMILTONIAN_NONSU2
!:synopsis: Routines for Hamiltonian construction, :code:`NONSU2` case
  USE ED_HAMILTONIAN_NONSU2_COMMON
  USE ED_HAMILTONIAN_NONSU2_STORED_HxV
  USE ED_HAMILTONIAN_NONSU2_DIRECT_HxV
  !
  USE ED_MPI_NONSU2
  USE ED_HAMILTONIAN_NONSU2_FACTORIZED_HxV
  USE ED_BLOCKS, only: block,build_block_permutation,fock_to_blocks
  USE ED_BLOCKS, only: scatter_fock_MPI
  USE ED_OPERATORS, only: profile_sector_storage
  USE ED_FACTORIZED_HxV, only: coupling
  USE ED_PROFILING
  implicit none
  private
  procedure(cc_sparse_HxV),pointer :: product_kernel=>null()


  ! Hmat requests a dense Fock matrix. Otherwise bind the product on
  ! active ranks. min_local defaults to one. layout returns [nl,active]
  ! for MPI blocks and zero otherwise. Serial block products expose
  ! the signed Fock indices until collective deletion.
  public :: build_Hv_sector_nonsu2,delete_Hv_sector_nonsu2
  public :: vecDim_Hv_sector_nonsu2,tridiag_Hv_sector_nonsu2
  ! Serial FACTORIZED works in block order. Each entry gives the signed
  ! one-based Fock index, valid from sector setup through deletion.
  integer,allocatable,protected,public :: nonsu2_permutation(:)
  type(block),allocatable :: serial_blocks(:)
  integer :: method
  public :: nonsu2_comm

contains

  subroutine build_Hv_sector_nonsu2(isector,Hmat,min_local,layout)
    integer,intent(in)           :: isector
    complex(8),optional          :: Hmat(:,:)
    integer,optional,intent(in)  :: min_local
    integer,optional,intent(out) :: layout(2)
    integer                      :: required,info(2),nleft,nright
    !
    if(profiling)call profile_start(p_build)
    call build_sector(isector,Hsector)
    Dim = Hsector%Dim
    DimEl = Hsector%DimEl
    !
    method = nonsu2_HxV_method(present(Hmat))
    ! Set local bounds and reduce the solver communicator if needed.
    required = 1
    if(present(min_local))required = min_local
    call open_nonsu2_MPI(method,required,info)
    if(present(layout))layout = info
    !
    ! Build the Hamiltonian and select the product on active ranks.
    nullify(spHtimesV_cc)
    if(MpiStatus.and.nonsu2_comm==MPI_COMM_NULL)then
       if(profiling)call profile_stop(p_build)
       return
    endif
    select case(method)
    case(HXV_DENSE)
       call ed_buildh_nonsu2_main(isector,Hmat)
    case(HXV_STORED)
       if(phonon_sector)MpiStatus = .false.
       call ed_buildh_nonsu2_main(isector)
       spHtimesV_cc => spMatVec_nonsu2_main
       if(MpiStatus)spHtimesV_cc => spMatVec_MPI_nonsu2_main
       if(phonon_sector)MpiStatus = .true.
    case(HXV_DIRECT)
       spHtimesV_cc => directMatVec_nonsu2_main
       if(MpiStatus.and..not.phonon_sector)spHtimesV_cc => directMatVec_MPI_nonsu2_main
    case(HXV_FACTORIZED)
       if(MpiStatus)then
          call build_nonsu2_factors_MPI(blocks,nl,nr)
          spHtimesV_cc => factorizedMatVec_MPI_nonsu2_main
       else
          call ed_buildH_factorized_nonsu2(isector,serial_blocks,nleft,nright)
          call build_block_permutation(Hsector,serial_blocks,nleft,nright,nonsu2_permutation)
          spHtimesV_cc => factorizedMatVec_nonsu2_main
       endif
    case default
       error stop "build_Hv_sector_nonsu2: invalid method"
    end select
    !
    if(profiling)then
       call profile_stop(p_build)
       call profile_sector_storage(method,coupling)
       if(associated(spHtimesV_cc))then
          product_kernel => spHtimesV_cc
          spHtimesV_cc => timed_product
       endif
    endif
  end subroutine build_Hv_sector_nonsu2

  ! Preserve the solver callback signature and include communication.
  subroutine timed_product(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call profile_start(p_hxv)
    call product_kernel(Nloc,v,Hv)
    call profile_stop(p_hxv)
  end subroutine timed_product





  subroutine delete_Hv_sector_nonsu2()
    ! Release numerical storage before closing its communicator.
    nullify(spHtimesV_cc)
    select case(method)
    case(HXV_STORED,HXV_DENSE)
       if(MpiStatus.and..not.phonon_sector)then
          if(nonsu2_comm/=MPI_COMM_NULL)call sp_delete_matrix(nonsu2_comm,spH0)
       else if(.not.MpiStatus.or.MpiMaster)then
          call sp_delete_matrix(spH0)
       endif
    case(HXV_FACTORIZED)
       if(allocated(serial_blocks))then
          deallocate(nonsu2_permutation)
          call ed_deleteH_factorized_nonsu2(serial_blocks)
       else
          if(nonsu2_comm/=MPI_COMM_NULL)call delete_nonsu2_factors_MPI()
       endif
    end select
    call close_nonsu2_MPI()
    call delete_sector(Hsector)
    Dim = 0
    DimEl = 0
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
       if(nonsu2_comm/=MPI_COMM_NULL)vecDim = mpiVecDim*DimPh
       return
    endif
    Dim  = getdim(isector)
    MpiQ = Dim
    MpiR = 0

    if(MpiStatus)then
       ! Dense vectors are scattered independently for each phonon
       ! slice. Each local length must be a multiple of DimPh.
       MpiQ = (Dim/DimPh/MpiSize)*DimPh
       MpiR = 0
       if(MpiRank==MpiSize-1)MpiR = mod(Dim/DimPh,MpiSize)*DimPh
    endif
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
    if(MpiStatus)call bcast_MPI(MpiComm,norm2)
    call build_Hv_sector_nonsu2(isector,layout=layout)
    allocate(alanc(Hsector%Nlanc),blanc(Hsector%Nlanc))
    alanc = 0d0
    blanc = 0d0
    if(norm2/=0d0)then
       if(allocated(nonsu2_permutation))then
          allocate(vvloc(size(nonsu2_permutation)))
          call fock_to_blocks(nonsu2_permutation,vvinit,vvloc)
          call sp_lanc_tridiag(spHtimesV_cc,vvloc,alanc,blanc)
       else if(MpiFock%parent/=MPI_COMM_NULL)then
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
    endif
    call delete_Hv_sector_nonsu2()
  end subroutine tridiag_Hv_sector_nonsu2


end MODULE ED_HAMILTONIAN_NONSU2
