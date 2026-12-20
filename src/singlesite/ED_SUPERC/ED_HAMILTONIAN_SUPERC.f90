MODULE ED_HAMILTONIAN_SUPERC
  !:synopsis: Routines for Hamiltonian construction, :code:`SUPERC` case
  USE ED_HAMILTONIAN_SUPERC_COMMON
  USE ED_HAMILTONIAN_SUPERC_STORED_HxV
  USE ED_HAMILTONIAN_SUPERC_DIRECT_HxV
  !
  USE ED_MPI_SUPERC
  USE ED_HAMILTONIAN_SUPERC_FACTORIZED_HxV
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
  public :: build_Hv_sector_superc,delete_Hv_sector_superc
  public :: vecDim_Hv_sector_superc,tridiag_Hv_sector_superc
  ! Serial FACTORIZED works in block order. Each entry gives the signed
  ! one-based Fock index, valid from sector setup through deletion.
  integer,allocatable,protected,public :: superc_permutation(:)
  type(block),allocatable :: serial_blocks(:)
  integer :: method
  public :: superc_comm

contains

  subroutine build_Hv_sector_superc(isector,Hmat,min_local,layout)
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
    method = superc_HxV_method(present(Hmat))
    ! Set local bounds and reduce the solver communicator if needed.
    required = 1
    if(present(min_local))required = min_local
    call open_superc_MPI(method,required,info)
    if(present(layout))layout = info
    !
    ! Build the Hamiltonian and select the product on active ranks.
    nullify(spHtimesV_cc)
    if(MpiStatus.and.superc_comm==MPI_COMM_NULL)then
       if(profiling)call profile_stop(p_build)
       return
    endif
    select case(method)
    case(HXV_DENSE)
       call ed_buildh_superc_main(isector,Hmat)
    case(HXV_STORED)
       if(phonon_sector)MpiStatus = .false.
       call ed_buildh_superc_main(isector)
       spHtimesV_cc => spMatVec_superc_main
       if(MpiStatus)spHtimesV_cc => spMatVec_MPI_superc_main
       if(phonon_sector)MpiStatus = .true.
    case(HXV_DIRECT)
       spHtimesV_cc => directMatVec_superc_main
       if(MpiStatus.and..not.phonon_sector)spHtimesV_cc => directMatVec_MPI_superc_main
    case(HXV_FACTORIZED)
       if(allocated(blocks))then
          call build_superc_factors_MPI(blocks,nl,nr)
          spHtimesV_cc => factorizedMatVec_MPI_superc_main
       else
          call ed_buildH_factorized_superc(isector,serial_blocks,nleft,nright)
          call build_block_permutation(Hsector,serial_blocks,nleft,nright,superc_permutation)
          spHtimesV_cc => factorizedMatVec_superc_main
       endif
    case default
       error stop "build_Hv_sector_superc: invalid method"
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
  end subroutine build_Hv_sector_superc

  ! Preserve the solver callback signature and include communication.
  subroutine timed_product(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call profile_start(p_hxv)
    call product_kernel(Nloc,v,Hv)
    call profile_stop(p_hxv)
  end subroutine timed_product





  subroutine delete_Hv_sector_superc()
    ! Release numerical storage before closing its communicator.
    nullify(spHtimesV_cc)
    select case(method)
    case(HXV_STORED,HXV_DENSE)
       if(MpiStatus.and..not.phonon_sector)then
          if(superc_comm/=MPI_COMM_NULL)call sp_delete_matrix(superc_comm,spH0)
       else if(.not.MpiStatus.or.MpiMaster)then
          call sp_delete_matrix(spH0)
       endif
    case(HXV_FACTORIZED)
       if(allocated(serial_blocks))then
          deallocate(superc_permutation)
          call ed_deleteH_factorized_superc(serial_blocks)
       else
          if(superc_comm/=MPI_COMM_NULL)call delete_superc_factors_MPI()
       endif
    end select
    call close_superc_MPI()
    call delete_sector(Hsector)
    Dim = 0
    DimEl = 0
  end subroutine delete_Hv_sector_superc


  function vecDim_Hv_sector_superc(isector) result(vecDim)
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
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_superc: wrong sector"
       vecDim = MpiFock%nlocal
       return
    endif
    if(allocated(blocks))then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_superc: wrong sector"
       vecDim = 0
       if(superc_comm/=MPI_COMM_NULL)vecDim = mpiVecDim*DimPh
       return
    endif
    ! Dense eigenvectors are scattered in DimPh equal sections.
    Dim  = getdim(isector)/DimPh
    MpiQ = Dim
    MpiR = 0
    !
    if(MpiStatus)then
       MpiQ = Dim/MpiSize
       MpiR = 0
       if(MpiRank==(MpiSize-1))MpiR=mod(Dim,MpiSize)
    end if
    !
    vecDim = (MpiQ + MpiR)*DimPh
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
    if(MpiStatus)call bcast_MPI(MpiComm,norm2)
    call build_Hv_sector_superc(isector)
    allocate(alanc(Hsector%Nlanc),blanc(Hsector%Nlanc))
    alanc=0d0 ; blanc=0d0
    !
    !
    if(norm2/=0d0)then
       if(allocated(superc_permutation))then
          allocate(vvloc(size(superc_permutation)))
          call fock_to_blocks(superc_permutation,vvinit,vvloc)
          call sp_lanc_tridiag(spHtimesV_cc,vvloc,alanc,blanc)
       else if(MpiFock%parent/=MPI_COMM_NULL)then
          if(superc_comm/=MPI_COMM_NULL)then
             allocate(vvloc(MpiFock%nlocal))
             call scatter_vector_MPI(superc_comm,vvinit,vvloc)
             call sp_lanc_tridiag(superc_comm,spHtimesV_cc,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiFock%parent,alanc)
             call bcast_MPI(MpiFock%parent,blanc)
          endif
       else if(phonon_sector)then
          if(MpiMaster)call sp_lanc_tridiag(spHtimesV_cc,vvinit,alanc,blanc)
          call bcast_MPI(MpiComm,alanc)
          call bcast_MPI(MpiComm,blanc)
       else if(MpiStatus)then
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
    endif
    call delete_Hv_sector_superc()
  end subroutine tridiag_Hv_sector_superc


end MODULE ED_HAMILTONIAN_SUPERC
