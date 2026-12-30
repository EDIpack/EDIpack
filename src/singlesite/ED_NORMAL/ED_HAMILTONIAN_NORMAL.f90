MODULE ED_HAMILTONIAN_NORMAL
  !:synopsis: Routines for Hamiltonian construction, :code:`NORMAL` case
  !Setup and build the sector Hamiltonian, returns the correct dimension of the vectors in the Arpack/Lanczos procedure in each thread and provides an interface to Tri-Diagonalize the Hamiltonian on a Krylov basis given a starting vector.
  !
  USE ED_HAMILTONIAN_NORMAL_COMMON
  USE ED_HAMILTONIAN_NORMAL_STORED_HxV
  USE ED_HAMILTONIAN_NORMAL_DIRECT_HxV
  !
  USE ED_NORMAL_SPIN_MPI
  USE ED_MPI_NORMAL
  USE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE ED_PROFILING
  implicit none
  private
  procedure(dd_sparse_HxV),pointer :: product_kernel=>null()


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



  ! Serial FACTORIZED works in block order. Each entry gives the signed
  ! one-based Fock index, valid from sector setup through deletion.
  integer,allocatable,protected,public :: normal_permutation(:)
  type(block),allocatable :: serial_blocks(:)
  integer :: method
  public :: normal_comm

contains

  !####################################################################
  !                 MAIN ROUTINES: BUILD/DELETE SECTOR
  !####################################################################
  subroutine build_Hv_sector_normal(isector,Hmat,min_local,layout)
    ! Hmat requests the dense sector matrix in Fock order. Otherwise
    ! bind the global product on active ranks. min_local defaults to
    ! one and applies only to the nonlocal electronic MPI layouts.
    ! layout returns [nl,active] for MPI blocks and zero otherwise.
    ! Serial block products expose normal_permutation to the caller.
    integer,intent(in)                 :: isector
    integer,optional,intent(in)        :: min_local
    integer,optional,intent(out)       :: layout(2)
    integer                            :: required,info(2),nleft,nright
#ifdef _CMPLX_NORMAL
    complex(8),dimension(:,:),optional :: Hmat    !Dense matrix to store the sector Hamiltonian is dim < :f:var:`lanc_dim_threshold`
#else
    real(8),dimension(:,:),optional    :: Hmat    !Dense matrix to store the sector Hamiltonian is dim < :f:var:`lanc_dim_threshold`
#endif
    !
    if(profiling)call profile_start(p_build)
    call build_sector(isector,Hsector)
    allocate(DimUps(Ns_Ud),DimDws(Ns_Ud))
    Dim    = Hsector%Dim
    DimUp  = Hsector%DimUp
    DimDw  = Hsector%DimDw
    DimUps = Hsector%DimUps
    DimDws = Hsector%DimDws
    !
    ! Dense and original Up/Dw products retain their Fock ordering.
    method = normal_HxV_method(present(Hmat))
    ! Set local bounds and reduce the solver communicator if needed.
    required = 1
    if(present(min_local))required = min_local
    call open_normal_MPI(method,required,info)
    if(present(layout))layout = info
    !
    ! Build the Hamiltonian and select the product on active ranks.
    nullify(spHtimesV_p)
    if(MpiStatus.and.normal_comm==MPI_COMM_NULL)then
       if(profiling)call profile_stop(p_build)
       return
    endif
    if(MpiStatus.and.ed_total_ud.and.(method==HXV_DIRECT.or.method==HXV_STORED))then
       call build_spin_maps()
       if(ed_hxv=="direct_halo")call build_halo_MPI()
    endif
    select case(method)
    case(HXV_DENSE)
       if(ed_total_ud)then
          call ed_buildh_normal_main(Hmat)
       else
          call ed_buildh_normal_orbs(Hmat)
       endif
    case(HXV_STORED)
       if(ed_total_ud)then
          spHtimesV_p => spMatVec_normal_main
          if(MpiStatus)spHtimesV_p => spMatVec_MPI_normal_main
          call ed_buildh_normal_main()
       else
          spHtimesV_p => spMatVec_normal_orbs
          if(MpiStatus)spHtimesV_p => spMatVec_MPI_normal_orbs
          call ed_buildh_normal_orbs()
       endif
    case(HXV_DIRECT)
#ifdef _DEBUG
       if(ed_verbose>2)write(Logfile,"(A)")"DEBUG ed_build_Hv_sector NORMAL: direct H*v product, no further debug info..."
#endif
       if(ed_total_ud)then
          spHtimesV_p => directMatVec_normal_main
          ! With one rank the full phonon vector is already in Fock order.
          if(MpiStatus.and.(Nph==0.or.MpiSize>1))spHtimesV_p => directMatVec_MPI_normal_main
       else
          spHtimesV_p => directMatVec_normal_orbs
          if(MpiStatus)spHtimesV_p => directMatVec_MPI_normal_orbs
       endif
    case(HXV_FACTORIZED)
       if(allocated(blocks))then
          call build_normal_factors_MPI(blocks,nl,nr)
          spHtimesV_p => factorizedMatVec_MPI_normal_main
       else
          call ed_buildH_factorized_normal(isector,serial_blocks,nleft,nright)
          call build_block_permutation(Hsector,serial_blocks,nleft,nright,normal_permutation)
          spHtimesV_p => factorizedMatVec_normal_main
       endif
    case default
       error stop "build_Hv_sector_normal: invalid method"
    end select
    !
    if(profiling)then
       call profile_stop(p_build)
       call profile_sector_storage(method,coupling)
       if(associated(spHtimesV_p))then
          product_kernel => spHtimesV_p
          spHtimesV_p => timed_product
       endif
    endif
  end subroutine build_Hv_sector_normal

  ! Preserve the solver callback signature and include communication.
  subroutine timed_product(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call profile_start(p_hxv)
    call product_kernel(Nloc,v,Hv)
    call profile_stop(p_hxv)
  end subroutine timed_product





  subroutine delete_Hv_sector_normal()
    ! Release numerical storage before closing its communicator.
    nullify(spHtimesV_p)
    select case(method)
    case(HXV_STORED,HXV_DENSE)
       if(.not.MpiStatus.or.normal_comm/=MPI_COMM_NULL)call delete_normal_matrices()
    case(HXV_FACTORIZED)
       if(allocated(serial_blocks))then
          deallocate(normal_permutation)
          call ed_deleteH_factorized_normal(serial_blocks)
       else
          if(normal_comm/=MPI_COMM_NULL)call delete_normal_factors_MPI()
       endif
    end select
    call delete_spin_maps()
    call close_normal_MPI()
    call delete_sector(Hsector)
    deallocate(DimUps,DimDws)
    Dim = 0
    DimUp = 0
    DimDw = 0
    iter = 0
  end subroutine delete_Hv_sector_normal


  subroutine delete_normal_matrices()
    integer :: iud
    logical :: nonloc_condition
    !
    nonloc_condition = allocated(coulomb_sundry)
    if(Norb>1)nonloc_condition = nonloc_condition.or.any(Jx_internal/=0d0).or.any(Jp_internal/=0d0)
    if(MpiStatus)then
       call sp_delete_matrix(MpiComm,spH0d)
       if(DimPh>1)call sp_delete_matrix(MpiComm,spH0e_eph)
       if(nonloc_condition.and.method==HXV_DENSE)call sp_delete_matrix(MpiComm,spH0nd)
    else
       call sp_delete_matrix(spH0d)
       if(DimPh>1)call sp_delete_matrix(spH0e_eph)
       if(nonloc_condition)call sp_delete_matrix(spH0nd)
    endif
    do iud=1,Ns_Ud
       call sp_delete_matrix(spH0ups(iud))
       call sp_delete_matrix(spH0dws(iud))
    enddo
    if(DimPh>1) then
       call sp_delete_matrix(spH0_ph)
       call sp_delete_matrix(spH0ph_eph)
    endif
    !
  end subroutine delete_normal_matrices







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
    if(MpiFock%parent/=MPI_COMM_NULL)then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_normal: wrong sector"
       vecDim = MpiFock%nlocal
       return
    endif
    if(allocated(blocks))then
       if(Hsector%index/=isector)error stop "vecDim_Hv_sector_normal: wrong sector"
       vecDim = 0
       if(normal_comm/=MPI_COMM_NULL)vecDim = mpiVecDim*DimPh
       return
    endif
    call get_DimUp(isector,DimUps) ; DimUp = product(DimUps)
    call get_DimDw(isector,DimDws) ; DimDw = product(DimDws)
    !
    if(MpiStatus)then
       !Dw split:
       mpiQdw = DimDw/MpiSize
       if(MpiRank < mod(DimDw,MpiSize) ) MpiQdw = MpiQdw+1
    else
       mpiQdw = DimDw
    endif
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
    if(MpiStatus)call bcast_MPI(MpiComm,norm2)
    call build_Hv_sector_normal(isector,layout=layout)
    allocate(alanc(Hsector%Nlanc),blanc(Hsector%Nlanc))
    alanc = 0d0
    blanc = 0d0
    if(norm2/=0d0)then
       if(allocated(normal_permutation))then
          allocate(vvloc(size(normal_permutation)))
          call fock_to_blocks(normal_permutation,vvinit,vvloc)
          call sp_lanc_tridiag(spHtimesV_p,vvloc,alanc,blanc)
       ! Convert from Fock order only on the active communicator.
       else if(MpiFock%parent/=MPI_COMM_NULL)then
          if(normal_comm/=MPI_COMM_NULL)then
             allocate(vvloc(MpiFock%nlocal))
             call scatter_vector_MPI(normal_comm,vvinit,vvloc)
             call sp_lanc_tridiag(normal_comm,spHtimesV_p,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiFock%parent,alanc)
             call bcast_MPI(MpiFock%parent,blanc)
          endif
       else if(MpiStatus.and.layout(2)>0)then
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
          ! Only owners of down columns enter the Up/Dw collectives.
          if(normal_comm/=MPI_COMM_NULL)then
             vecDim = vecDim_Hv_sector_normal(isector)
             allocate(vvloc(vecDim))
             call scatter_vector_MPI(normal_comm,vvinit,vvloc)
             call sp_lanc_tridiag(normal_comm,spHtimesV_p,vvloc,alanc,blanc)
          endif
          if(.not.mpiAllThreads)then
             call bcast_MPI(MpiComm_Global,alanc)
             call bcast_MPI(MpiComm_Global,blanc)
          endif
       else
          call sp_lanc_tridiag(spHtimesV_p,vvinit,alanc,blanc)
       endif
    endif
    call delete_Hv_sector_normal()
  end subroutine tridiag_Hv_sector_normal

end MODULE ED_HAMILTONIAN_NORMAL
