MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
  !:synopsis: Factorized NORMAL Hamiltonian in native block order.
  USE ED_INPUT_VARS
  USE ED_AUX_FUNX
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE ED_OPERATORS_NORMAL
  USE ED_SPARSE_MATRIX
  USE ED_FACTORIZED_HxV
  implicit none
  private
  !
#ifdef _CMPLX_NORMAL
  logical,parameter :: is_complex=.true.
#else
  logical,parameter :: is_complex=.false.
#endif
  !
  ! Replicated left factors, exposed for storage profiling.
  type(sparse_matrix_csr),allocatable,protected,public :: coupling(:)
  !
  ! For sector isector return the serial blocks and cut (nl,nr).
  ! Release the factors and the same blocks before changing sector.
  public :: ed_buildH_factorized_normal,ed_deleteH_factorized_normal
  !
  ! Active ranks build and release factors for the supplied cut.
  ! ED_MPI_NORMAL owns the distributed layout and communicator.
  public :: build_normal_factors_MPI,delete_normal_factors_MPI
  !
  ! Return Hv for Nph+1 consecutive electronic slices, left index
  ! fastest. Nloc is the full serial or active rank local length.
  ! Only electronic terms communicate. Invalid lengths stop.
  public :: factorizedMatVec_normal_main
  public :: factorizedMatVec_MPI_normal_main

contains

  subroutine ed_buildH_factorized_normal(isector,blocks,nl,nr)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    !
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
  end subroutine ed_buildH_factorized_normal


  subroutine build_normal_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
  end subroutine build_normal_factors_MPI


  subroutine build_normal_operators(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_normal(blocks,nl,nr)
    call build_hybridization_operators_normal(blocks,nl,nr)
#ifndef _CMPLX_NORMAL
    call real_operators_normal()
#endif
    !
    if(Nph>0)call build_displacement_normal(blocks,coupling)
  end subroutine build_normal_operators


  subroutine ed_deleteH_factorized_normal(blocks)
    type(block),allocatable,intent(inout) :: blocks(:)
    !
    call delete_displacement(coupling)
    call delete_factorized_HxV()
    call delete_operators()
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_normal


  subroutine delete_normal_factors_MPI()
    call delete_displacement(coupling)
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_normal_factors_MPI


  subroutine factorizedMatVec_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_slices(v,Hv,coupling,.false.)
  end subroutine factorizedMatVec_normal_main

  subroutine factorizedMatVec_MPI_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_slices(v,Hv,coupling,.true.)
  end subroutine factorizedMatVec_MPI_normal_main

END MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
