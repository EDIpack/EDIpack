MODULE ED_HAMILTONIAN_NONSU2_FACTORIZED_HxV
  !:synopsis: Factorized NONSU2 Hamiltonian in native block order.
  USE ED_INPUT_VARS, only: Norb,ed_mode,Nph
  USE ED_AUX_FUNX, only: get_cut
  USE ED_BLOCKS, only: block,build_blocks,delete_blocks
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_NONSU2, only: build_local_operators_nonsu2,build_hybridization_operators_nonsu2
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV,delete_factorized_HxV
  USE ED_FACTORIZED_HxV, only: init_displacement,delete_displacement,apply_complex_slices
  USE MPI, only: MPI_COMM_NULL
  USE ED_BLOCKS, only: mpiDimRight,open_blocks_MPI,close_blocks_MPI
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV_MPI,delete_factorized_HxV_MPI
  implicit none
  private
  logical,parameter :: is_complex=.true.
  !
  ! Build operators for an initialized electronic sector. Return the
  ! ordered blocks and cut (nl,nr). Omit all optional arguments for
  ! serial use. For MPI supply comm, required and layout(2) together
  ! on every rank. Delete with the same blocks and optional comm.
  public :: ed_buildH_factorized_nonsu2
  public :: ed_deleteH_factorized_nonsu2
  ! On active ranks build and release only the numerical factors.
  ! The caller owns the initialized block layout and communicator.
  public :: build_nonsu2_factors_MPI,delete_nonsu2_factors_MPI
  !
  ! Serial and local MPI vectors contain Nph+1 electronic slices, phonon index last.
  ! All levels of a local column share one owner. Only electronic terms communicate.
  ! Compute Hv from v in block order, left index fastest. Nloc is
  ! the full serial size or the local size on active MPI ranks.
  ! The shared kernels check the initialized layout and vector size.
  public :: factorizedMatVec_nonsu2_main
  public :: factorizedMatVec_MPI_nonsu2_main

contains

  subroutine ed_buildH_factorized_nonsu2(isector,blocks,nl,nr,comm,required,layout)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    integer,optional,intent(out)        :: comm,layout(2)
    integer,optional,intent(in)         :: required
    !
    if((present(comm).neqv.present(required)).or.(present(comm).neqv.present(layout)))&
         error stop "ed_buildH_factorized_nonsu2: incomplete MPI arguments"
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    !
    if(present(comm))then
       call open_blocks_MPI(blocks,nl,required,comm,layout)
       if(comm/=MPI_COMM_NULL)call build_nonsu2_factors_MPI(blocks,nl,nr)
       return
    endif
    !
    call build_nonsu2_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
    if(Nph>0)call init_displacement(blocks,nl,blocks%DimRight)
  end subroutine ed_buildH_factorized_nonsu2


  subroutine build_nonsu2_operators(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_nonsu2(blocks,nl,nr)
    call build_hybridization_operators_nonsu2(blocks,nl,nr)
    !
  end subroutine build_nonsu2_operators

  subroutine build_nonsu2_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_nonsu2_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
    if(Nph>0)call init_displacement(blocks,nl,mpiDimRight)
  end subroutine build_nonsu2_factors_MPI

  subroutine delete_nonsu2_factors_MPI()
    call delete_displacement()
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_nonsu2_factors_MPI

  subroutine ed_deleteH_factorized_nonsu2(blocks,comm)
    type(block),allocatable,intent(inout) :: blocks(:)
    integer,optional,intent(inout)        :: comm
    !
    if(present(comm))then
       if(comm/=MPI_COMM_NULL)then
          call delete_nonsu2_factors_MPI()
          call close_blocks_MPI(comm)
       endif
    else
       call delete_displacement()
       call delete_factorized_HxV()
       call delete_operators()
    endif
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_nonsu2


  subroutine factorizedMatVec_nonsu2_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_complex_slices(Nloc,v,Hv,.false.)
  end subroutine factorizedMatVec_nonsu2_main

  subroutine factorizedMatVec_MPI_nonsu2_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_complex_slices(Nloc,v,Hv,.true.)
  end subroutine factorizedMatVec_MPI_nonsu2_main

END MODULE ED_HAMILTONIAN_NONSU2_FACTORIZED_HxV
