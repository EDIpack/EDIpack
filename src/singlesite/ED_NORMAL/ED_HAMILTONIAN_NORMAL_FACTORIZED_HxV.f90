MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
  !:synopsis: Factorized NORMAL Hamiltonian in native block order.
  USE ED_INPUT_VARS, only: Norb,ed_mode
  USE ED_AUX_FUNX, only: get_cut
  USE ED_BLOCKS, only: block,build_blocks,delete_blocks
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_NORMAL, only: build_local_operators_normal,build_hybridization_operators_normal,real_operators_normal
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV,delete_factorized_HxV,apply_factorized_HxV
#ifdef _MPI
  USE MPI, only: MPI_COMM_NULL
  USE ED_BLOCKS, only: open_blocks_MPI,close_blocks_MPI
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV_MPI,delete_factorized_HxV_MPI,apply_factorized_HxV_MPI
#endif
  implicit none
  private
#ifdef _CMPLX_NORMAL
  logical,parameter :: is_complex=.true.
#else
  logical,parameter :: is_complex=.false.
#endif
  !
  ! Build operators for an initialized electronic sector. Return the
  ! ordered blocks and cut (nl,nr). Omit all optional arguments for
  ! serial use. For MPI supply comm, required and layout(2) together
  ! on every rank. Delete with the same blocks and optional comm.
  public :: ed_buildH_factorized_normal
  public :: ed_deleteH_factorized_normal
#ifdef _MPI
  ! On active ranks build and release only the numerical factors.
  ! The caller owns the initialized block layout and communicator.
  public :: build_normal_factors_MPI,delete_normal_factors_MPI
#endif
  !
  ! Compute Hv from v in block order, left index fastest. Nloc is
  ! the full serial size or the local size on active MPI ranks.
  ! The shared kernels check the initialized layout and vector size.
  public :: factorizedMatVec_normal_main
#ifdef _MPI
  public :: factorizedMatVec_MPI_normal_main
#endif

contains

  subroutine ed_buildH_factorized_normal(isector,blocks,nl,nr,comm,required,layout)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    integer,optional,intent(out)        :: comm,layout(2)
    integer,optional,intent(in)         :: required
    !
    if((present(comm).neqv.present(required)).or.(present(comm).neqv.present(layout)))&
         error stop "ed_buildH_factorized_normal: incomplete MPI arguments"
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    !
    if(present(comm))then
#ifdef _MPI
       call open_blocks_MPI(blocks,nl,required,comm,layout)
       if(comm/=MPI_COMM_NULL)call build_normal_factors_MPI(blocks,nl,nr)
       return
#else
       error stop "ed_buildH_factorized_normal: MPI disabled"
#endif
    endif
    !
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
  end subroutine ed_buildH_factorized_normal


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
  end subroutine build_normal_operators

#ifdef _MPI
  subroutine build_normal_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
  end subroutine build_normal_factors_MPI

  subroutine delete_normal_factors_MPI()
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_normal_factors_MPI
#endif

  subroutine ed_deleteH_factorized_normal(blocks,comm)
    type(block),allocatable,intent(inout) :: blocks(:)
    integer,optional,intent(inout)        :: comm
    !
    if(present(comm))then
#ifdef _MPI
       if(comm/=MPI_COMM_NULL)then
          call delete_normal_factors_MPI()
          call close_blocks_MPI(comm)
       endif
#else
       error stop "ed_deleteH_factorized_normal: MPI disabled"
#endif
    else
       call delete_factorized_HxV()
       call delete_operators()
    endif
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_normal


  subroutine factorizedMatVec_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_factorized_HxV(v,Hv)
  end subroutine factorizedMatVec_normal_main

#ifdef _MPI
  subroutine factorizedMatVec_MPI_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_factorized_HxV_MPI(v,Hv)
  end subroutine factorizedMatVec_MPI_normal_main
#endif

END MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
