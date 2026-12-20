MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
  !:synopsis: Factorized NORMAL Hamiltonian in native block order.
  USE ED_INPUT_VARS, only: Norb,ed_mode,Nph,w0_ph,A_ph
  USE ED_AUX_FUNX, only: get_cut
  USE ED_BLOCKS, only: block,build_blocks,delete_blocks
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_NORMAL, only: build_local_operators_normal,build_hybridization_operators_normal,real_operators_normal
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV,delete_factorized_HxV,apply_factorized_HxV
  USE MPI, only: MPI_COMM_NULL
  USE ED_BLOCKS, only: mpiDimRight,open_blocks_MPI,close_blocks_MPI
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV_MPI,delete_factorized_HxV_MPI,apply_factorized_HxV_MPI
  USE ED_OPERATORS_NORMAL, only: build_displacement_normal
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_delete_matrix
  implicit none
  private
#ifdef _CMPLX_NORMAL
  logical,parameter :: is_complex=.true.
#else
  logical,parameter :: is_complex=.false.
#endif
  !
  type(sparse_matrix_csr),allocatable,protected,public :: coupling(:)
  integer,allocatable                 :: columns(:)
  !
  ! Build operators for an initialized electronic sector. Return the
  ! ordered blocks and cut (nl,nr). Omit all optional arguments for
  ! serial use. For MPI supply comm, required and layout(2) together
  ! on every rank. Delete with the same blocks and optional comm.
  public :: ed_buildH_factorized_normal
  public :: ed_deleteH_factorized_normal
  ! On active ranks build and release only the numerical factors.
  ! The caller owns the initialized block layout and communicator.
  public :: build_normal_factors_MPI,delete_normal_factors_MPI
  !
  ! Compute Hv from v in block order, left index fastest. Nloc is
  ! the full serial size or the local size on active MPI ranks.
  ! Serial vectors contain Nph+1 consecutive electronic slices.
  ! MPI uses the same ordering with mpiVecDim entries per slice.
  ! All oscillator levels of a local column stay together. Invalid
  ! lengths stop. Only the electronic product communicates.
  public :: factorizedMatVec_normal_main
  public :: factorizedMatVec_MPI_normal_main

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
       call open_blocks_MPI(blocks,nl,required,comm,layout)
       if(comm/=MPI_COMM_NULL)call build_normal_factors_MPI(blocks,nl,nr)
       return
    endif
    !
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
    if(Nph>0)then
       call build_displacement_normal(blocks,coupling)
       columns = blocks%DimRight
    endif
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

  subroutine build_normal_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
    if(Nph>0)then
       call build_displacement_normal(blocks,coupling)
       columns = mpiDimRight
    endif
  end subroutine build_normal_factors_MPI

  subroutine delete_displacement()
    integer :: q
    !
    if(allocated(coupling))then
       do q=1,size(coupling)
          call sp_delete_matrix(coupling(q))
       enddo
       deallocate(coupling,columns)
    endif
  end subroutine delete_displacement

  subroutine delete_normal_factors_MPI()
    call delete_displacement()
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_normal_factors_MPI

  subroutine ed_deleteH_factorized_normal(blocks,comm)
    type(block),allocatable,intent(inout) :: blocks(:)
    integer,optional,intent(inout)        :: comm
    !
    if(present(comm))then
       if(comm/=MPI_COMM_NULL)then
          call delete_normal_factors_MPI()
          call close_blocks_MPI(comm)
       endif
    else
       call delete_displacement()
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
    call apply_normal_slices(Nloc,v,Hv,.false.)
  end subroutine factorizedMatVec_normal_main

  subroutine apply_normal_slices(Nloc,v,Hv,distributed)
    integer,intent(in) :: Nloc
    logical,intent(in) :: distributed
#ifdef _CMPLX_NORMAL
    complex(8),intent(in)  :: v(Nloc)
    complex(8),intent(out) :: Hv(Nloc)
#else
    real(8),intent(in)     :: v(Nloc)
    real(8),intent(out)    :: Hv(Nloc)
#endif
    integer :: n,m,lo,hi,q,r,i,j,p,base
    real(8) :: weight
#ifdef _CMPLX_NORMAL
    complex(8) :: val
#else
    real(8) :: val
#endif
    !
    if(mod(Nloc,Nph+1)/=0)error stop "apply_normal_slices: invalid Nloc"
    m = Nloc/(Nph+1)
    !
    ! Each electronic application overwrites its output slice.
    do n=0,Nph
       lo = n*m+1
       hi = lo+m-1
       if(distributed)then
          call apply_factorized_HxV_MPI(v(lo:hi),Hv(lo:hi))
       else
          call apply_factorized_HxV(v(lo:hi),Hv(lo:hi))
       endif
       if(Nph==0)return
       Hv(lo:hi) = Hv(lo:hi)+w0_ph*n*v(lo:hi)
    enddo
    !
    ! Accumulate both directions of each oscillator transition.
    do n=1,Nph
       weight = sqrt(dble(n))
       base = (n-1)*m
       do q=1,size(coupling)
          associate(G=>coupling(q))
            do r=1,columns(q)
               do i=1,G%Nrow
                  Hv(base+i) = Hv(base+i)+weight*A_ph*v(base+m+i)
                  Hv(base+m+i) = Hv(base+m+i)+weight*A_ph*v(base+i)
                  do p=1,G%row(i)%size
                     j = G%row(i)%cols(p)
#ifdef _CMPLX_NORMAL
                     val = weight*G%row(i)%cvals(p)
#else
                     val = weight*real(G%row(i)%cvals(p),8)
#endif
                     Hv(base+i) = Hv(base+i)+val*v(base+m+j)
                     Hv(base+m+i) = Hv(base+m+i)+val*v(base+j)
                  enddo
               enddo
               base = base+G%Nrow
            enddo
          end associate
       enddo
    enddo
  end subroutine apply_normal_slices

  subroutine factorizedMatVec_MPI_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_normal_slices(Nloc,v,Hv,.true.)
  end subroutine factorizedMatVec_MPI_normal_main

END MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
