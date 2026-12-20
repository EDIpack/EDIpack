MODULE ED_HAMILTONIAN_SUPERC_FACTORIZED_HxV
  !:synopsis: Factorized SUPERC Hamiltonian in native block order.
  USE ED_INPUT_VARS, only: Norb,ed_mode,Nph,w0_ph,A_ph
  USE ED_AUX_FUNX, only: get_cut
  USE ED_BLOCKS, only: block,build_blocks,delete_blocks
  USE ED_OPERATORS, only: init_operators,delete_operators
  USE ED_OPERATORS_SUPERC, only: build_local_operators_superc,build_hybridization_operators_superc
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV,delete_factorized_HxV,apply_factorized_HxV
  USE MPI, only: MPI_COMM_NULL
  USE ED_BLOCKS, only: mpiDimRight,open_blocks_MPI,close_blocks_MPI
  USE ED_FACTORIZED_HxV, only: init_factorized_HxV_MPI,delete_factorized_HxV_MPI,apply_factorized_HxV_MPI
  USE ED_OPERATORS_SUPERC, only: build_displacement_superc
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_delete_matrix
  implicit none
  private
  type(sparse_matrix_csr),allocatable :: coupling(:)
  integer,allocatable                 :: columns(:)
  logical,parameter :: is_complex=.true.
  !
  ! Build operators for an initialized electronic sector. Return the
  ! ordered blocks and cut (nl,nr). Omit all optional arguments for
  ! serial use. For MPI supply comm, required and layout(2) together
  ! on every rank. Delete with the same blocks and optional comm.
  public :: ed_buildH_factorized_superc
  public :: ed_deleteH_factorized_superc
  ! On active ranks build and release only the numerical factors.
  ! The caller owns the initialized block layout and communicator.
  public :: build_superc_factors_MPI,delete_superc_factors_MPI
  !
  ! Compute Hv from v in block order, left index fastest. Nloc is
  ! the full serial size or the local size on active MPI ranks.
  ! Serial and local MPI vectors contain Nph+1 consecutive electronic slices.
  ! All oscillator levels of a local column share one owner.
  ! Only the electronic product communicates. Invalid lengths stop.
  public :: factorizedMatVec_superc_main
  public :: factorizedMatVec_MPI_superc_main

contains

  subroutine ed_buildH_factorized_superc(isector,blocks,nl,nr,comm,required,layout)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    integer,optional,intent(out)        :: comm,layout(2)
    integer,optional,intent(in)         :: required
    !
    if((present(comm).neqv.present(required)).or.(present(comm).neqv.present(layout)))&
         error stop "ed_buildH_factorized_superc: incomplete MPI arguments"
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    !
    if(present(comm))then
       call open_blocks_MPI(blocks,nl,required,comm,layout)
       if(comm/=MPI_COMM_NULL)call build_superc_factors_MPI(blocks,nl,nr)
       return
    endif
    !
    call build_superc_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
    if(Nph>0)then
       call build_displacement_superc(blocks,nl,coupling)
       columns = blocks%DimRight
    endif
  end subroutine ed_buildH_factorized_superc


  subroutine build_superc_operators(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_superc(blocks,nl,nr)
    call build_hybridization_operators_superc(blocks,nl,nr)
    !
  end subroutine build_superc_operators

  subroutine build_superc_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_superc_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
    if(Nph>0)then
       call build_displacement_superc(blocks,nl,coupling)
       columns = mpiDimRight
    endif
  end subroutine build_superc_factors_MPI

  subroutine delete_displacement()
    integer :: q
    !
    if(.not.allocated(coupling))return
    do q=1,size(coupling)
       call sp_delete_matrix(coupling(q))
    enddo
    deallocate(coupling,columns)
  end subroutine delete_displacement

  subroutine delete_superc_factors_MPI()
    call delete_displacement()
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_superc_factors_MPI

  subroutine ed_deleteH_factorized_superc(blocks,comm)
    type(block),allocatable,intent(inout) :: blocks(:)
    integer,optional,intent(inout)        :: comm
    !
    if(present(comm))then
       if(comm/=MPI_COMM_NULL)then
          call delete_superc_factors_MPI()
          call close_blocks_MPI(comm)
       endif
    else
       call delete_displacement()
       call delete_factorized_HxV()
       call delete_operators()
    endif
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_superc


  subroutine factorizedMatVec_superc_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_superc_slices(Nloc,v,Hv,.false.)
  end subroutine factorizedMatVec_superc_main

  subroutine apply_superc_slices(Nloc,v,Hv,distributed)
    integer,intent(in)     :: Nloc
    logical,intent(in)     :: distributed
    complex(8),intent(in)  :: v(Nloc)
    complex(8),intent(out) :: Hv(Nloc)
    integer    :: n,m,lo,hi,q,r,i,j,p,base
    real(8)    :: weight
    complex(8) :: val
    !
    if(mod(Nloc,Nph+1)/=0)error stop "apply_superc_slices: invalid Nloc"
    m = Nloc/(Nph+1)
    !
    ! Complete all electronic slices before coupling neighbours.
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
    ! The same Hermitian G acts on both oscillator transitions.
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
                     val = weight*G%row(i)%cvals(p)
                     Hv(base+i) = Hv(base+i)+val*v(base+m+j)
                     Hv(base+m+i) = Hv(base+m+i)+val*v(base+j)
                  enddo
               enddo
               base = base+G%Nrow
            enddo
          end associate
       enddo
    enddo
  end subroutine apply_superc_slices

  subroutine factorizedMatVec_MPI_superc_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_superc_slices(Nloc,v,Hv,.true.)
  end subroutine factorizedMatVec_MPI_superc_main

END MODULE ED_HAMILTONIAN_SUPERC_FACTORIZED_HxV
