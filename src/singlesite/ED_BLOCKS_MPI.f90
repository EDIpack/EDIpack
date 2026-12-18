MODULE ED_BLOCKS_MPI
#ifdef _MPI
  USE MPI
  USE ED_BLOCKS, only: block,fock_to_blocks,blocks_to_fock
  implicit none
  private
  !
  ! Shared, non-reentrant transpose scratch, released with the layout.
  integer,allocatable    :: send_counts(:),send_offset(:),recv_counts(:),recv_offset(:)
  real(8),allocatable    :: send_d(:),recv_d(:)
  complex(8),allocatable :: send_c(:),recv_c(:)
  ! Reserve at least n local coefficients per MPI buffer for the
  ! selected arithmetic. Standalone transposes also grow on demand.
  public :: reserve_transpose_MPI
  !
  ! init_blocks_MPI(blocks,comm) collectively replaces the layout for
  ! identical, ordered blocks on a borrowed sector communicator.
  ! mpiDimRight and mpiDimLeft count local columns of V and transpose(V).
  ! mpiDim and mpiDimT count local coefficients in those two layouts.
  ! mpiOffset counts preceding local coefficients in V, mpiVecDim is
  ! their total. No sector maps are copied. Invalid layouts stop.
  ! Call delete_blocks_MPI collectively before releasing comm or MPI.
  ! Check global dimensions against the active layout on this rank.
  public :: check_block_MPI
  public :: init_blocks_MPI,delete_blocks_MPI
  integer,protected,public             :: mpiVecDim=0
  integer,protected,public,allocatable :: mpiDimLeft(:),mpiDimRight(:)
  integer,protected,public,allocatable :: mpiDim(:),mpiDimT(:),mpiOffset(:)
  integer,protected,public,allocatable :: mpiNactive(:),mpiBlockComm(:)
  integer                              :: parent=MPI_COMM_NULL,nproc=0,rank_id
  integer,allocatable                  :: left(:),right(:),offset(:)
  !
  ! Collective simple transpose of real or complex a(nrow,qcol) into
  ! b(ncol,qrow). Local column counts use the parent distribution.
  ! Pass mpiBlockComm(q) or, for mixed blocks, the larger active group.
  ! Null ranks own neither input nor output. Invalid extents stop.
  public :: vector_transpose_MPI
  interface vector_transpose_MPI
     module procedure transpose_d,transpose_c
  end interface
  !
  ! Collective scatter(global,local) and gather(local,global) on parent.
  ! Global is in serial block order on rank zero and empty elsewhere.
  ! Local has mpiVecDim entries, possibly zero. Wrong sizes stop.
  ! No Fock permutation or fermionic sign is applied here.
  public :: scatter_blocks_MPI,gather_blocks_MPI
  interface scatter_blocks_MPI
     module procedure scatter_d,scatter_c
  end interface
  interface gather_blocks_MPI
     module procedure gather_d,gather_c
  end interface
  ! Local planning on replicated blocks. Return the largest prefix of
  ! up to np ranks with at least required coefficients each, or zero.
  ! dmin,dmax are extrema at that size, both zero for no feasible group.
  public :: plan_blocks_MPI
  ! Root only, after gathering native rank chunks with gather_vector_MPI.
  ! Recover one complex Fock vector in place from saved [Nleft,active].
  ! Independent of the current sector communicator and input cut.
  public :: restore_block_state
  ! Collective signed conversions on the active sector communicator.
  ! Root owns perm and the full Fock vector. Others pass empty arrays.
  ! Local vectors have mpiVecDim entries. Invalid sizes stop.
  public :: scatter_fock_MPI,gather_fock_MPI
  interface scatter_fock_MPI
     module procedure scatter_fock_d,scatter_fock_c
  end interface
  interface gather_fock_MPI
     module procedure gather_fock_d,gather_fock_c
  end interface
contains
  subroutine plan_blocks_MPI(blocks,np,required,active,dmin,dmax)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: np,required
    integer,intent(out)    :: active,dmin,dmax
    integer                :: low,high,mid
    integer(8)             :: total
    !
    if(np<1.or.required<1.or.size(blocks)==0)error stop "plan_blocks_MPI: invalid input"
    if(any(blocks%DimLeft<1.or.blocks%DimRight<1))error stop "plan_blocks_MPI: dimensions"
    total = sum(int(blocks%DimLeft,8)*blocks%DimRight)
    if(total>huge(np))error stop "plan_blocks_MPI: sector too large"
    !
    ! The last rank gets no remainder columns, the first gets all extras.
    low = 0
    high = min(np,int(total)/required)
    do while(low<high)
       mid = low+(high-low)/2+1
       if(sum(blocks%DimLeft*(blocks%DimRight/mid))>=required)then
          low = mid
       else
          high = mid-1
       endif
    enddo
    active = low
    dmin = 0
    dmax = 0
    if(active==0)return
    dmin = sum(blocks%DimLeft*(blocks%DimRight/active))
    dmax = sum(blocks%DimLeft*(1+(blocks%DimRight-1)/active))
  end subroutine plan_blocks_MPI

  subroutine restore_block_state(isector,layout,v)
    USE ED_BLOCKS, only: build_blocks,build_block_permutation,delete_blocks
    USE ED_VARS_GLOBAL, only: sector,Ns
    USE ED_SECTOR, only: build_sector,delete_sector
    integer,intent(in)       :: isector,layout(2)
    complex(8),intent(inout) :: v(:)
    type(block),allocatable  :: blocks(:)
    type(sector)             :: basis
    integer,allocatable      :: perm(:)
    complex(8),allocatable   :: packed(:)
    integer                  :: nl,np,p,q,l,r,n,first,pos
    !
    nl = layout(1)
    np = layout(2)
    if(np<1)error stop "restore_block_state: invalid active group"
    call build_sector(isector,basis)
    if(size(v)/=basis%DimEl)error stop "restore_block_state: vector size"
    call build_blocks(isector,nl,Ns-nl,blocks)
    call build_block_permutation(basis,blocks,nl,Ns-nl,perm)
    call delete_sector(basis)
    !
    ! Undo rank concatenation before applying the signed permutation.
    allocate(packed(size(v)))
    pos = 0
    do p=0,np-1
       do q=1,size(blocks)
          l = blocks(q)%DimLeft
          r = blocks(q)%DimRight
          n = l*(r/np+merge(1,0,p<mod(r,np)))
          first = blocks(q)%Offset+l*(p*(r/np)+min(p,mod(r,np)))+1
          packed(first:first+n-1) = v(pos+1:pos+n)
          pos = pos+n
       enddo
    enddo
    call blocks_to_fock(perm,packed,v)
    call delete_blocks(blocks)
  end subroutine restore_block_state

  integer function extent(n,p)
    integer,intent(in) :: n,p
    extent = n/nproc+merge(1,0,p<mod(n,nproc))
  end function extent

  subroutine init_blocks_MPI(blocks,comm)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: comm
    integer                :: q,n,color,ierr
    integer(8)             :: total
    !
    n = size(blocks)
    if(comm==MPI_COMM_NULL.or.n==0)error stop "init_blocks_MPI: invalid comm or blocks"
    total = 0
    do q=1,n
       associate(b=>blocks(q))
         if(min(b%DimLeft,b%DimRight)<1.or.b%Offset/=total)&
              error stop "init_blocks_MPI: invalid block dimensions or offset"
         total = total+int(b%DimLeft,8)*b%DimRight
         if(total>huge(mpiVecDim))error stop "init_blocks_MPI: sector too large"
       end associate
    enddo
    !
    call delete_blocks_MPI()
    parent = comm
    call MPI_Comm_size(parent,nproc,ierr)
    if(ierr/=MPI_SUCCESS)error stop "init_blocks_MPI: MPI_Comm_size"
    call MPI_Comm_rank(parent,rank_id,ierr)
    if(ierr/=MPI_SUCCESS)error stop "init_blocks_MPI: MPI_Comm_rank"
    !
    allocate(send_counts(0:nproc-1),send_offset(0:nproc-1))
    allocate(recv_counts(0:nproc-1),recv_offset(0:nproc-1))
    allocate(mpiDimLeft(n),mpiDimRight(n),mpiDim(n),mpiDimT(n),mpiOffset(n))
    allocate(mpiNactive(n),mpiBlockComm(n))
    left = blocks%DimLeft
    right = blocks%DimRight
    offset = blocks%Offset
    do q=1,n
       mpiDimLeft(q)  = extent(left(q),rank_id)
       mpiDimRight(q) = extent(right(q),rank_id)
       mpiDim(q)      = left(q)*mpiDimRight(q)
       mpiDimT(q)     = right(q)*mpiDimLeft(q)
       mpiOffset(q)   = mpiVecDim
       mpiVecDim      = mpiVecDim+mpiDim(q)
       !
       ! Include ranks receiving data only after the transpose.
       mpiNactive(q) = min(nproc,max(left(q),right(q)))
       mpiBlockComm(q) = parent
       if(mpiNactive(q)==nproc)cycle
       color = merge(0,MPI_UNDEFINED,rank_id<mpiNactive(q))
       call MPI_Comm_split(parent,color,rank_id,mpiBlockComm(q),ierr)
       if(ierr/=MPI_SUCCESS)error stop "init_blocks_MPI: MPI_Comm_split"
    enddo
  end subroutine init_blocks_MPI

  subroutine delete_blocks_MPI()
    integer :: q,ierr
    !
    if(parent==MPI_COMM_NULL)return
    do q=1,size(mpiBlockComm)
       if(mpiNactive(q)==nproc.or.mpiBlockComm(q)==MPI_COMM_NULL)cycle
       call MPI_Comm_free(mpiBlockComm(q),ierr)
       if(ierr/=MPI_SUCCESS)error stop "delete_blocks_MPI: MPI_Comm_free"
    enddo
    deallocate(send_counts,send_offset,recv_counts,recv_offset)
    if(allocated(send_d))deallocate(send_d,recv_d)
    if(allocated(send_c))deallocate(send_c,recv_c)
    deallocate(left,right,offset,mpiNactive,mpiBlockComm)
    deallocate(mpiDimLeft,mpiDimRight,mpiDim,mpiDimT,mpiOffset)
    mpiVecDim = 0
    parent = MPI_COMM_NULL
  end subroutine delete_blocks_MPI

  subroutine reserve_transpose_MPI(n,is_complex)
    integer,intent(in) :: n
    logical,intent(in) :: is_complex
    !
    if(parent==MPI_COMM_NULL.or.n<0)error stop "reserve_transpose_MPI: invalid layout or size"
    if(is_complex)then
       if(allocated(send_c))then
          if(size(send_c)>=n)return
          deallocate(send_c,recv_c)
       endif
       allocate(send_c(max(1,n)),recv_c(max(1,n)))
    else
       if(allocated(send_d))then
          if(size(send_d)>=n)return
          deallocate(send_d,recv_d)
       endif
       allocate(send_d(max(1,n)),recv_d(max(1,n)))
    endif
  end subroutine reserve_transpose_MPI

  subroutine check_block_MPI(q,dl,dr)
    integer,intent(in) :: q,dl,dr
    !
    if(.not.allocated(left))error stop "check_block_MPI: missing layout"
    if(q<1.or.q>size(left))error stop "check_block_MPI: invalid block"
    if(dl/=left(q).or.dr/=right(q))error stop "check_block_MPI: inconsistent dimensions"
  end subroutine check_block_MPI

  subroutine check_vectors(ng,nl)
    integer,intent(in) :: ng,nl
    !
    if(parent==MPI_COMM_NULL)error stop "check_vectors: missing MPI layout"
    if(nl/=mpiVecDim)error stop "check_vectors: wrong local size"
    if(ng/=merge(sum(left*right),0,rank_id==0))error stop "check_vectors: wrong global size"
  end subroutine check_vectors

  subroutine partition(q,counts,displs)
    integer,intent(in)  :: q
    integer,intent(out) :: counts(0:),displs(0:)
    integer             :: p
    !
    do p=0,nproc-1
       counts(p) = left(q)*extent(right(q),p)
       displs(p) = offset(q)+left(q)*(p*(right(q)/nproc)+min(p,mod(right(q),nproc)))
    enddo
  end subroutine partition

#define SCALAR real(8)
#define DATATYPE MPI_DOUBLE_PRECISION
#define sendbuf send_d
#define recvbuf recv_d
#define IS_COMPLEX .false.
#define TRANSPOSE_PROC transpose_d
#define SCATTER_FOCK scatter_fock_d
#define GATHER_FOCK gather_fock_d
#define SCATTER_PROC scatter_d
#define GATHER_PROC gather_d
#include "blocks_mpi_impl.f90"
#undef SCALAR
#undef DATATYPE
#undef sendbuf
#undef recvbuf
#undef IS_COMPLEX
#undef TRANSPOSE_PROC
#undef SCATTER_FOCK
#undef GATHER_FOCK
#undef SCATTER_PROC
#undef GATHER_PROC
#define SCALAR complex(8)
#define DATATYPE MPI_DOUBLE_COMPLEX
#define sendbuf send_c
#define recvbuf recv_c
#define IS_COMPLEX .true.
#define TRANSPOSE_PROC transpose_c
#define SCATTER_FOCK scatter_fock_c
#define GATHER_FOCK gather_fock_c
#define SCATTER_PROC scatter_c
#define GATHER_PROC gather_c
#include "blocks_mpi_impl.f90"
#endif
END MODULE ED_BLOCKS_MPI
