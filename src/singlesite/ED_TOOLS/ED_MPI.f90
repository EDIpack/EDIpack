MODULE ED_MPI
  !:synopsis: Distributed transposes and section-wise vector transfers.
  USE ED_PROFILING
  USE MPI
  USE SF_MPI, only: get_size_MPI,get_rank_MPI
  implicit none
  private
  !
  !
  ! One contiguous electronic Fock range per active rank. The parent
  ! communicator is borrowed. Only an active prefix participates.
  type,public :: fock_distribution
     integer             :: parent=MPI_COMM_NULL,comm=MPI_COMM_NULL
     integer             :: nlocal=0,shift=0
     integer,allocatable :: counts(:),displs(:)
     real(8),allocatable :: dvec(:)
     complex(8),allocatable :: cvec(:)
  end type fock_distribution
  !
  ! Collectively split ncol columns of width coefficients, retaining
  ! at least required entries per active rank. Invalid sizes stop.
  ! Close collectively before changing the sector or freeing parent.
  public :: open_fock_MPI,close_fock_MPI
  ! Replicate the local vector in Fock order on active ranks only.
  ! Reuse the partition and the selected dvec/cvec on every product.
  public :: collect_fock_MPI
  interface collect_fock_MPI
     module procedure collect_fock_d,collect_fock_c
  end interface
  !
  ! Shared, non-reentrant transpose scratch, released with the layout.
  integer,allocatable    :: send_counts(:)
  integer,allocatable    :: send_offset(:)
  integer,allocatable    :: recv_counts(:)
  integer,allocatable    :: recv_offset(:)
  real(8),allocatable    :: send_d(:)
  real(8),allocatable    :: recv_d(:)
  complex(8),allocatable :: send_c(:)
  complex(8),allocatable :: recv_c(:)
  !
  ! Reserve at least n local coefficients per MPI buffer for the
  ! selected arithmetic. Standalone transposes also grow on demand.
  public :: reserve_transpose_MPI
  !
  ! Release the local scratch buffers. No communication is needed.
  public :: delete_transpose_MPI
  !
  ! Return the local length of n entries on zero-based rank p of np.
  ! The first mod(n,np) ranks receive one additional entry.
  public :: local_extent_MPI
  !
  ! Transpose a(nrow,qcol) to b(ncol,qrow) without conjugation.
  ! Flat arrays use the same Fortran order. Local column counts
  ! follow local_extent_MPI on parent (default comm). A subgroup
  ! must retain the parent rank order and all nonempty ranks.
  ! MPI_COMM_NULL is valid only for empty input and output.
  ! Invalid dimensions, distribution or communicator order stop.
  public :: vector_transpose_MPI
  interface vector_transpose_MPI
     module procedure transpose_d,transpose_c,flat_d,flat_c
  end interface
  !
  ! Distribute real or complex vectors in nsections equal slices
  ! (default one). Local lengths may differ between ranks and may
  ! vanish. Each global slice concatenates local slices in rank
  ! order. Root zero owns the global vector for scatter and gather.
  ! Allgather writes it everywhere. Nonowners may pass empty vectors.
  ! Basis scatter reads the first size(vloc,2) columns of v.
  ! Nonowners may pass v(0,size(vloc,2)).
  ! All ranks agree on section and column counts. Invalid sizes
  ! stop. Null or excluded communicators leave outputs unchanged.
  public :: scatter_sections_MPI
  interface scatter_sections_MPI
     module procedure scatter_vector_d,scatter_vector_c
  end interface
  public :: gather_sections_MPI
  interface gather_sections_MPI
     module procedure gather_vector_d,gather_vector_c
  end interface
  public :: allgather_sections_MPI
  interface allgather_sections_MPI
     module procedure allgather_vector_d,allgather_vector_c
  end interface
  public :: scatter_basis_sections_MPI
  interface scatter_basis_sections_MPI
     module procedure scatter_basis_d,scatter_basis_c
  end interface




contains





  subroutine open_fock_MPI(plan,parent,ncol,width,required,is_complex)
    type(fock_distribution),intent(inout) :: plan
    integer,intent(in)                    :: parent,ncol,width,required
    logical,intent(in)                    :: is_complex
    integer                               :: np,rank,active,p,color,ierr,mincols
    !
    if(plan%parent/=MPI_COMM_NULL)error stop "open_fock_MPI: layout already active"
    if(parent==MPI_COMM_NULL.or.min(ncol,width,required)<1)error stop "open_fock_MPI: invalid input"
    if(int(ncol,8)*width>huge(ncol))error stop "open_fock_MPI: sector too large"
    !
    ! Keep whole columns and enough local space for the Krylov basis.
    np = get_size_MPI(parent)
    rank = get_rank_MPI(parent)
    mincols = 1+(required-1)/width
    active = min(np,ncol/mincols)
    if(active==0)error stop "open_fock_MPI: insufficient sector dimension"
    plan%parent = parent
    plan%comm = parent
    if(active<np)then
       color = merge(0,MPI_UNDEFINED,rank<active)
       call MPI_Comm_split(parent,color,rank,plan%comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "open_fock_MPI: MPI_Comm_split"
       if(plan%comm==MPI_COMM_NULL)return
    endif
    !
    allocate(plan%counts(0:active-1),plan%displs(0:active-1))
    do p=0,active-1
       plan%counts(p) = width*local_extent_MPI(ncol,active,p)
       plan%displs(p) = width*(p*(ncol/active)+min(p,mod(ncol,active)))
    enddo
    plan%nlocal = plan%counts(rank)
    plan%shift = plan%displs(rank)
    if(is_complex)then
       allocate(plan%cvec(width*ncol))
    else
       allocate(plan%dvec(width*ncol))
    endif
  end subroutine open_fock_MPI


  subroutine close_fock_MPI(plan)
    type(fock_distribution),intent(inout) :: plan
    integer                               :: ierr
    !
    if(plan%comm/=MPI_COMM_NULL.and.plan%comm/=plan%parent)then
       call MPI_Comm_free(plan%comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "close_fock_MPI: MPI_Comm_free"
    endif
    plan = fock_distribution()
  end subroutine close_fock_MPI


  subroutine collect_fock_d(plan,v)
    type(fock_distribution),intent(inout) :: plan
    real(8),intent(in)                     :: v(:)
    integer                               :: ierr
    !
    if(.not.allocated(plan%dvec).or.size(v)/=plan%nlocal)error stop "collect_fock_d: invalid layout"
    if(profiling)call profile_start(p_fock)
    call MPI_Allgatherv(v,plan%nlocal,MPI_DOUBLE_PRECISION,plan%dvec,&
         plan%counts,plan%displs,MPI_DOUBLE_PRECISION,plan%comm,ierr)
    if(profiling)call profile_stop(p_fock,&
         int(plan%nlocal,8)*(size(plan%counts)-1)*(storage_size(v)/8),&
         int(size(plan%dvec)-plan%nlocal,8)*(storage_size(v)/8))
    if(ierr/=MPI_SUCCESS)error stop "collect_fock_d: MPI_Allgatherv"
  end subroutine collect_fock_d


  subroutine collect_fock_c(plan,v)
    type(fock_distribution),intent(inout) :: plan
    complex(8),intent(in)                  :: v(:)
    integer                               :: ierr
    !
    if(.not.allocated(plan%cvec).or.size(v)/=plan%nlocal)error stop "collect_fock_c: invalid layout"
    if(profiling)call profile_start(p_fock)
    call MPI_Allgatherv(v,plan%nlocal,MPI_DOUBLE_COMPLEX,plan%cvec,&
         plan%counts,plan%displs,MPI_DOUBLE_COMPLEX,plan%comm,ierr)
    if(profiling)call profile_stop(p_fock,&
         int(plan%nlocal,8)*(size(plan%counts)-1)*(storage_size(v)/8),&
         int(size(plan%cvec)-plan%nlocal,8)*(storage_size(v)/8))
    if(ierr/=MPI_SUCCESS)error stop "collect_fock_c: MPI_Allgatherv"
  end subroutine collect_fock_c


  integer function local_extent_MPI(n,np,p)
    integer,intent(in) :: n,np,p
    !
    if(n<0.or.np<1.or.p<0.or.p>=np)error stop "local_extent_MPI: invalid n, np or rank"
    local_extent_MPI = n/np+merge(1,0,p<mod(n,np))
  end function local_extent_MPI






  subroutine delete_transpose_MPI()
    if(allocated(send_counts))deallocate(send_counts,send_offset,recv_counts,recv_offset)
    if(allocated(send_d))deallocate(send_d,recv_d)
    if(allocated(send_c))deallocate(send_c,recv_c)
  end subroutine delete_transpose_MPI






  subroutine reserve_transpose_MPI(n,is_complex)
    integer,intent(in) :: n
    logical,intent(in) :: is_complex
    !
    if(n<0)error stop "reserve_transpose_MPI: invalid size"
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






  ! Compute the per-section partition once for all columns.
  subroutine vector_partition(comm,nloc,nglob,nsections,replicated,counts,offset,ns)
    integer,intent(in)               :: comm,nloc,nglob
    integer,optional,intent(in)      :: nsections
    logical,intent(in)               :: replicated
    integer,allocatable,intent(out)  :: counts(:),offset(:)
    integer,intent(out)              :: ns
    integer                          :: np,i,ierr
    !
    ns = 1
    if(present(nsections))ns = nsections
    if(ns<1)error stop "vector_partition: invalid nsections"
    if(mod(nloc,ns)/=0)error stop "vector_partition: invalid local length"
    !
    ! Gather one count per rank, including empty slices.
    np = get_size_MPI(comm)
    allocate(counts(0:np-1),offset(0:np-1))
    call MPI_Allgather(nloc/ns,1,MPI_INTEGER,counts,1,MPI_INTEGER,comm,ierr)
    if(ierr/=MPI_SUCCESS)error stop "vector_partition: MPI_Allgather"
    if(replicated.or.get_rank_MPI(comm)==0)then
       if(sum(int(counts,8))*ns/=nglob)error stop "vector_partition: invalid global length"
    endif
    offset(0) = 0
    do i=1,np-1
       offset(i) = offset(i-1)+counts(i-1)
    enddo
  end subroutine vector_partition



!DIY templating:
#define SCALAR real(8)
#define DATATYPE MPI_DOUBLE_PRECISION
#define sendbuf send_d
#define recvbuf recv_d
#define IS_COMPLEX .false.
#define TRANSPOSE_PROC transpose_d
#define FLAT_PROC flat_d
#define SCATTER_VECTOR_PROC scatter_vector_d
#define GATHER_VECTOR_PROC gather_vector_d
#define ALLGATHER_VECTOR_PROC allgather_vector_d
#define SCATTER_BASIS_PROC scatter_basis_d
#include "mpi_impl.f90"
#undef SCALAR
#undef DATATYPE
#undef sendbuf
#undef recvbuf
#undef IS_COMPLEX
#undef TRANSPOSE_PROC
#undef FLAT_PROC
#undef SCATTER_VECTOR_PROC
#undef GATHER_VECTOR_PROC
#undef ALLGATHER_VECTOR_PROC
#undef SCATTER_BASIS_PROC




#define SCALAR complex(8)
#define DATATYPE MPI_DOUBLE_COMPLEX
#define sendbuf send_c
#define recvbuf recv_c
#define IS_COMPLEX .true.
#define TRANSPOSE_PROC transpose_c
#define FLAT_PROC flat_c
#define SCATTER_VECTOR_PROC scatter_vector_c
#define GATHER_VECTOR_PROC gather_vector_c
#define ALLGATHER_VECTOR_PROC allgather_vector_c
#define SCATTER_BASIS_PROC scatter_basis_c
#include "mpi_impl.f90"
#undef SCALAR
#undef DATATYPE
#undef sendbuf
#undef recvbuf
#undef IS_COMPLEX
#undef TRANSPOSE_PROC
#undef FLAT_PROC
#undef SCATTER_VECTOR_PROC
#undef GATHER_VECTOR_PROC
#undef ALLGATHER_VECTOR_PROC
#undef SCATTER_BASIS_PROC


END MODULE ED_MPI
