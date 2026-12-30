MODULE ED_MPI
  !:synopsis: Distributed transposes and section-wise vector transfers.
  USE ED_PROFILING
  USE MPI
  USE SF_MPI, only: get_size_MPI,get_rank_MPI
  implicit none
  private
  !
  ! One contiguous electronic Fock range per active rank. The parent
  ! communicator is borrowed. Only an active prefix participates.
  type,public :: fock_distribution
     integer                :: parent=MPI_COMM_NULL,comm=MPI_COMM_NULL
     integer                :: nlocal=0,shift=0
     integer,allocatable    :: counts(:),displs(:)
     real(8),allocatable    :: dvec(:)
     complex(8),allocatable :: cvec(:)
  end type fock_distribution
  !
  ! Split ncol Fock columns of width coefficients on parent.
  ! Each active rank owns at least required entries. Excluded ranks
  ! receive plan%comm=MPI_COMM_NULL. Invalid sizes stop.
  ! replicate defaults to true. Set false for layout only, without
  ! collect_fock_MPI. is_complex selects the replicated cvec or dvec buffer.
  ! Close collectively before changing the sector or freeing parent.
  public :: open_fock_MPI,close_fock_MPI
  ! Collect v(plan%nlocal) in Fock order on active ranks only.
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
  ! Pass (comm,v,vloc[,nsections]) for scatter and reverse the
  ! vector arguments for gather and allgather. vloc is local.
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


  !####################################################################
  ! Fock distribution and replicated vectors
  !####################################################################

  subroutine open_fock_MPI(plan,parent,ncol,width,required,is_complex,replicate)
    type(fock_distribution),intent(inout) :: plan
    integer,intent(in)                    :: parent,ncol,width,required
    logical,intent(in)                    :: is_complex
    logical,optional,intent(in)           :: replicate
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
    ! Store the active partition and allocate the replicated vector.
    allocate(plan%counts(0:active-1),plan%displs(0:active-1))
    do p=0,active-1
       plan%counts(p) = width*local_extent_MPI(ncol,active,p)
       plan%displs(p) = width*(p*(ncol/active)+min(p,mod(ncol,active)))
    enddo
    plan%nlocal = plan%counts(rank)
    plan%shift = plan%displs(rank)
    if(present(replicate))then
       if(.not.replicate)return
    endif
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
    ! Free only a communicator created by the split.
    if(plan%comm/=MPI_COMM_NULL.and.plan%comm/=plan%parent)then
       call MPI_Comm_free(plan%comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "close_fock_MPI: MPI_Comm_free"
    endif
    plan = fock_distribution()
  end subroutine close_fock_MPI


  subroutine collect_fock_d(plan,v)
    type(fock_distribution),intent(inout) :: plan
    real(8),intent(in)                    :: v(:)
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
    complex(8),intent(in)                 :: v(:)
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


  !####################################################################
  ! Distributed transpose and reusable work buffers
  !####################################################################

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


  ! Remap contiguous solver vectors without copying the matrices.
  subroutine flat_d(comm,nrow,ncol,a,b,parent)
    integer,intent(in)                    :: comm,nrow,ncol
    integer,optional,intent(in)           :: parent
    real(8),contiguous,target,intent(in)  :: a(:)
    real(8),contiguous,target,intent(out) :: b(:)
    real(8),pointer                       :: x(:,:),y(:,:)
    !
    if(min(nrow,ncol)<1)error stop "vector_transpose_MPI: invalid dimensions"
    if(mod(size(a),nrow)/=0.or.mod(size(b),ncol)/=0)error stop "vector_transpose_MPI: invalid vector"
    x(1:nrow,1:size(a)/nrow) => a
    y(1:ncol,1:size(b)/ncol) => b
    call transpose_d(comm,nrow,ncol,x,y,parent)
  end subroutine flat_d


  subroutine flat_c(comm,nrow,ncol,a,b,parent)
    integer,intent(in)                       :: comm,nrow,ncol
    integer,optional,intent(in)              :: parent
    complex(8),contiguous,target,intent(in)  :: a(:)
    complex(8),contiguous,target,intent(out) :: b(:)
    complex(8),pointer                       :: x(:,:),y(:,:)
    !
    if(min(nrow,ncol)<1)error stop "vector_transpose_MPI: invalid dimensions"
    if(mod(size(a),nrow)/=0.or.mod(size(b),ncol)/=0)error stop "vector_transpose_MPI: invalid vector"
    x(1:nrow,1:size(a)/nrow) => a
    y(1:ncol,1:size(b)/ncol) => b
    call transpose_c(comm,nrow,ncol,x,y,parent)
  end subroutine flat_c


  subroutine transpose_d(comm,nrow,ncol,a,b,parent)
    integer,intent(in)          :: comm,nrow,ncol
    integer,optional,intent(in) :: parent
    integer                     :: qcol,qrow,nproc,rank_id,layout
    real(8),intent(in)          :: a(:,:)
    real(8),intent(out)         :: b(:,:)
    integer                     :: comm_size,comm_rank,ierr
    integer                     :: irank,nrows,ncols,row_first,col_first
    integer                     :: ilocal,jlocal,first,last
    !
    ! Validate the local slices against the parent distribution.
    qcol = size(a,2)
    qrow = size(b,2)
    layout = comm
    if(present(parent))layout = parent
    if(layout==MPI_COMM_NULL)then
       if(comm/=MPI_COMM_NULL.or.max(qcol,qrow)>0)error stop "vector_transpose_MPI: missing layout"
       return
    endif
    nproc   = get_size_MPI(layout)
    rank_id = get_rank_MPI(layout)
    if(min(nrow,ncol)<1)error stop "vector_transpose_MPI: invalid dimensions"
    if(any(shape(a)/=[nrow,qcol]).or.any(shape(b)/=[ncol,qrow]))&
         error stop "vector_transpose_MPI: invalid local shape"
    if(qcol/=local_extent_MPI(ncol,nproc,rank_id).or.qrow/=local_extent_MPI(nrow,nproc,rank_id))&
         error stop "vector_transpose_MPI: invalid local counts"
    if(comm==MPI_COMM_NULL.and.max(qcol,qrow)>0)&
         error stop "vector_transpose_MPI: missing active rank"
    if(comm==MPI_COMM_NULL)return
    !
    ! Only a prefix of the parent ranks may participate.
    comm_size = nproc
    comm_rank = rank_id
    if(comm/=layout)then
       comm_size = get_size_MPI(comm)
       comm_rank = get_rank_MPI(comm)
    endif
    if(comm_rank/=rank_id)error stop "vector_transpose_MPI: unexpected sector rank order"
    if(comm_size>nproc.or.comm_size<min(nproc,max(nrow,ncol)))&
         error stop "vector_transpose_MPI: incomplete communicator"
    !
    ! Reuse the count buffers across transposes and communicator changes.
    if(allocated(send_counts))then
       if(size(send_counts)<comm_size)deallocate(send_counts,send_offset,recv_counts,recv_offset)
    endif
    if(.not.allocated(send_counts))then
       allocate(send_counts(0:comm_size-1),send_offset(0:comm_size-1))
       allocate(recv_counts(0:comm_size-1),recv_offset(0:comm_size-1))
    endif
    do irank = 0,comm_size-1
       nrows = local_extent_MPI(nrow,nproc,irank)
       ncols = local_extent_MPI(ncol,nproc,irank)
       send_counts(irank) = nrows*qcol
       recv_counts(irank) = qrow*ncols
    enddo
    send_offset(0) = 0
    recv_offset(0) = 0
    do irank = 1,comm_size-1
       send_offset(irank) = send_offset(irank-1)+send_counts(irank-1)
       recv_offset(irank) = recv_offset(irank-1)+recv_counts(irank-1)
    enddo
    if(sum(send_counts(:comm_size-1))/=nrow*qcol.or.sum(recv_counts(:comm_size-1))/=ncol*qrow)&
         error stop "vector_transpose_MPI: incomplete active communicator"
    !
    ! MPI permits zero counts but some implementations still inspect buffers.
    call reserve_transpose_MPI(max(nrow*qcol,ncol*qrow),.false.)
    !
    ! Group all local columns by destination rank.  Within a destination,
    ! keep the original column order and the contiguous row block order.
    row_first = 1
    do irank = 0,comm_size-1
       nrows = local_extent_MPI(nrow,nproc,irank)
       do jlocal = 1,qcol
          first = send_offset(irank)+(jlocal-1)*nrows+1
          last = first+nrows-1
          if(nrows>0)send_d(first:last) = a(row_first:row_first+nrows-1,jlocal)
       enddo
       row_first = row_first+nrows
    enddo
    !
    ! Exchange all column sections in one collective.
    if(profiling)call profile_start(p_transpose)
    call MPI_Alltoallv(send_d,send_counts,send_offset,MPI_DOUBLE_PRECISION,&
         recv_d,recv_counts,recv_offset,MPI_DOUBLE_PRECISION,comm,ierr)
    if(profiling)call profile_stop(p_transpose,&
         int(nrow*qcol-send_counts(comm_rank),8)*(storage_size(send_d)/8),&
         int(ncol*qrow-recv_counts(comm_rank),8)*(storage_size(recv_d)/8))
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Alltoallv failed"
    !
    ! Each source contributes its contiguous columns, with qrow elements per
    ! column.  Unpack directly into the transposed local output layout.
    col_first = 1
    do irank = 0,comm_size-1
       ncols = local_extent_MPI(ncol,nproc,irank)
       do jlocal = 1,ncols
          first = recv_offset(irank)+(jlocal-1)*qrow
          do ilocal = 1,qrow
             b(col_first+jlocal-1,ilocal) = recv_d(first+ilocal)
          enddo
       enddo
       col_first = col_first+ncols
    enddo
  end subroutine transpose_d


  subroutine transpose_c(comm,nrow,ncol,a,b,parent)
    integer,intent(in)          :: comm,nrow,ncol
    integer,optional,intent(in) :: parent
    integer                     :: qcol,qrow,nproc,rank_id,layout
    complex(8),intent(in)       :: a(:,:)
    complex(8),intent(out)      :: b(:,:)
    integer                     :: comm_size,comm_rank,ierr
    integer                     :: irank,nrows,ncols,row_first,col_first
    integer                     :: ilocal,jlocal,first,last
    !
    ! Validate the local slices against the parent distribution.
    qcol = size(a,2)
    qrow = size(b,2)
    layout = comm
    if(present(parent))layout = parent
    if(layout==MPI_COMM_NULL)then
       if(comm/=MPI_COMM_NULL.or.max(qcol,qrow)>0)error stop "vector_transpose_MPI: missing layout"
       return
    endif
    nproc   = get_size_MPI(layout)
    rank_id = get_rank_MPI(layout)
    if(min(nrow,ncol)<1)error stop "vector_transpose_MPI: invalid dimensions"
    if(any(shape(a)/=[nrow,qcol]).or.any(shape(b)/=[ncol,qrow]))&
         error stop "vector_transpose_MPI: invalid local shape"
    if(qcol/=local_extent_MPI(ncol,nproc,rank_id).or.qrow/=local_extent_MPI(nrow,nproc,rank_id))&
         error stop "vector_transpose_MPI: invalid local counts"
    if(comm==MPI_COMM_NULL.and.max(qcol,qrow)>0)&
         error stop "vector_transpose_MPI: missing active rank"
    if(comm==MPI_COMM_NULL)return
    !
    ! Only a prefix of the parent ranks may participate.
    comm_size = nproc
    comm_rank = rank_id
    if(comm/=layout)then
       comm_size = get_size_MPI(comm)
       comm_rank = get_rank_MPI(comm)
    endif
    if(comm_rank/=rank_id)error stop "vector_transpose_MPI: unexpected sector rank order"
    if(comm_size>nproc.or.comm_size<min(nproc,max(nrow,ncol)))&
         error stop "vector_transpose_MPI: incomplete communicator"
    !
    ! Reuse the count buffers across transposes and communicator changes.
    if(allocated(send_counts))then
       if(size(send_counts)<comm_size)deallocate(send_counts,send_offset,recv_counts,recv_offset)
    endif
    if(.not.allocated(send_counts))then
       allocate(send_counts(0:comm_size-1),send_offset(0:comm_size-1))
       allocate(recv_counts(0:comm_size-1),recv_offset(0:comm_size-1))
    endif
    do irank = 0,comm_size-1
       nrows = local_extent_MPI(nrow,nproc,irank)
       ncols = local_extent_MPI(ncol,nproc,irank)
       send_counts(irank) = nrows*qcol
       recv_counts(irank) = qrow*ncols
    enddo
    send_offset(0) = 0
    recv_offset(0) = 0
    do irank = 1,comm_size-1
       send_offset(irank) = send_offset(irank-1)+send_counts(irank-1)
       recv_offset(irank) = recv_offset(irank-1)+recv_counts(irank-1)
    enddo
    if(sum(send_counts(:comm_size-1))/=nrow*qcol.or.sum(recv_counts(:comm_size-1))/=ncol*qrow)&
         error stop "vector_transpose_MPI: incomplete active communicator"
    !
    ! MPI permits zero counts but some implementations still inspect buffers.
    call reserve_transpose_MPI(max(nrow*qcol,ncol*qrow),.true.)
    !
    ! Group all local columns by destination rank.  Within a destination,
    ! keep the original column order and the contiguous row block order.
    row_first = 1
    do irank = 0,comm_size-1
       nrows = local_extent_MPI(nrow,nproc,irank)
       do jlocal = 1,qcol
          first = send_offset(irank)+(jlocal-1)*nrows+1
          last = first+nrows-1
          if(nrows>0)send_c(first:last) = a(row_first:row_first+nrows-1,jlocal)
       enddo
       row_first = row_first+nrows
    enddo
    !
    ! Exchange all column sections in one collective.
    if(profiling)call profile_start(p_transpose)
    call MPI_Alltoallv(send_c,send_counts,send_offset,MPI_DOUBLE_COMPLEX,&
         recv_c,recv_counts,recv_offset,MPI_DOUBLE_COMPLEX,comm,ierr)
    if(profiling)call profile_stop(p_transpose,&
         int(nrow*qcol-send_counts(comm_rank),8)*(storage_size(send_c)/8),&
         int(ncol*qrow-recv_counts(comm_rank),8)*(storage_size(recv_c)/8))
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Alltoallv failed"
    !
    ! Each source contributes its contiguous columns, with qrow elements per
    ! column.  Unpack directly into the transposed local output layout.
    col_first = 1
    do irank = 0,comm_size-1
       ncols = local_extent_MPI(ncol,nproc,irank)
       do jlocal = 1,ncols
          first = recv_offset(irank)+(jlocal-1)*qrow
          do ilocal = 1,qrow
             b(col_first+jlocal-1,ilocal) = recv_c(first+ilocal)
          enddo
       enddo
       col_first = col_first+ncols
    enddo
  end subroutine transpose_c


  !####################################################################
  ! Section-wise transfers of vectors and Krylov bases
  !####################################################################

  ! Compute the per-section partition once for all columns.
  subroutine vector_partition(comm,nloc,nglob,nsections,replicated,counts,offset,ns)
    integer,intent(in)              :: comm,nloc,nglob
    integer,optional,intent(in)     :: nsections
    logical,intent(in)              :: replicated
    integer,allocatable,intent(out) :: counts(:),offset(:)
    integer,intent(out)             :: ns
    integer                         :: np,i,ierr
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


  subroutine scatter_vector_d(comm,v,vloc,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    real(8),intent(in)          :: v(:)
    real(8),intent(inout)       :: vloc(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc),size(v),nsections,.false.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i = 1,ns
       if(profiling)call profile_start(p_scatter)
       call MPI_Scatterv(v((i-1)*n+1:i*n),counts,offset,MPI_DOUBLE_PRECISION,&
            vloc((i-1)*m+1:i*m),m,MPI_DOUBLE_PRECISION,0,comm,ierr)
       if(profiling)call profile_rooted(p_scatter,counts,get_rank_MPI(comm),storage_size(vloc)/8)
       if(ierr/=MPI_SUCCESS)error stop "scatter_sections_MPI: MPI_Scatterv"
    enddo
  end subroutine scatter_vector_d


  subroutine scatter_vector_c(comm,v,vloc,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    complex(8),intent(in)       :: v(:)
    complex(8),intent(inout)    :: vloc(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc),size(v),nsections,.false.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i = 1,ns
       if(profiling)call profile_start(p_scatter)
       call MPI_Scatterv(v((i-1)*n+1:i*n),counts,offset,MPI_DOUBLE_COMPLEX,&
            vloc((i-1)*m+1:i*m),m,MPI_DOUBLE_COMPLEX,0,comm,ierr)
       if(profiling)call profile_rooted(p_scatter,counts,get_rank_MPI(comm),storage_size(vloc)/8)
       if(ierr/=MPI_SUCCESS)error stop "scatter_sections_MPI: MPI_Scatterv"
    enddo
  end subroutine scatter_vector_c


  subroutine scatter_basis_d(comm,v,vloc,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    real(8),intent(in)          :: v(:,:)
    real(8),intent(inout)       :: vloc(:,:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,j,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    if(size(v,2)<size(vloc,2))error stop "scatter_basis_sections_MPI: missing columns"
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc,1),size(v,1),nsections,.false.,counts,offset,ns)
    n = size(v,1)/ns
    m = size(vloc,1)/ns
    !
    do j = 1,size(vloc,2)
       do i = 1,ns
          if(profiling)call profile_start(p_scatter)
          call MPI_Scatterv(v((i-1)*n+1:i*n,j),counts,offset,MPI_DOUBLE_PRECISION,&
               vloc((i-1)*m+1:i*m,j),m,MPI_DOUBLE_PRECISION,0,comm,ierr)
          if(profiling)call profile_rooted(p_scatter,counts,get_rank_MPI(comm),storage_size(vloc)/8)
          if(ierr/=MPI_SUCCESS)error stop "scatter_basis_sections_MPI: MPI_Scatterv"
       enddo
    enddo
  end subroutine scatter_basis_d


  subroutine scatter_basis_c(comm,v,vloc,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    complex(8),intent(in)       :: v(:,:)
    complex(8),intent(inout)    :: vloc(:,:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,j,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    if(size(v,2)<size(vloc,2))error stop "scatter_basis_sections_MPI: missing columns"
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc,1),size(v,1),nsections,.false.,counts,offset,ns)
    n = size(v,1)/ns
    m = size(vloc,1)/ns
    !
    do j = 1,size(vloc,2)
       do i = 1,ns
          if(profiling)call profile_start(p_scatter)
          call MPI_Scatterv(v((i-1)*n+1:i*n,j),counts,offset,MPI_DOUBLE_COMPLEX,&
               vloc((i-1)*m+1:i*m,j),m,MPI_DOUBLE_COMPLEX,0,comm,ierr)
          if(profiling)call profile_rooted(p_scatter,counts,get_rank_MPI(comm),storage_size(vloc)/8)
          if(ierr/=MPI_SUCCESS)error stop "scatter_basis_sections_MPI: MPI_Scatterv"
       enddo
    enddo
  end subroutine scatter_basis_c


  subroutine gather_vector_d(comm,vloc,v,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    real(8),intent(in)          :: vloc(:)
    real(8),intent(inout)       :: v(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc),size(v),nsections,.false.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i = 1,ns
       if(profiling)call profile_start(p_gather)
       call MPI_Gatherv(vloc((i-1)*m+1:i*m),m,MPI_DOUBLE_PRECISION,&
            v((i-1)*n+1:i*n),counts,offset,MPI_DOUBLE_PRECISION,0,comm,ierr)
       if(profiling)call profile_rooted(p_gather,counts,get_rank_MPI(comm),storage_size(vloc)/8)
       if(ierr/=MPI_SUCCESS)error stop "gather_sections_MPI: MPI_Gatherv"
    enddo
  end subroutine gather_vector_d


  subroutine gather_vector_c(comm,vloc,v,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    complex(8),intent(in)       :: vloc(:)
    complex(8),intent(inout)    :: v(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc),size(v),nsections,.false.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i = 1,ns
       if(profiling)call profile_start(p_gather)
       call MPI_Gatherv(vloc((i-1)*m+1:i*m),m,MPI_DOUBLE_COMPLEX,&
            v((i-1)*n+1:i*n),counts,offset,MPI_DOUBLE_COMPLEX,0,comm,ierr)
       if(profiling)call profile_rooted(p_gather,counts,get_rank_MPI(comm),storage_size(vloc)/8)
       if(ierr/=MPI_SUCCESS)error stop "gather_sections_MPI: MPI_Gatherv"
    enddo
  end subroutine gather_vector_c


  subroutine allgather_vector_d(comm,vloc,v,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    real(8),intent(in)          :: vloc(:)
    real(8),intent(inout)       :: v(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc),size(v),nsections,.true.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i = 1,ns
       if(profiling)call profile_start(p_allgather)
       call MPI_Allgatherv(vloc((i-1)*m+1:i*m),m,MPI_DOUBLE_PRECISION,&
            v((i-1)*n+1:i*n),counts,offset,MPI_DOUBLE_PRECISION,comm,ierr)
       if(profiling)call profile_stop(p_allgather,&
            int(m,8)*(size(counts)-1)*(storage_size(vloc)/8),&
            int(n-m,8)*(storage_size(vloc)/8))
       if(ierr/=MPI_SUCCESS)error stop "allgather_sections_MPI: MPI_Allgatherv"
    enddo
  end subroutine allgather_vector_d


  subroutine allgather_vector_c(comm,vloc,v,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    complex(8),intent(in)       :: vloc(:)
    complex(8),intent(inout)    :: v(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    ! Compute the partition once for all sections.
    call vector_partition(comm,size(vloc),size(v),nsections,.true.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i = 1,ns
       if(profiling)call profile_start(p_allgather)
       call MPI_Allgatherv(vloc((i-1)*m+1:i*m),m,MPI_DOUBLE_COMPLEX,&
            v((i-1)*n+1:i*n),counts,offset,MPI_DOUBLE_COMPLEX,comm,ierr)
       if(profiling)call profile_stop(p_allgather,&
            int(m,8)*(size(counts)-1)*(storage_size(vloc)/8),&
            int(n-m,8)*(storage_size(vloc)/8))
       if(ierr/=MPI_SUCCESS)error stop "allgather_sections_MPI: MPI_Allgatherv"
    enddo
  end subroutine allgather_vector_c


END MODULE ED_MPI
