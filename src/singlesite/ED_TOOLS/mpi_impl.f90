  ! Remap contiguous solver vectors without allocating a matrix copy.
  subroutine FLAT_PROC(comm,nrow,ncol,a,b,parent)
    integer,intent(in)               :: comm,nrow,ncol
    integer,optional,intent(in)      :: parent
    SCALAR,contiguous,target,intent(in)  :: a(:)
    SCALAR,contiguous,target,intent(out) :: b(:)
    SCALAR,pointer                   :: x(:,:),y(:,:)
    !
    if(min(nrow,ncol)<1)error stop "vector_transpose_MPI: invalid dimensions"
    if(mod(size(a),nrow)/=0.or.mod(size(b),ncol)/=0)error stop "vector_transpose_MPI: invalid vector"
    x(1:nrow,1:size(a)/nrow) => a
    y(1:ncol,1:size(b)/ncol) => b
    call TRANSPOSE_PROC(comm,nrow,ncol,x,y,parent)
  end subroutine FLAT_PROC




  !THIS IS THE MOST IMPORTANT SUBROUTINE HERE:
  subroutine TRANSPOSE_PROC(comm,nrow,ncol,a,b,parent)
    integer,intent(in)              :: comm,nrow,ncol
    integer,optional,intent(in)     :: parent
    integer                         :: qcol,qrow,nproc,rank_id,layout
    SCALAR,intent(in)               :: a(:,:)
    SCALAR,intent(out)              :: b(:,:)
    integer                         :: comm_size,comm_rank,ierr
    integer                         :: irank,nrows,ncols,row_first,col_first
    integer                         :: ilocal,jlocal,first,last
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
    !
    ! Reuse the count buffers across transposes and communicator changes.
    if(allocated(send_counts))then
       if(size(send_counts)<comm_size)deallocate(send_counts,send_offset,recv_counts,recv_offset)
    endif
    if(.not.allocated(send_counts))then
       allocate(send_counts(0:comm_size-1),send_offset(0:comm_size-1))
       allocate(recv_counts(0:comm_size-1),recv_offset(0:comm_size-1))
    endif
    do irank=0,comm_size-1
       nrows=local_extent_MPI(nrow,nproc,irank)
       ncols=local_extent_MPI(ncol,nproc,irank)
       send_counts(irank)=nrows*qcol
       recv_counts(irank)=qrow*ncols
    enddo
    send_offset(0)=0
    recv_offset(0)=0
    do irank=1,comm_size-1
       send_offset(irank)=send_offset(irank-1)+send_counts(irank-1)
       recv_offset(irank)=recv_offset(irank-1)+recv_counts(irank-1)
    enddo
    if(sum(send_counts(:comm_size-1))/=nrow*qcol.or.sum(recv_counts(:comm_size-1))/=ncol*qrow)&
         error stop "vector_transpose_MPI: incomplete active communicator"
    ! MPI permits zero counts but some implementations still inspect buffers.
    call reserve_transpose_MPI(max(nrow*qcol,ncol*qrow),IS_COMPLEX)
    ! Group all local columns by destination rank.  Within a destination,
    ! keep the original column order and the contiguous row block order.
    row_first=1
    do irank=0,comm_size-1
       nrows=local_extent_MPI(nrow,nproc,irank)
       do jlocal=1,qcol
          first=send_offset(irank)+(jlocal-1)*nrows+1
          last=first+nrows-1
          if(nrows>0)sendbuf(first:last)=a(row_first:row_first+nrows-1,jlocal)
       enddo
       row_first=row_first+nrows
    enddo
    ! A single collective replaces one count exchange and one data exchange
    ! per possible local column in the legacy implementation.
    if(profiling)call profile_start(p_transpose)
    call MPI_Alltoallv(sendbuf,send_counts,send_offset,DATATYPE,&
         recvbuf,recv_counts,recv_offset,DATATYPE,comm,ierr)
    if(profiling)call profile_stop(p_transpose,&
         int(nrow*qcol-send_counts(comm_rank),8)*(storage_size(sendbuf)/8),&
         int(ncol*qrow-recv_counts(comm_rank),8)*(storage_size(recvbuf)/8))
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Alltoallv failed"
    ! Each source contributes its contiguous columns, with qrow elements per
    ! column.  Unpack directly into the transposed local output layout.
    col_first=1
    do irank=0,comm_size-1
       ncols=local_extent_MPI(ncol,nproc,irank)
       do jlocal=1,ncols
          first=recv_offset(irank)+(jlocal-1)*qrow
          do ilocal=1,qrow
             b(col_first+jlocal-1,ilocal)=recvbuf(first+ilocal)
          enddo
       enddo
       col_first=col_first+ncols
    enddo
  end subroutine TRANSPOSE_PROC







  subroutine SCATTER_VECTOR_PROC(comm,v,vloc,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    SCALAR,intent(in)           :: v(:)
    SCALAR,intent(inout)        :: vloc(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    call vector_partition(comm,size(vloc),size(v),nsections,.false.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i=1,ns
       if(profiling)call profile_start(p_scatter)
       call MPI_Scatterv(v((i-1)*n+1:i*n),counts,offset,DATATYPE,&
            vloc((i-1)*m+1:i*m),m,DATATYPE,0,comm,ierr)
       if(profiling)call profile_rooted(p_scatter,counts,get_rank_MPI(comm),storage_size(vloc)/8)
       if(ierr/=MPI_SUCCESS)error stop "scatter_sections_MPI: MPI_Scatterv"
    enddo
  end subroutine SCATTER_VECTOR_PROC







  subroutine SCATTER_BASIS_PROC(comm,v,vloc,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    SCALAR,intent(in)           :: v(:,:)
    SCALAR,intent(inout)        :: vloc(:,:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,j,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    if(size(v,2)<size(vloc,2))error stop "scatter_basis_sections_MPI: missing columns"
    call vector_partition(comm,size(vloc,1),size(v,1),nsections,.false.,counts,offset,ns)
    n = size(v,1)/ns
    m = size(vloc,1)/ns
    !
    do j=1,size(vloc,2)
       do i=1,ns
          if(profiling)call profile_start(p_scatter)
          call MPI_Scatterv(v((i-1)*n+1:i*n,j),counts,offset,DATATYPE,&
               vloc((i-1)*m+1:i*m,j),m,DATATYPE,0,comm,ierr)
          if(profiling)call profile_rooted(p_scatter,counts,get_rank_MPI(comm),storage_size(vloc)/8)
          if(ierr/=MPI_SUCCESS)error stop "scatter_basis_sections_MPI: MPI_Scatterv"
       enddo
    enddo
  end subroutine SCATTER_BASIS_PROC






  subroutine GATHER_VECTOR_PROC(comm,vloc,v,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    SCALAR,intent(in)           :: vloc(:)
    SCALAR,intent(inout)        :: v(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    call vector_partition(comm,size(vloc),size(v),nsections,.false.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i=1,ns
       if(profiling)call profile_start(p_gather)
       call MPI_Gatherv(vloc((i-1)*m+1:i*m),m,DATATYPE,&
            v((i-1)*n+1:i*n),counts,offset,DATATYPE,0,comm,ierr)
       if(profiling)call profile_rooted(p_gather,counts,get_rank_MPI(comm),storage_size(vloc)/8)
       if(ierr/=MPI_SUCCESS)error stop "gather_sections_MPI: MPI_Gatherv"
    enddo
  end subroutine GATHER_VECTOR_PROC





  subroutine ALLGATHER_VECTOR_PROC(comm,vloc,v,nsections)
    integer,intent(in)          :: comm
    integer,optional,intent(in) :: nsections
    SCALAR,intent(in)           :: vloc(:)
    SCALAR,intent(inout)        :: v(:)
    integer,allocatable         :: counts(:),offset(:)
    integer                     :: ns,i,n,m,ierr
    !
    if(comm==MPI_COMM_NULL.or.comm==MPI_UNDEFINED)return
    call vector_partition(comm,size(vloc),size(v),nsections,.true.,counts,offset,ns)
    n = size(v)/ns
    m = size(vloc)/ns
    !
    do i=1,ns
       if(profiling)call profile_start(p_allgather)
       call MPI_Allgatherv(vloc((i-1)*m+1:i*m),m,DATATYPE,&
            v((i-1)*n+1:i*n),counts,offset,DATATYPE,comm,ierr)
       if(profiling)call profile_stop(p_allgather,&
            int(m,8)*(size(counts)-1)*(storage_size(vloc)/8),&
            int(n-m,8)*(storage_size(vloc)/8))
       if(ierr/=MPI_SUCCESS)error stop "allgather_sections_MPI: MPI_Allgatherv"
    enddo
  end subroutine ALLGATHER_VECTOR_PROC
