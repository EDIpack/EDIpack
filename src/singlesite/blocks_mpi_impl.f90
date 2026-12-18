  subroutine SCATTER_FOCK(perm,global,local)
    integer,intent(in) :: perm(:)
    SCALAR,intent(in)  :: global(:)
    SCALAR,intent(out) :: local(:)
    SCALAR,allocatable :: packed(:)
    !
    call check_vectors(size(global),size(local))
    allocate(packed(size(global)))
    call fock_to_blocks(perm,global,packed)
    call SCATTER_PROC(packed,local)
  end subroutine SCATTER_FOCK

  subroutine GATHER_FOCK(perm,local,global)
    integer,intent(in) :: perm(:)
    SCALAR,intent(in)  :: local(:)
    SCALAR,intent(out) :: global(:)
    SCALAR,allocatable :: packed(:)
    !
    call check_vectors(size(global),size(local))
    allocate(packed(size(global)))
    call GATHER_PROC(local,packed)
    call blocks_to_fock(perm,packed,global)
  end subroutine GATHER_FOCK

  subroutine SCATTER_PROC(global,local)
    SCALAR,intent(in)  :: global(:)
    SCALAR,intent(out) :: local(:)
    integer            :: q,ierr,first,last
    integer            :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    do q=1,size(left)
       call partition(q,counts,displs)
       first = mpiOffset(q)+1
       last = mpiOffset(q)+mpiDim(q)
       call MPI_Scatterv(global,counts,displs,DATATYPE,local(first:last),&
            mpiDim(q),DATATYPE,0,parent,ierr)
       if(ierr/=MPI_SUCCESS)error stop "scatter_blocks_MPI: MPI_Scatterv"
    enddo
  end subroutine SCATTER_PROC

  subroutine GATHER_PROC(local,global)
    SCALAR,intent(in)  :: local(:)
    SCALAR,intent(out) :: global(:)
    integer            :: q,ierr,first,last
    integer            :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    do q=1,size(left)
       call partition(q,counts,displs)
       first = mpiOffset(q)+1
       last = mpiOffset(q)+mpiDim(q)
       call MPI_Gatherv(local(first:last),mpiDim(q),DATATYPE,global,&
            counts,displs,DATATYPE,0,parent,ierr)
       if(ierr/=MPI_SUCCESS)error stop "gather_blocks_MPI: MPI_Gatherv"
    enddo
  end subroutine GATHER_PROC

  subroutine TRANSPOSE_PROC(nrow,qcol,a,ncol,qrow,b,sub_comm)
    integer,intent(in)                  :: nrow,qcol,ncol,qrow,sub_comm
    SCALAR ,intent(in)                  :: a(:,:)
    SCALAR ,intent(out)                 :: b(:,:)
    integer                             :: comm_size,comm_rank,ierr
    integer                             :: irank,nrows,ncols,row_first,col_first
    integer                             :: ilocal,jlocal,first,last
    !
    if(parent==MPI_COMM_NULL)error stop "vector_transpose_MPI: missing MPI layout"
    if(min(nrow,ncol)<1)error stop "vector_transpose_MPI: invalid dimensions"
    if(any(shape(a)/=[nrow,qcol]).or.any(shape(b)/=[ncol,qrow]))&
         error stop "vector_transpose_MPI: invalid local shape"
    if(qcol/=extent(ncol,rank_id).or.qrow/=extent(nrow,rank_id))&
         error stop "vector_transpose_MPI: invalid local counts"
    if(sub_comm==MPI_COMM_NULL.and.max(qcol,qrow)>0)&
         error stop "vector_transpose_MPI: missing active rank"
    if(sub_comm==MPI_COMM_NULL)return
    call MPI_Comm_size(sub_comm,comm_size,ierr)
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Comm_size failed"
    call MPI_Comm_rank(sub_comm,comm_rank,ierr)
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Comm_rank failed"
    if(comm_rank/=rank_id)error stop "vector_transpose_MPI: unexpected sector rank order"
    if(comm_size<min(nproc,max(nrow,ncol)))&
         error stop "vector_transpose_MPI: incomplete communicator"
    !
    do irank=0,comm_size-1
       nrows=extent(nrow,irank)
       ncols=extent(ncol,irank)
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
       nrows=extent(nrow,irank)
       do jlocal=1,qcol
          first=send_offset(irank)+(jlocal-1)*nrows+1
          last=first+nrows-1
          if(nrows>0)sendbuf(first:last)=a(row_first:row_first+nrows-1,jlocal)
       enddo
       row_first=row_first+nrows
    enddo
    ! A single collective replaces one count exchange and one data exchange
    ! per possible local column in the legacy implementation.
    call MPI_Alltoallv(sendbuf,send_counts,send_offset,DATATYPE,&
         recvbuf,recv_counts,recv_offset,DATATYPE,sub_comm,ierr)
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Alltoallv failed"
    ! Each source contributes its contiguous columns, with qrow elements per
    ! column.  Unpack directly into the transposed local output layout.
    col_first=1
    do irank=0,comm_size-1
       ncols=extent(ncol,irank)
       do jlocal=1,ncols
          first=recv_offset(irank)+(jlocal-1)*qrow
          do ilocal=1,qrow
             b(col_first+jlocal-1,ilocal)=recvbuf(first+ilocal)
          enddo
       enddo
       col_first=col_first+ncols
    enddo
  end subroutine TRANSPOSE_PROC
