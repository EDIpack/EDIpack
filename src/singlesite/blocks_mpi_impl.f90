  subroutine RESTORE_STATE(isector,layout,v)
    USE ED_SECTOR, only: build_sector,delete_sector
    integer,intent(in)       :: isector,layout(2)
    SCALAR,intent(inout) :: v(:)
    type(block),allocatable  :: blocks(:)
    type(sector)             :: basis
    integer,allocatable      :: perm(:)
    SCALAR,allocatable   :: packed(:)
    integer                  :: nl,np,p,q,l,r,n,first,pos,iph,nel
    !
    nl = layout(1)
    np = layout(2)
    if(np<1)error stop "restore_block_state: invalid active group"
    call build_sector(isector,basis)
    nel = basis%DimEl
    if(size(v)/=basis%Dim)error stop "restore_block_state: vector size"
    call build_blocks(isector,nl,Ns-nl,blocks)
    call build_block_permutation(basis,blocks,nl,Ns-nl,perm)
    call delete_sector(basis)
    !
    ! Undo rank concatenation before applying the signed permutation.
    allocate(packed(size(v)))
    pos = 0
    ! gather_vector_MPI concatenates ranks within each phonon slice.
    do iph=0,Nph
       do p=0,np-1
          do q=1,size(blocks)
             l = blocks(q)%DimLeft
             r = blocks(q)%DimRight
             n = l*(r/np+merge(1,0,p<mod(r,np)))
             first = iph*nel+blocks(q)%Offset+l*(p*(r/np)+min(p,mod(r,np)))+1
             packed(first:first+n-1) = v(pos+1:pos+n)
             pos = pos+n
          enddo
       enddo
    enddo
    call blocks_to_fock(perm,packed,v)
    call delete_blocks(blocks)
  end subroutine RESTORE_STATE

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
    integer            :: q,ierr,first,last,iph,nel
    integer            :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    nel = sum(left*right)
    do iph=0,Nph
       do q=1,size(left)
          call partition(q,counts,displs,iph*nel)
          first = iph*mpiVecDim+mpiOffset(q)+1
          last = iph*mpiVecDim+mpiOffset(q)+mpiDim(q)
          if(profiling)call profile_start(p_scatter)
          call MPI_Scatterv(global,counts,displs,DATATYPE,local(first:last),&
               mpiDim(q),DATATYPE,0,parent,ierr)
          if(profiling)call profile_rooted(p_scatter,counts,rank_id,storage_size(local)/8)
          if(ierr/=MPI_SUCCESS)error stop "scatter_blocks_MPI: MPI_Scatterv"
       enddo
    enddo
  end subroutine SCATTER_PROC

  subroutine GATHER_PROC(local,global)
    SCALAR,intent(in)  :: local(:)
    SCALAR,intent(out) :: global(:)
    integer            :: q,ierr,first,last,iph,nel
    integer            :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    nel = sum(left*right)
    do iph=0,Nph
       do q=1,size(left)
          call partition(q,counts,displs,iph*nel)
          first = iph*mpiVecDim+mpiOffset(q)+1
          last = iph*mpiVecDim+mpiOffset(q)+mpiDim(q)
          if(profiling)call profile_start(p_gather)
          call MPI_Gatherv(local(first:last),mpiDim(q),DATATYPE,global,&
               counts,displs,DATATYPE,0,parent,ierr)
          if(profiling)call profile_rooted(p_gather,counts,rank_id,storage_size(local)/8)
          if(ierr/=MPI_SUCCESS)error stop "gather_blocks_MPI: MPI_Gatherv"
       enddo
    enddo
  end subroutine GATHER_PROC
