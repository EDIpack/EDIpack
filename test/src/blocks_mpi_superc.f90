program blocks_mpi_superc
  USE MPI
  USE ED_BLOCKS_MPI
  USE ED_INPUT_VARS,  only: ed_mode,Nph,Norb,Nbath,lanc_ngfiter
  USE ED_VARS_GLOBAL, only: Ns,getSz,getDim
  USE ED_SETUP,       only: get_superc_sector_dimension
  USE ED_CUT
  USE ED_BLOCKS
  implicit none
  character(len=8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(len=8),parameter :: cuts(*)=[character(8)::"imp_bath","balanced"]
  type(block),allocatable    :: blocks(:)
  integer                    :: rank,np,ierr,comm
  integer                    :: ib,ic,isector,nl,nr,checks,states
  !
  call MPI_Init(ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_split(MPI_COMM_WORLD,0,np-rank,comm,ierr)
  call MPI_Comm_rank(comm,rank,ierr)
  ed_mode = "superc"
  Nph = 0
  lanc_ngfiter = 10
  Norb = 2
  checks = 0
  states = 0
  do ib=1,size(baths)
     do Nbath=0,3
        Ns = Norb+Norb*Nbath
        if(baths(ib)=="hybrid")Ns = Norb+Nbath
        allocate(getSz(2*Ns+1),getDim(2*Ns+1))
        do isector=1,2*Ns+1
           getSz(isector) = isector-Ns-1
           getDim(isector) = get_superc_sector_dimension(getSz(isector))
           do ic=1,size(cuts)
              call get_cut(Ns,Norb,baths(ib),cuts(ic),nl,nr)
              call build_blocks(isector,nl,nr,blocks)
              call init_blocks_MPI(blocks,comm)
              call check_layout()
              checks = checks+1
              states = states+getDim(isector)
           enddo
        enddo
        deallocate(getSz,getDim)
     enddo
  enddo
  call delete_blocks_MPI()
  call delete_blocks_MPI()
  call delete_blocks(blocks)
  if(rank==0)print *, "PASS ranks, sector/cuts, states",np,checks,states
  call MPI_Comm_free(comm,ierr)
  call MPI_Finalize(ierr)
contains
  subroutine check_layout()
    integer                 :: ng,i,j,k,l,r,x,y,pos,idx,start,active,p
    real(8),allocatable     :: g(:),v(:),a(:,:),t(:,:)
    complex(8),allocatable  :: h(:),w(:),b(:,:),u(:,:)
    !
    ng = merge(getDim(isector),0,rank==0)
    allocate(g(ng),h(ng),v(mpiVecDim),w(mpiVecDim))
    do i=1,ng
       g(i) = i
       h(i) = cmplx(i,-2*i,8)
    enddo
    call scatter_blocks_MPI(g,v)
    call scatter_blocks_MPI(h,w)
    !
    pos = 0
    do k=1,size(blocks)
       l = blocks(k)%DimLeft
       r = blocks(k)%DimRight
       x = (l+np-1-rank)/np
       y = (r+np-1-rank)/np
       if(mpiDimLeft(k)/=x.or.mpiDimRight(k)/=y)error stop "columns"
       if(mpiDim(k)/=l*y.or.mpiDimT(k)/=r*x)error stop "sizes"
       if(mpiOffset(k)/=pos)error stop "offset"
       active = min(np,max(l,r))
       if(mpiNactive(k)/=active)error stop "active"
       if((mpiBlockComm(k)==MPI_COMM_NULL).neqv.(rank>=active))error stop "membership"
       if(rank<active)then
          call MPI_Comm_size(mpiBlockComm(k),p,ierr)
          if(p/=active)error stop "comm size"
       endif
       !
       allocate(a(l,y),b(l,y),t(r,x),u(r,x))
       start = sum([( (r+np-1-p)/np,p=0,rank-1 )])
       do j=1,y
          do i=1,l
             idx = blocks(k)%Offset+(start+j-1)*l+i
             pos = pos+1
             if(v(pos)/=idx.or.w(pos)/=cmplx(idx,-2*idx,8))error stop "scatter"
             a(i,j) = v(pos)
             b(i,j) = w(pos)
          enddo
       enddo
       call vector_transpose_MPI(l,y,a,r,x,t,mpiBlockComm(k))
       call vector_transpose_MPI(l,y,b,r,x,u,mpiBlockComm(k))
       start = sum([( (l+np-1-p)/np,p=0,rank-1 )])
       do j=1,x
          do i=1,r
             idx = blocks(k)%Offset+(i-1)*l+start+j
             if(t(i,j)/=idx.or.u(i,j)/=cmplx(idx,-2*idx,8))error stop "transpose"
          enddo
       enddo
       call vector_transpose_MPI(r,x,t,l,y,a,mpiBlockComm(k))
       call vector_transpose_MPI(r,x,u,l,y,b,mpiBlockComm(k))
       if(any(reshape(a,[l*y])/=v(pos-l*y+1:pos)))error stop "inverse real"
       if(any(reshape(b,[l*y])/=w(pos-l*y+1:pos)))error stop "inverse complex"
       deallocate(a,b,t,u)
       if(k>1)call check_mixed(k-1,k)
       if(k<size(blocks))call check_mixed(k+1,k)
    enddo
    if(pos/=mpiVecDim)error stop "local size"
    !
    g = 0
    h = 0
    call gather_blocks_MPI(v,g)
    call gather_blocks_MPI(w,h)
    do i=1,ng
       if(g(i)/=i.or.h(i)/=cmplx(i,-2*i,8))error stop "gather"
    enddo
  end subroutine check_layout

  ! C = A(k,q) V(q) has the rows of k and the columns of q.
  subroutine check_mixed(k,q)
    integer,intent(in)      :: k,q
    integer                 :: l,r,x,y,i,j,group,row,col
    complex(8),allocatable  :: c(:,:),ct(:,:)
    !
    l = blocks(k)%DimLeft
    r = blocks(q)%DimRight
    x = mpiDimLeft(k)
    y = mpiDimRight(q)
    group = merge(k,q,mpiNactive(k)>=mpiNactive(q))
    row = rank*(l/np)+min(rank,mod(l,np))
    col = rank*(r/np)+min(rank,mod(r,np))
    allocate(c(l,y),ct(r,x))
    do j=1,y
       do i=1,l
          c(i,j) = cmplx(i,col+j,8)
       enddo
    enddo
    call vector_transpose_MPI(l,y,c,r,x,ct,mpiBlockComm(group))
    do j=1,x
       do i=1,r
          if(ct(i,j)/=cmplx(row+j,i,8))error stop "mixed transpose"
       enddo
    enddo
  end subroutine check_mixed
end program blocks_mpi_superc
