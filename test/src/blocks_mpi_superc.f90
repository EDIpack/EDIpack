program blocks_mpi_superc
  USE MPI
  USE ED_INPUT_VARS,  only: ed_mode,Nph,Norb,Nbath,lanc_ngfiter
  USE ED_VARS_GLOBAL, only: Ns,getSz,getDim,sector,getSector,DimPh,Ns_Ud
  USE ED_SECTOR, only: build_sector,delete_sector,twin_sector_order
  USE ED_EIGENSPACE, only: sparse_espace,es_init_espace,es_add_state,es_return_cvector,es_delete_espace
  USE ED_SETUP,       only: get_superc_sector_dimension
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: bath_type,ed_mpi_cut
  USE ED_BLOCKS
  USE ED_MPI, only: vector_transpose_MPI
  USE ED_VARS_GLOBAL, only: mpiBlockParent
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
  DimPh = 1
  Ns_Ud = 1
  lanc_ngfiter = 10
  Norb = 2
  checks = 0
  states = 0
  do ib=1,size(baths)
     do Nbath=0,3
        Ns = Norb+Norb*Nbath
        if(baths(ib)=="hybrid")Ns = Norb+Nbath
        allocate(getSz(2*Ns+1),getDim(2*Ns+1),getSector(-Ns:Ns,1))
        do isector=1,2*Ns+1
           getSz(isector) = isector-Ns-1
           getSector(getSz(isector),1) = isector
           getDim(isector) = get_superc_sector_dimension(getSz(isector))
           do ic=1,size(cuts)
              bath_type  = baths(ib)
              ed_mpi_cut = cuts(ic)
              call get_cut(nl,nr)
              call build_blocks(isector,nl,nr,blocks)
              call init_blocks_MPI(blocks,comm)
              call check_layout()
              call check_fock()
              checks = checks+1
              states = states+getDim(isector)
           enddo
        enddo
        deallocate(getSz,getDim,getSector)
     enddo
  enddo
  call delete_blocks_MPI()
  call delete_blocks_MPI()
  call delete_blocks(blocks)
  if(rank==0)print *, "PASS ranks, sector/cuts, states",np,checks,states
  call MPI_Comm_free(comm,ierr)
  call MPI_Finalize(ierr)
contains
  subroutine check_fock()
    type(sector)           :: basis
    type(sparse_espace)    :: states
    complex(8),allocatable :: restored(:)
    integer,allocatable    :: order(:)
    integer,allocatable    :: perm(:)
    integer                :: i,ng,required,active,lo,hi,p,r,counts(np),best
    real(8),allocatable    :: g(:),v(:)
    complex(8),allocatable :: z(:),w(:)
    !
    ! Enumerate candidate process counts independently.
    do required=1,5
       best = 0
       do p=1,np
          do r=0,p-1
             counts(r+1) = sum(blocks%DimLeft*((blocks%DimRight+p-1-r)/p))
          enddo
          if(minval(counts(:p))>=required)best = p
       enddo
       call plan_blocks_MPI(blocks,np,required,active,lo,hi)
       if(active/=best)error stop "active ranks"
       if(active==0)cycle
       do r=0,active-1
          counts(r+1) = sum(blocks%DimLeft*((blocks%DimRight+active-1-r)/active))
       enddo
       if(lo/=minval(counts(:active)).or.hi/=maxval(counts(:active)))error stop "local extrema"
    enddo
    !
    ng = merge(getDim(isector),0,rank==0)
    if(rank==0)then
       call build_sector(isector,basis)
       call build_block_permutation(basis,blocks,nl,nr,perm)
       call delete_sector(basis)
    else
       allocate(perm(0))
    endif
    allocate(g(ng),z(ng),v(mpiVecDim),w(mpiVecDim))
    do i=1,ng
       g(i) = i
       z(i) = cmplx(i,-i,8)
    enddo
    call scatter_fock_MPI(perm,g,v)
    call scatter_fock_MPI(perm,z,w)
    ! Native eigenstates must be converted before the spin exchange.
    if(getSz(isector)==1)then
       states = es_init_espace()
       call es_add_state(states,0d0,w,isector,twin=.true.,layout=[nl,np])
       call es_return_cvector(comm,states,1,restored)
       if(rank==0)then
          if(any(restored/=z))error stop "native eigenstate"
       endif
       deallocate(restored)
       call es_return_cvector(comm,states,2,restored)
       if(rank==0)then
          allocate(order(ng))
          call twin_sector_order(isector,order)
          if(any(restored/=z(order)))error stop "native twin"
       endif
       call es_delete_espace(states)
    endif
    g = 0
    z = 0
    call gather_fock_MPI(perm,v,g)
    call gather_fock_MPI(perm,w,z)
    do i=1,ng
       if(g(i)/=i.or.z(i)/=cmplx(i,-i,8))error stop "Fock round trip"
    enddo
  end subroutine check_fock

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
       call vector_transpose_MPI(mpiBlockComm(k),l,r,a,t,mpiBlockParent)
       call vector_transpose_MPI(mpiBlockComm(k),l,r,b,u,mpiBlockParent)
       start = sum([( (l+np-1-p)/np,p=0,rank-1 )])
       do j=1,x
          do i=1,r
             idx = blocks(k)%Offset+(i-1)*l+start+j
             if(t(i,j)/=idx.or.u(i,j)/=cmplx(idx,-2*idx,8))error stop "transpose"
          enddo
       enddo
       call vector_transpose_MPI(mpiBlockComm(k),r,l,t,a,mpiBlockParent)
       call vector_transpose_MPI(mpiBlockComm(k),r,l,u,b,mpiBlockParent)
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
    call vector_transpose_MPI(mpiBlockComm(group),l,r,c,ct,mpiBlockParent)
    do j=1,x
       do i=1,r
          if(ct(i,j)/=cmplx(row+j,i,8))error stop "mixed transpose"
       enddo
    enddo
  end subroutine check_mixed
end program blocks_mpi_superc
