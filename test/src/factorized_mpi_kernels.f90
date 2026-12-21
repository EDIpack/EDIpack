program factorized_mpi_kernels
  USE MPI
  USE ED_BLOCKS, only: block,mpiVecDim,init_blocks_MPI,delete_blocks_MPI,&
       scatter_blocks_MPI,gather_blocks_MPI
  USE ED_FACTORIZED_HxV
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_init_matrix,sp_insert_element,sp_delete_matrix
  USE ED_SPARSE_MATRIX, only: sp_hconjg_matrix
  implicit none
  type(block) :: blocks(2)
  integer     :: rank,np,ierr,l,r,m,n,mode
  real(8)     :: errors(4,2)
  !
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  errors = 0
  do l=1,4
     do r=1,4
        do m=1,4
           do n=1,4
              call check_layout(l,r,m,n)
           enddo
        enddo
     enddo
  enddo
  call check_layout(16,4,4,16)
  call check_layout(4,16,16,4)
  call check_real_sector()
  call delete_blocks_MPI()
  if(rank==0)print *, "PASS ranks, max errors L/R/AB/LR real then complex",np,errors
  call MPI_Finalize(ierr)
contains
  subroutine check_real_sector()
    USE ED_OPERATORS, only: init_operators,delete_operators,Hleft,Hright,A,B,Nso
    real(8)     :: v(4),w(4),expected(4)
    integer     :: q
    real(8),allocatable :: local(:),result(:)
    integer             :: ng
    !
    ! Two artificial blocks, with a rectangular pair and its adjoint.
    blocks(1)%Qleft = [0,0]
    blocks(1)%Qright = [1,0]
    blocks(2)%Qleft = [1,0]
    blocks(2)%Qright = [0,0]
    blocks%DimLeft = [2,1]
    blocks%DimRight = [1,2]
    blocks%Offset = [0,2]
    call init_operators(blocks,1,"normal")
    do q=1,size(blocks)
       call sp_init_matrix(Hleft(q),blocks(q)%DimLeft)
       call sp_init_matrix(Hright(q),blocks(q)%DimRight)
    enddo
    call sp_insert_element(Hright(1),2d0,1,1)
    call sp_insert_element(Hleft(2),5d0,1,1)
    !
    ! The Up transition maps block 1 to block 2.
    call sp_init_matrix(A(1,1),blocks(2)%DimLeft,blocks(1)%DimLeft)
    call sp_init_matrix(B(1,1),blocks(2)%DimRight,blocks(1)%DimRight)
    call sp_insert_element(A(1,1),1d0,1,1)
    call sp_insert_element(A(1,1),2d0,1,2)
    call sp_insert_element(B(1,1),3d0,1,1)
    call sp_insert_element(B(1,1),4d0,2,1)
    call sp_hconjg_matrix(A(1,1),A(1+Nso,2))
    call sp_hconjg_matrix(B(1,1),B(1+Nso,2))
    !
    ng = merge(4,0,rank==0)
    v = [1d0,2d0,3d0,4d0]
    expected = [27d0,54d0,30d0,40d0]
    call init_blocks_MPI(blocks,MPI_COMM_WORLD)
    call init_factorized_HxV_MPI(blocks,is_complex=.false.)
    allocate(local(mpiVecDim),result(mpiVecDim))
    call scatter_blocks_MPI(v(:ng),local)
    call spMatVec_factorized_MPI_d(mpiVecDim,local,result)
    call gather_blocks_MPI(result,w(:ng))
    if(rank==0)then
       if(any(w/=expected))error stop "real MPI callback"
    endif
    local = 0
    call apply_factorized_HxV_MPI(local,result)
    if(any(result/=0))error stop "stale real MPI result"
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine check_real_sector

  subroutine check_layout(lq,rq,lk,rk)
    integer,intent(in) :: lq,rq,lk,rk
    integer            :: kind_id
    !
    blocks%DimLeft = [lq,lk]
    blocks%DimRight = [rq,rk]
    blocks%Offset = [0,lq*rq]
    call init_blocks_MPI(blocks,MPI_COMM_WORLD)
    do kind_id=1,2
       do mode=1,4
          call check_product(1,merge(2,1,mode==3),kind_id)
          call check_product(2,merge(1,2,mode==3),kind_id)
       enddo
    enddo
  end subroutine check_layout

  subroutine check_product(q,k,id)
    integer,intent(in)      :: q,k,id
    type(sparse_matrix_csr) :: left,right
    integer                 :: i,j,lq,rq,lk,rk,ng,first,last
    complex(8),allocatable  :: a(:,:),b(:,:),x(:,:),ref(:,:),g(:),v(:),w(:),expect(:)
    real(8),allocatable     :: gd(:),vd(:),wd(:)
    real(8)                 :: delta
    !
    lq = blocks(q)%DimLeft
    rq = blocks(q)%DimRight
    lk = blocks(k)%DimLeft
    rk = blocks(k)%DimRight
    ng = merge(sum(blocks%DimLeft*blocks%DimRight),0,rank==0)
    allocate(a(lk,lq),b(rk,rq),x(lq,rq),g(ng),expect(ng),v(mpiVecDim),w(mpiVecDim))
    do j=1,lq
       do i=1,lk
          a(i,j) = cmplx(i-2*j,i+j,8)/7
          if(mod(i+j,3)==0.or.mode==2)a(i,j) = 0
       enddo
    enddo
    do j=1,rq
       do i=1,rk
          b(i,j) = cmplx(i+j,2*i-j,8)/11
          if(mod(i+2*j,4)==0.or.mode==1)b(i,j) = 0
       enddo
    enddo
    call prepare(left,a,id==2)
    call prepare(right,b,id==2)
    !
    ! Include a nonzero spectator block and pre-existing output.
    do i=1,ng
       g(i) = cmplx(sin(dble(i)),(id-1)*cos(dble(i)),8)
    enddo
    expect = 0.25d0
    if(rank==0)then
       first = blocks(q)%Offset+1
       x = reshape(g(first:first+lq*rq-1),[lq,rq])
       if(mode==3)then
          ref = matmul(matmul(a,x),transpose(b))
       else
          ref = matmul(a,x)+matmul(x,transpose(b))
       endif
       first = blocks(k)%Offset+1
       last = first+lk*rk-1
       expect(first:last) = expect(first:last)+reshape(ref,[lk*rk])
    endif
    !
    if(id==1)then
       allocate(vd(mpiVecDim),wd(mpiVecDim))
       gd = real(g,8)
       wd = 0.25d0
       call scatter_blocks_MPI(gd,vd)
       if(mode==3)then
          call apply_AxB_MPI_direct(left,right,k,q,vd,wd)
       else
          call apply_local_MPI_direct(left,right,q,vd,wd)
       endif
       call gather_blocks_MPI(wd,gd)
       g = gd
    else
       w = 0.25d0
       call scatter_blocks_MPI(g,v)
       if(mode==3)then
          call apply_AxB_MPI_direct(left,right,k,q,v,w)
       else
          call apply_local_MPI_direct(left,right,q,v,w)
       endif
       call gather_blocks_MPI(w,g)
    endif
    if(rank==0)then
       delta = maxval(abs(g-expect))
       if(.not.all(abs(g-expect)<1d-12))error stop "MPI product mismatch"
       errors(mode,id) = max(errors(mode,id),delta)
    endif
    call sp_delete_matrix(left)
    call sp_delete_matrix(right)
  end subroutine check_product

  subroutine prepare(op,dense,use_complex)
    type(sparse_matrix_csr),intent(inout) :: op
    complex(8),intent(inout)              :: dense(:,:)
    logical,intent(in)                    :: use_complex
    integer                               :: i,j
    !
    if(.not.use_complex)dense = real(dense,8)
    call sp_init_matrix(op,size(dense,1),size(dense,2))
    do i=1,size(dense,1)
       do j=1,size(dense,2)
          if(dense(i,j)==0d0)cycle
          if(use_complex)then
             call sp_insert_element(op,dense(i,j),i,j)
          else
             call sp_insert_element(op,real(dense(i,j),8),i,j)
          endif
       enddo
    enddo
  end subroutine prepare
end program factorized_mpi_kernels
