  subroutine CALLBACK(Nloc,v,Hv)
    integer :: Nloc
    SCALAR  :: v(Nloc),Hv(Nloc)
    !
    call APPLY_PROC(v,Hv)
  end subroutine CALLBACK

  subroutine APPLY_PROC(v,Hv)
    SCALAR,contiguous,intent(in) :: v(:)
    SCALAR,intent(out)           :: Hv(:)
    integer                      :: q,k,it
    !
    if(.not.allocated(SCRATCH).or..not.allocated(Target).or..not.allocated(mpiDim))&
         error stop "apply_factorized_HxV_MPI: inactive sector or wrong arithmetic"
    if(size(Target,2)/=mpi_blocks.or.size(mpiDim)/=mpi_blocks)&
         error stop "apply_factorized_HxV_MPI: changed sector"
    if(size(v)/=mpiVecDim.or.size(Hv)/=mpiVecDim)error stop "apply_factorized_HxV_MPI: local size"
    !
    ! Never skip an empty input rank. It may own transposed columns.
    Hv = 0
    do q=1,mpi_blocks
       call KERNEL_PROC(HL(q),HR(q),q,q,v,Hv,.true.,SCRATCH)
       do it=1,Nterms
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          call KERNEL_PROC(A(it,q),B(it,q),k,q,v,Hv,.false.,SCRATCH)
       enddo
    enddo
  end subroutine APPLY_PROC

  subroutine LOCAL_PROC(Hleft,Hright,q,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: q
    SCALAR,contiguous,intent(in)       :: v(:)
    SCALAR,intent(inout)               :: Hv(:)
    SCALAR,allocatable                 :: tmp(:,:)
    !
    call check_factor(Hleft,IS_COMPLEX)
    call check_factor(Hright,IS_COMPLEX)
    allocate(tmp(workspace_size(Hleft,Hright,q,q),2))
    call KERNEL_PROC(Hleft,Hright,q,q,v,Hv,.true.,tmp)
  end subroutine LOCAL_PROC

  subroutine TENSOR_PROC(Aop,Bop,k,q,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: k,q
    SCALAR,contiguous,intent(in)       :: v(:)
    SCALAR,intent(inout)               :: Hv(:)
    SCALAR,allocatable                 :: tmp(:,:)
    !
    call check_factor(Aop,IS_COMPLEX)
    call check_factor(Bop,IS_COMPLEX)
    allocate(tmp(workspace_size(Aop,Bop,k,q),2))
    call KERNEL_PROC(Aop,Bop,k,q,v,Hv,.false.,tmp)
  end subroutine TENSOR_PROC

  subroutine KERNEL_PROC(Aop,Bop,k,q,v,Hv,local,work)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: k,q
    SCALAR,contiguous,target,intent(in) :: v(:)
    SCALAR,intent(inout)               :: Hv(:)
    logical,intent(in)                 :: local
    SCALAR,pointer                     :: src(:,:)
    SCALAR,contiguous,target,intent(inout) :: work(:,:)
    SCALAR,pointer                     :: C(:,:),Ct(:,:),Z(:,:),W(:,:)
    integer                            :: lq,rq,lk,rk,nr,nl,group,i,j,p,col,base
    !
    lq = Aop%Ncol
    rq = Bop%Ncol
    lk = Aop%Nrow
    rk = Bop%Nrow
    if(size(v)/=mpiVecDim.or.size(Hv)/=mpiVecDim)error stop "contract_MPI: wrong local size"
    !
    ! The intermediate has the rows of k and the columns of q.
    nr = mpiDimRight(q)
    nl = mpiDimLeft(k)
    group = merge(k,q,mpiNactive(k)>=mpiNactive(q))
    base = mpiOffset(q)
    src(1:lq,1:nr) => v(base+1:base+lq*nr)
    !
    ! Add Hleft V directly, or form C = Aop V for the tensor product.
    if(.not.local)then
       C(1:lk,1:nr) => work(1:lk*nr,1)
       C = 0
    endif
    do j=1,nr
       if(local)base = mpiOffset(k)+(j-1)*lk
       do i=1,lk
          do p=1,Aop%row(i)%size
             col = Aop%row(i)%cols(p)
             if(local)then
                Hv(base+i) = Hv(base+i)+Aop%row(i)%VALUES(p)*src(col,j)
             else
                C(i,j) = C(i,j)+Aop%row(i)%VALUES(p)*src(col,j)
             endif
          enddo
       enddo
    enddo
    !
    ! Transpose V or C. A rank with no input columns can receive rows.
    Ct(1:rq,1:nl) => work(1:rq*nl,2)
    if(local)then
       call vector_transpose_MPI(mpiBlockComm(q),lk,rq,src,Ct,mpiBlockParent)
    else
       call vector_transpose_MPI(mpiBlockComm(group),lk,rq,C,Ct,mpiBlockParent)
       nullify(C)
    endif
    !
    ! Multiply by Hright or Bop on local columns of the transpose.
    Z(1:rk,1:nl) => work(1:rk*nl,1)
    Z = 0
    do j=1,nl
       do i=1,rk
          do p=1,Bop%row(i)%size
             col = Bop%row(i)%cols(p)
             Z(i,j) = Z(i,j)+Bop%row(i)%VALUES(p)*Ct(col,j)
          enddo
       enddo
    enddo
    nullify(Ct)
    !
    ! Restore the destination layout and accumulate without conjugation.
    W(1:lk,1:mpiDimRight(k)) => work(1:lk*mpiDimRight(k),2)
    call vector_transpose_MPI(mpiBlockComm(k),rk,lk,Z,W,mpiBlockParent)
    do j=1,mpiDimRight(k)
       base = mpiOffset(k)+(j-1)*lk
       Hv(base+1:base+lk) = Hv(base+1:base+lk)+W(:,j)
    enddo
  end subroutine KERNEL_PROC
