program factorized_kernels
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_init_matrix,sp_insert_element,sp_delete_matrix
  USE ED_SPARSE_MATRIX, only: sp_hconjg_matrix
  USE SF_LINALG, only: kronecker_product
  USE ED_FACTORIZED_HxV
  implicit none
  real(8),parameter :: tol=1d-12
  real(8)           :: err
  !
  err = 0d0
  call check(.false.)
  call check(.true.)
  if(.not.(err<1d-12))error stop "factorized kernels: incorrect product"
  print *, "Initial local and tensor checks",err
  call rectangular_suite(.false.)
  call rectangular_suite(.true.)
  call check_real_sector()
contains

  subroutine check_real_sector()
    USE ED_BLOCKS, only: block
    USE ED_OPERATORS, only: init_operators,delete_operators,Hleft,Hright,A,B,Nso
    type(block) :: blocks(2)
    real(8)     :: v(4),w(4),expected(4)
    integer     :: q
    integer     :: n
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
    n = 4
    v = [1d0,2d0,3d0,4d0]
    expected = [27d0,54d0,30d0,40d0]
    call init_factorized_HxV(blocks,is_complex=.false.)
    call apply_factorized_HxV(v,w)
    if(any(w/=expected))error stop "real sector"
    call spMatVec_factorized_d(n,v,w)
    if(any(w/=expected))error stop "real callback"
    call delete_factorized_HxV()
    call delete_factorized_HxV()
    call delete_operators()
    print *, "Real sector and callback passed"
  end subroutine check_real_sector

  subroutine check(use_complex)
    logical,intent(in)      :: use_complex
    type(sparse_matrix_csr) :: left,right
    complex(8)              :: x(10),y(12),ref(12),u(2,2),z(3,3),a(3,2),b(2,3)
    real(8)                 :: yr(12)
    integer                 :: i
    !
    ! Six input coefficients at offset 1. Local and rectangular
    ! outputs overlap, with distinct untouched guards on both ends.
    do i=1,size(x)
       x(i) = cmplx(i,2*i-1,8)
    enddo
    y = (2d0,-3d0)
    if(.not.use_complex)then
       x = real(x,8)
       y = real(y,8)
    endif
    ref = y
    yr = real(y,8)
    !
    u = 0d0
    z = 0d0
    u(1,2) = (1d0,2d0)
    u(2,1) = (-3d0,1d0)
    z(1,3) = (2d0,-1d0)
    z(3,2) = (-1d0,3d0)
    call prepare(left,u,use_complex)
    call prepare(right,z,use_complex)
    ref(2:7) = ref(2:7)+reshape(matmul(u,reshape(x(2:7),[2,3]))+&
         matmul(reshape(x(2:7),[2,3]),transpose(z)),[6])
    if(use_complex)then
       call apply_local_direct(left,right,1,x,y)
    else
       call apply_local_direct(left,right,1,real(x,8),yr)
       y = yr
    endif
    err = max(err,maxval(abs(y-ref)))
    call sp_delete_matrix(left)
    call sp_delete_matrix(right)
    !
    ! A(3,2) and B(2,3) give vec(A X B^T) = (B x A) vec(X).
    a = 0d0
    b = 0d0
    a(1,1) = (-2d0,1d0)
    a(3,2) = (1d0,-1d0)
    b(1,1) = (1d0,-3d0)
    b(1,3) = (2d0,1d0)
    b(2,2) = (-1d0,2d0)
    call prepare(left,a,use_complex)
    call prepare(right,b,use_complex)
    ref(4:9) = ref(4:9)+reshape(matmul(matmul(a,reshape(x(2:7),[2,3])),transpose(b)),[6])
    if(use_complex)then
       call apply_AxB_direct(left,right,3,1,x,y)
    else
       call apply_AxB_direct(left,right,3,1,real(x,8),yr)
       y = yr
    endif
    err = max(err,maxval(abs(y-ref)))
    call sp_delete_matrix(left)
    call sp_delete_matrix(right)
  end subroutine check

  subroutine rectangular_suite(use_complex)
    logical,intent(in) :: use_complex
    integer            :: lq,rq,lk,rk,mode,checks
    real(8)            :: errors(3)
    !
    ! Include unequal input/output lengths and all unit dimensions.
    checks = 0
    errors = 0d0
    do lq=1,4
       do rq=1,4
          do lk=1,4
             do rk=1,4
                do mode=1,4
                   call check_pair(lq,rq,lk,rk,mode,use_complex,checks,errors)
                enddo
             enddo
          enddo
       enddo
    enddo
    ! Large and small intermediate relative to both vector lengths.
    call check_pair(16,4,4,16,2,use_complex,checks,errors)
    call check_pair(4,16,16,4,2,use_complex,checks,errors)
    print *, "complex, pairs, max errors (dense, Kronecker, adjoint)",use_complex,checks,errors
  end subroutine rectangular_suite

  subroutine check_pair(lq,rq,lk,rk,mode,use_complex,checks,errors)
    integer,intent(in)     :: lq,rq,lk,rk,mode
    logical,intent(in)     :: use_complex
    integer,intent(inout)  :: checks
    real(8),intent(inout)  :: errors(3)
    type(sparse_matrix_csr) :: left,right,lh,rh
    complex(8) :: a(lk,lq),b(rk,rq),kron(lk*rk,lq*rq)
    complex(8) :: x(lq*rq),y(lk*rk),dense(lk*rk),ref(lk*rk),back(lq*rq)
    integer    :: i,j
    real(8)    :: delta(3)
    !
    ! Deterministic nonsymmetric factors. Mode 2 has empty rows
    ! and columns. Modes 3 and 4 suppress one factor at a time.
    do j=1,lq
       do i=1,lk
          a(i,j) = cmplx(sin(2d0*i+j),cos(3d0*j-i),8)
          if(mode==2.and.(mod(i,3)==0.or.mod(j,4)==0))a(i,j) = 0d0
       enddo
    enddo
    do j=1,rq
       do i=1,rk
          b(i,j) = cmplx(cos(i-4d0*j),sin(5d0*i+j),8)
          if(mode==2.and.(mod(i,4)==0.or.mod(j,3)==0))b(i,j) = 0d0
       enddo
    enddo
    if(mode==3)a = 0d0
    if(mode==4)b = 0d0
    call prepare(left,a,use_complex)
    call prepare(right,b,use_complex)
    call sp_hconjg_matrix(left,lh)
    call sp_hconjg_matrix(right,rh)
    !
    ! The left index runs fastest. Test every column of B x A
    ! with zero offsets and one dense input with nonzero offsets.
    if(use_complex)then
       kron = kronecker_product(b,a)
    else
       kron = kronecker_product(real(b,8),real(a,8))
    endif
    ! Negative controls on a non-square case with distinct factors.
    if(mode==1.and.all([lq,rq,lk,rk]==[2,3,4,2]))then
       if(maxval(abs(kron-kronecker_product(a,b)))<=tol)error stop "insensitive to factor order"
       if(use_complex)then
          if(maxval(abs(kron-kronecker_product(conjg(b),a)))<=tol)error stop "insensitive to conjugation"
       endif
    endif
    do j=0,size(x)
       if(j==0)then
          do i=1,size(x)
             x(i) = cmplx(sin(0.7d0*i),cos(1.3d0*i),8)
          enddo
          if(.not.use_complex)x = real(x,8)
       else
          x = 0d0
          x(j) = 1d0
       endif
       dense = reshape(matmul(matmul(a,reshape(x,[lq,rq])),transpose(b)),[lk*rk])
       ref = matmul(kron,x)
       call contract(left,right,x,y,use_complex,j==0)
       delta(1) = maxval(abs(y-dense))
       delta(2) = maxval(abs(y-ref))
       delta(3) = 0d0
       if(j==0)then
          ! Reverse factors already contain complex conjugation.
          call contract(lh,rh,ref,back,use_complex,.true.)
          delta(3) = maxval(abs(back-matmul(transpose(conjg(kron)),ref)))
       endif
       if(.not.all(delta<=tol))then
          print *, "lq,rq,lk,rk,mode,column,complex,errors",lq,rq,lk,rk,mode,j,use_complex,delta
          error stop "rectangular contraction mismatch"
       endif
       errors = max(errors,delta)
    enddo
    checks = checks+1
    call sp_delete_matrix(left)
    call sp_delete_matrix(right)
    call sp_delete_matrix(lh)
    call sp_delete_matrix(rh)
  end subroutine check_pair

  subroutine contract(left,right,x,y,use_complex,padded)
    type(sparse_matrix_csr),intent(in) :: left,right
    complex(8),intent(in)              :: x(:)
    complex(8),intent(out)             :: y(:)
    logical,intent(in)                 :: use_complex,padded
    integer                            :: src,dst,nrep,i
    complex(8)                         :: v(size(x)+5),w(size(y)+7),initial
    real(8)                            :: wr(size(w))
    !
    src = merge(2,0,padded)
    dst = merge(4,0,padded)
    nrep = merge(2,1,padded)
    initial = merge((0.25d0,-0.5d0),(0.25d0,0d0),use_complex)
    v = -31d0
    v(src+1:src+size(x)) = x
    w = initial
    wr = real(w,8)
    do i=1,nrep
       if(use_complex)then
          call apply_AxB_direct(left,right,dst,src,v,w)
       else
          call apply_AxB_direct(left,right,dst,src,real(v,8),wr)
          w = wr
       endif
    enddo
    if(any(w(:dst)/=initial).or.any(w(dst+size(y)+1:)/=initial))error stop "output guard overwritten"
    y = (w(dst+1:dst+size(y))-initial)/nrep
  end subroutine contract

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
end program factorized_kernels
