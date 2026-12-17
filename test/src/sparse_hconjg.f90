program sparse_hconjg
  USE ED_SPARSE_MATRIX
  implicit none
  type(sparse_matrix_csr) :: A,B,C
  real(8)                 :: D(3,5),Dt(5,3),Dback(3,5)
  complex(8)              :: Z(5,3),Zt(3,5),Zback(5,3)
  integer                 :: i,j
  !
  ! Unsorted input, empty rows and columns, and a stored zero.
  D = 0d0
  D(1,5) = 2d0
  D(1,2) = -3d0
  D(3,5) = 4d0
  call sp_init_matrix(A,3,5)
  call sp_insert_element(A,D(1,5),1,5)
  call sp_insert_element(A,D(1,2),1,2)
  call sp_insert_element(A,D(3,5),3,5)
  call sp_insert_element(A,0d0,3,1)
  call sp_hconjg_matrix(A,B)
  call sp_delete_matrix(A)
  call check_rows(B,5,3,4)
  ! The real dump accumulates into the supplied array.
  Dt = 0d0
  Dback = 0d0
  call sp_dump_matrix(B,Dt)
  call sp_hconjg_matrix(B,C)
  call sp_dump_matrix(C,Dback)
  if(any(Dt/=transpose(D)).or.any(Dback/=D))error stop "real adjoint"
  !
  ! Reuse both real destinations for complex matrices of different shapes.
  Z = (0d0,0d0)
  Z(1,3) = (2d0,-4d0)
  Z(3,1) = (-1d0,3d0)
  Z(5,3) = (0d0,7d0)
  call sp_init_matrix(A,5,3)
  do i=1,5
     do j=3,1,-1
        if(abs(Z(i,j))>0d0)call sp_insert_element(A,Z(i,j),i,j)
     enddo
  enddo
  call sp_hconjg_matrix(A,B)
  call sp_delete_matrix(A)
  call check_rows(B,3,5,3)
  call sp_dump_matrix(B,Zt)
  call sp_hconjg_matrix(B,C)
  call sp_dump_matrix(C,Zback)
  if(any(Zt/=conjg(transpose(Z))).or.any(Zback/=Z))error stop "complex adjoint"
  !
  call sp_init_matrix(A,3,5)
  call sp_hconjg_matrix(A,B)
  call check_rows(B,5,3,0)
  Dt = 0d0
  call sp_dump_matrix(B,Dt)
  if(any(Dt/=0d0))error stop "empty adjoint"
  call sp_delete_matrix(A)
  call sp_delete_matrix(B)
  call sp_delete_matrix(C)
  print *, "Sparse adjoint checks passed"
contains
  subroutine check_rows(H,nrow,ncol,nnz)
    type(sparse_matrix_csr),intent(in) :: H
    integer,intent(in)                 :: nrow,ncol,nnz
    integer                            :: k,n
    !
    if(H%Nrow/=nrow.or.H%Ncol/=ncol)error stop "shape"
    if(sum(H%row%size)/=nnz)error stop "nnz"
    do k=1,nrow
       n = H%row(k)%size
       if(n<2)cycle
       if(any(H%row(k)%cols(2:n)<=H%row(k)%cols(1:n-1)))error stop "column order"
    enddo
  end subroutine check_rows
end program sparse_hconjg
