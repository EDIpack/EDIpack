program ed_mpi_primitives
  USE MPI
  USE ED_MPI
  USE ED_VARS_GLOBAL, only: DimPh
  USE ED_AUX_FUNX, only: scatter_ph=>scatter_vector_MPI,gather_ph=>gather_vector_MPI,&
       basis_ph=>scatter_basis_MPI,allgather_ph=>allgather_vector_MPI
  implicit none
  integer :: comm,np,rank,ierr,m,n
  !
  call MPI_Init(ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_split(MPI_COMM_WORLD,0,np-rank,comm,ierr)
  call MPI_Comm_rank(comm,rank,ierr)
  !
  ! Exercise empty, uneven and rectangular partitions in both orders.
  do m=1,2*np+1
     do n=1,2*np+1
        call check_transpose(m,n)
     enddo
  enddo
  call delete_transpose_MPI()
  call check_sections(1)
  call check_sections(3)
  if(rank==0)print *, "PASS ranks, shapes, section counts",np,(2*np+1)**2,2
  call MPI_Comm_free(comm,ierr)
  call MPI_Finalize(ierr)
  !
contains
  !
  subroutine check_transpose(m,n)
    integer,intent(in)     :: m,n
    integer                :: i,j,r,c,qrow,qcol
    real(8),allocatable    :: a(:,:),b(:,:),x(:),y(:)
    complex(8),allocatable :: z(:,:),w(:,:),u(:),v(:)
    !
    ! Compute the reference column ranges independently of ED_MPI.
    qrow = m/np+merge(1,0,rank<mod(m,np))
    qcol = n/np+merge(1,0,rank<mod(n,np))
    r = rank*(m/np)+min(rank,mod(m,np))
    c = rank*(n/np)+min(rank,mod(n,np))
    allocate(a(m,qcol),b(n,qrow),z(m,qcol),w(n,qrow))
    allocate(x(m*qcol),y(n*qrow),u(m*qcol),v(n*qrow))
    do j=1,qcol
       do i=1,m
          a(i,j) = i+m*(c+j-1)
       enddo
    enddo
    z = cmplx(a,-a-1,8)
    call vector_transpose_MPI(comm,m,n,a,b)
    call vector_transpose_MPI(comm,m,n,z,w)
    do j=1,qrow
       do i=1,n
          if(b(i,j)/=r+j+m*(i-1))error stop "wrong real transpose"
          if(w(i,j)/=cmplx(b(i,j),-b(i,j)-1,8))error stop "wrong complex transpose"
       enddo
    enddo
    !
    ! Use the flat NORMAL interface for the inverse.
    y = reshape(b,[size(b)])
    v = reshape(w,[size(w)])
    call vector_transpose_MPI(comm,n,m,y,x)
    call vector_transpose_MPI(comm,n,m,v,u)
    if(any(x/=reshape(a,[size(a)])))error stop "real round trip"
    if(any(u/=reshape(z,[size(z)])))error stop "complex round trip"
  end subroutine check_transpose


  subroutine check_sections(ns)
    integer,intent(in)     :: ns
    integer                :: i,j,l,n,k,ng,first
    real(8),allocatable    :: a(:,:),b(:,:),g(:),h(:)
    complex(8),allocatable :: z(:,:),w(:,:),u(:),v(:)
    !
    ! Unequal slices with zero entries on the last rank (np>1).
    DimPh = ns
    l = merge(rank+1,0,rank<np-1.or.np==1)
    n = max(1,np*(np-1)/2)
    first = rank*(rank+1)/2
    ng = merge(n*ns,0,rank==0)
    allocate(a(ng,2),b(l*ns,2),g(ng),h(n*ns))
    allocate(z(ng,2),w(l*ns,2),u(ng),v(n*ns))
    do j=1,2
       a(:,j) = [(i+j*n*ns,i=1,ng)]
    enddo
    z = cmplx(a,-a,8)
    call basis_ph(comm,a,b)
    call basis_ph(comm,z,w)
    do j=1,2
       do k=1,ns
          do i=1,l
             if(b(i+(k-1)*l,j)/=first+i+(k-1)*n+j*n*ns)error stop "basis order"
          enddo
       enddo
    enddo
    if(any(w/=cmplx(b,-b,8)))error stop "complex basis"
    call scatter_ph(comm,a(:,1),b(:,2))
    call scatter_ph(comm,z(:,1),w(:,2))
    if(any(b(:,2)/=b(:,1)).or.any(w(:,2)/=w(:,1)))error stop "scatter"
    call gather_ph(comm,b(:,1),g)
    call gather_ph(comm,w(:,1),u)
    if(any(g/=a(:,1)).or.any(u/=z(:,1)))error stop "gather"
    call allgather_ph(comm,b(:,1),h)
    call allgather_ph(comm,w(:,1),v)
    if(any(h/=[(i+n*ns,i=1,n*ns)]).or.any(v/=cmplx(h,-h,8)))error stop "allgather"
    if(ns==1)then
       call allgather_sections_MPI(comm,b(:,1),h)
       if(any(h/=[(i+n,i=1,n)]))error stop "default section count"
    endif
  end subroutine check_sections
end program ed_mpi_primitives
