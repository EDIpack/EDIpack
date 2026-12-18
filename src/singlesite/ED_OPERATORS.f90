MODULE ED_OPERATORS
  !:synopsis: Local Hamiltonians and tensor factors for one active sector.
  USE SF_CONSTANTS, only: zero,one
  USE ED_AUX_FUNX, only: c,cdg,binary_search
  USE ED_SPARSE_MATRIX, only: sp_insert_element
  USE ED_BLOCKS, only: block,get_block_index
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_init_matrix,sp_delete_matrix,sp_hconjg_matrix
  implicit none
  private
  !
  integer,public,protected                          :: Nso=0,Nterms=0
  integer,allocatable,public,protected               :: Target(:,:)
  type(sparse_matrix_csr),allocatable,public         :: Hleft(:),Hright(:)
  type(sparse_matrix_csr),allocatable,public         :: A(:,:),B(:,:)
  !
  ! Replace the active sector using complementary blocks(:), Norb>0
  ! and mode normal (total up/down), superc or nonsu2 (N only).
  ! Hleft/Hright have one slot per block. A, B and Target have shape
  ! (4*Norb,size(blocks)). Target(it,q)=k maps source q to output k,
  ! or zero for a forbidden transition. No sparse rows allocated yet.
  ! All routines operate on replicated data without MPI communication.
  ! Invalid charges, dimensions, indices or setup order stop execution.
  public :: init_operators
  ! Allocate square factors for the same blocks, once per setup.
  public :: init_local_operators
  ! Allocate one allowed direct pair for spin-orbital io (up then down)
  ! and source q. Rows refer to k, columns to q. Fill A with d^dag P_L
  ! and B with the weighted bath operator. Unused pairs stay unset.
  public :: init_operator_pair
  ! Replace reverse factors at (io+Nso,k) by the two adjoints.
  public :: build_operator_adjoints
  ! Return +/-1 for a two-component charge, including scalar [Q,0].
  public :: get_block_parity
  ! Release all owned rows and containers, including partial setups.
  public :: delete_operators
  !
  ! Accumulate replicated factors in initialized Op(size(MapF),
  ! size(MapI)) for sorted single-map Fock bases, without MPI.
  ! Left creates at site after applying source parity (+1 or -1).
  ! Right sums coeff(k)*c(Stride(k)+shift), skipping zero strides.
  ! Supply matching stride and coefficient vectors. Missing kets stop.
  public :: build_left_creation,build_right_bath
contains
  subroutine build_left_creation(Op,MapI,MapF,site,parity)
    type(sparse_matrix_csr),intent(inout) :: Op
    integer,intent(in)                    :: MapI(:),MapF(:),site,parity
    integer                               :: i,j,m
    real(8)                               :: sg
    !
    ! Act on source columns. The parity acts before creation.
    do i=1,size(MapI)
       if(btest(MapI(i),site-1))cycle
       call cdg(site,MapI(i),m,sg)
       j = binary_search(MapF,m)
       if(j==0)error stop "build_left_creation: missing target state"
       call sp_insert_element(Op,one*parity*sg,j,i)
    enddo
  end subroutine build_left_creation

  subroutine build_right_bath(Op,MapI,MapF,shift,Stride,coeff)
    type(sparse_matrix_csr),intent(inout) :: Op
    integer,intent(in)                    :: MapI(:),MapF(:),shift,Stride(:)
    complex(8),intent(in)                 :: coeff(:)
    integer                               :: i,j,m,kp,site
    real(8)                               :: sg
    !
    if(size(coeff)/=size(Stride))error stop "build_right_bath: invalid coeff size"
    ! Sum the active right levels into one factor per spin-orbital.
    do kp=1,size(Stride)
       if(Stride(kp)==0.or.coeff(kp)==zero)cycle
       site = Stride(kp)+shift
       do i=1,size(MapI)
          if(.not.btest(MapI(i),site-1))cycle
          call c(site,MapI(i),m,sg)
          j = binary_search(MapF,m)
          if(j==0)error stop "build_right_bath: missing target state"
          call sp_insert_element(Op,coeff(kp)*sg,j,i)
       enddo
    enddo
  end subroutine build_right_bath
  !
  subroutine init_operators(blocks,Norb,ed_mode)
    type(block),dimension(:),intent(in) :: blocks
    integer,intent(in)                  :: Norb
    character(len=*),intent(in)         :: ed_mode
    integer                             :: nblocks,q,k,ispin,first,last
    integer,dimension(2)                :: total,delta
    integer,dimension(2,2)              :: change
    !
    ! Charge increments for creation on the left.
    if(Norb<1)error stop "init_operators: invalid Norb"
    nblocks = size(blocks)
    if(nblocks==0)error stop "init_operators: empty blocks"
    change(:,1) = [1,0]
    select case(ed_mode)
    case("normal")
       change(:,2) = [0,1]
    case("superc")
       change(:,2) = [-1,0]
    case("nonsu2")
       change(:,2) = [1,0]
    case default
       error stop "init_operators: invalid ed_mode"
    end select
    !
    total = blocks(1)%Qleft+blocks(1)%Qright
    do q=1,nblocks
       if(min(blocks(q)%DimLeft,blocks(q)%DimRight)<1)error stop "init_operators: invalid block dimensions"
       if(any(blocks(q)%Qleft+blocks(q)%Qright/=total))error stop "init_operators: inconsistent total charge"
       if(get_block_index(blocks,blocks(q)%Qleft)/=q)error stop "init_operators: duplicate block charge"
       if(ed_mode/="normal".and.any([blocks(q)%Qleft(2),blocks(q)%Qright(2)]/=0))&
            error stop "init_operators: expected scalar charges"
    enddo
    !
    ! Keep both physical spins even for spin-independent bath parameters.
    call delete_operators()
    Nso = 2*Norb
    Nterms = 2*Nso
    allocate(Hleft(nblocks),Hright(nblocks))
    allocate(A(Nterms,nblocks),B(Nterms,nblocks),Target(Nterms,nblocks))
    Target = 0
    !
    ! All orbitals of a given spin have the same target charge.
    do ispin=1,2
       delta = change(:,ispin)
       first = (ispin-1)*Norb+1
       last  = ispin*Norb
       do q=1,nblocks
          k = get_block_index(blocks,blocks(q)%Qleft+delta)
          if(k==0)cycle
          Target(first:last,q) = k
          Target(first+Nso:last+Nso,k) = q
       enddo
    enddo
  end subroutine init_operators
  !
  subroutine init_local_operators(blocks)
    type(block),dimension(:),intent(in) :: blocks
    integer                             :: k
    !
    if(.not.allocated(Target))error stop "init_local_operators: no active sector"
    if(size(blocks)/=size(Target,2))error stop "init_local_operators: invalid blocks size"
    if(any(Hleft%status).or.any(Hright%status))error stop "init_local_operators: already initialized"
    !
    do k=1,size(blocks)
       call sp_init_matrix(Hleft(k),blocks(k)%DimLeft)
       call sp_init_matrix(Hright(k),blocks(k)%DimRight)
    enddo
  end subroutine init_local_operators
  !
  subroutine init_operator_pair(blocks,io,q)
    type(block),dimension(:),intent(in) :: blocks
    integer,intent(in)                  :: io,q
    integer                             :: k
    !
    if(.not.allocated(Target))error stop "init_operator_pair: no active sector"
    if(size(blocks)/=size(Target,2))error stop "init_operator_pair: invalid blocks size"
    if(io<1.or.io>Nso)error stop "init_operator_pair: invalid io"
    if(q<1.or.q>size(blocks))error stop "init_operator_pair: invalid q"
    k = Target(io,q)
    if(k==0)error stop "init_operator_pair: forbidden transition"
    if(A(io,q)%status.or.B(io,q)%status)error stop "init_operator_pair: already initialized"
    !
    call sp_init_matrix(A(io,q),blocks(k)%DimLeft,blocks(q)%DimLeft)
    call sp_init_matrix(B(io,q),blocks(k)%DimRight,blocks(q)%DimRight)
  end subroutine init_operator_pair
  !
  subroutine build_operator_adjoints()
    integer :: io,q,k
    !
    if(.not.allocated(Target))error stop "build_operator_adjoints: no active sector"
    do q=1,size(Target,2)
       do io=1,Nso
          if(A(io,q)%status.neqv.B(io,q)%status)error stop "build_operator_adjoints: incomplete pair"
          if(.not.A(io,q)%status)cycle
          k = Target(io,q)
          if(k==0)error stop "build_operator_adjoints: forbidden transition"
          call sp_hconjg_matrix(A(io,q),A(io+Nso,k))
          call sp_hconjg_matrix(B(io,q),B(io+Nso,k))
       enddo
    enddo
  end subroutine build_operator_adjoints
  !
  pure integer function get_block_parity(QN) result(parity)
    integer,dimension(2),intent(in) :: QN
    !
    parity = merge(1,-1,modulo(sum(QN),2)==0)
  end function get_block_parity
  !
  subroutine delete_operators()
    integer :: q,it
    !
    if(.not.allocated(Target))return
    ! Release pointer-owned rows before dropping the matrix arrays.
    do q=1,size(Target,2)
       call sp_delete_matrix(Hleft(q))
       call sp_delete_matrix(Hright(q))
       do it=1,Nterms
          call sp_delete_matrix(A(it,q))
          call sp_delete_matrix(B(it,q))
       enddo
    enddo
    deallocate(Hleft,Hright,A,B,Target)
    Nso = 0
    Nterms = 0
  end subroutine delete_operators
END MODULE ED_OPERATORS
