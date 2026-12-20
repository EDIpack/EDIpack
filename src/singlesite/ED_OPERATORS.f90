MODULE ED_OPERATORS
  !:synopsis: Local Hamiltonians and tensor factors for one active sector.
  USE SF_CONSTANTS, only: zero,one
  USE ED_AUX_FUNX, only: c,cdg,binary_search
  USE ED_SPARSE_MATRIX, only: sp_insert_element
  USE ED_VARS_GLOBAL, only: sector_map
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
  ! Sample the local sparse payload once after each active build.
  ! Coupling holds optional phonon factors and may be unallocated.
  public :: profile_sector_storage
  !
  ! Accumulate replicated factors in initialized Op(size(MapF),
  ! size(MapI)) for sorted single-map Fock bases, without MPI.
  ! Left creates at site after applying source parity (+1 or -1).
  ! Right sums coeff(k)*c(Stride(k)+shift), skipping zero strides.
  ! Supply matching stride and coefficient vectors. Missing kets stop.
  !
  ! For normal pass MapI and MapF as the two sector_map arrays
  ! Left or Right from the source and target blocks. Up (1) runs
  ! fastest, Dw (2) includes the sign from all occupied Up modes.
  ! Op has one row per target state and one column per source state.
  ! Left takes (Op,MapI,MapF,site,ispin,parity), with parity from
  ! get_block_parity of the source Qleft. Right takes ispin instead
  ! of shift. Site and nonzero strides are one-based within spin
  ! ispin (1 Up, 2 Dw) on the corresponding side. No MPI calls.
  ! Invalid spin, parity, map shapes or CSR dimensions stop.
  interface build_left_creation
     module procedure build_left_creation_single
     module procedure build_left_creation_normal
  end interface
  interface build_right_bath
     module procedure build_right_bath_single
     module procedure build_right_bath_normal
  end interface
  public :: build_left_creation,build_right_bath
  ! Return one replicated CSR for sum_ab,s g_ph(a,b) d^+_as d_bs
  ! per left block. Nleft counts sites per spin including the impurity.
  ! Missing couplings or transitions outside the N or Sz block stop.
  ! Release each factor with sp_delete_matrix. No MPI calls.
  public :: build_displacement
contains
  subroutine profile_sector_storage(method,coupling)
    USE ED_PROFILING, only: profile_metric
    USE ED_VARS_GLOBAL, only: HXV_STORED,HXV_FACTORIZED,spH0,spH0d,spH0nd,&
         spH0ups,spH0dws,spH0_ph,spH0e_eph,spH0ph_eph
    integer,intent(in)                              :: method
    type(sparse_matrix_csr),allocatable,intent(in) :: coupling(:)
    integer(8)                                     :: nnz,bytes
    integer                                        :: q,j
    !
    nnz = 0
    bytes = 0
    select case(method)
    case(HXV_STORED)
       call count_matrix(spH0)
       call count_matrix(spH0d)
       call count_matrix(spH0nd)
       call count_matrix(spH0_ph)
       call count_matrix(spH0e_eph)
       call count_matrix(spH0ph_eph)
       if(allocated(spH0ups))then
          do q=1,size(spH0ups)
             call count_matrix(spH0ups(q))
             call count_matrix(spH0dws(q))
          enddo
       endif
       call profile_metric("stored_nnz",nnz)
       call profile_metric("stored_sparse_matrix_bytes",bytes)
    case(HXV_FACTORIZED)
       do q=1,size(Hleft)
          call count_matrix(Hleft(q))
          call count_matrix(Hright(q))
          do j=1,size(A,1)
             call count_matrix(A(j,q))
             call count_matrix(B(j,q))
          enddo
          if(allocated(coupling))call count_matrix(coupling(q))
       enddo
       call profile_metric("factorized_nnz",nnz)
       call profile_metric("factorized_operators_bytes",bytes)
    end select
    !
  contains
    subroutine count_matrix(mat)
      type(sparse_matrix_csr),intent(in) :: mat
      !
      if(.not.mat%status)return
      call count_rows(mat%row)
      if(mat%mpi)call count_rows(mat%loc)
    end subroutine count_matrix

    subroutine count_rows(rows)
      USE ED_SPARSE_MATRIX, only: sparse_row_csr
      type(sparse_row_csr),intent(in) :: rows(:)
      integer                         :: i
      !
      ! Stored entries include explicit zeros. Count both value types
      ! from their allocated lengths, including real NORMAL factors.
      do i=1,size(rows)
         associate(r=>rows(i))
           nnz = nnz+r%size
           bytes = bytes+int(r%size,8)*(storage_size(r%cols)/8)
           if(allocated(r%dvals))bytes = bytes+size(r%dvals,kind=8)*(storage_size(r%dvals)/8)
           if(allocated(r%cvals))bytes = bytes+size(r%cvals,kind=8)*(storage_size(r%cvals)/8)
         end associate
      enddo
    end subroutine count_rows
  end subroutine profile_sector_storage

  subroutine build_displacement(blocks,Nleft,G)
    USE ED_INPUT_VARS, only: Norb,g_ph
    USE ED_VARS_GLOBAL, only: Ns
    type(block),intent(in)                          :: blocks(:)
    integer,intent(in)                              :: Nleft
    type(sparse_matrix_csr),allocatable,intent(out) :: G(:)
    integer                                         :: q,s,a,b,i,j,m,k,l
    real(8)                                         :: sg1,sg2
    !
    if(Nleft<Norb.or.Nleft>Ns)error stop "build_displacement: invalid Nleft"
    if(.not.allocated(g_ph))error stop "build_displacement: missing g_ph"
    if(any(shape(g_ph)/=[Norb,Norb]))error stop "build_displacement: invalid g_ph"
    !
    ! Apply the hopping to ket i. Both spin channels preserve N and Sz.
    allocate(G(size(blocks)))
    do q=1,size(blocks)
       call sp_init_matrix(G(q),blocks(q)%DimLeft)
       associate(Map=>blocks(q)%Left(1)%map)
         do i=1,size(Map)
            m = Map(i)
            do s=0,Nleft,Nleft
               do b=1,Norb
                  if(.not.btest(m,s+b-1))cycle
                  call c(s+b,m,k,sg1)
                  do a=1,Norb
                     if(g_ph(a,b)==zero.or.btest(k,s+a-1))cycle
                     call cdg(s+a,k,l,sg2)
                     j = binary_search(Map,l)
                     if(j==0)error stop "build_displacement: missing ket"
                     call sp_insert_element(G(q),g_ph(a,b)*sg1*sg2,j,i)
                  enddo
               enddo
            enddo
         enddo
       end associate
    enddo
  end subroutine build_displacement

  subroutine build_left_creation_single(Op,MapI,MapF,site,parity)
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
  end subroutine build_left_creation_single

  subroutine build_right_bath_single(Op,MapI,MapF,shift,Stride,coeff)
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
  end subroutine build_right_bath_single
  !
  subroutine build_left_creation_normal(Op,MapI,MapF,site,ispin,parity)
    type(sparse_matrix_csr),intent(inout) :: Op
    type(sector_map),intent(in)           :: MapI(:),MapF(:)
    integer,intent(in)                    :: site,ispin,parity
    !
    ! Apply the full source parity before local creation.
    if(abs(parity)/=1)error stop "build_left_creation_normal: invalid parity"
    if(site<1.or.site>=bit_size(0))error stop "build_left_creation_normal: invalid site"
    call check_normal_pair(Op,MapI,MapF,ispin)
    !
    call insert_normal_factor(Op,MapI,MapF,ispin,site,one*parity,.true.)
  end subroutine build_left_creation_normal
  !
  subroutine build_right_bath_normal(Op,MapI,MapF,ispin,Stride,coeff)
    type(sparse_matrix_csr),intent(inout) :: Op
    type(sector_map),intent(in)           :: MapI(:),MapF(:)
    integer,intent(in)                    :: ispin,Stride(:)
    complex(8),intent(in)                 :: coeff(:)
    integer                               :: kp
    !
    ! Strides already refer to the right side within one spin.
    if(size(coeff)/=size(Stride))error stop "build_right_bath_normal: invalid coeff size"
    if(any(Stride<0.or.Stride>=bit_size(0)))error stop "build_right_bath_normal: invalid Stride"
    call check_normal_pair(Op,MapI,MapF,ispin)
    !
    do kp=1,size(Stride)
       if(Stride(kp)==0.or.coeff(kp)==zero)cycle
       call insert_normal_factor(Op,MapI,MapF,ispin,Stride(kp),coeff(kp),.false.)
    enddo
  end subroutine build_right_bath_normal
  !
  subroutine check_normal_pair(Op,MapI,MapF,ispin)
    type(sparse_matrix_csr),intent(in) :: Op
    type(sector_map),intent(in)        :: MapI(:),MapF(:)
    integer,intent(in)                 :: ispin
    integer                            :: s
    !
    if(ispin<1.or.ispin>2)error stop "check_normal_pair: invalid ispin"
    if(size(MapI)/=2.or.size(MapF)/=2)error stop "check_normal_pair: expected Up and Dw"
    do s=1,2
       if(.not.allocated(MapI(s)%map).or..not.allocated(MapF(s)%map))error stop "check_normal_pair: missing map"
       if(min(size(MapI(s)%map),size(MapF(s)%map))<1)error stop "check_normal_pair: empty map"
    enddo
    if(.not.Op%status)error stop "check_normal_pair: uninitialized Op"
    if(Op%Ncol/=size(MapI(1)%map)*size(MapI(2)%map))error stop "check_normal_pair: invalid Ncol"
    if(Op%Nrow/=size(MapF(1)%map)*size(MapF(2)%map))error stop "check_normal_pair: invalid Nrow"
    !
    ! The opposite spin retains its local index.
    s = 3-ispin
    if(size(MapI(s)%map)/=size(MapF(s)%map))error stop "check_normal_pair: opposite spin dimension"
    if(any(MapI(s)%map/=MapF(s)%map))error stop "check_normal_pair: opposite spin states"
  end subroutine check_normal_pair
  !
  subroutine insert_normal_factor(Op,MapI,MapF,ispin,site,coeff,create)
    type(sparse_matrix_csr),intent(inout) :: Op
    type(sector_map),intent(in)           :: MapI(:),MapF(:)
    integer,intent(in)                    :: ispin,site
    complex(8),intent(in)                 :: coeff
    logical,intent(in)                    :: create
    integer                               :: i,j,m,k,dupI,dupF,parity
    real(8)                               :: sg
    !
    ! Dw crosses all Up modes. Their number is fixed in this block.
    dupI = size(MapI(1)%map)
    dupF = size(MapF(1)%map)
    parity = 1
    if(ispin==2)parity = (-1)**popcnt(MapI(1)%map(1))
    !
    ! Search once per active-spin ket, then replicate over the other spin.
    do i=1,size(MapI(ispin)%map)
       m = MapI(ispin)%map(i)
       if(btest(m,site-1).eqv.create)cycle
       if(create)then
          call cdg(site,MapI(ispin)%map(i),m,sg)
       else
          call c(site,MapI(ispin)%map(i),m,sg)
       endif
       j = binary_search(MapF(ispin)%map,m)
       if(j==0)error stop "insert_normal_factor: missing target state"
       !
       if(ispin==1)then
          do k=0,size(MapI(2)%map)-1
             call sp_insert_element(Op,coeff*sg,j+k*dupF,i+k*dupI)
          enddo
       else
          do k=1,dupI
             call sp_insert_element(Op,coeff*sg*parity,k+(j-1)*dupF,k+(i-1)*dupI)
          enddo
       endif
    enddo
  end subroutine insert_normal_factor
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
