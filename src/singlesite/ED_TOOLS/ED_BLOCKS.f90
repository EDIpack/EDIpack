MODULE ED_BLOCKS
  !:synopsis: Electronic sector decomposition across a contiguous cut.
  !
  USE ED_INPUT_VARS
  USE ED_VARS_GLOBAL, parent=>mpiBlockParent
  USE ED_AUX_FUNX
  USE ED_SECTOR
  USE ED_SETUP, binomial=>get_normal_sector_dimension
  USE ED_PROFILING
  USE MPI
  USE ED_MPI
  implicit none
  private
  !
  ! Each block pairs complementary charges. Scalar charges use
  ! [Q,0]. Normal uses [Nup,Ndw] and separate up/down maps.
  ! Offset counts preceding coefficients, with the left index fast.
  type,public :: block
     integer,dimension(2)                      :: Qleft=0
     integer,dimension(2)                      :: Qright=0
     integer                                   :: DimLeft=0
     integer                                   :: DimRight=0
     integer                                   :: Offset=0
     type(sector_map),dimension(:),allocatable :: Left
     type(sector_map),dimension(:),allocatable :: Right
  end type block
  !
  interface fock_to_blocks
     module procedure pack_d,pack_c
  end interface
  !
  interface blocks_to_fock
     module procedure unpack_d,unpack_c
  end interface
  !
  ! mpiVecDim and offsets refer to one electronic slice. Transfers
  ! concatenate Nph+1 slices on each rank, phonon index slowest.
  !
  integer             :: nproc=0
  integer             :: rank_id
  integer,allocatable :: left(:)
  integer,allocatable :: right(:)
  integer,allocatable :: offset(:)
  !
  interface scatter_blocks_MPI
     module procedure scatter_d,scatter_c
  end interface
  interface gather_blocks_MPI
     module procedure gather_d,gather_c
  end interface
  interface restore_block_state
     module procedure restore_state_d,restore_state_c
  end interface
  interface scatter_fock_MPI
     module procedure scatter_fock_d,scatter_fock_c
  end interface
  interface gather_fock_MPI
     module procedure gather_fock_d,gather_fock_c
  end interface


  ! Build replicated electronic blocks for sector isector.
  ! Nleft includes the impurity and Nleft+Nright must equal Ns.
  ! Return blocks(:) in increasing left charge order (up fast
  ! in NORMAL), with zero-based electronic offsets and local maps.
  ! Invalid cuts, charges or inconsistent dimensions stop the build.
  public :: build_blocks
  ! Release all maps and blocks. Safe on an unallocated array.
  public :: delete_blocks
  ! Return the one-based index of Qleft(2), or zero if absent.
  public :: get_block_index
  ! Return perm(basis%Dim) in block order, oscillator index last.
  ! abs(perm(i)) is the Fock index and its sign is the fermion parity.
  public :: build_block_permutation
  ! Convert distinct full real or complex vectors of length size(perm).
  public :: fock_to_blocks
  public :: blocks_to_fock
  !
  ! Scatter (perm,global,local) or gather (perm,local,global).
  ! On rank zero global is in Fock order and perm spans all slices.
  ! Pass empty global and perm on other active ranks. Each local
  ! vector has mpiVecDim*(Nph+1) entries. Size mismatches stop.
  public :: scatter_fock_MPI
  public :: gather_fock_MPI
  ! Collective scatter(global,local) and gather(local,global) on parent.
  ! Global is in serial block order on rank zero and empty elsewhere.
  public :: scatter_blocks_MPI,gather_blocks_MPI
  ! Local planning on replicated blocks. Return the largest prefix of
  ! up to np ranks with at least required coefficients each, or zero.
  ! dmin,dmax are extrema at that size, both zero for no feasible group.
  public :: plan_blocks_MPI
  ! Select an active prefix of parent with at least required local
  ! coefficients per rank. Return [Nleft,active] on all ranks and
  ! MPI_COMM_NULL outside the prefix. Release before freeing parent.
  public :: open_blocks_MPI,close_blocks_MPI
  ! Root only, after gathering native rank chunks with gather_vector_MPI.
  ! Recover one real or complex Fock vector in place from saved [Nleft,active].
  ! Independent of the current sector communicator and input cut.
  public :: restore_block_state
  ! init_blocks_MPI(blocks,comm) collectively replaces the layout for
  ! identical, ordered blocks on a borrowed sector communicator.
  ! mpiDimRight and mpiDimLeft count local columns of V and transpose(V).
  ! mpiDim and mpiDimT count local coefficients in those two layouts.
  ! mpiOffset counts preceding local coefficients in V, mpiVecDim is
  ! their total. No sector maps are copied. Invalid layouts stop.
  ! Call delete_blocks_MPI collectively before releasing comm or MPI.
  public :: init_blocks_MPI,delete_blocks_MPI
  ! Check global dimensions against the active layout on this rank.
  public :: check_block_MPI
  public :: mpiVecDim
  public :: mpiDimLeft,mpiDimRight
  public :: mpiDim
  public :: mpiDimT
  public :: mpiOffset
  public :: mpiNactive,mpiBlockComm


contains


  !####################################################################
  ! Electronic blocks and charge maps
  !####################################################################

  subroutine build_blocks(isector,Nleft,Nright,blocks)
    integer,intent(in)                               :: isector,Nleft,Nright
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer                                          :: Q,nel
    !
    ! Check the electronic sector and cut before allocating maps.
    if(Nleft<Norb.or.Nleft<1.or.Nleft>Ns)error stop "build_blocks: invalid Nleft"
    if(Nright/=Ns-Nleft)error stop "build_blocks: invalid Nright"
    if(.not.allocated(getDim))error stop "build_blocks: getDim not initialized"
    if(isector<1.or.isector>size(getDim))error stop "build_blocks: invalid isector"
    if(Nph<0)error stop "build_blocks: invalid Nph"
    if(mod(getDim(isector),Nph+1)/=0)error stop "build_blocks: invalid sector dimension"
    nel = getDim(isector)/(Nph+1)
    !
    select case(ed_mode)
    case("normal")
      if(.not.ed_total_ud)error stop "build_blocks: normal requires ed_total_ud=T"
      if(Ns_ud/=1.or.Ns_orb/=Ns)error stop "build_blocks: invalid normal setup"
      if(Ns>=bit_size(0))error stop "build_blocks: Ns exceeds normal Fock code capacity"
      call build_blocks_normal(isector,Nleft,Nright,nel,blocks)
      !
    case("superc")
      if(.not.allocated(getSz))error stop "build_blocks: getSz not initialized"
      if(isector>size(getSz))error stop "build_blocks: missing sector charge"
      if(Ns>(bit_size(0)-1)/2)error stop "build_blocks: Ns exceeds superc Fock code capacity"
      !
      Q = getSz(isector)
      if(Q < -Ns.or.Q>Ns)error stop "build_blocks: invalid Sz"
      call build_blocks_superc(Q,Nleft,Nright,nel,blocks)
      !

    case("nonsu2")
      if(.not.allocated(getN))error stop "build_blocks: getN not initialized"
      if(isector>size(getN))error stop "build_blocks: missing sector charge"
      if(Ns>(bit_size(0)-1)/2)error stop "build_blocks: Ns exceeds nonsu2 Fock code capacity"
      !
      Q = getN(isector)
      if(Q<0.or.Q>2*Ns)error stop "build_blocks: invalid N"
      call build_blocks_nonsu2(Q,Nleft,Nright,nel,blocks)
      !
    case default
      error stop "build_blocks: unsupported ed_mode"
    end select
  end subroutine build_blocks


  subroutine build_blocks_normal(isector,Nleft,Nright,Dim,blocks)
    integer,intent(in)                              :: isector,Nleft,Nright,Dim
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer,dimension(2)                            :: Q,qmin,qmax,dimsL,dimsR
    integer                                         :: up,dw,k,offset,spin
    !
    ! Restrict each spin count to the capacity of both sides.
    call get_Nup(isector,Q(1:1))
    call get_Ndw(isector,Q(2:2))
    if(any(Q<0.or.Q>Ns))error stop "build_blocks_normal: invalid charges"
    qmin = max(0,Q-Nright)
    qmax = min(Nleft,Q)
    allocate(blocks(product(qmax-qmin+1)))
    !
    ! Keep Up fast in both the block list and the local bases.
    k = 0
    offset = 0
    do dw=qmin(2),qmax(2)
      do up=qmin(1),qmax(1)
        k = k+1
        associate(b=>blocks(k))
          b%Qleft  = [up,dw]
          b%Qright = Q-b%Qleft
          b%Offset = offset
          !
          ! Each spin has one vacuum state on an empty side.
          do spin=1,2
            dimsL(spin) = binomial(Nleft,b%Qleft(spin))
            dimsR(spin) = binomial(Nright,b%Qright(spin))
          enddo
          if(any(dimsL<1).or.any(dimsR<1))error stop "build_blocks_normal: invalid map dimensions"
          if(dimsL(1)>huge(Dim)/dimsL(2).or.dimsR(1)>huge(Dim)/dimsR(2))&
               error stop "build_blocks_normal: dimension overflow"
          b%DimLeft  = product(dimsL)
          b%DimRight = product(dimsR)
          if(b%DimLeft>(Dim-offset)/b%DimRight)error stop "build_blocks_normal: sector overflow"
          offset = offset+b%DimLeft*b%DimRight
          !
          ! Keep separate up and down maps on each side.
          allocate(b%Left(2),b%Right(2))
          call map_allocate(b%Left,dimsL)
          call map_allocate(b%Right,dimsR)
          do spin=1,2
            call fill_number_map(Nleft,b%Qleft(spin),b%Left(spin)%map)
            call fill_number_map(Nright,b%Qright(spin),b%Right(spin)%map)
          enddo
        end associate
      enddo
    enddo
    if(offset/=Dim)error stop "build_blocks_normal: inconsistent sector dimension"
  end subroutine build_blocks_normal
  !
  subroutine build_blocks_superc(Q,Nleft,Nright,Dim,blocks)
    integer,intent(in)                              :: Q,Nleft,Nright,Dim
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer                                         :: qmin,qmax,ql,qr,k,offset
    !
    ! Intersect the two charge ranges. A down hole contributes
    ! the same unit as an up electron to Nside + Sz.
    qmin = max(-Nleft,Q-Nright)
    qmax = min( Nleft,Q+Nright)
    allocate(blocks(qmax-qmin+1))
    offset = 0
    do k=1,size(blocks)
      ql = qmin+k-1
      qr = Q-ql
      associate(b=>blocks(k))
        b%Qleft    = [ql,0]
        b%Qright   = [qr,0]
        b%DimLeft  = binomial(2*Nleft,Nleft+ql)
        b%DimRight = binomial(2*Nright,Nright+qr)
        b%Offset   = offset
        if(min(b%DimLeft,b%DimRight)<1)error stop "build_blocks_superc: invalid map dimensions"
        if(b%DimLeft>(Dim-offset)/b%DimRight)error stop "build_blocks_superc: sector overflow"
        offset = offset+b%DimLeft*b%DimRight
        !
        ! Keep local bases only. No array of global product states.
        allocate(b%Left(1),b%Right(1))
        call map_allocate(b%Left,[b%DimLeft])
        call map_allocate(b%Right,[b%DimRight])
        call fill_superc_map(Nleft,ql,b%Left(1)%map)
        call fill_superc_map(Nright,qr,b%Right(1)%map)
      end associate
    enddo
    if(offset/=Dim)error stop "build_blocks_superc: inconsistent sector dimension"
  end subroutine build_blocks_superc
  !
  subroutine fill_superc_map(nlevels,charge,map)
    integer,intent(in)               :: nlevels,charge
    integer,dimension(:),intent(out) :: map
    integer                          :: count
    ! Visit the most significant bits first, empty before occupied.
    ! Prune prefixes whose remaining bits cannot supply the charge.
    count = 0
    call visit(2*nlevels,charge,0)
    if(count/=size(map))error stop "fill_superc_map: inconsistent map size"
  contains
    recursive subroutine visit(nbits,remaining,state)
      integer,intent(in) :: nbits,remaining,state
      integer            :: weight
      !
      if(remaining < -max(0,nbits-nlevels))return
      if(remaining > min(nbits,nlevels))return
      if(nbits==0)then
        count = count+1
        map(count) = state
        return
      endif
      !
      weight = merge(1,-1,nbits<=nlevels)
      call visit(nbits-1,remaining,state)
      call visit(nbits-1,remaining-weight,ibset(state,nbits-1))
    end subroutine visit
  end subroutine fill_superc_map
  !
  subroutine build_blocks_nonsu2(Q,Nleft,Nright,Dim,blocks)
    integer,intent(in)                              :: Q,Nleft,Nright,Dim
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer                                         :: qmin,qmax,ql,qr,k,offset
    !
    ! Both spins contribute one particle per occupied level.
    qmin = max(0,Q-2*Nright)
    qmax = min(2*Nleft,Q)
    allocate(blocks(qmax-qmin+1))
    offset = 0
    do k=1,size(blocks)
      ql = qmin+k-1
      qr = Q-ql
      associate(b=>blocks(k))
        b%Qleft    = [ql,0]
        b%Qright   = [qr,0]
        b%DimLeft  = binomial(2*Nleft,ql)
        b%DimRight = binomial(2*Nright,qr)
        b%Offset   = offset
        if(min(b%DimLeft,b%DimRight)<1)error stop "build_blocks_nonsu2: invalid map dimensions"
        if(b%DimLeft>(Dim-offset)/b%DimRight)error stop "build_blocks_nonsu2: sector overflow"
        offset = offset+b%DimLeft*b%DimRight
        !
        ! Keep local bases only. No array of global product states.
        allocate(b%Left(1),b%Right(1))
        call map_allocate(b%Left,[b%DimLeft])
        call map_allocate(b%Right,[b%DimRight])
        call fill_number_map(2*Nleft,ql,b%Left(1)%map)
        call fill_number_map(2*Nright,qr,b%Right(1)%map)
      end associate
    enddo
    if(offset/=Dim)error stop "build_blocks_nonsu2: inconsistent sector dimension"
  end subroutine build_blocks_nonsu2
  !
  subroutine fill_number_map(nlevels,charge,map)
    integer,intent(in)               :: nlevels,charge
    integer,dimension(:),intent(out) :: map
    integer                          :: count
    ! Visit the most significant bits first, empty before occupied.
    ! Prune prefixes whose remaining bits cannot supply the charge.
    count = 0
    call visit(nlevels,charge,0)
    if(count/=size(map))error stop "fill_number_map: inconsistent map size"
  contains
    recursive subroutine visit(nbits,remaining,state)
      integer,intent(in) :: nbits,remaining,state
      !
      if(remaining<0.or.remaining>nbits)return
      if(nbits==0)then
        count = count+1
        map(count) = state
        return
      endif
      !
      call visit(nbits-1,remaining,state)
      call visit(nbits-1,remaining-1,ibset(state,nbits-1))
    end subroutine visit
  end subroutine fill_number_map
  !
  integer function get_block_index(blocks,Qleft) result(idx)
    type(block),dimension(:),intent(in) :: blocks
    integer,dimension(2),intent(in)     :: Qleft
    integer                             :: k
    !
    idx = 0
    do k=1,size(blocks)
      if(all(blocks(k)%Qleft==Qleft))then
          idx = k
          return
      endif
    enddo
  end function get_block_index
  !
  subroutine delete_blocks(blocks)
    type(block),dimension(:),allocatable,intent(inout) :: blocks
    integer                                            :: k
    !
    if(.not.allocated(blocks))return
    do k=1,size(blocks)
      call map_deallocate(blocks(k)%Left)
      call map_deallocate(blocks(k)%Right)
    enddo
    deallocate(blocks)
  end subroutine delete_blocks


  !####################################################################
  ! Signed permutations between Fock and block order
  !####################################################################

  subroutine build_block_permutation(basis,blocks,nleft,nright,perm)
    type(sector),intent(in)          :: basis
    type(block),intent(in)           :: blocks(:)
    integer,intent(in)               :: nleft,nright
    integer,allocatable,intent(out)  :: perm(:)
    integer                          :: k,il,ir,l,r,ld,rup,up,dw,i,f,n,shift
    logical,allocatable              :: seen(:)
    !
    ! Check the sector and the global Fock map.
    select case(ed_mode)
    case("normal")
      if(.not.ed_total_ud)error stop "build_block_permutation: normal requires ed_total_ud=T"
      if(Ns>=bit_size(0))error stop "build_block_permutation: invalid Ns"
    case("superc","nonsu2")
      if(Ns>(bit_size(0)-1)/2)error stop "build_block_permutation: invalid cut"
    case default
      error stop "build_block_permutation: unsupported sector"
    end select
    if(nleft<Norb.OR.nright<0.OR.nleft+nright/=Ns)error stop "build_block_permutation: invalid cut"
    if(.not.allocated(basis%H))error stop "build_block_permutation: missing sector"
    if(ed_mode=="normal")then
      call normal_permutation(basis,blocks,nleft,perm)
      return
    endif
    if(size(basis%H)/=1)error stop "build_block_permutation: unexpected map count"
    if(.not.allocated(basis%H(1)%map))error stop "build_block_permutation: missing Fock map"
    if(size(basis%H(1)%map)/=basis%DimEl)error stop "build_block_permutation: sector dimension"
    !
    n = basis%DimEl
    allocate(perm(n*(Nph+1)),seen(n))
    seen = .false.
    f = 0
    do k=1,size(blocks)
       associate(b=>blocks(k))
         if(b%Offset/=f.or.min(b%DimLeft,b%DimRight)<1)&
              error stop "build_block_permutation: invalid block"
         if(.not.allocated(b%Left).or..not.allocated(b%Right))error stop "build_block_permutation: missing maps"
         if(size(b%Left)/=1.or.size(b%Right)/=1)error stop "build_block_permutation: map count"
         if(.not.allocated(b%Left(1)%map).or..not.allocated(b%Right(1)%map))&
              error stop "build_block_permutation: uninitialized maps"
         if(size(b%Left(1)%map)/=b%DimLeft.or.size(b%Right(1)%map)/=b%DimRight)&
              error stop "build_block_permutation: map sizes"
         do ir=1,b%DimRight
            r = b%Right(1)%map(ir)
            rup = ibits(r,0,nright)
            do il=1,b%DimLeft
               l = b%Left(1)%map(il)
               ld = ibits(l,nleft,nleft)
               up = ibits(l,0,nleft)+shiftl(rup,nleft)
               dw = ld+shiftl(ibits(r,nright,nright),nleft)
               i = binary_search(basis%H(1)%map,up+shiftl(dw,Ns))
               if(i==0)error stop "build_block_permutation: missing ket"
               if(seen(i))error stop "build_block_permutation: duplicate ket"
               seen(i) = .true.
               ! Each right up fermion crosses every left down fermion.
               f = f+1
               perm(f) = (-1)**(popcnt(rup)*popcnt(ld))*i
            enddo
         enddo
       end associate
    enddo
    if(f/=n)error stop "build_block_permutation: incomplete sector"
    ! The oscillator commutes with the electronic reordering.
    do shift=n,n*Nph,n
       perm(shift+1:shift+n) = perm(:n)+sign(shift,perm(:n))
    enddo
  end subroutine build_block_permutation


  subroutine normal_permutation(basis,blocks,nleft,perm)
    type(sector),intent(in)         :: basis
    type(block),intent(in)          :: blocks(:)
    integer,intent(in)              :: nleft
    integer,allocatable,intent(out) :: perm(:)
    logical,allocatable             :: seen(:)
    integer                         :: k,f,i,sgn,lu,ld,ru,rd,iu,id,dup,n,shift
    !
    ! Validate the original Up-fast sector.
    call check_normal_maps(basis%H,basis%DimEl,[basis%Nup,basis%Ndw],Ns)
    dup = size(basis%H(1)%map)
    n = basis%DimEl
    allocate(perm(n*(Nph+1)),seen(n))
    seen = .false.
    f = 0
    !
    ! Moving R Up past L Dw gives one common sign per block.
    do k=1,size(blocks)
      associate(b=>blocks(k))
        if(b%Offset/=f)error stop "normal_permutation: invalid offset"
        if(.not.allocated(b%Left).or..not.allocated(b%Right))error stop "normal_permutation: missing maps"
        call check_normal_maps(b%Left,b%DimLeft,b%Qleft,nleft)
        call check_normal_maps(b%Right,b%DimRight,b%Qright,Ns-nleft)
        sgn = (-1)**(b%Qright(1)*b%Qleft(2))
        do rd=1,size(b%Right(2)%map)
          do ru=1,size(b%Right(1)%map)
            do ld=1,size(b%Left(2)%map)
              id = binary_search(basis%H(2)%map,b%Left(2)%map(ld)+shiftl(b%Right(2)%map(rd),nleft))
              if(id==0)error stop "normal_permutation: missing Dw ket"
              do lu=1,size(b%Left(1)%map)
                iu = binary_search(basis%H(1)%map,b%Left(1)%map(lu)+shiftl(b%Right(1)%map(ru),nleft))
                if(iu==0)error stop "normal_permutation: missing Up ket"
                i = iu+dup*(id-1)
                if(seen(i))error stop "normal_permutation: duplicate ket"
                seen(i) = .true.
                f = f+1
                perm(f) = sgn*i
              enddo
            enddo
          enddo
        enddo
      end associate
    enddo
    if(f/=n)error stop "normal_permutation: incomplete sector"
    ! Phonons commute with the electronic permutation.
    do shift=n,n*Nph,n
       perm(shift+1:shift+n) = perm(:n)+sign(shift,perm(:n))
    enddo
  end subroutine normal_permutation
  !
  subroutine check_normal_maps(maps,Dim,Q,nlevels)
    type(sector_map),intent(in) :: maps(:)
    integer,intent(in)          :: Dim,Q(2),nlevels
    integer                     :: spin
    !
    if(size(maps)/=2)error stop "check_normal_maps: expected Up and Dw"
    do spin=1,2
      if(.not.allocated(maps(spin)%map))error stop "check_normal_maps: missing map"
      associate(m=>maps(spin)%map)
        if(size(m)<1.or.any(shiftr(m,nlevels)/=0))error stop "check_normal_maps: invalid state"
        if(any(popcnt(m)/=Q(spin)))error stop "check_normal_maps: incorrect charge"
      end associate
    enddo
    if(size(maps(1)%map)*size(maps(2)%map)/=Dim)error stop "check_normal_maps: dimension mismatch"
  end subroutine check_normal_maps
  !
  subroutine check_permutation(perm,n,m)
    integer,intent(in) :: perm(:),n,m
    !
    if(size(perm)/=n.or.m/=n)error stop "check_permutation: vector size"
    if(any(perm==0.or.perm>n.or.perm< -n))error stop "check_permutation: index"
  end subroutine check_permutation


  subroutine pack_d(perm,v,w)
    integer,intent(in)  :: perm(:)
    real(8),intent(in)  :: v(:)
    real(8),intent(out) :: w(:)
    integer             :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(f) = sign(1,perm(f))*v(abs(perm(f)))
    enddo
  end subroutine pack_d

  subroutine unpack_d(perm,v,w)
    integer,intent(in)  :: perm(:)
    real(8),intent(in)  :: v(:)
    real(8),intent(out) :: w(:)
    integer             :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(abs(perm(f))) = sign(1,perm(f))*v(f)
    enddo
  end subroutine unpack_d


  subroutine pack_c(perm,v,w)
    integer,intent(in)     :: perm(:)
    complex(8),intent(in)  :: v(:)
    complex(8),intent(out) :: w(:)
    integer                :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(f) = sign(1,perm(f))*v(abs(perm(f)))
    enddo
  end subroutine pack_c

  subroutine unpack_c(perm,v,w)
    integer,intent(in)     :: perm(:)
    complex(8),intent(in)  :: v(:)
    complex(8),intent(out) :: w(:)
    integer                :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(abs(perm(f))) = sign(1,perm(f))*v(f)
    enddo
  end subroutine unpack_c


  !####################################################################
  ! Sector distribution and block communicators
  !####################################################################

  subroutine plan_blocks_MPI(blocks,np,required,active,dmin,dmax)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: np,required
    integer,intent(out)    :: active,dmin,dmax
    integer                :: low,high,mid
    integer(8)             :: total
    !
    if(np<1.or.required<1.or.size(blocks)==0)error stop "plan_blocks_MPI: invalid input"
    if(any(blocks%DimLeft<1.or.blocks%DimRight<1))error stop "plan_blocks_MPI: dimensions"
    total = sum(int(blocks%DimLeft,8)*blocks%DimRight)
    if(total>huge(np))error stop "plan_blocks_MPI: sector too large"
    !
    ! The last rank gets no remainder columns, the first gets all extras.
    low = 0
    high = min(np,int(total)/required)
    do while(low<high)
       mid = low+(high-low)/2+1
       if(sum(blocks%DimLeft*(blocks%DimRight/mid))>=required)then
          low = mid
       else
          high = mid-1
       endif
    enddo
    active = low
    dmin = 0
    dmax = 0
    if(active==0)return
    dmin = sum(blocks%DimLeft*(blocks%DimRight/active))
    dmax = sum(blocks%DimLeft*(1+(blocks%DimRight-1)/active))
  end subroutine plan_blocks_MPI

  subroutine open_blocks_MPI(blocks,nl,required,comm,layout)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,required
    integer,intent(out)    :: comm,layout(2)
    integer                :: active,dmin,dmax,color,ierr
    !
    ! Each local column carries the complete oscillator basis.
    if(required<1)error stop "open_blocks_MPI: invalid minimum"
    call plan_blocks_MPI(blocks,MpiSize,1+(required-1)/(Nph+1),active,dmin,dmax)
    dmin = dmin*(Nph+1)
    dmax = dmax*(Nph+1)
    if(active==0)error stop "open_blocks_MPI: insufficient sector dimension"
    layout = [nl,active]
    mpiAllThreads = active==MpiSize
    if(MpiMaster.and.ed_verbose>3)write(LOGfile,*) &
         trim(ed_mode)," balanced cut, active ranks, min/max local size ",active,dmin,dmax
    !
    ! Borrow the solver communicator when all ranks participate.
    comm = MpiComm
    if(.not.mpiAllThreads)then
       color = merge(0,MPI_UNDEFINED,MpiRank<active)
       call MPI_Comm_split(MpiComm,color,MpiRank,comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "open_blocks_MPI: MPI_Comm_split"
    endif
    if(comm/=MPI_COMM_NULL)call init_blocks_MPI(blocks,comm)
  end subroutine open_blocks_MPI


  subroutine close_blocks_MPI(comm)
    integer,intent(inout) :: comm
    integer               :: ierr
    !
    if(comm==MPI_COMM_NULL)return
    call delete_blocks_MPI()
    if(comm/=MpiComm)then
       call MPI_Comm_free(comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "close_blocks_MPI: MPI_Comm_free"
    endif
    comm = MPI_COMM_NULL
  end subroutine close_blocks_MPI


  subroutine init_blocks_MPI(blocks,comm)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: comm
    integer                :: q,n,color,ierr
    integer(8)             :: total
    !
    n = size(blocks)
    if(comm==MPI_COMM_NULL.or.n==0)error stop "init_blocks_MPI: invalid comm or blocks"
    total = 0
    do q=1,n
       associate(b=>blocks(q))
         if(min(b%DimLeft,b%DimRight)<1.or.b%Offset/=total)&
              error stop "init_blocks_MPI: invalid block dimensions or offset"
         total = total+int(b%DimLeft,8)*b%DimRight
         if(total>huge(mpiVecDim))error stop "init_blocks_MPI: sector too large"
       end associate
    enddo
    !
    ! Borrow the sector communicator for the lifetime of the layout.
    call delete_blocks_MPI()
    parent = comm
    call MPI_Comm_size(parent,nproc,ierr)
    if(ierr/=MPI_SUCCESS)error stop "init_blocks_MPI: MPI_Comm_size"
    call MPI_Comm_rank(parent,rank_id,ierr)
    if(ierr/=MPI_SUCCESS)error stop "init_blocks_MPI: MPI_Comm_rank"
    !
    ! Count local columns before and after the distributed transpose.
    allocate(mpiDimLeft(n),mpiDimRight(n),mpiDim(n),mpiDimT(n),mpiOffset(n))
    allocate(mpiNactive(n),mpiBlockComm(n))
    left = blocks%DimLeft
    right = blocks%DimRight
    offset = blocks%Offset
    do q=1,n
       mpiDimLeft(q)  = local_extent_MPI(left(q),nproc,rank_id)
       mpiDimRight(q) = local_extent_MPI(right(q),nproc,rank_id)
       mpiDim(q)      = left(q)*mpiDimRight(q)
       mpiDimT(q)     = right(q)*mpiDimLeft(q)
       mpiOffset(q)   = mpiVecDim
       mpiVecDim      = mpiVecDim+mpiDim(q)
       !
       ! Include ranks receiving data only after the transpose.
       mpiNactive(q) = min(nproc,max(left(q),right(q)))
       mpiBlockComm(q) = parent
       if(mpiNactive(q)==nproc)cycle
       color = merge(0,MPI_UNDEFINED,rank_id<mpiNactive(q))
       call MPI_Comm_split(parent,color,rank_id,mpiBlockComm(q),ierr)
       if(ierr/=MPI_SUCCESS)error stop "init_blocks_MPI: MPI_Comm_split"
    enddo
  end subroutine init_blocks_MPI

  subroutine delete_blocks_MPI()
    integer :: q,ierr
    !
    if(parent==MPI_COMM_NULL)return
    ! Free only subgroups created by MPI_Comm_split.
    do q=1,size(mpiBlockComm)
       if(mpiNactive(q)==nproc.or.mpiBlockComm(q)==MPI_COMM_NULL)cycle
       call MPI_Comm_free(mpiBlockComm(q),ierr)
       if(ierr/=MPI_SUCCESS)error stop "delete_blocks_MPI: MPI_Comm_free"
    enddo
    call delete_transpose_MPI()
    deallocate(left,right,offset,mpiNactive,mpiBlockComm)
    deallocate(mpiDimLeft,mpiDimRight,mpiDim,mpiDimT,mpiOffset)
    mpiVecDim = 0
    parent = MPI_COMM_NULL
  end subroutine delete_blocks_MPI

  subroutine check_block_MPI(q,dl,dr)
    integer,intent(in) :: q,dl,dr
    !
    if(.not.allocated(left))error stop "check_block_MPI: missing layout"
    if(q<1.or.q>size(left))error stop "check_block_MPI: invalid block"
    if(dl/=left(q).or.dr/=right(q))error stop "check_block_MPI: inconsistent dimensions"
  end subroutine check_block_MPI

  !####################################################################
  ! Collective transfers and recovery of saved states
  !####################################################################

  subroutine check_vectors(ng,nl)
    integer,intent(in) :: ng,nl
    !
    if(parent==MPI_COMM_NULL)error stop "check_vectors: missing MPI layout"
    if(nl/=mpiVecDim*(Nph+1))error stop "check_vectors: wrong local size"
    if(ng/=merge(sum(left*right)*(Nph+1),0,rank_id==0))error stop "check_vectors: wrong global size"
  end subroutine check_vectors

  ! Return the count and zero-based displacement within one block.
  ! Use the same column split for live transfers and saved states.
  subroutine block_range(dl,dr,np,p,count,displ)
    integer,intent(in)  :: dl,dr,np,p
    integer,intent(out) :: count,displ
    !
    count = dl*local_extent_MPI(dr,np,p)
    displ = dl*(p*(dr/np)+min(p,mod(dr,np)))
  end subroutine block_range

  subroutine partition(q,counts,displs,shift)
    integer,intent(in)  :: q,shift
    integer,intent(out) :: counts(0:),displs(0:)
    integer             :: p
    !
    do p=0,nproc-1
       call block_range(left(q),right(q),nproc,p,counts(p),displs(p))
       displs(p) = shift+offset(q)+displs(p)
    enddo
  end subroutine partition


  subroutine restore_state_d(isector,layout,v)
    integer,intent(in)      :: isector,layout(2)
    real(8),intent(inout)   :: v(:)
    type(block),allocatable :: blocks(:)
    type(sector)            :: basis
    integer,allocatable     :: perm(:)
    real(8),allocatable     :: packed(:)
    integer                 :: nl,np,p,q,l,r,n,first,pos,iph,nel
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
             call block_range(l,r,np,p,n,first)
             first = iph*nel+blocks(q)%Offset+first+1
             packed(first:first+n-1) = v(pos+1:pos+n)
             pos = pos+n
          enddo
       enddo
    enddo
    call blocks_to_fock(perm,packed,v)
    call delete_blocks(blocks)
  end subroutine restore_state_d

  subroutine scatter_fock_d(perm,global,local)
    integer,intent(in)  :: perm(:)
    real(8),intent(in)  :: global(:)
    real(8),intent(out) :: local(:)
    real(8),allocatable :: packed(:)
    !
    call check_vectors(size(global),size(local))
    allocate(packed(size(global)))
    call fock_to_blocks(perm,global,packed)
    call scatter_d(packed,local)
  end subroutine scatter_fock_d

  subroutine gather_fock_d(perm,local,global)
    integer,intent(in)  :: perm(:)
    real(8),intent(in)  :: local(:)
    real(8),intent(out) :: global(:)
    real(8),allocatable :: packed(:)
    !
    call check_vectors(size(global),size(local))
    allocate(packed(size(global)))
    call gather_d(local,packed)
    call blocks_to_fock(perm,packed,global)
  end subroutine gather_fock_d

  subroutine scatter_d(global,local)
    real(8),intent(in)  :: global(:)
    real(8),intent(out) :: local(:)
    integer             :: q,ierr,first,last,iph,nel
    integer             :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    nel = sum(left*right)
    do iph=0,Nph
       do q=1,size(left)
          call partition(q,counts,displs,iph*nel)
          first = iph*mpiVecDim+mpiOffset(q)+1
          last = first+mpiDim(q)-1
          if(profiling)call profile_start(p_scatter)
          call MPI_Scatterv(global,counts,displs,MPI_DOUBLE_PRECISION,local(first:last),&
               mpiDim(q),MPI_DOUBLE_PRECISION,0,parent,ierr)
          if(profiling)call profile_rooted(p_scatter,counts,rank_id,storage_size(local)/8)
          if(ierr/=MPI_SUCCESS)error stop "scatter_blocks_MPI: MPI_Scatterv"
       enddo
    enddo
  end subroutine scatter_d

  subroutine gather_d(local,global)
    real(8),intent(in)  :: local(:)
    real(8),intent(out) :: global(:)
    integer             :: q,ierr,first,last,iph,nel
    integer             :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    nel = sum(left*right)
    do iph=0,Nph
       do q=1,size(left)
          call partition(q,counts,displs,iph*nel)
          first = iph*mpiVecDim+mpiOffset(q)+1
          last = first+mpiDim(q)-1
          if(profiling)call profile_start(p_gather)
          call MPI_Gatherv(local(first:last),mpiDim(q),MPI_DOUBLE_PRECISION,global,&
               counts,displs,MPI_DOUBLE_PRECISION,0,parent,ierr)
          if(profiling)call profile_rooted(p_gather,counts,rank_id,storage_size(local)/8)
          if(ierr/=MPI_SUCCESS)error stop "gather_blocks_MPI: MPI_Gatherv"
       enddo
    enddo
  end subroutine gather_d

  subroutine restore_state_c(isector,layout,v)
    integer,intent(in)       :: isector,layout(2)
    complex(8),intent(inout) :: v(:)
    type(block),allocatable  :: blocks(:)
    type(sector)             :: basis
    integer,allocatable      :: perm(:)
    complex(8),allocatable   :: packed(:)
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
             call block_range(l,r,np,p,n,first)
             first = iph*nel+blocks(q)%Offset+first+1
             packed(first:first+n-1) = v(pos+1:pos+n)
             pos = pos+n
          enddo
       enddo
    enddo
    call blocks_to_fock(perm,packed,v)
    call delete_blocks(blocks)
  end subroutine restore_state_c

  subroutine scatter_fock_c(perm,global,local)
    integer,intent(in)     :: perm(:)
    complex(8),intent(in)  :: global(:)
    complex(8),intent(out) :: local(:)
    complex(8),allocatable :: packed(:)
    !
    call check_vectors(size(global),size(local))
    allocate(packed(size(global)))
    call fock_to_blocks(perm,global,packed)
    call scatter_c(packed,local)
  end subroutine scatter_fock_c

  subroutine gather_fock_c(perm,local,global)
    integer,intent(in)     :: perm(:)
    complex(8),intent(in)  :: local(:)
    complex(8),intent(out) :: global(:)
    complex(8),allocatable :: packed(:)
    !
    call check_vectors(size(global),size(local))
    allocate(packed(size(global)))
    call gather_c(local,packed)
    call blocks_to_fock(perm,packed,global)
  end subroutine gather_fock_c

  subroutine scatter_c(global,local)
    complex(8),intent(in)  :: global(:)
    complex(8),intent(out) :: local(:)
    integer                :: q,ierr,first,last,iph,nel
    integer                :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    nel = sum(left*right)
    do iph=0,Nph
       do q=1,size(left)
          call partition(q,counts,displs,iph*nel)
          first = iph*mpiVecDim+mpiOffset(q)+1
          last = first+mpiDim(q)-1
          if(profiling)call profile_start(p_scatter)
          call MPI_Scatterv(global,counts,displs,MPI_DOUBLE_COMPLEX,local(first:last),&
               mpiDim(q),MPI_DOUBLE_COMPLEX,0,parent,ierr)
          if(profiling)call profile_rooted(p_scatter,counts,rank_id,storage_size(local)/8)
          if(ierr/=MPI_SUCCESS)error stop "scatter_blocks_MPI: MPI_Scatterv"
       enddo
    enddo
  end subroutine scatter_c

  subroutine gather_c(local,global)
    complex(8),intent(in)  :: local(:)
    complex(8),intent(out) :: global(:)
    integer                :: q,ierr,first,last,iph,nel
    integer                :: counts(nproc),displs(nproc)
    !
    call check_vectors(size(global),size(local))
    nel = sum(left*right)
    do iph=0,Nph
       do q=1,size(left)
          call partition(q,counts,displs,iph*nel)
          first = iph*mpiVecDim+mpiOffset(q)+1
          last = first+mpiDim(q)-1
          if(profiling)call profile_start(p_gather)
          call MPI_Gatherv(local(first:last),mpiDim(q),MPI_DOUBLE_COMPLEX,global,&
               counts,displs,MPI_DOUBLE_COMPLEX,0,parent,ierr)
          if(profiling)call profile_rooted(p_gather,counts,rank_id,storage_size(local)/8)
          if(ierr/=MPI_SUCCESS)error stop "gather_blocks_MPI: MPI_Gatherv"
       enddo
    enddo
  end subroutine gather_c

END MODULE ED_BLOCKS
