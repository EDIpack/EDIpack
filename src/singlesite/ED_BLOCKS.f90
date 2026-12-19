MODULE ED_BLOCKS
  !:synopsis: Electronic sector decomposition across a contiguous cut.
  !
  USE ED_INPUT_VARS,  only: ed_mode,Nph,Norb,ed_total_ud
  USE ED_VARS_GLOBAL, only: sector,sector_map,Ns,Ns_ud,Ns_orb,getSz,getN,getDim
  USE ED_AUX_FUNX, only: binary_search
  USE ED_SECTOR,      only: map_allocate,map_deallocate,get_Nup,get_Ndw
  USE ED_SETUP,       only: binomial => get_normal_sector_dimension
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
  !
  ! Build or replace blocks(:) for an initialized global sector.
  ! Use normal (ed_total_ud=T only), superc (Sz) or nonsu2 (N only).
  ! Invalid cuts, nonzero Nph or inconsistent dimensions stop.
  ! Supply the two level counts per spin returned by ED_CUT.
  ! Blocks are ordered by increasing left quantum number.
  ! Normal varies NupL fastest within each NdwL. Left and Right
  ! each store sorted Up (1) and Dw (2) maps, Up index fastest.
  ! Other modes use one sorted map of i_up + 2**Nside * i_down.
  ! Maps and offsets are replicated on all ranks.
  public :: build_blocks
  ! Release all maps and blocks. Safe on an unallocated array.
  public :: delete_blocks
  ! Return the one-based index of Qleft(2), or zero if absent.
  public :: get_block_index
  !
  ! Build signed Fock indices for consecutive block coefficients.
  ! Supply the matching ED_SECTOR basis and cut as in build_blocks.
  ! perm(:) has basis%DimEl entries with the left index fastest.
  ! Normal exchanges R Up and L Dw with sign (-1)**(NupR*NdwL).
  ! Invalid maps or dimensions stop. No MPI calls, root only is enough.
  public :: build_block_permutation
  !
  ! Convert distinct full real or complex vectors of length size(perm).
  ! perm(f)=sign*index maps block entry f to the original Fock entry.
  ! Require a signed bijection. Invalid indices or vector sizes stop.

  interface fock_to_blocks
     module procedure pack_d,pack_c
  end interface
  interface blocks_to_fock
     module procedure unpack_d,unpack_c
  end interface
  public :: fock_to_blocks
  public :: blocks_to_fock




contains


  subroutine build_blocks(isector,Nleft,Nright,blocks)
    integer,intent(in)                               :: isector,Nleft,Nright
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer                                          :: Q
    !
    ! Check the electronic sector and cut before allocating maps.
    if(Nph/=0)error stop "build_blocks: requires Nph=0"
    if(Nleft<Norb.or.Nleft<1.or.Nleft>Ns)error stop "build_blocks: invalid Nleft"
    if(Nright/=Ns-Nleft)error stop "build_blocks: invalid Nright"
    if(.not.allocated(getDim))error stop "build_blocks: getDim not initialized"
    if(isector<1.or.isector>size(getDim))error stop "build_blocks: invalid isector"
    !
    select case(ed_mode)
    case("normal")
      if(.not.ed_total_ud)error stop "build_blocks: normal requires ed_total_ud=T"
      if(Ns_ud/=1.or.Ns_orb/=Ns)error stop "build_blocks: invalid normal setup"
      if(Ns>=bit_size(0))error stop "build_blocks: Ns exceeds normal Fock code capacity"
      call build_blocks_normal(isector,Nleft,Nright,getDim(isector),blocks)
      !
    case("superc")
      if(.not.allocated(getSz))error stop "build_blocks: getSz not initialized"
      if(isector>size(getSz))error stop "build_blocks: missing sector charge"
      if(Ns>(bit_size(0)-1)/2)error stop "build_blocks: Ns exceeds superc Fock code capacity"
      !
      Q = getSz(isector)
      if(Q < -Ns.or.Q>Ns)error stop "build_blocks: invalid Sz"
      call build_blocks_superc(Q,Nleft,Nright,getDim(isector),blocks)
      !

    case("nonsu2")
      if(.not.allocated(getN))error stop "build_blocks: getN not initialized"
      if(isector>size(getN))error stop "build_blocks: missing sector charge"
      if(Ns>(bit_size(0)-1)/2)error stop "build_blocks: Ns exceeds nonsu2 Fock code capacity"
      !
      Q = getN(isector)
      if(Q<0.or.Q>2*Ns)error stop "build_blocks: invalid N"
      call build_blocks_nonsu2(Q,Nleft,Nright,getDim(isector),blocks)
      !
    case default
      error stop "build_blocks: unsupported ed_mode"
    end select
  end subroutine build_blocks




  subroutine build_blocks_normal(isector,Nleft,Nright,Dim,blocks)
    integer,intent(in)                              :: isector,Nleft,Nright,Dim
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer,dimension(2)                            :: Q,qmin,qmax
    integer                                         :: up,dw,k,offset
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
          call build_normal_side(Nleft,b%Qleft,b%Left,b%DimLeft)
          call build_normal_side(Nright,b%Qright,b%Right,b%DimRight)
          if(b%DimLeft>(Dim-offset)/b%DimRight)error stop "build_blocks_normal: sector overflow"
          offset = offset+b%DimLeft*b%DimRight
        end associate
      enddo
    enddo
    if(offset/=Dim)error stop "build_blocks_normal: inconsistent sector dimension"
  end subroutine build_blocks_normal
  !
  subroutine build_normal_side(nlevels,Q,maps,Dim)
    integer,intent(in)                                   :: nlevels,Q(2)
    type(sector_map),dimension(:),allocatable,intent(out) :: maps
    integer,intent(out)                                  :: Dim
    integer                                              :: dims(2),spin
    !
    ! An empty side has one vacuum state in each spin map.
    dims = [binomial(nlevels,Q(1)),binomial(nlevels,Q(2))]
    if(any(dims<1))error stop "build_normal_side: invalid map dimensions"
    if(dims(1)>huge(Dim)/dims(2))error stop "build_normal_side: dimension overflow"
    Dim = product(dims)
    allocate(maps(2))
    call map_allocate(maps,dims)
    do spin=1,2
      call fill_number_map(nlevels,Q(spin),maps(spin)%map)
    enddo
  end subroutine build_normal_side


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
      blocks(k)%Qleft    = [ql,0]
      blocks(k)%Qright   = [qr,0]
      blocks(k)%DimLeft  = binomial(2*Nleft,Nleft+ql)
      blocks(k)%DimRight = binomial(2*Nright,Nright+qr)
      blocks(k)%Offset   = offset
      offset = offset + blocks(k)%DimLeft*blocks(k)%DimRight
    enddo
    if(offset/=Dim)error stop "build_blocks_superc: inconsistent sector dimension"
    !
    ! Keep local bases only. No array of global product states.
    do k=1,size(blocks)
      allocate(blocks(k)%Left(1),blocks(k)%Right(1))
      call map_allocate(blocks(k)%Left,[blocks(k)%DimLeft])
      call map_allocate(blocks(k)%Right,[blocks(k)%DimRight])
      call fill_superc_map(Nleft,blocks(k)%Qleft(1),blocks(k)%Left(1)%map)
      call fill_superc_map(Nright,blocks(k)%Qright(1),blocks(k)%Right(1)%map)
    enddo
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
      blocks(k)%Qleft    = [ql,0]
      blocks(k)%Qright   = [qr,0]
      blocks(k)%DimLeft  = binomial(2*Nleft,ql)
      blocks(k)%DimRight = binomial(2*Nright,qr)
      blocks(k)%Offset   = offset
      offset = offset + blocks(k)%DimLeft*blocks(k)%DimRight
    enddo
    if(offset/=Dim)error stop "build_blocks_nonsu2: inconsistent sector dimension"
    !
    ! Keep local bases only. No array of global product states.
    do k=1,size(blocks)
      allocate(blocks(k)%Left(1),blocks(k)%Right(1))
      call map_allocate(blocks(k)%Left,[blocks(k)%DimLeft])
      call map_allocate(blocks(k)%Right,[blocks(k)%DimRight])
      call fill_number_map(2*Nleft,blocks(k)%Qleft(1),blocks(k)%Left(1)%map)
      call fill_number_map(2*Nright,blocks(k)%Qright(1),blocks(k)%Right(1)%map)
    enddo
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








  subroutine build_block_permutation(basis,blocks,nleft,nright,perm)
    type(sector),intent(in)          :: basis
    type(block),intent(in)           :: blocks(:)
    integer,intent(in)               :: nleft,nright
    integer,allocatable,intent(out)  :: perm(:)
    integer                          :: k,il,ir,l,r,ld,rup,up,dw,i,f
    logical,allocatable              :: seen(:)
    !
    ! Check the sector and the global Fock map.
    if(Nph/=0)error stop "build_block_permutation: unsupported sector"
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
    allocate(perm(basis%DimEl),seen(basis%DimEl))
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
    if(f/=size(perm))error stop "build_block_permutation: incomplete sector"
  end subroutine build_block_permutation





  subroutine normal_permutation(basis,blocks,nleft,perm)
    type(sector),intent(in)         :: basis
    type(block),intent(in)          :: blocks(:)
    integer,intent(in)              :: nleft
    integer,allocatable,intent(out) :: perm(:)
    logical,allocatable             :: seen(:)
    integer                         :: k,f,i,sgn,lu,ld,ru,rd,iu,id,dup
    !
    ! Validate the original Up-fast sector.
    call check_normal_maps(basis%H,basis%DimEl,[basis%Nup,basis%Ndw],Ns)
    dup = size(basis%H(1)%map)
    allocate(perm(basis%DimEl),seen(basis%DimEl))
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
    if(f/=size(perm))error stop "normal_permutation: incomplete sector"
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
    integer,intent(in)      :: perm(:)
    real(8),intent(in)     :: v(:)
    real(8),intent(out)    :: w(:)
    integer                 :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(f) = sign(1,perm(f))*v(abs(perm(f)))
    enddo
  end subroutine pack_d

  subroutine unpack_d(perm,v,w)
    integer,intent(in)      :: perm(:)
    real(8),intent(in)     :: v(:)
    real(8),intent(out)    :: w(:)
    integer                 :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(abs(perm(f))) = sign(1,perm(f))*v(f)
    enddo
  end subroutine unpack_d





  subroutine pack_c(perm,v,w)
    integer,intent(in)      :: perm(:)
    complex(8),intent(in)  :: v(:)
    complex(8),intent(out) :: w(:)
    integer                 :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(f) = sign(1,perm(f))*v(abs(perm(f)))
    enddo
  end subroutine pack_c

  subroutine unpack_c(perm,v,w)
    integer,intent(in)      :: perm(:)
    complex(8),intent(in)  :: v(:)
    complex(8),intent(out) :: w(:)
    integer                 :: f
    !
    call check_permutation(perm,size(v),size(w))
    do f=1,size(perm)
       w(abs(perm(f))) = sign(1,perm(f))*v(f)
    enddo
  end subroutine unpack_c







END MODULE ED_BLOCKS
