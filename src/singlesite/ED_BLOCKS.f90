MODULE ED_BLOCKS
  !:synopsis: Electronic sector decomposition across a contiguous cut.
  USE ED_INPUT_VARS,  only: ed_mode,Nph,Norb
  USE ED_VARS_GLOBAL, only: sector_map,Ns,getSz,getDim
  USE ED_SECTOR,      only: map_allocate,map_deallocate
  USE ED_SETUP,       only: binomial => get_normal_sector_dimension
  implicit none
  private
  !
  ! Each block pairs complementary charges. Scalar charges use
  ! [Q,0]. Normal reserves [Nup,Ndw] and separate up/down maps.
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
  ! Build or replace blocks(:) for an initialized global sector.
  ! Supply the two level counts per spin returned by ED_CUT.
  ! Currently requires superc, Nph=0 and representable Fock codes.
  ! Blocks are ordered by increasing left Sz = Nup-Ndw. Each side
  ! has one sorted map of local up + 2**Nside * down codes.
  ! Invalid inputs or inconsistent sector dimensions stop execution.
  ! Maps and offsets are replicated on all ranks. No communication.
  public :: build_blocks
  ! Release all maps and blocks. Safe on an unallocated array.
  public :: delete_blocks
  ! Return the one-based index of Qleft(2), or zero if absent.
  public :: get_block_index
  !
contains
  !
  subroutine build_blocks(isector,Nleft,Nright,blocks)
    integer,intent(in)                             :: isector,Nleft,Nright
    type(block),dimension(:),allocatable,intent(out) :: blocks
    integer                                         :: Q
    !
    ! Check the electronic sector and cut before allocating maps.
    if(Nph/=0)error stop "build_blocks: requires Nph=0"
    if(Nleft<Norb.or.Nleft<1.or.Nleft>Ns)error stop "build_blocks: invalid Nleft"
    if(Nright/=Ns-Nleft)error stop "build_blocks: invalid Nright"
    if(.not.allocated(getDim))error stop "build_blocks: getDim not initialized"
    if(isector<1.or.isector>size(getDim))error stop "build_blocks: invalid isector"
    !
    select case(ed_mode)
    case("superc")
       if(.not.allocated(getSz))error stop "build_blocks: getSz not initialized"
       if(isector>size(getSz))error stop "build_blocks: missing sector charge"
       if(Ns>(bit_size(0)-1)/2)error stop "build_blocks: Ns exceeds superc Fock code capacity"
       Q = getSz(isector)
       if(Q < -Ns.or.Q>Ns)error stop "build_blocks: invalid Sz"
       call build_blocks_superc(Q,Nleft,Nright,getDim(isector),blocks)
    case default
       error stop "build_blocks: unsupported ed_mode"
    end select
  end subroutine build_blocks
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
    !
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
END MODULE ED_BLOCKS
