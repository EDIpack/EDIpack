program blocks_superc
  USE ED_INPUT_VARS,  only: ed_mode,Nph,Norb,Nbath,lanc_ngfiter
  USE ED_VARS_GLOBAL, only: Ns,getSz,getN,getDim,sector
  USE ED_SETUP,       only: get_superc_sector_dimension,get_normal_sector_dimension
  USE ED_SECTOR,      only: build_sector,delete_sector
  USE ED_AUX_FUNX,    only: binary_search
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: bath_type,ed_mpi_cut
  USE ED_BLOCKS
  implicit none
  character(len=8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(len=8),parameter :: cuts(*)=[character(8)::"imp_bath","balanced"]
  type(block),allocatable    :: blocks(:)
  type(sector)               :: reference
  integer                    :: ib,ic,isector,nl,nr,checks,states
  !
  call check_mode("superc")
  call check_mode("nonsu2")
contains
  subroutine check_mode(mode)
    character(len=*),intent(in) :: mode
    !
    ed_mode = mode
    Nph = 0
    lanc_ngfiter = 10
    Norb = 2
    checks = 0
    states = 0
    do ib=1,size(baths)
       do Nbath=0,3
          Ns = Norb+Norb*Nbath
          if(baths(ib)=="hybrid")Ns = Norb+Nbath
          allocate(getSz(2*Ns+1),getN(2*Ns+1),getDim(2*Ns+1))
          do isector=1,2*Ns+1
             getSz(isector) = isector-Ns-1
             getN(isector) = isector-1
             getDim(isector) = get_normal_sector_dimension(2*Ns,getN(isector))
             if(getDim(isector)/=get_superc_sector_dimension(getSz(isector)))error stop "sector dimension"
             call build_sector(isector,reference)
             do ic=1,size(cuts)
                bath_type  = baths(ib)
                ed_mpi_cut = cuts(ic)
                call get_cut(nl,nr)
                call build_blocks(isector,nl,nr,blocks)
                call check_basis()
                checks = checks+1
                states = states+reference%DimEl
             enddo
             call delete_sector(reference)
          enddo
          deallocate(getSz,getN,getDim)
       enddo
    enddo
    call delete_blocks(blocks)
    call delete_blocks(blocks)
    if(allocated(blocks))error stop "delete_blocks"
    print *, mode," sector/cut checks, states:",checks,states
  end subroutine check_mode
  !
  subroutine check_basis()
    integer :: k,offset,j,up,dw,l,r,il,ir,q,pos,phase
    integer,allocatable :: perm(:)
    integer :: packed(reference%DimEl)
    !
    real(8) :: x(reference%DimEl),y(reference%DimEl),z(reference%DimEl)
    complex(8) :: u(reference%DimEl),v(reference%DimEl),w(reference%DimEl)
    !
    if(ed_mode=="nonsu2")then
       q = reference%Ntot
    else
       q = reference%Sz
    endif
    offset = 0
    do k=1,size(blocks)
       associate(b=>blocks(k))
         if(any(b%Qleft+b%Qright/=[q,0]))error stop "charge"
         if(b%Offset/=offset)error stop "offset"
         if(b%DimLeft/=size(b%Left(1)%map))error stop "left size"
         if(b%DimRight/=size(b%Right(1)%map))error stop "right size"
         associate(lmap=>b%Left(1)%map,rmap=>b%Right(1)%map)
           if(any(lmap(2:)<=lmap(:b%DimLeft-1)))error stop "left order"
           if(any(rmap(2:)<=rmap(:b%DimRight-1)))error stop "right order"
         end associate
         offset = offset+b%DimLeft*b%DimRight
       end associate
    enddo
    if(offset/=reference%DimEl)error stop "dimension"
    if(get_block_index(blocks,[2*nl+1,0])/=0)error stop "absent charge"
    !
    ! Split every ED ket independently and locate its signed coefficient.
    packed = 0
    do j=1,reference%DimEl
       up = ibits(reference%H(1)%map(j),0,Ns)
       dw = ibits(reference%H(1)%map(j),Ns,Ns)
       l = ibits(up,0,nl)+ishft(ibits(dw,0,nl),nl)
       r = ishft(up,-nl)+ishft(ishft(dw,-nl),nr)
       q = popcnt(ibits(up,0,nl))-popcnt(ibits(dw,0,nl))
       if(ed_mode=="nonsu2")q = popcnt(l)
       k = get_block_index(blocks,[q,0])
       if(k==0)error stop "missing block"
       il = binary_search(blocks(k)%Left(1)%map,l)
       ir = binary_search(blocks(k)%Right(1)%map,r)
       if(min(il,ir)<1)error stop "missing ket"
       pos = blocks(k)%Offset+il+(ir-1)*blocks(k)%DimLeft
       if(packed(pos)/=0)error stop "duplicate ket"
       phase = (-1)**(popcnt(ishft(up,-nl))*popcnt(ibits(dw,0,nl)))
       packed(pos) = phase*j
    enddo
    call build_block_permutation(reference,blocks,nl,nr,perm)
    if(any(packed/=perm))error stop "signed permutation"
    if(any(packed==0))error stop "incomplete basis"
    !
    x = [(dble(j),j=1,size(perm))]
    u = cmplx(x,-2*x,kind=8)
    call fock_to_blocks(perm,x,y)
    call blocks_to_fock(perm,y,z)
    call fock_to_blocks(perm,u,v)
    call blocks_to_fock(perm,v,w)
    if(any(y/=packed).or.any(z/=x))error stop "real permutation"
    if(any(v/=cmplx(y,-2*y,kind=8)).or.any(w/=u))error stop "complex permutation"
    !
    ! Reassemble in ED order and count crossings one down bit at a time.
    pos = 0
    do k=1,size(blocks)
       do ir=1,blocks(k)%DimRight
          r = blocks(k)%Right(1)%map(ir)
          do il=1,blocks(k)%DimLeft
             l = blocks(k)%Left(1)%map(il)
             up = ibits(l,0,nl)+ishft(ibits(r,0,nr),nl)
             dw = ishft(l,-nl)+ishft(ishft(r,-nr),nl)
             phase = 1
             do q=0,nl-1
                if(btest(dw,q))phase = phase*(-1)**popcnt(ibits(r,0,nr))
             enddo
             pos = pos+1
             j = phase*packed(pos)
             if(j<1)error stop "fermionic phase"
             if(reference%H(1)%map(j)/=up+ishft(dw,Ns))error stop "inverse ket"
          enddo
       enddo
    enddo
  end subroutine check_basis
end program blocks_superc
