MODULE ED_OPERATORS_NORMAL
  !:synopsis: Electronic Hamiltonians on both sides of a normal cut.
  USE SF_CONSTANTS,     only: zero
  USE ED_INPUT_VARS,    only: bath_type,Nbath,ed_mode,ed_total_ud,g_ph,Norb,Nspin,xmu,hfmode,exc_field
  USE ED_VARS_GLOBAL,   only: sector_map,dmft_bath,Ns,getBathStride,impHloc,mfHloc,spin_field,coulomb_sundry,&
                              Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_AUX_FUNX,      only: c,cdg,binary_search,get_cut_bath_stride
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_insert_element,sp_init_matrix
  USE ED_BATH_REPLICA,  only: Hb,build_Hreplica,build_Hgeneral
  USE ED_BLOCKS,        only: block
  USE ED_OPERATORS,     only: init_local_operators,Hleft,Hright,Nso,Target
  USE ED_OPERATORS,     only: A,B,init_operator_pair,get_block_parity,build_operator_adjoints,&
                              build_left_creation,build_right_bath
  implicit none
  private
  !
  ! After init_operators, supply the same normal blocks and the level
  ! counts per spin from get_cut. Require total Up/Dw and
  ! initialized one-body fields, bath and parsed interaction arrays.
  ! Hleft(k) contains the impurity, left bath and internal hybridization.
  ! Hright(k) contains only the right bath. Both are square CSR matrices
  ! in block k with Up fast, replicated on every rank without MPI calls.
  ! Split replicas, spin-changing terms and inconsistent inputs stop.
  ! The caller supplies Hermitian couplings including reverse terms.
  public :: build_local_operators_normal
  !
  ! Return one replicated complex CSR coupling per left charge block.
  ! Both spins use the same Hermitian impurity matrix g_ph(Norb,Norb).
  ! Release each factor with sp_delete_matrix after the sector solve.
  public :: build_displacement_normal
  !
  ! For the same initialized sector and cut, build the cross-cut
  ! factors once. For k=Target(io,q), A(io,q) maps q to k on L
  ! by d^dag P_L and B(io,q) annihilates the weighted bath mode
  ! on R. Reverse pairs are their adjoints. Skip forbidden or
  ! uncoupled channels. All factors are replicated, no MPI calls.
  ! Invalid cuts, split replicas or missing couplings stop.
  public :: build_hybridization_operators_normal
  !
  ! For a real normal solver, convert all replicated factors once
  ! after constructing the adjoints. Reject complex matrix elements.
  public :: real_operators_normal
  !
contains
  subroutine real_operators_normal()
    integer :: q,it
    !
    if(.not.allocated(Target))error stop "real_operators_normal: no active sector"
    do q=1,size(Target,2)
       call make_real(Hleft(q))
       call make_real(Hright(q))
       do it=1,size(Target,1)
          if(.not.A(it,q)%status)cycle
          call make_real(A(it,q))
          call make_real(B(it,q))
       enddo
    enddo
  contains
    subroutine make_real(Op)
      type(sparse_matrix_csr),intent(inout) :: Op
      integer                               :: i
      !
      if(.not.Op%status)error stop "real_operators_normal: missing factor"
      do i=1,Op%Nrow
         associate(row=>Op%row(i))
           if(row%size==0)cycle
           if(size(row%cvals)/=row%size)error stop "real_operators_normal: expected complex CSR"
           if(any(aimag(row%cvals)/=0d0))error stop "real_operators_normal: enable CMPLX_NORMAL"
           row%dvals = real(row%cvals,8)
           deallocate(row%cvals)
           allocate(row%cvals(0))
         end associate
      enddo
    end subroutine make_real
  end subroutine real_operators_normal
  !
  subroutine build_hybridization_operators_normal(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: left(Norb,Nbath),right(Norb,Nbath)
    complex(8)             :: V(Nspin,Norb,Nbath)
    integer                :: io,orb,s,t,q,k,parity
    !
    call check_sector(blocks,Nleft,Nright)
    if(Nbath==0)return
    call setup_links(Nleft,Nright,left,right,V)
    if(Nright==0)return
    !
    ! io labels the physical spin even for a spin-independent bath.
    do io=1,Nso
       orb = mod(io-1,Norb)+1
       s = (io-1)/Norb+1
       t = min(s,Nspin)
       if(.not.any(right(orb,:)>0.and.V(t,orb,:)/=zero))cycle
       do q=1,size(blocks)
          k = Target(io,q)
          if(k==0)cycle
          call init_operator_pair(blocks,io,q)
          parity = get_block_parity(blocks(q)%Qleft)
          call build_left_creation(A(io,q),blocks(q)%Left,blocks(k)%Left,orb,s,parity)
          call build_right_bath(B(io,q),blocks(q)%Right,blocks(k)%Right,s,right(orb,:),V(t,orb,:))
       enddo
    enddo
    call build_operator_adjoints()
  end subroutine build_hybridization_operators_normal
  !
  subroutine build_local_operators_normal(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    complex(8),allocatable :: hL(:,:,:),hR(:,:,:)
    integer                :: k,s,t,a,b
    !
    ! Check the active sector before allocating the CSR factors.
    call check_sector(blocks,Nleft,Nright)
    call check_impurity()
    !
    ! Nspin=1 shares the bare one-body matrix, but mfHloc always
    ! resolves both spins. Only the impurity carries the chemical potential.
    allocate(hL(Nleft,Nleft,2),hR(Nright,Nright,2))
    hL = zero
    hR = zero
    do s=1,2
       t = min(s,Nspin)
       do a=1,Norb
          do b=1,Norb
             hL(a,b,s) = impHloc(t,t,a,b)+mfHloc(s,s,a,b)
             if(a==b)then
                hL(a,b,s) = hL(a,b,s)-xmu+(3-2*s)*spin_field(a,3)
             else
                hL(a,b,s) = hL(a,b,s)+exc_field(1)+(3-2*s)*exc_field(4)
             endif
          enddo
       enddo
    enddo
    if(Nbath>0)call add_bath(hL,hR)
    !
    ! Insert local one-body terms and the full interaction on L.
    call init_local_operators(blocks)
    do k=1,size(blocks)
       call add_one_body(Hleft(k),blocks(k)%Left,hL)
       call add_one_body(Hright(k),blocks(k)%Right,hR)
       call add_interaction(Hleft(k),blocks(k)%Left)
    enddo
  end subroutine build_local_operators_normal
  !
  subroutine build_displacement_normal(blocks,G)
    type(block),intent(in)                           :: blocks(:)
    type(sparse_matrix_csr),allocatable,intent(out) :: G(:)
    integer                                         :: q
    !
    if(.not.allocated(g_ph))error stop "build_displacement_normal: missing g_ph"
    if(any(shape(g_ph)/=[Norb,Norb]))error stop "build_displacement_normal: invalid g_ph"
#ifndef _CMPLX_NORMAL
    if(any(aimag(g_ph)/=0d0))error stop "build_displacement_normal: enable CMPLX_NORMAL"
#endif
    !
    ! The cut always contains the entire impurity on the left.
    allocate(G(size(blocks)))
    do q=1,size(blocks)
       call sp_init_matrix(G(q),blocks(q)%DimLeft)
       call add_one_body(G(q),blocks(q)%Left,spread(g_ph,3,2))
    enddo
  end subroutine build_displacement_normal
  !
  subroutine check_impurity()
    integer :: line,orb(4),spin(4)
    !
    if(.not.allocated(impHloc).or..not.allocated(mfHloc).or..not.allocated(spin_field))&
         error stop "check_impurity: missing fields"
    if(any(shape(impHloc)/=[Nspin,Nspin,Norb,Norb]).or.any(shape(mfHloc)/=[2,2,Norb,Norb]))&
         error stop "check_impurity: invalid Hloc shape"
    if(any(shape(spin_field)/=[Norb,3]))error stop "check_impurity: invalid spin_field"
    if(any(spin_field(:,1:2)/=0d0).or.any(exc_field(2:3)/=0d0))error stop "check_impurity: transverse field"
    if(Nspin==2)then
       if(any(impHloc(1,2,:,:)/=zero).or.any(impHloc(2,1,:,:)/=zero))error stop "check_impurity: spin mixing"
    endif
    if(any(mfHloc(1,2,:,:)/=zero).or.any(mfHloc(2,1,:,:)/=zero))error stop "check_impurity: mfHloc spin mixing"
    if(.not.allocated(Uloc_internal).or..not.allocated(Ust_internal).or..not.allocated(Jh_internal).or.&
         .not.allocated(Jx_internal).or..not.allocated(Jp_internal))error stop "check_impurity: missing interaction"
    if(size(Uloc_internal)<Norb.or.any(shape(Ust_internal)/=[Norb,Norb]).or.&
         any(shape(Jh_internal)/=[Norb,Norb]).or.any(shape(Jx_internal)/=[Norb,Norb]).or.&
         any(shape(Jp_internal)/=[Norb,Norb]))error stop "check_impurity: invalid interaction dimensions"
    !
    ! Check charge conservation even if the current block is empty
    ! for one of the spins.
    if(.not.allocated(coulomb_sundry))return
    do line=1,size(coulomb_sundry)
       associate(u=>coulomb_sundry(line))
         if(u%U==0d0)cycle
         orb  = [u%cd_i(1),u%cd_j(1),u%c_k(1),u%c_l(1)]
         spin = [u%cd_i(2),u%cd_j(2),u%c_k(2),u%c_l(2)]
         if(any(orb<1.or.orb>Norb))error stop "check_impurity: invalid sundry orbital"
         if(any(spin<1.or.spin>2))error stop "check_impurity: invalid sundry spin"
         if(sum(spin(1:2))/=sum(spin(3:4)))error stop "check_impurity: sundry changes Nup or Ndw"
       end associate
    enddo
  end subroutine check_impurity
  !
  subroutine check_sector(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    !
    if(ed_mode/="normal".or..not.ed_total_ud)error stop "check_sector: invalid mode"
    if(Nspin<1.or.Nspin>2.or.Nbath<0)error stop "check_sector: invalid Nspin or Nbath"
    if(Nleft<Norb.or.Nright<0.or.Nleft+Nright/=Ns)error stop "check_sector: invalid cut"
    if(.not.allocated(Target))error stop "check_sector: no active sector"
    if(Nso/=2*Norb.or.size(Target,2)/=size(blocks))error stop "check_sector: invalid blocks"
  end subroutine check_sector
  !
  subroutine setup_links(nl,nr,left,right,V)
    integer,intent(in)     :: nl,nr
    integer,intent(out)    :: left(Norb,Nbath),right(Norb,Nbath)
    complex(8),intent(out) :: V(Nspin,Norb,Nbath)
    integer                :: p
    !
    ! Use the same bath labels and amplitudes on both sides.
    if(.not.allocated(getBathStride))error stop "setup_links: missing getBathStride"
    if(any(shape(getBathStride)/=[Norb,Nbath]))error stop "setup_links: invalid getBathStride"
    call get_cut_bath_stride(getBathStride,nl,nr,left,right)
    select case(bath_type)
    case("normal","hybrid")
       if(.not.allocated(dmft_bath%v))error stop "setup_links: missing v"
       if(any(shape(dmft_bath%v)/=shape(V)))error stop "setup_links: invalid v"
       V = dmft_bath%v
    case("replica","general")
       if(.not.allocated(dmft_bath%item))error stop "setup_links: missing bath"
       if(size(dmft_bath%item)/=Nbath)error stop "setup_links: invalid bath size"
       do p=1,Nbath
          if(any(left(:,p)>0).and.any(right(:,p)>0))error stop "setup_links: split replica"
          associate(item=>dmft_bath%item(p))
            if(bath_type=="replica")then
               V(:,:,p) = item%v
            else
               if(.not.allocated(item%vg))error stop "setup_links: missing vg"
               if(size(item%vg)/=Nspin*Norb)error stop "setup_links: invalid vg"
               V(:,:,p) = transpose(reshape(item%vg,[Norb,Nspin]))
            endif
          end associate
       enddo
    case default
       error stop "setup_links: invalid bath_type"
    end select
  end subroutine setup_links
  !
  subroutine add_bath(hL,hR)
    complex(8),intent(inout) :: hL(:,:,:),hR(:,:,:)
    complex(8)               :: E(Nspin,Nspin,Norb,Norb)
    integer                  :: left(Norb,Nbath),right(Norb,Nbath)
    integer                  :: p,a,b,s,t,m,i,j
    complex(8)               :: V(Nspin,Norb,Nbath)
    !
    call setup_links(size(hL,1),size(hR,1),left,right,V)
    m = merge(1,Norb,bath_type=="hybrid")
    if(bath_type=="normal".or.bath_type=="hybrid")then
       if(.not.allocated(dmft_bath%e))error stop "add_bath: missing e"
       if(any(shape(dmft_bath%e)/=[Nspin,m,Nbath]))error stop "add_bath: invalid e"
    else
       if(.not.Hb%status)error stop "add_bath: missing basis"
    endif
    !
    ! Hybrid orbitals share one bath level. A replica stays on one side.
    do p=1,Nbath
       select case(bath_type)
       case("normal","hybrid")
          E = zero
          do a=1,m
             do s=1,Nspin
                E(s,s,a,a) = dmft_bath%e(s,a,p)
             enddo
          enddo
       case("replica","general")
          associate(item=>dmft_bath%item(p))
            if(.not.allocated(item%lambda))error stop "add_bath: missing lambda"
            if(size(item%lambda)/=Hb%Nsym)error stop "add_bath: invalid lambda"
            if(bath_type=="replica")then
               E = build_Hreplica(item%lambda)
            else
               E = build_Hgeneral(item%lambda)
            endif
          end associate
          if(Nspin==2)then
             if(any(E(1,2,:,:)/=zero).or.any(E(2,1,:,:)/=zero))error stop "add_bath: spin mixing"
          endif
       end select
       !
       do s=1,2
          t = min(s,Nspin)
          do a=1,m
             do b=1,m
                if(E(t,t,a,b)==zero)cycle
                if(left(a,p)>0)then
                   i = left(a,p)
                   j = left(b,p)
                   hL(i,j,s) = hL(i,j,s)+E(t,t,a,b)
                else
                   i = right(a,p)
                   j = right(b,p)
                   hR(i,j,s) = hR(i,j,s)+E(t,t,a,b)
                endif
             enddo
          enddo
          do a=1,Norb
             i = left(a,p)
             if(i==0)cycle
             hL(a,i,s) = V(t,a,p)
             hL(i,a,s) = conjg(V(t,a,p))
          enddo
       enddo
    enddo
  end subroutine add_bath
  !
  subroutine add_one_body(Op,maps,h)
    type(sparse_matrix_csr),intent(inout) :: Op
    type(sector_map),intent(in)           :: maps(:)
    complex(8),intent(in)                 :: h(:,:,:)
    integer                               :: s,a,b,i,j,k,m,n,dup,ddw
    real(8)                               :: sg1,sg2
    !
    if(size(maps)/=2)error stop "add_one_body: expected Up and Dw"
    if(.not.allocated(maps(1)%map).or..not.allocated(maps(2)%map))error stop "add_one_body: missing maps"
    dup = size(maps(1)%map)
    ddw = size(maps(2)%map)
    if(dup*ddw/=Op%Nrow)error stop "add_one_body: inconsistent map dimensions"
    !
    ! Both Dw operators cross the same Up sector, so the two signs cancel.
    do s=1,2
       do b=1,size(h,2)
          do a=1,size(h,1)
             if(h(a,b,s)==zero)cycle
             do i=1,size(maps(s)%map)
                if(.not.btest(maps(s)%map(i),b-1))cycle
                call c(b,maps(s)%map(i),m,sg1)
                if(btest(m,a-1))cycle
                call cdg(a,m,n,sg2)
                j = binary_search(maps(s)%map,n)
                if(j==0)error stop "add_one_body: missing ket"
                if(s==1)then
                   do k=0,ddw-1
                      call sp_insert_element(Op,h(a,b,s)*sg1*sg2,j+k*dup,i+k*dup)
                   enddo
                else
                   do k=1,dup
                      call sp_insert_element(Op,h(a,b,s)*sg1*sg2,k+(j-1)*dup,k+(i-1)*dup)
                   enddo
                endif
             enddo
          enddo
       enddo
    enddo
  end subroutine add_one_body
  !
  subroutine add_interaction(Op,maps)
    type(sparse_matrix_csr),intent(inout) :: Op
    type(sector_map),intent(in)           :: maps(:)
    integer                               :: i,j,a,b,line,col,ket(2)
    real(8)                               :: up(Norb),dw(Norb),shift,energy
    !
    ! In hfmode center each density separately, including the constant.
    shift = merge(0.5d0,0d0,hfmode)
    col = 0
    do j=1,size(maps(2)%map)
       do i=1,size(maps(1)%map)
          col = col+1
          ket = [maps(1)%map(i),maps(2)%map(j)]
          do a=1,Norb
             up(a) = merge(1d0,0d0,btest(ket(1),a-1))-shift
             dw(a) = merge(1d0,0d0,btest(ket(2),a-1))-shift
          enddo
          energy = 0d0
          do a=1,Norb
             energy = energy+Uloc_internal(a)*up(a)*dw(a)
             do b=a+1,Norb
                energy = energy+Ust_internal(a,b)*(up(a)*dw(b)+dw(a)*up(b))&
                     +(Ust_internal(a,b)-Jh_internal(a,b))*(up(a)*up(b)+dw(a)*dw(b))
             enddo
          enddo
          if(energy/=0d0)call sp_insert_element(Op,cmplx(energy,0d0,8),col,col)
          !
          ! Exchange moves the spins in opposite directions, pair hopping
          ! moves both from b to a. Jx and Jp multiply ordered bilinears.
          do a=1,Norb
             do b=1,Norb
                if(a==b)cycle
                if(Jx_internal(a,b)/=0d0)call insert_term(Jx_internal(a,b),[a,2],[b,2],[b,1],[a,1])
                if(Jp_internal(a,b)/=0d0)call insert_term(Jp_internal(a,b),[b,2],[a,2],[b,1],[a,1])
             enddo
          enddo
          !
          ! ED_PARSE_UMATRIX stores U d_i^dag d_k d_j^dag d_l.
          if(.not.allocated(coulomb_sundry))cycle
          do line=1,size(coulomb_sundry)
             associate(u=>coulomb_sundry(line))
               if(u%U/=0d0)call insert_term(u%U,u%c_l,u%cd_j,u%c_k,u%cd_i)
             end associate
          enddo
       enddo
    enddo
  contains
    subroutine insert_term(value,l,jdag,k,idag)
      real(8),intent(in) :: value
      integer,intent(in) :: l(2),jdag(2),k(2),idag(2)
      integer            :: site(4),spin(4),state(2),step,s,m,iu,id,row
      real(8)            :: weight,sg
      !
      ! Apply right to left. Count Up particles in the intermediate
      ! state before every Dw operator, including mixed-spin bilinears.
      site = [l(1),jdag(1),k(1),idag(1)]
      spin = [l(2),jdag(2),k(2),idag(2)]
      state = ket
      weight = value
      do step=1,4
         s = spin(step)
         if(s==2)weight = weight*(-1)**popcnt(state(1))
         if(mod(step,2)==1)then
            if(.not.btest(state(s),site(step)-1))return
            call c(site(step),state(s),m,sg)
         else
            if(btest(state(s),site(step)-1))return
            call cdg(site(step),state(s),m,sg)
         endif
         state(s) = m
         weight = weight*sg
      enddo
      !
      iu = binary_search(maps(1)%map,state(1))
      id = binary_search(maps(2)%map,state(2))
      if(iu==0.or.id==0)error stop "insert_term: missing target ket"
      row = iu+(id-1)*size(maps(1)%map)
      call sp_insert_element(Op,cmplx(weight,0d0,8),row,col)
    end subroutine insert_term
  end subroutine add_interaction
END MODULE ED_OPERATORS_NORMAL
