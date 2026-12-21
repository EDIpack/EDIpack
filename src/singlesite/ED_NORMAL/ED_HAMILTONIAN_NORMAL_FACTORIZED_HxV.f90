MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
  !:synopsis: Factorized NORMAL Hamiltonian in native block order.
  USE ED_INPUT_VARS
  USE ED_AUX_FUNX
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE SF_CONSTANTS, only: zero,one
  USE ED_VARS_GLOBAL
  USE ED_BATH_REPLICA
  USE ED_SPARSE_MATRIX
  USE ED_FACTORIZED_HxV
  implicit none
  private
  !
#ifdef _CMPLX_NORMAL
  logical,parameter :: is_complex=.true.
#else
  logical,parameter :: is_complex=.false.
#endif
  !
  ! Replicated left factors, exposed for storage profiling.
  type(sparse_matrix_csr),allocatable,protected,public :: coupling(:)
  !
  ! For sector isector return the serial blocks and cut (nl,nr).
  ! Require ed_total_ud and spin-conserving impurity and bath terms.
  ! Left contains the impurity. Up is fast on both sides. Invalid
  ! maps, split replicas or complex terms in a real build stop.
  ! Release the factors and the same blocks before changing sector.
  public :: ed_buildH_factorized_normal,ed_deleteH_factorized_normal
  !
  ! Active ranks build replicated factors for blocks(:) and the
  ! per-spin cut (nl,nr). Only the vector layout is distributed.
  ! ED_MPI_NORMAL owns the distributed layout and communicator.
  public :: build_normal_factors_MPI,delete_normal_factors_MPI
  !
  ! Return Hv for Nph+1 consecutive electronic slices, left index
  ! fastest. Nloc is the full serial or active rank local length.
  ! Only electronic terms communicate. Invalid lengths stop.
  public :: factorizedMatVec_normal_main
  public :: factorizedMatVec_MPI_normal_main

contains

  subroutine ed_buildH_factorized_normal(isector,blocks,nl,nr)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    !
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
  end subroutine ed_buildH_factorized_normal


  subroutine build_normal_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_normal_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
  end subroutine build_normal_factors_MPI


  subroutine build_normal_operators(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: left(Norb,Nbath),right(Norb,Nbath)
    integer                :: q,k,io,orb,s,t,p,ia,ja,m,i,j,site,parity
    integer                :: dupI,dupF,iup,idw,upParity
    real(8)                :: sg
    complex(8)             :: E(Nspin,Nspin,Norb,Norb),V(Nspin,Norb,Nbath)
    complex(8),allocatable :: hL(:,:,:),hR(:,:,:)
    !
    if(ed_mode/="normal".or..not.ed_total_ud)error stop "build_normal_operators: invalid mode"
    if(Nspin<1.or.Nspin>2.or.Nbath<0)error stop "build_normal_operators: invalid Nspin or Nbath"
    if(Nleft<Norb.or.Nright<0.or.Nleft+Nright/=Ns)error stop "build_normal_operators: invalid cut"
    call check_impurity()
    if(Nph>0)then
       if(.not.allocated(g_ph))error stop "build_normal_operators: missing g_ph"
       if(any(shape(g_ph)/=[Norb,Norb]))error stop "build_normal_operators: invalid g_ph"
#ifndef _CMPLX_NORMAL
       if(any(aimag(g_ph)/=0d0))error stop "build_normal_operators: enable CMPLX_NORMAL"
#endif
    endif
    call init_operators(blocks,Norb,ed_mode)
    !
    !---------------------------------------------------------------
    ! One-body terms. Use the same bath indices for local and
    ! crossing hybridizations.
    !---------------------------------------------------------------
    ! Nspin=1 shares the bare one-body matrix, but mfHloc always
    ! resolves both spins. Only the impurity carries the chemical potential.
    allocate(hL(Nleft,Nleft,2),hR(Nright,Nright,2))
    hL = zero
    hR = zero
    do s=1,2
       t = min(s,Nspin)
       do ia=1,Norb
          do ja=1,Norb
             hL(ia,ja,s) = impHloc(t,t,ia,ja)+mfHloc(s,s,ia,ja)
             if(ia==ja)then
                hL(ia,ja,s) = hL(ia,ja,s)-xmu+(3-2*s)*spin_field(ia,3)
             else
                hL(ia,ja,s) = hL(ia,ja,s)+exc_field(1)+(3-2*s)*exc_field(4)
             endif
          enddo
       enddo
    enddo
    !
    if(Nbath>0)then
       if(.not.allocated(getBathStride))error stop "build_normal_operators: missing getBathStride"
       if(any(shape(getBathStride)/=[Norb,Nbath]))error stop "build_normal_operators: invalid getBathStride"
       call get_cut_bath_stride(getBathStride,Nleft,Nright,left,right)
       m = merge(1,Norb,bath_type=="hybrid")
       select case(bath_type)
       case("normal","hybrid")
          if(.not.allocated(dmft_bath%v))error stop "build_normal_operators: missing v"
          if(any(shape(dmft_bath%v)/=shape(V)))error stop "build_normal_operators: invalid v"
          if(.not.allocated(dmft_bath%e))error stop "build_normal_operators: missing e"
          if(any(shape(dmft_bath%e)/=[Nspin,m,Nbath]))error stop "build_normal_operators: invalid e"
          V = dmft_bath%v
       case("replica","general")
          if(.not.Hb%status)error stop "build_normal_operators: missing basis"
          if(.not.allocated(dmft_bath%item))error stop "build_normal_operators: missing bath"
          if(size(dmft_bath%item)/=Nbath)error stop "build_normal_operators: invalid bath size"
       case default
          error stop "build_normal_operators: invalid bath_type"
       end select
       !
       ! Hybrid orbitals share one bath level. A replica stays on one side.
       do p=1,Nbath
          select case(bath_type)
          case("normal","hybrid")
             E = zero
             do ia=1,m
                do s=1,Nspin
                   E(s,s,ia,ia) = dmft_bath%e(s,ia,p)
                enddo
             enddo
          case("replica","general")
             if(any(left(:,p)>0).and.any(right(:,p)>0))error stop "build_normal_operators: split replica"
             associate(item=>dmft_bath%item(p))
               if(.not.allocated(item%lambda))error stop "build_normal_operators: missing lambda"
               if(size(item%lambda)/=Hb%Nsym)error stop "build_normal_operators: invalid lambda"
               if(bath_type=="replica")then
                  V(:,:,p) = item%v
                  E = build_Hreplica(item%lambda)
               else
                  if(.not.allocated(item%vg))error stop "build_normal_operators: missing vg"
                  if(size(item%vg)/=Nspin*Norb)error stop "build_normal_operators: invalid vg"
                  V(:,:,p) = transpose(reshape(item%vg,[Norb,Nspin]))
                  E = build_Hgeneral(item%lambda)
               endif
             end associate
             if(Nspin==2)then
                if(any(E(1,2,:,:)/=zero).or.any(E(2,1,:,:)/=zero))error stop "build_normal_operators: spin mixing"
             endif
          end select
          !
          do s=1,2
             t = min(s,Nspin)
             do ia=1,m
                do ja=1,m
                   if(E(t,t,ia,ja)==zero)cycle
                   if(left(ia,p)>0)then
                      i = left(ia,p)
                      j = left(ja,p)
                      hL(i,j,s) = hL(i,j,s)+E(t,t,ia,ja)
                   else
                      i = right(ia,p)
                      j = right(ja,p)
                      hR(i,j,s) = hR(i,j,s)+E(t,t,ia,ja)
                   endif
                enddo
             enddo
             do ia=1,Norb
                i = left(ia,p)
                if(i==0)cycle
                hL(ia,i,s) = V(t,ia,p)
                hL(i,ia,s) = conjg(V(t,ia,p))
             enddo
          enddo
       enddo
    endif
    !
    !---------------------------------------------------------------
    ! Local Hamiltonians. Up is the fast index on both sides.
    !---------------------------------------------------------------
    do q=1,size(blocks)
       call sp_init_matrix(Hleft(q),blocks(q)%DimLeft)
       call sp_init_matrix(Hright(q),blocks(q)%DimRight)
       call add_one_body(Hleft(q),blocks(q)%Left,hL)
       call add_one_body(Hright(q),blocks(q)%Right,hR)
       call add_interaction(Hleft(q),blocks(q)%Left)
    enddo
    deallocate(hL,hR)
    !
    !---------------------------------------------------------------
    ! Crossing terms. Create on L and annihilate on R with the
    ! same physical spin, even for spin-independent bath parameters.
    !---------------------------------------------------------------
    do s=1,2
       t = min(s,Nspin)
       ! All orbitals of spin s leave the same spectator maps intact.
       do q=1,size(blocks)
          k = Target(1+(s-1)*Norb,q)
          if(k==0)cycle
          associate(Li=>blocks(q)%Left(3-s)%map,Lf=>blocks(k)%Left(3-s)%map,&
                    Ri=>blocks(q)%Right(3-s)%map,Rf=>blocks(k)%Right(3-s)%map)
            if(size(Li)/=size(Lf).or.size(Ri)/=size(Rf))error stop "build_normal_operators: spectator dimensions"
            if(any(Li/=Lf).or.any(Ri/=Rf))error stop "build_normal_operators: spectator states"
          end associate
       enddo
       !
       do orb=1,Norb
          io = orb+(s-1)*Norb
          if(.not.any(right(orb,:)>0.and.V(t,orb,:)/=zero))cycle
          do q=1,size(blocks)
             k = Target(io,q)
             if(k==0)cycle
             call sp_init_matrix(A(io,q),blocks(k)%DimLeft,blocks(q)%DimLeft)
             call sp_init_matrix(B(io,q),blocks(k)%DimRight,blocks(q)%DimRight)
             !
             ! A = d^dagger P_L. Dw also crosses all Up modes on L.
             parity = (-1)**sum(blocks(q)%Qleft)
             upParity = (-1)**blocks(q)%Qleft(1)
             associate(src=>blocks(q)%Left,dst=>blocks(k)%Left)
               dupI = size(src(1)%map)
               dupF = size(dst(1)%map)
               do i=1,size(src(s)%map)
                  if(btest(src(s)%map(i),orb-1))cycle
                  call cdg(orb,src(s)%map(i),m,sg)
                  j = binary_search(dst(s)%map,m)
                  if(j==0)error stop "build_normal_operators: missing left state"
                  if(s==1)then
                     do idw=0,size(src(2)%map)-1
                        call sp_insert_element(A(io,q),one*parity*sg,j+idw*dupF,i+idw*dupI)
                     enddo
                  else
                     do iup=1,dupI
                        call sp_insert_element(A(io,q),one*parity*sg*upParity,&
                             iup+(j-1)*dupF,iup+(i-1)*dupI)
                     enddo
                  endif
               enddo
             end associate
             !
             ! B = sum_p V_p c_p. Dw crosses the Up modes on R only.
             upParity = (-1)**blocks(q)%Qright(1)
             associate(src=>blocks(q)%Right,dst=>blocks(k)%Right)
               dupI = size(src(1)%map)
               dupF = size(dst(1)%map)
               do p=1,Nbath
                  site = right(orb,p)
                  if(site==0.or.V(t,orb,p)==zero)cycle
                  do i=1,size(src(s)%map)
                     if(.not.btest(src(s)%map(i),site-1))cycle
                     call c(site,src(s)%map(i),m,sg)
                     j = binary_search(dst(s)%map,m)
                     if(j==0)error stop "build_normal_operators: missing right state"
                     if(s==1)then
                        do idw=0,size(src(2)%map)-1
                           call sp_insert_element(B(io,q),V(t,orb,p)*sg,j+idw*dupF,i+idw*dupI)
                        enddo
                     else
                        do iup=1,dupI
                           call sp_insert_element(B(io,q),V(t,orb,p)*sg*upParity,&
                                iup+(j-1)*dupF,iup+(i-1)*dupI)
                        enddo
                     endif
                  enddo
               enddo
             end associate
             !
             ! Reverse transition k -> q.
             call sp_hconjg_matrix(A(io,q),A(io+Nso,k))
             call sp_hconjg_matrix(B(io,q),B(io+Nso,k))
          enddo
       enddo
    enddo
    !
#ifndef _CMPLX_NORMAL
    ! Convert only after all complex contributions have been summed.
    call real_operators_normal()
#endif
    !
    ! Both spins couple to the same displacement on the impurity.
    if(Nph>0)then
       allocate(coupling(size(blocks)))
       do q=1,size(blocks)
          call sp_init_matrix(coupling(q),blocks(q)%DimLeft)
          call add_one_body(coupling(q),blocks(q)%Left,spread(g_ph,3,2))
       enddo
    endif
  end subroutine build_normal_operators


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
    if(min(dup,ddw)<1)error stop "add_one_body: empty spin map"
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

#ifndef _CMPLX_NORMAL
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
#endif

  subroutine ed_deleteH_factorized_normal(blocks)
    type(block),allocatable,intent(inout) :: blocks(:)
    !
    call delete_displacement(coupling)
    call delete_factorized_HxV()
    call delete_operators()
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_normal


  subroutine delete_normal_factors_MPI()
    call delete_displacement(coupling)
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_normal_factors_MPI


  subroutine factorizedMatVec_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_slices(v,Hv,coupling,.false.)
  end subroutine factorizedMatVec_normal_main

  subroutine factorizedMatVec_MPI_normal_main(Nloc,v,Hv)
    integer    :: Nloc
#ifdef _CMPLX_NORMAL
    complex(8) :: v(Nloc),Hv(Nloc)
#else
    real(8)    :: v(Nloc),Hv(Nloc)
#endif
    !
    call apply_slices(v,Hv,coupling,.true.)
  end subroutine factorizedMatVec_MPI_normal_main

END MODULE ED_HAMILTONIAN_NORMAL_FACTORIZED_HxV
