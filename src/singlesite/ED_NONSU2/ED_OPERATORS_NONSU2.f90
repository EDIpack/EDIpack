MODULE ED_OPERATORS_NONSU2
  USE SF_CONSTANTS,     only: zero,one,xi
  USE ED_INPUT_VARS,    only: bath_type,Nbath,ed_mode,Nph,Norb,Nspin,xmu,hfmode,exc_field
  USE ED_VARS_GLOBAL,   only: dmft_bath,Ns,impHloc,mfHloc,spin_field,coulomb_sundry,&
                              Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_AUX_FUNX,      only: bdecomp,c,cdg,binary_search
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_insert_element
  USE ED_BATH_REPLICA,  only: Hb,build_Hreplica,build_Hgeneral
  USE ED_CUT,           only: get_cut_bath_stride
  USE ED_VARS_GLOBAL,   only: getBathStride
  USE ED_BLOCKS,        only: block
  USE ED_OPERATORS,     only: init_local_operators,Hleft,Hright,A,B,Nso,Target,&
                              init_operator_pair,get_block_parity,build_operator_adjoints
  USE ED_OPERATORS,     only: build_left_creation,build_right_bath
  implicit none
  private
  !
  ! After init_operators, fill replicated Hleft/Hright for blocks(:)
  ! at fixed N, with Nleft and Nright levels per spin. Then build
  ! the crossing A,B pairs and their adjoints for the same cut.
  ! Uses the initialized impurity and bath on each rank, no MPI.
  ! Invalid cuts, phonons and incompatible bath shapes stop.
  public :: build_local_operators_nonsu2
  public :: build_hybridization_operators_nonsu2
contains
  subroutine add_impurity_nonsu2(spH0,FockMap,Ns,MpiIstart,MpiIend)
    type(sparse_matrix_csr),intent(inout) :: spH0
    integer,intent(in)                    :: FockMap(:),Ns,MpiIstart,MpiIend
    integer                               :: DimEl,i,j,i_el,j_el,iph,m,ib(2*Ns)
    integer                               :: iorb,jorb,k1,k2,k3,k4,iline
    integer                               :: orbvec(2),orbvec_dag(2),spinvec(2),spinvec_dag(2)
    real(8)                               :: nup(Norb),ndw(Norb),sg1,sg2,sg3,sg4
    complex(8)                            :: htmp
    integer                               :: ispin,jspin,ialfa,ibeta
    logical                               :: Jcondition
    ! The stored includes insert into replicated CSR rows here.
    logical,parameter                     :: MpiStatus=.false.
    integer,parameter                     :: MpiComm=0
    !
    DimEl = size(FockMap)
    if(Ns<Norb.or.DimEl==0)error stop "add_impurity_nonsu2: invalid Ns or FockMap"
    if(.not.spH0%status)error stop "add_impurity_nonsu2: uninitialized matrix"
    if(spH0%Nrow/=DimEl.or.spH0%Ncol/=DimEl)error stop "add_impurity_nonsu2: invalid matrix shape"
    if(MpiIstart<1.or.MpiIend>DimEl)error stop "add_impurity_nonsu2: invalid rows"
    !
    ! The starting Fock state labels the row, hence the conjugate
    ! hopping amplitude in the stored representation.
    include "stored/Himp.f90"
    include "stored/Hint.f90"
  end subroutine add_impurity_nonsu2

  subroutine setup_links(blocks,nl,nr,left,right,V)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    integer,intent(out)    :: left(Norb,Nbath),right(Norb,Nbath)
    complex(8),intent(out) :: V(2,2,Norb,Nbath)
    integer                :: p,s
    !
    if(ed_mode/="nonsu2".or.Nspin/=2.or.Nph/=0)error stop "setup_links: invalid sector"
    if(nl<Norb.or.nr<0.or.nl+nr/=Ns.or.Nbath<0)error stop "setup_links: invalid cut"
    if(.not.allocated(Target))error stop "setup_links: no active sector"
    if(Nso/=2*Norb.or.size(Target,2)/=size(blocks))error stop "setup_links: inconsistent blocks"
    if(Nbath==0)return
    if(.not.allocated(getBathStride))error stop "setup_links: missing getBathStride"
    call get_cut_bath_stride(getBathStride,nl,nr,left,right)
    !
    ! V carries impurity spin first, bath spin second.
    V = zero
    select case(bath_type)
    case("normal","hybrid")
       if(.not.allocated(dmft_bath%v).or..not.allocated(dmft_bath%u))error stop "setup_links: missing v or u"
       if(any(shape(dmft_bath%v)/=[2,Norb,Nbath]))error stop "setup_links: invalid v"
       if(any(shape(dmft_bath%u)/=[2,Norb,Nbath]))error stop "setup_links: invalid u"
       do s=1,2
          V(s,s,:,:) = dmft_bath%v(s,:,:)
          V(s,3-s,:,:) = dmft_bath%u(s,:,:)
       enddo
    case("replica","general")
       if(.not.allocated(dmft_bath%item))error stop "setup_links: missing bath"
       if(size(dmft_bath%item)/=Nbath)error stop "setup_links: invalid bath size"
       do p=1,Nbath
          if(any(left(:,p)>0).and.any(right(:,p)>0))error stop "setup_links: split replica"
          associate(item=>dmft_bath%item(p))
            if(bath_type=="general")then
               if(.not.allocated(item%vg))error stop "setup_links: missing vg"
               if(size(item%vg)/=2*Norb)error stop "setup_links: invalid vg"
               V(1,1,:,p) = item%vg(:Norb)
               V(2,2,:,p) = item%vg(Norb+1:)
            else
               V(1,1,:,p) = item%v
               V(2,2,:,p) = item%v
            endif
          end associate
       enddo
    case default
       error stop "setup_links: invalid bath_type"
    end select
  end subroutine setup_links

  subroutine build_local_operators_nonsu2(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: left(Norb,Nbath),right(Norb,Nbath),k,p,m,s,t,a,b
    complex(8)             :: V(2,2,Norb,Nbath)
    complex(8),allocatable :: E(:,:,:,:,:)
    !
    call setup_links(blocks,Nleft,Nright,left,right,V)
    !
    ! Prepare one spin-orbital Hamiltonian per bath group.
    m = merge(1,Norb,bath_type=="hybrid")
    allocate(E(2,2,m,m,Nbath))
    E = zero
    do p=1,Nbath
       select case(bath_type)
       case("normal","hybrid")
          if(.not.allocated(dmft_bath%e))error stop "build_local_operators_nonsu2: missing e"
          if(any(shape(dmft_bath%e)/=[2,m,Nbath]))error stop "build_local_operators_nonsu2: invalid e"
          do a=1,m
             do s=1,2
                E(s,s,a,a,p) = dmft_bath%e(s,a,p)
             enddo
          enddo
       case("replica","general")
          if(.not.Hb%status)error stop "build_local_operators_nonsu2: missing basis"
          associate(item=>dmft_bath%item(p))
            if(.not.allocated(item%lambda))error stop "build_local_operators_nonsu2: missing lambda"
            if(size(item%lambda)/=Hb%Nsym)error stop "build_local_operators_nonsu2: invalid lambda"
            if(bath_type=="replica")then
               E(:,:,:,:,p) = build_Hreplica(item%lambda)
            else
               E(:,:,:,:,p) = build_Hgeneral(item%lambda)
            endif
          end associate
       end select
    enddo
    !
    call init_local_operators(blocks)
    do k=1,size(blocks)
       associate(L=>blocks(k)%Left(1)%map,R=>blocks(k)%Right(1)%map)
         call add_impurity_nonsu2(Hleft(k),L,Nleft,1,size(L))
         do p=1,Nbath
            do s=1,2
               do t=1,2
                  ! The shared hybrid bath has only one energy per spin.
                  do a=1,m
                     do b=1,m
                        if(E(s,t,a,b,p)==zero)cycle
                        if(left(a,p)>0)then
                           call hop(Hleft(k),L,left(a,p)+(s-1)*Nleft,left(b,p)+(t-1)*Nleft,E(s,t,a,b,p))
                        else
                           call hop(Hright(k),R,right(a,p)+(s-1)*Nright,right(b,p)+(t-1)*Nright,E(s,t,a,b,p))
                        endif
                     enddo
                  enddo
                  ! Only links entirely on L belong to Hleft.
                  do a=1,Norb
                     if(left(a,p)==0.or.V(s,t,a,p)==zero)cycle
                     call hop(Hleft(k),L,a+(s-1)*Nleft,left(a,p)+(t-1)*Nleft,V(s,t,a,p))
                     call hop(Hleft(k),L,left(a,p)+(t-1)*Nleft,a+(s-1)*Nleft,conjg(V(s,t,a,p)))
                  enddo
               enddo
            enddo
         enddo
       end associate
    enddo
  end subroutine build_local_operators_nonsu2

  ! Insert h*c^dag(dst)*c(src) acting on columns, including dst=src.
  subroutine hop(Op,Map,dst,src,h)
    type(sparse_matrix_csr),intent(inout) :: Op
    integer,intent(in)                    :: Map(:),dst,src
    complex(8),intent(in)                 :: h
    integer                               :: i,j,m,n
    real(8)                               :: sg1,sg2
    !
    do i=1,size(Map)
       if(.not.btest(Map(i),src-1))cycle
       call c(src,Map(i),m,sg1)
       if(btest(m,dst-1))cycle
       call cdg(dst,m,n,sg2)
       j = binary_search(Map,n)
       if(j==0)error stop "hop: missing target state"
       call sp_insert_element(Op,h*sg1*sg2,j,i)
    enddo
  end subroutine hop

  subroutine build_hybridization_operators_nonsu2(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: left(Norb,Nbath),right(Norb,Nbath),io,s,t,aorb,q,k,parity
    complex(8)             :: V(2,2,Norb,Nbath)
    !
    call setup_links(blocks,Nleft,Nright,left,right,V)
    if(Nright==0.or.Nbath==0)return
    !
    ! Both bath spins lower the same charge. Accumulate them in B.
    do io=1,Nso
       aorb = modulo(io-1,Norb)+1
       s = (io-1)/Norb+1
       if(.not.any(right(aorb,:)>0.and.any(V(s,:,aorb,:)/=zero,dim=1)))cycle
       do q=1,size(blocks)
          k = Target(io,q)
          if(k==0)cycle
          call init_operator_pair(blocks,io,q)
          parity = get_block_parity(blocks(q)%Qleft)
          call build_left_creation(A(io,q),blocks(q)%Left(1)%map,blocks(k)%Left(1)%map,&
               aorb+(s-1)*Nleft,parity)
          do t=1,2
             call build_right_bath(B(io,q),blocks(q)%Right(1)%map,blocks(k)%Right(1)%map,&
                  (t-1)*Nright,right(aorb,:),V(s,t,aorb,:))
          enddo
       enddo
    enddo
    call build_operator_adjoints()
  end subroutine build_hybridization_operators_nonsu2
END MODULE ED_OPERATORS_NONSU2
