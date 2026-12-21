MODULE ED_HAMILTONIAN_NONSU2_FACTORIZED_HxV
  !:synopsis: Factorized NONSU2 Hamiltonian in native block order.
  USE ED_INPUT_VARS
  USE ED_AUX_FUNX
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE SF_CONSTANTS, only: zero,one,xi
  USE ED_VARS_GLOBAL
  USE ED_BATH_REPLICA
  USE ED_SPARSE_MATRIX
  USE ED_FACTORIZED_HxV
  implicit none
  private
  !
  logical,parameter :: is_complex=.true.
  ! Replicated left factors, exposed for storage profiling.
  type(sparse_matrix_csr),allocatable,protected,public :: coupling(:)
  !
  ! For sector isector return the serial blocks and cut (nl,nr).
  ! Build replicated local and crossing operators at fixed N.
  ! Invalid cuts, bath shapes or missing target states stop.
  ! Release the factors and the same blocks before changing sector.
  public :: ed_buildH_factorized_nonsu2,ed_deleteH_factorized_nonsu2
  !
  ! Each active rank builds the same factors from blocks(:) and
  ! the supplied per-spin cut (nl,nr), without exchanging rows.
  ! ED_MPI_NONSU2 owns the distributed layout and communicator.
  public :: build_nonsu2_factors_MPI,delete_nonsu2_factors_MPI
  !
  ! Return Hv for Nph+1 consecutive electronic slices, left index
  ! fastest. Nloc is the full serial or active rank local length.
  ! Only electronic terms communicate. Invalid lengths stop.
  public :: factorizedMatVec_nonsu2_main
  public :: factorizedMatVec_MPI_nonsu2_main

contains

  subroutine ed_buildH_factorized_nonsu2(isector,blocks,nl,nr)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    !
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    call build_nonsu2_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
  end subroutine ed_buildH_factorized_nonsu2


  subroutine build_nonsu2_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_nonsu2_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
  end subroutine build_nonsu2_factors_MPI


  subroutine build_nonsu2_operators(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: left(Norb,Nbath),right(Norb,Nbath)
    integer                :: q,k,p,s,t,ia,ja,width,io,site,parity
    complex(8)             :: V(2,2,Norb,Nbath)
    complex(8),allocatable :: E(:,:,:,:,:)
    !
    ! Local variables for the STORED impurity terms on L.
    integer                :: DimEl,i,j,i_el,j_el,iph,m,ib(2*Nleft)
    integer                :: iorb,jorb,k1,k2,k3,k4,iline
    integer                :: orbvec(2),orbvec_dag(2),spinvec(2),spinvec_dag(2)
    integer                :: ispin,jspin,ialfa,ibeta
    real(8)                :: nup(Norb),ndw(Norb),sg1,sg2,sg3,sg4
    complex(8)             :: htmp
    logical                :: Jcondition
    logical,parameter      :: MpiStatus=.false.
    integer,parameter      :: MpiComm=0,MpiIstart=1
    !
    if(ed_mode/="nonsu2".or.Nspin/=2)error stop "build_nonsu2_operators: invalid sector"
    if(Nleft<Norb.or.Nright<0.or.Nleft+Nright/=Ns.or.Nbath<0)error stop "build_nonsu2_operators: invalid cut"
    !
    ! Set the operator slots and charge targets, including inactive links.
    call init_operators(blocks,Norb,ed_mode)
    !
    !---------------------------------------------------------------
    ! Bath energies and hybridizations for both sides of the cut.
    ! V(s,t,ia,p) couples impurity spin s to bath spin t.
    !---------------------------------------------------------------
    width = merge(1,Norb,bath_type=="hybrid")
    allocate(E(2,2,width,width,Nbath))
    E = zero
    V = zero
    if(Nbath>0)then
       if(.not.allocated(getBathStride))error stop "build_nonsu2_operators: missing getBathStride"
       call get_cut_bath_stride(getBathStride,Nleft,Nright,left,right)
       !
       select case(bath_type)
       case("normal","hybrid")
          if(.not.allocated(dmft_bath%e))error stop "build_nonsu2_operators: missing e"
          if(any(shape(dmft_bath%e)/=[2,width,Nbath]))error stop "build_nonsu2_operators: invalid e"
          if(.not.allocated(dmft_bath%v).or..not.allocated(dmft_bath%u))error stop "build_nonsu2_operators: missing v or u"
          if(any(shape(dmft_bath%v)/=[2,Norb,Nbath]))error stop "build_nonsu2_operators: invalid v"
          if(any(shape(dmft_bath%u)/=[2,Norb,Nbath]))error stop "build_nonsu2_operators: invalid u"
          do s=1,2
             V(s,s,:,:)   = dmft_bath%v(s,:,:)
             V(s,3-s,:,:) = dmft_bath%u(s,:,:)
             do ia=1,width
                E(s,s,ia,ia,:) = dmft_bath%e(s,ia,:)
             enddo
          enddo
       case("replica","general")
          if(.not.Hb%status)error stop "build_nonsu2_operators: missing basis"
          if(.not.allocated(dmft_bath%item))error stop "build_nonsu2_operators: missing bath"
          if(size(dmft_bath%item)/=Nbath)error stop "build_nonsu2_operators: invalid bath size"
          do p=1,Nbath
             if(any(left(:,p)>0).and.any(right(:,p)>0))error stop "build_nonsu2_operators: split replica"
             associate(item=>dmft_bath%item(p))
               if(.not.allocated(item%lambda))error stop "build_nonsu2_operators: missing lambda"
               if(size(item%lambda)/=Hb%Nsym)error stop "build_nonsu2_operators: invalid lambda"
               if(bath_type=="general")then
                  if(.not.allocated(item%vg))error stop "build_nonsu2_operators: missing vg"
                  if(size(item%vg)/=2*Norb)error stop "build_nonsu2_operators: invalid vg"
                  E(:,:,:,:,p) = build_Hgeneral(item%lambda)
                  V(1,1,:,p) = item%vg(:Norb)
                  V(2,2,:,p) = item%vg(Norb+1:)
               else
                  E(:,:,:,:,p) = build_Hreplica(item%lambda)
                  V(1,1,:,p) = item%v
                  V(2,2,:,p) = item%v
               endif
             end associate
          enddo
       case default
          error stop "build_nonsu2_operators: invalid bath_type"
       end select
    endif
    !
    !---------------------------------------------------------------
    ! Local Hamiltonians. The impurity belongs entirely to L.
    !---------------------------------------------------------------
    do q=1,size(blocks)
       call sp_init_matrix(Hleft(q),blocks(q)%DimLeft)
       call sp_init_matrix(Hright(q),blocks(q)%DimRight)
       !
       ! The STORED terms use Ns as the spin stride and insert rows
       ! of the full left matrix on each rank.
       DimEl = blocks(q)%DimLeft
       associate(Ns=>Nleft,FockMap=>blocks(q)%Left(1)%map,&
            spH0=>Hleft(q),MpiIend=>DimEl)
         include "stored/Himp.f90"
         include "stored/Hint.f90"
       end associate
       !
       associate(L=>blocks(q)%Left(1)%map,R=>blocks(q)%Right(1)%map)
         do p=1,Nbath
            do s=1,2
               do t=1,2
                  ! The shared hybrid bath has only one energy per spin.
                  do ia=1,width
                     do ja=1,width
                        if(E(s,t,ia,ja,p)==zero)cycle
                        if(left(ia,p)>0)then
                           call hop(Hleft(q),L,left(ia,p)+(s-1)*Nleft,left(ja,p)+(t-1)*Nleft,E(s,t,ia,ja,p))
                        else
                           call hop(Hright(q),R,right(ia,p)+(s-1)*Nright,right(ja,p)+(t-1)*Nright,E(s,t,ia,ja,p))
                        endif
                     enddo
                  enddo
                  ! Only links entirely on L belong to Hleft.
                  do ia=1,Norb
                     if(left(ia,p)==0.or.V(s,t,ia,p)==zero)cycle
                     call hop(Hleft(q),L,ia+(s-1)*Nleft,left(ia,p)+(t-1)*Nleft,V(s,t,ia,p))
                     call hop(Hleft(q),L,left(ia,p)+(t-1)*Nleft,ia+(s-1)*Nleft,conjg(V(s,t,ia,p)))
                  enddo
               enddo
            enddo
         enddo
       end associate
    enddo
    deallocate(E)
    !
    !---------------------------------------------------------------
    ! Crossing terms. Both spins take (NL,NR) to (NL+1,NR-1).
    ! Rows belong to the target k, columns to the source q.
    !---------------------------------------------------------------
    do s=1,2
       do ia=1,Norb
          io = ia+(s-1)*Norb
          if(.not.any(right(ia,:)>0.and.any(V(s,:,ia,:)/=zero,dim=1)))cycle
          do q=1,size(blocks)
             k = Target(io,q)
             if(k==0)cycle
             call sp_init_matrix(A(io,q),blocks(k)%DimLeft,blocks(q)%DimLeft)
             call sp_init_matrix(B(io,q),blocks(k)%DimRight,blocks(q)%DimRight)
             !
             ! A = d^dagger P_L. Evaluate parity before creation.
             parity = (-1)**blocks(q)%Qleft(1)
             site = ia+(s-1)*Nleft
             associate(MapI=>blocks(q)%Left(1)%map,MapF=>blocks(k)%Left(1)%map)
               do i=1,size(MapI)
                  if(btest(MapI(i),site-1))cycle
                  call cdg(site,MapI(i),m,sg1)
                  j = binary_search(MapF,m)
                  if(j==0)error stop "build_nonsu2_operators: missing left state"
                  call sp_insert_element(A(io,q),one*parity*sg1,j,i)
               enddo
             end associate
             !
             ! B = sum_{t,p} V(s,t,ia,p) c(t,p) on R.
             associate(MapI=>blocks(q)%Right(1)%map,MapF=>blocks(k)%Right(1)%map)
               do t=1,2
                  do p=1,Nbath
                     if(right(ia,p)==0.or.V(s,t,ia,p)==zero)cycle
                     site = right(ia,p)+(t-1)*Nright
                     do i=1,size(MapI)
                        if(.not.btest(MapI(i),site-1))cycle
                        call c(site,MapI(i),m,sg1)
                        j = binary_search(MapF,m)
                        if(j==0)error stop "build_nonsu2_operators: missing right state"
                        call sp_insert_element(B(io,q),V(s,t,ia,p)*sg1,j,i)
                     enddo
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
    if(Nph>0)call build_displacement(blocks,Nleft,coupling)
    !
  contains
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
  end subroutine build_nonsu2_operators


  subroutine ed_deleteH_factorized_nonsu2(blocks)
    type(block),allocatable,intent(inout) :: blocks(:)
    !
    call delete_displacement(coupling)
    call delete_factorized_HxV()
    call delete_operators()
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_nonsu2


  subroutine delete_nonsu2_factors_MPI()
    call delete_displacement(coupling)
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_nonsu2_factors_MPI


  subroutine factorizedMatVec_nonsu2_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_slices(v,Hv,coupling,.false.)
  end subroutine factorizedMatVec_nonsu2_main

  subroutine factorizedMatVec_MPI_nonsu2_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_slices(v,Hv,coupling,.true.)
  end subroutine factorizedMatVec_MPI_nonsu2_main

END MODULE ED_HAMILTONIAN_NONSU2_FACTORIZED_HxV
