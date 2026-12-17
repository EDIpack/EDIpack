MODULE ED_OPERATORS_SUPERC
  USE SF_CONSTANTS,     only: zero,one
  USE ED_INPUT_VARS,    only: bath_type,Nbath,ed_mode,Nph,Norb,Nspin,xmu,hfmode,pair_field
  USE ED_VARS_GLOBAL,   only: Nnambu,dmft_bath,Ns,impHloc,mfHloc,impHloc_anomalous,coulomb_sundry,&
                              Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_AUX_FUNX,      only: bdecomp,c,cdg,binary_search
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_insert_element
  USE ED_BATH_REPLICA,  only: Hb,build_Hreplica,build_Hgeneral
  USE ED_CUT,           only: get_cut_bath_stride
  USE ED_VARS_GLOBAL,   only: getBathStride
  USE ED_BLOCKS,        only: block
  USE ED_OPERATORS,     only: init_local_operators,Hleft,Hright
  implicit none
  private

  ! After init_operators, initialize replicated square matrices for
  ! blocks(:) of a phonon-free SUPERC sector. The first Norb sites
  ! of each spin on the left must be the impurity. Nleft and Nright
  ! count spatial sites. Hleft receives Himp + Hint and
  ! both sides receive their bath terms. No hybridization or MPI calls.
  public :: build_local_operators_superc

  ! Accumulate Himp + Hint in rows MpiIstart:MpiIend of an initialized
  ! serial CSR matrix. Map(:) is the sorted electronic sector map
  ! with Ns sites per spin. Shared with the serial stored builder.
  public :: add_impurity_superc

  ! Prepare replicated SUPERC coefficients from dmft_bath once per
  ! sector, before looping over blocks. No MPI communication.
  ! Both complex outputs are reallocated on entry. For normal and
  ! hybrid, bath_diag(Nspin,Norb or 1,Nbath) holds the energies,
  ! Hbath_tmp has zero size and pairing stays in dmft_bath%d.
  ! For replica and general, Hbath_tmp(2,2,Norb,Norb,Nbath) holds
  ! the Nambu matrices and bath_diag(2,Norb,Nbath) their unmodified
  ! diagonals. Nbath=0 requires no allocated bath or basis.
  ! Invalid dimensions, missing data or nonsymmetric pairing stop.
  public :: setup_bath_superc

  ! Return the real hybridizations of dmft_bath in a complex array
  ! diag_hybr(Nspin,Norb,Nbath), replicated without MPI communication.
  ! Keep all impurity orbitals for hybrid and broadcast each replica
  ! amplitude over orbitals. Both physical spins use the same slice.
  ! Nbath=0 returns an allocated empty array without reading bath data.
  ! Invalid SUPERC dimensions, bath type or amplitude shapes stop.
  public :: setup_hybridization_superc

  ! Add bath terms to rows MpiIstart:MpiIend of an initialized
  ! serial square CSR matrix on the sorted electronic map Map(:).
  ! Ns counts local levels per spin. BathStride(Norb,Nbath) uses
  ! zero for excluded levels. Replicas must be whole. Pass both
  ! outputs of setup_bath_superc and keep dmft_bath%d available
  ! for normal/hybrid. Invalid shapes, indices or split replicas
  ! stop. Each rank works independently.
  public :: add_bath_superc

contains

  subroutine setup_hybridization_superc(diag_hybr)
    complex(8),allocatable,intent(out) :: diag_hybr(:,:,:)
    integer                            :: ibath,ispin,iorb
    !
    ! Check the parameters independently of the bath Hamiltonian.
    if(ed_mode/="superc".or.Nspin/=1.or.Nnambu/=2)&
         error stop "setup_hybridization_superc: invalid SUPERC dimensions"
    if(Norb<1.or.Nbath<0)error stop "setup_hybridization_superc: invalid Norb or Nbath"
    select case(bath_type)
    case("normal","hybrid")
       if(Nbath>0)then
          if(.not.allocated(dmft_bath%v))error stop "setup_hybridization_superc: missing v"
          if(any(shape(dmft_bath%v)/=[Nspin,Norb,Nbath]))error stop "setup_hybridization_superc: invalid v shape"
       endif
    case("replica","general")
       if(Nbath>0)then
          if(.not.allocated(dmft_bath%item))error stop "setup_hybridization_superc: missing bath items"
          if(size(dmft_bath%item)/=Nbath)error stop "setup_hybridization_superc: invalid bath item count"
       endif
       if(bath_type=="general")then
          do ibath=1,Nbath
             if(.not.allocated(dmft_bath%item(ibath)%vg))error stop "setup_hybridization_superc: missing vg"
             if(size(dmft_bath%item(ibath)%vg)/=Norb*Nspin)error stop "setup_hybridization_superc: invalid vg size"
          enddo
       endif
    case default
       error stop "setup_hybridization_superc: invalid bath_type"
    end select
    !
    ! Preserve the global orbital and bath labels for either cut.
    allocate(diag_hybr(Nspin,Norb,Nbath))
    if(Nbath==0)return
    select case(bath_type)
    case("normal","hybrid")
       diag_hybr = dmft_bath%v
    case("replica")
       do ibath=1,Nbath
          diag_hybr(:,:,ibath) = dmft_bath%item(ibath)%v
       enddo
    case("general")
       do ibath=1,Nbath
          do ispin=1,Nspin
             do iorb=1,Norb
                diag_hybr(ispin,iorb,ibath) = dmft_bath%item(ibath)%vg(iorb+(ispin-1)*Norb)
             enddo
          enddo
       enddo
    end select
  end subroutine setup_hybridization_superc

  subroutine setup_bath_superc(Hbath_tmp,bath_diag)
    complex(8),allocatable,intent(out) :: Hbath_tmp(:,:,:,:,:),bath_diag(:,:,:)
    integer                            :: ibath,iorb,ispin,Nfoo
    !
    ! Check the electronic dimensions before accessing the bath.
    if(ed_mode/="superc".or.Nspin/=1.or.Nnambu/=2)error stop "setup_bath_superc: invalid SUPERC dimensions"
    if(Norb<1.or.Nbath<0)error stop "setup_bath_superc: invalid Norb or Nbath"
    !
    select case(bath_type)
    case("normal","hybrid")
       ! Hybrid levels are shared by all impurity orbitals.
       Nfoo = merge(1,Norb,bath_type=="hybrid")
       allocate(Hbath_tmp(0,0,0,0,0),bath_diag(Nspin,Nfoo,Nbath))
       if(Nbath==0)return
       if(.not.allocated(dmft_bath%e))error stop "setup_bath_superc: missing bath energies"
       if(any(shape(dmft_bath%e)/=shape(bath_diag)))error stop "setup_bath_superc: invalid bath energy shape"
       bath_diag = dmft_bath%e
    case("replica","general")
       allocate(Hbath_tmp(Nnambu,Nnambu,Norb,Norb,Nbath),bath_diag(Nnambu,Norb,Nbath))
       if(Nbath==0)return
       if(.not.Hb%status)error stop "setup_bath_superc: missing bath basis"
       if(.not.allocated(dmft_bath%item))error stop "setup_bath_superc: missing bath items"
       if(size(dmft_bath%item)/=Nbath)error stop "setup_bath_superc: invalid bath item count"
       do ibath=1,Nbath
          if(.not.allocated(dmft_bath%item(ibath)%lambda))error stop "setup_bath_superc: missing lambda"
          if(size(dmft_bath%item(ibath)%lambda)/=Hb%Nsym)error stop "setup_bath_superc: invalid lambda size"
       enddo
       !
       ! Reconstruct each replica once and check both singlet blocks.
       do ibath=1,Nbath
          if(bath_type=="replica")then
             Hbath_tmp(:,:,:,:,ibath) = build_Hreplica(dmft_bath%item(ibath)%lambda)
          else
             Hbath_tmp(:,:,:,:,ibath) = build_Hgeneral(dmft_bath%item(ibath)%lambda)
          endif
          do ispin=1,Nnambu
             associate(delta=>Hbath_tmp(ispin,1+Nnambu-ispin,:,:,ibath))
               if(any(abs(delta-transpose(delta))>1d-10))&
                    error stop "setup_bath_superc: anomalous Hbath is not symmetric"
             end associate
             do iorb=1,Norb
                bath_diag(ispin,iorb,ibath) = Hbath_tmp(ispin,ispin,iorb,iorb,ibath)
             enddo
          enddo
       enddo
    case default
       error stop "setup_bath_superc: invalid bath_type"
    end select
  end subroutine setup_bath_superc

  subroutine build_local_operators_superc(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: k,StrideLeft(Norb,Nbath),StrideRight(Norb,Nbath)
    complex(8),allocatable :: Hbath_tmp(:,:,:,:,:),bath_diag(:,:,:)
    !
    if(ed_mode/="superc".or.Nph/=0)error stop "build_local_operators_superc: invalid mode or Nph"
    if(Nleft<Norb.or.Nright<0.or.Nleft+Nright/=Ns)error stop "build_local_operators_superc: invalid cut"
    do k=1,size(blocks)
       if(size(blocks(k)%Left(1)%map)/=blocks(k)%DimLeft)error stop "build_local_operators_superc: invalid map"
    enddo
    !
    ! Prepare coefficients and geometry once for the sector.
    if(Nbath>0)then
       if(.not.allocated(getBathStride))error stop "build_local_operators_superc: missing getBathStride"
       call get_cut_bath_stride(getBathStride,Nleft,Nright,StrideLeft,StrideRight)
       call setup_bath_superc(Hbath_tmp,bath_diag)
    endif
    !
    call init_local_operators(blocks)
    do k=1,size(blocks)
       call add_impurity_superc(Hleft(k),blocks(k)%Left(1)%map,Nleft,1,blocks(k)%DimLeft)
       if(Nbath==0)cycle
       if(Nleft>Norb)then
          call add_bath_superc(Hleft(k),blocks(k)%Left(1)%map,Nleft,StrideLeft,&
                               Hbath_tmp,bath_diag,1,blocks(k)%DimLeft)
       endif
       if(Nright>0)then
          call add_bath_superc(Hright(k),blocks(k)%Right(1)%map,Nright,StrideRight,&
                               Hbath_tmp,bath_diag,1,blocks(k)%DimRight)
       endif
    enddo
  end subroutine build_local_operators_superc

  subroutine add_impurity_superc(spH0,Map,Ns,MpiIstart,MpiIend)
    type(sparse_matrix_csr),intent(inout) :: spH0
    integer,intent(in)                    :: Map(:),Ns,MpiIstart,MpiIend
    integer                               :: DimEl,i,j,i_el,j_el,iph,m,ib(2*Ns)
    integer                               :: iorb,jorb,k1,k2,k3,k4,iline
    integer                               :: orbvec(2),orbvec_dag(2),spinvec(2),spinvec_dag(2)
    real(8)                               :: nup(Norb),ndw(Norb),sg1,sg2,sg3,sg4
    complex(8)                            :: htmp
    logical                               :: Jcondition
    !
    DimEl = size(Map)
    if(Ns<Norb.or.DimEl==0)error stop "add_impurity_superc: invalid Ns or Map"
    if(.not.spH0%status)error stop "add_impurity_superc: uninitialized matrix"
    if(spH0%Nrow/=DimEl.or.spH0%Ncol/=DimEl)error stop "add_impurity_superc: invalid matrix shape"
    if(MpiIstart<1.or.MpiIend>DimEl)error stop "add_impurity_superc: invalid rows"
    !
    ! The starting Fock state labels the row, hence the conjugate
    ! hopping amplitude in the stored representation.
    include "stored/Himp.f90"
    include "stored/Hint.f90"
  end subroutine add_impurity_superc

  subroutine add_bath_superc(spH0,Map,Ns,BathStride,Hbath_tmp,bath_diag,MpiIstart,MpiIend)
    type(sparse_matrix_csr),intent(inout) :: spH0
    integer,intent(in)                    :: Map(:),Ns,BathStride(:,:),MpiIstart,MpiIend
    complex(8),intent(in)                 :: Hbath_tmp(:,:,:,:,:),bath_diag(:,:,:)
    integer                               :: i,j,m,ib(2*Ns),kp,iorb,jorb,ialfa,ibeta,ms,k1,k2
    real(8)                               :: sg1,sg2
    complex(8)                            :: htmp
    logical                               :: Jcondition
    !
    ! The right subsystem can contain fewer than Norb levels.
    if(Ns<0.or.size(Map)==0)error stop "add_bath_superc: invalid Ns or Map"
    if(.not.spH0%status)error stop "add_bath_superc: uninitialized matrix"
    if(spH0%Nrow/=size(Map).or.spH0%Ncol/=size(Map))error stop "add_bath_superc: invalid matrix shape"
    if(MpiIstart<1.or.MpiIend>size(Map))error stop "add_bath_superc: invalid rows"
    if(any(shape(BathStride)/=[Norb,Nbath]))error stop "add_bath_superc: invalid BathStride shape"
    if(any(BathStride<0.or.BathStride>Ns))error stop "add_bath_superc: invalid BathStride index"
    if(Nbath==0)return
    !
    select case(bath_type)
    case("normal","hybrid")
       if(any(shape(bath_diag)/=[Nspin,merge(1,Norb,bath_type=="hybrid"),Nbath]))&
            error stop "add_bath_superc: invalid energy shape"
       if(.not.allocated(dmft_bath%d))error stop "add_bath_superc: missing pairing"
       if(any(shape(dmft_bath%d)/=shape(bath_diag)))error stop "add_bath_superc: invalid pairing shape"
    case("replica","general")
       if(any(shape(bath_diag)/=[Nnambu,Norb,Nbath]))error stop "add_bath_superc: invalid diagonal shape"
       if(any(shape(Hbath_tmp)/=[Nnambu,Nnambu,Norb,Norb,Nbath]))error stop "add_bath_superc: invalid Nambu shape"
       do kp=1,Nbath
          if(any(BathStride(:,kp)==0).and.any(BathStride(:,kp)>0))error stop "add_bath_superc: split replica"
       enddo
    case default
       error stop "add_bath_superc: invalid bath_type"
    end select
    !
    include "stored/Hbath.f90"
  end subroutine add_bath_superc
END MODULE ED_OPERATORS_SUPERC
