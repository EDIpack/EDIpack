MODULE ED_HAMILTONIAN_SUPERC_COMMON
  !:synopsis: Common variables for Hamiltonian construction, :code:`SUPERC` case
  USE SF_MISC,      only: assert_shape
  USE SF_CONSTANTS, only: zero
  USE SF_LINALG,    only: kronecker_product,zeye
  USE SF_SP_LINALG, only: sp_lanc_tridiag
  USE ED_INPUT_VARS
  USE ED_VARS_GLOBAL
  USE ED_BATH
  USE ED_BATH_REPLICA, only: Hb,build_Hreplica,build_Hgeneral
  USE ED_AUX_FUNX
  USE ED_SECTOR
  USE ED_SETUP
  implicit none

  !
  ! integer          :: Hsector=0
  ! logical          :: Hstatus=.false.
  ! type(sector_map) :: H

  type(sector)       :: Hsector

  integer                              :: Dim, DimEl
  integer                              :: i,iup,idw
  integer                              :: m,mup,mdw
  integer                              :: ishift,ishift_up,ishift_dw
  integer                              :: j,ms
  integer                              :: iorb,jorb,ispin,jspin,ibath
  integer                              :: kp,k1,k2,k3,k4
  integer                              :: ialfa,ibeta
  real(8)                              :: sg1,sg2,sg3,sg4
  complex(8)                           :: htmp,htmpup,htmpdw
  logical                              :: Jcondition
  integer                              :: Nfoo
  integer                                 :: iline
  integer,dimension(2)                    :: orbvec, orbvec_dag, spinvec, spinvec_dag
  complex(8),dimension(:,:,:),allocatable :: diag_hybr ![Nspin,Norb,Nbath]
  complex(8),dimension(:,:,:),allocatable :: bath_diag ![Nspin,Norb/1,Nbath]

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

end MODULE ED_HAMILTONIAN_SUPERC_COMMON
