! > SPARSE MAT-VEC DIRECT ON-THE-FLY PRODUCT 
MODULE ED_HAMILTONIAN_NONSU2_DIRECT_HxV
!:synopsis: Routines for direct matrix-vector product, :code:`NONSU2` case
  USE ED_HAMILTONIAN_NONSU2_COMMON
  implicit none
  private


  !>Sparse Mat-Vec direct on-the-fly product 
  public  :: directMatVec_nonsu2_main
  ! Electronic Fock rows MpiIstart:MpiIend on MpiComm, in rank order.
  ! v and Hv contain Nloc local coefficients. Requires the matching
  ! Fock sector and, for stored products, the distributed CSR rows.
  ! This entry point does not accept a factorized block layout.
  public :: directMatVec_MPI_nonsu2_main

contains



  subroutine directMatVec_MPI_nonsu2_main(Nloc,v,Hv)
    USE ED_MPI, only: collect_fock_MPI
    integer                :: Nloc
    complex(8)             :: v(Nloc),Hv(Nloc)
    !
    if(.not.Hsector%status.or.DimPh/=1)error stop "directMatVec_MPI_nonsu2_main: invalid sector"
    if(Nloc/=MpiIend-MpiIstart+1.or.MpiIshift/=MpiIstart-1)&
         error stop "directMatVec_MPI_nonsu2_main: invalid local range"
    !
    call collect_fock_MPI(MpiFock,v)
    call direct_rows(MpiFock%cvec,Hv,MpiIshift)
  end subroutine directMatVec_MPI_nonsu2_main


  subroutine directMatVec_nonsu2_main(Nloc,vin,Hv)
    !
    ! Serial version of the direct, on-the-fly matrix-vector product :math:`\vec{w}=H\times\vec{v}` used in Arpack/Lanczos algorithm.
    ! This procedures evaluates the non-zero terms of any part of the global Hamiltonian and applies them to the input vector using serial algorithm.  
    !
    integer                                           :: Nloc  !Global dimension of the problem. :code:`size(v)=Nloc=size(Hv)`
    complex(8),dimension(Nloc)                        :: vin   !input vector (passed by Arpack/Lanczos) :math:`\vec{v}`
    complex(8),dimension(Nloc)                        :: Hv    !output vector (required by Arpack/Lanczos) :math:`\vec{w}`
    !
    call direct_rows(vin,Hv,0)
  end subroutine directMatVec_nonsu2_main


  subroutine direct_rows(vin,Hv,MpiIshift)
    complex(8),intent(in)  :: vin(:)
    complex(8),intent(out) :: Hv(:)
    integer,intent(in)     :: MpiIshift
    integer                                           :: isector
    integer,dimension(Nlevels)                        :: ib
    integer,dimension(Ns)                             :: ibup,ibdw
    real(8),dimension(Norb)                           :: nup,ndw
    complex(8),dimension(Nspin,Nspin,Norb,Norb,Nbath) :: Hbath_tmp
    integer                                           :: first_state,last_state
    integer                                           :: first_state_up,last_state_up
    integer                                           :: first_state_dw,last_state_dw
    !
    if(.not.Hsector%status)stop "directMatVec_cc ERROR: Hsector NOT allocated"
    isector=Hsector%index
    !
    Dim = getdim(isector)
    DimEl = Dim/DimPh
    !
    if(size(vin)/=Dim)error stop "direct_rows: wrong global size"
    !
    !Get diagonal hybridization, bath energy
    if(allocated(diag_hybr))deallocate(diag_hybr)
    if(allocated(bath_diag))deallocate(bath_diag)
    select case (bath_type)
    case default
       Nfoo = size(dmft_bath%e,2)
       allocate(diag_hybr(Nspin,Norb,Nbath));diag_hybr=0d0
       allocate(bath_diag(Nspin,Nfoo,Nbath));bath_diag=0d0       
       do ibath=1,Nbath
          do ispin=1,Nspin             
             do iorb=1,Norb
                diag_hybr(ispin,iorb,ibath)=dmft_bath%v(ispin,iorb,ibath)
             enddo
             do iorb=1,Nfoo
                bath_diag(ispin,iorb,ibath)=dmft_bath%e(ispin,iorb,ibath)
             enddo
          enddo
       enddo
    case ("replica")
       allocate(diag_hybr(Nspin,Norb,Nbath));diag_hybr=0d0
       allocate(bath_diag(Nspin,Norb,Nbath));bath_diag=0d0
       do ibath=1,Nbath
          Hbath_tmp(:,:,:,:,ibath) = build_Hreplica(dmft_bath%item(ibath)%lambda)
          do ispin=1,Nspin
             do iorb=1,Norb
                diag_hybr(ispin,iorb,ibath)=dmft_bath%item(ibath)%v
                bath_diag(ispin,iorb,ibath)=Hbath_tmp(ispin,ispin,iorb,iorb,ibath)
             enddo
          enddo
       enddo
    case ("general")
       allocate(diag_hybr(Nspin,Norb,Nbath));diag_hybr=0d0
       allocate(bath_diag(Nspin,Norb,Nbath));bath_diag=0d0
       do ibath=1,Nbath
          Hbath_tmp(:,:,:,:,ibath) = build_Hgeneral(dmft_bath%item(ibath)%lambda)
          do ispin=1,Nspin
             do iorb=1,Norb
                diag_hybr(ispin,iorb,ibath)=dmft_bath%item(ibath)%vg(iorb+Norb*(ispin-1))
                bath_diag(ispin,iorb,ibath)=Hbath_tmp(ispin,ispin,iorb,iorb,ibath)
             enddo
          enddo
       enddo
    end select
    !
    Hv=zero
    !-----------------------------------------------!
    states: do j=MpiIshift+1,MpiIshift+size(Hv)
       j_el = mod(j-1,DimEl) + 1
       iph = (j-1)/DimEl + 1
       m    = Hsector%H(1)%map(j_el)
       ib   = bdecomp(m,2*Ns)
       !
       do iorb=1,Norb
          nup(iorb)=dble(ib(iorb))
          ndw(iorb)=dble(ib(iorb+Ns))
       enddo
       !
       !
       !IMPURITY  HAMILTONIAN
       include "direct/HxVimp.f90"
       !
       !LOCAL INTERACTION
       include "direct/HxVint.f90"
       !
       !BATH HAMILTONIAN
       include "direct/HxVbath.f90"
       !
       !IMPURITY- BATH HYBRIDIZATION
       include "direct/HxVimp_bath.f90"

       if(DimPh>1) then
          !PHONON TERMS
          ! Oscillator and density terms preserve the electronic row.
          i_el = j_el
          include "direct/HxV_ph.f90"
          !ELECTRON-PHONON INTERACTION
          include "direct/HxV_eph.f90"
       end if
    enddo states
    !-----------------------------------------------!
    !
  end subroutine direct_rows

end MODULE ED_HAMILTONIAN_NONSU2_DIRECT_HXV
