MODULE ED_HAMILTONIAN_SUPERC_FACTORIZED_HxV
  !:synopsis: Factorized SUPERC Hamiltonian in native block order.
  USE SF_CONSTANTS, only: zero,one
  USE ED_VARS_GLOBAL
  USE ED_INPUT_VARS
  USE ED_AUX_FUNX
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE ED_HAMILTONIAN_SUPERC_COMMON, only: setup_bath_superc,setup_hybridization_superc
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
  ! Build local Hamiltonians and crossing terms at fixed Nup-Ndw.
  ! Invalid cuts, bath data or missing target states stop.
  ! Release the factors and the same blocks before changing sector.
  public :: ed_buildH_factorized_superc,ed_deleteH_factorized_superc
  !
  ! Active ranks build replicated factors from blocks(:) and the
  ! per-spin cut (nl,nr). Only the vector layout is distributed.
  ! ED_MPI_SUPERC owns the distributed layout and communicator.
  public :: build_superc_factors_MPI,delete_superc_factors_MPI
  !
  ! Return Hv for Nph+1 consecutive electronic slices, left index
  ! fastest. Nloc is the full serial or active rank local length.
  ! Only electronic terms communicate. Invalid lengths stop.
  public :: factorizedMatVec_superc_main
  public :: factorizedMatVec_MPI_superc_main

contains

  subroutine ed_buildH_factorized_superc(isector,blocks,nl,nr)
    integer,intent(in)                  :: isector
    type(block),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                 :: nl,nr
    !
    call get_cut(nl,nr)
    call build_blocks(isector,nl,nr,blocks)
    call build_superc_operators(blocks,nl,nr)
    call init_factorized_HxV(blocks,is_complex)
  end subroutine ed_buildH_factorized_superc


  subroutine build_superc_factors_MPI(blocks,nl,nr)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,nr
    !
    call build_superc_operators(blocks,nl,nr)
    call init_factorized_HxV_MPI(blocks,is_complex)
  end subroutine build_superc_factors_MPI


  subroutine build_superc_operators(blocks,Nleft,Nright)
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: Nleft,Nright
    integer                :: StrideLeft(Norb,Nbath),StrideRight(Norb,Nbath)
    integer                :: q,k,io,ispin,iorb,p,site,parity,i,j,m
    !
    ! Local work arrays for the STORED terms on each side.
    integer,parameter      :: MpiIstart=1
    integer                :: DimEl,i_el,j_el,iph,jorb,k1,k2,k3,k4,iline
    integer                :: kp,ialfa,ibeta,ms,occupation(2*max(Nleft,Nright))
    integer                :: orbvec(2),orbvec_dag(2),spinvec(2),spinvec_dag(2)
    real(8)                :: sg,sg1,sg2,sg3,sg4,nup(Norb),ndw(Norb)
    logical                :: Jcondition
    complex(8)             :: htmp
    complex(8),allocatable :: Hbath_tmp(:,:,:,:,:),bath_diag(:,:,:),diag_hybr(:,:,:)
    !
    if(ed_mode/="superc")error stop "build_superc_operators: invalid mode"
    if(Nleft<Norb.or.Nright<0.or.Nleft+Nright/=Ns.or.Nbath<0)error stop "build_superc_operators: invalid cut"
    do q=1,size(blocks)
       if(size(blocks(q)%Left(1)%map)/=blocks(q)%DimLeft)error stop "build_superc_operators: invalid left map"
       if(size(blocks(q)%Right(1)%map)/=blocks(q)%DimRight)error stop "build_superc_operators: invalid right map"
    enddo
    !
    ! Prepare charge targets and the same bath coefficients as STORED.
    call init_operators(blocks,Norb,ed_mode)
    if(Nbath>0)then
       if(.not.allocated(getBathStride))error stop "build_superc_operators: missing getBathStride"
       call get_cut_bath_stride(getBathStride,Nleft,Nright,StrideLeft,StrideRight)
       call setup_bath_superc(Hbath_tmp,bath_diag)
       call setup_hybridization_superc(diag_hybr)
       !
       ! Pairing and the partition of whole replicas are sector-wide.
       select case(bath_type)
       case("normal","hybrid")
          if(.not.allocated(dmft_bath%d))error stop "build_superc_operators: missing pairing"
          if(any(shape(dmft_bath%d)/=shape(bath_diag)))error stop "build_superc_operators: invalid pairing shape"
       case("replica","general")
          do p=1,Nbath
             if(any(StrideLeft(:,p)>0).and.any(StrideRight(:,p)>0))&
                  error stop "build_superc_operators: split replica"
          enddo
       end select
    endif
    !
    !---------------------------------------------------------------
    ! Local Hamiltonians. Only L contains impurity and interaction.
    ! Bath pairing preserves Nup-Ndw on each side.
    !---------------------------------------------------------------
    do q=1,size(blocks)
       call sp_init_matrix(Hleft(q),blocks(q)%DimLeft)
       call sp_init_matrix(Hright(q),blocks(q)%DimRight)
       !
       ! Left block. The spin stride and occupation array are local.
       DimEl = blocks(q)%DimLeft
       associate(Ns=>Nleft,Map=>blocks(q)%Left(1)%map,spH0=>Hleft(q),&
            BathStride=>StrideLeft,ib=>occupation(:2*Nleft),MpiIend=>DimEl)
         include "stored/Himp.f90"
         include "stored/Hint.f90"
         if(Nbath>0.and.Nleft>Norb)then
            include "stored/Hbath.f90"
            include "stored/Himp_bath.f90"
         endif
       end associate
       !
       ! Right block. Only bath terms act on these levels.
       if(Nbath>0.and.Nright>0)then
          associate(Ns=>Nright,Map=>blocks(q)%Right(1)%map,spH0=>Hright(q),&
               BathStride=>StrideRight,ib=>occupation(:2*Nright),MpiIend=>blocks(q)%DimRight)
            include "stored/Hbath.f90"
          end associate
       endif
    enddo
    if(Nbath>0)deallocate(Hbath_tmp,bath_diag)
    !
    !---------------------------------------------------------------
    ! Crossing terms. Creation changes Qleft by +1 (up) or -1 (down).
    ! Both physical spins use the same SUPERC hybridization slice.
    !---------------------------------------------------------------
    if(Nbath>0.and.Nright>0)then
       do ispin=1,2
          do iorb=1,Norb
             io = iorb+(ispin-1)*Norb
             if(.not.any(StrideRight(iorb,:)>0.and.diag_hybr(1,iorb,:)/=zero))cycle
             do q=1,size(blocks)
                k = Target(io,q)
                if(k==0)cycle
                call sp_init_matrix(A(io,q),blocks(k)%DimLeft,blocks(q)%DimLeft)
                call sp_init_matrix(B(io,q),blocks(k)%DimRight,blocks(q)%DimRight)
                !
                ! A = d^dagger P_L. Nup-Ndw and Nup+Ndw have equal parity.
                parity = (-1)**modulo(blocks(q)%Qleft(1),2)
                site = iorb+(ispin-1)*Nleft
                associate(MapI=>blocks(q)%Left(1)%map,MapF=>blocks(k)%Left(1)%map)
                  do i=1,size(MapI)
                     if(btest(MapI(i),site-1))cycle
                     call cdg(site,MapI(i),m,sg)
                     j = binary_search(MapF,m)
                     if(j==0)error stop "build_superc_operators: missing left state"
                     call sp_insert_element(A(io,q),one*parity*sg,j,i)
                  enddo
                end associate
                !
                ! B = sum_p V(iorb,p) c(ispin,p) on R.
                associate(MapI=>blocks(q)%Right(1)%map,MapF=>blocks(k)%Right(1)%map)
                  do p=1,Nbath
                     if(StrideRight(iorb,p)==0.or.diag_hybr(1,iorb,p)==zero)cycle
                     site = StrideRight(iorb,p)+(ispin-1)*Nright
                     do i=1,size(MapI)
                        if(.not.btest(MapI(i),site-1))cycle
                        call c(site,MapI(i),m,sg)
                        j = binary_search(MapF,m)
                        if(j==0)error stop "build_superc_operators: missing right state"
                        call sp_insert_element(B(io,q),diag_hybr(1,iorb,p)*sg,j,i)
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
    endif
    !
    if(Nph>0)call build_displacement(blocks,Nleft,coupling)
  end subroutine build_superc_operators


  subroutine ed_deleteH_factorized_superc(blocks)
    type(block),allocatable,intent(inout) :: blocks(:)
    !
    call delete_displacement(coupling)
    call delete_factorized_HxV()
    call delete_operators()
    call delete_blocks(blocks)
  end subroutine ed_deleteH_factorized_superc


  subroutine delete_superc_factors_MPI()
    call delete_displacement(coupling)
    call delete_factorized_HxV_MPI()
    call delete_operators()
  end subroutine delete_superc_factors_MPI


  subroutine factorizedMatVec_superc_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_slices(v,Hv,coupling,.false.)
  end subroutine factorizedMatVec_superc_main


  subroutine factorizedMatVec_MPI_superc_main(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_slices(v,Hv,coupling,.true.)
  end subroutine factorizedMatVec_MPI_superc_main

END MODULE ED_HAMILTONIAN_SUPERC_FACTORIZED_HxV
