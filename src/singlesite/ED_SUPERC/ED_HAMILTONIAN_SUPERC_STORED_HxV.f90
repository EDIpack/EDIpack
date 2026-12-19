! > BUILD STORED SPARSE HAMILTONIAN of the SECTOR
MODULE ED_HAMILTONIAN_SUPERC_STORED_HxV
  !:synopsis: Routines for sparse matrix-vector product, :code:`SUPERC` case
  USE ED_HAMILTONIAN_SUPERC_COMMON
  USE ED_OPERATORS_SUPERC, only: add_impurity_superc,setup_bath_superc,add_bath_superc,&
                                setup_hybridization_superc,add_hybridization_superc
  implicit none
  private

  !>Sparse Matric constructors
  public :: ed_buildH_superc_main


  !>Sparse Mat-Vec product using stored sparse matrix 
  public  :: spMatVec_superc_main
#ifdef _MPI
  ! Electronic Fock rows MpiIstart:MpiIend on MpiComm, in rank order.
  ! v and Hv contain Nloc local coefficients. Requires the matching
  ! Fock sector and, for stored products, the distributed CSR rows.
  ! This entry point does not accept a factorized block layout.
  public :: spMatVec_MPI_superc_main
#endif

contains



  !####################################################################
  !             BUILD SPARSE HAMILTONIAN of the SECTOR
  !####################################################################
  subroutine ed_buildH_superc_main(isector,Hmat)
    !
    !
    ! Builds the sector Hamiltonian :math:`H` and save each term in a suitable sparse matrix instance for :f:var:`ed_total_ed` = :code:`True`. If the dimension :f:var:`dim` of the sector are smaller than :f:var:`lanc_dim_threshold` the global matrix is dumped to the optional variable :f:var:`hmat`.
    !
    ! Serial products and dense sector construction use the full Fock basis.
    !  * :math:`H_{\rm int} \rightarrow` :f:var:`sph0` : interaction part of the electronic Hamiltonian
    !  * :math:`H_{\rm imp} \rightarrow` :f:var:`sph0` : impurity part of the eletronic Hamiltonian 
    !  * :math:`H_{\rm bath} \rightarrow` :f:var:`sph0`: bath levels part of the eletronic Hamiltonian
    !  * :math:`H_{\rm hyb} \rightarrow` :f:var:`sph0` : impurity - bath coupling part of the eletronic Hamiltonian
    !  * :math:`H_{ph} \rightarrow` :f:var:`sph0_ph` : phonon part of the of the global Hamiltonian
    !  * :math:`H_{e-eph} \rightarrow` :f:var:`sph0e_eph` : electron part of the electron-phonon term of the global Hamiltonian
    !  * :math:`H_{ph-eph} \rightarrow` :f:var:`sph0e_ph` : phonon part of the electron-phonon term of the global Hamiltonian
    !
    integer                                                         :: isector
    complex(8),dimension(:,:),optional                              :: Hmat  !optional dense matrix
    complex(8),dimension(:,:),allocatable                           :: Htmp_e,Htmp_ph,Htmp_eph_e,Htmp_eph_ph
    integer,dimension(Nlevels)                                      :: ib
    integer,dimension(Ns)                                           :: ibup,ibdw
    real(8),dimension(Norb)                                         :: nup,ndw
    complex(8),allocatable                                         :: Hbath_tmp(:,:,:,:,:)
    complex(8)                                                      :: htmp_el
    integer                                                         :: first_state,last_state
    integer                                                         :: first_state_up,last_state_up
    integer                                                         :: first_state_dw,last_state_dw
    integer                                                         :: jup, jdw, iph, i_el, j_el
    !
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")"DEBUG ed_buildH_main SUPERC: build H"
#endif
    !
    if(.not.Hsector%status)stop "ed_buildh_main ERROR: Hsector NOT allocated"
    isector=Hsector%index
    !
    Dim   = Hsector%Dim
    DimEl = Hsector%DimEl
    !
    if(present(Hmat))call assert_shape(Hmat,[Dim,Dim],"ed_buildh_main","Hmat")
    !
    call setup_bath_superc(Hbath_tmp,bath_diag)
    !
    call setup_hybridization_superc(diag_hybr)
    !
#ifdef _MPI
    if(MpiStatus)then
       call sp_set_mpi_matrix(MpiComm,spH0,mpiIstart,mpiIend,mpiIshift)
       call sp_init_matrix(MpiComm,spH0,Dim)
       ! if(DimPh>1) then
       !    call sp_set_mpi_matrix(MpiComm,spH0e_eph,mpiIstart,mpiIend,mpiIshift)
       !    call sp_init_matrix(MpiComm,spH0e_eph,DimEl)
       ! endif
    else
       call sp_init_matrix(spH0,Dim)
       !if(DimPh>1) call sp_init_matrix(spH0e_eph,DimEl)
    endif
#else
    call sp_init_matrix(spH0,Dim)
    if(DimPh>1) then
       call sp_init_matrix(spH0e_eph,DimEl)
       call sp_init_matrix(spH0_ph,DimPh)
       call sp_init_matrix(spH0ph_eph,DimPh)
    end if
#endif
    !
    !-----------------------------------------------!
    !
#ifdef _MPI
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Himp"
#endif
    !IMPURITY  HAMILTONIAN
    include "stored_mpi/Himp.f90"
    !
    !LOCAL INTERACTION
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Hint"
#endif
    include "stored_mpi/Hint.f90"
    !
    !BATH HAMILTONIAN
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Hbath"
#endif
    include "stored_mpi/Hbath.f90"
    !
    !IMPURITY- BATH HYBRIDIZATION
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Himp_bath"
#endif
    include "stored_mpi/Himp_bath.f90"
    !
    if(DimPh>1) then
       !PHONON TERMS
#ifdef _DEBUG
       if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/H_ph"
#endif
       include "stored_mpi/H_ph.f90"
       !
       !ELECTRON-PHONON TERMS
#ifdef _DEBUG
       if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/H_e_ph"
#endif
       include "stored_mpi/H_e_ph.f90"
    endif


#else ! HERE NOT MPI
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Himp"
#endif
    if(DimPh==1)then
       call add_impurity_superc(spH0,Hsector%H(1)%map,Ns,MpiIstart,MpiIend)
    else
       ! Keep the original phonon indexing outside the electronic builder.
       associate(Map=>Hsector%H(1)%map)
         include "stored/Himp.f90"
         include "stored/Hint.f90"
       end associate
    endif
    !
    !BATH HAMILTONIAN
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Hbath"
#endif
    if(Nbath>0)then
       if(DimPh==1)then
          call add_bath_superc(spH0,Hsector%H(1)%map,Ns,getBathStride,Hbath_tmp,bath_diag,MpiIstart,MpiIend)
       else
          associate(Map=>Hsector%H(1)%map,BathStride=>getBathStride)
            include "stored/Hbath.f90"
          end associate
       endif
    endif
    !
    !IMPURITY- BATH HYBRIDIZATION
#ifdef _DEBUG
    if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/Himp_bath"
#endif
    if(Nbath>0)then
       if(DimPh==1)then
          call add_hybridization_superc(spH0,Hsector%H(1)%map,Ns,getBathStride,diag_hybr,MpiIstart,MpiIend)
       else
          associate(Map=>Hsector%H(1)%map,BathStride=>getBathStride)
            include "stored/Himp_bath.f90"
          end associate
       endif
    endif
    !
    if(DimPh>1) then
       !PHONON TERMS
#ifdef _DEBUG
       if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/H_ph"
#endif
       include "stored/H_ph.f90"
       !
       !ELECTRON-PHONON TERMS
#ifdef _DEBUG
       if(ed_verbose>3)write(Logfile,"(A)")"DEBUG ed_buildH_SUPERC: stored/H_e_ph"
#endif
       include "stored/H_e_ph.f90"
    endif
#endif !IFdef _MPI
    !
    !-----------------------------------------------!
    !
    !
    if(present(Hmat))then
       Hmat=zero
#ifdef _MPI
       allocate(Htmp_e(Dim,Dim))
       Htmp_e=0.d0
       if(MpiStatus)then
          call sp_dump_matrix(MpiComm,spH0,Htmp_e)
       else
          call sp_dump_matrix(spH0,Htmp_e)
       endif
       Hmat=Htmp_e
#else
       allocate(Htmp_e(DimEl,DimEl)); Htmp_e=0.d0
       call sp_dump_matrix(spH0,Htmp_e)
       if(DimPh>1) then
          allocate(Htmp_ph(DimPh,DimPh));Htmp_ph=0d0
          allocate(Htmp_eph_ph(DimPh,DimPh));Htmp_eph_ph=0d0
          allocate(Htmp_eph_e(DimEl,DimEl));Htmp_eph_e=0d0
          !
          call sp_dump_matrix(spH0_ph,Htmp_ph)
!#ifdef _MPI
          ! if(MpiStatus)then
          !    call sp_dump_matrix(MpiComm,spH0e_eph,Htmp_eph_e)
          ! else
          !    call sp_dump_matrix(spH0e_eph,Htmp_eph_e)
          ! endif
!#else
          call sp_dump_matrix(spH0e_eph,Htmp_eph_e)
!#endif
          call sp_dump_matrix(spH0ph_eph,Htmp_eph_ph)
          !
          Hmat = kronecker_product(zeye(DimPh),Htmp_e) + &
               kronecker_product(Htmp_ph,zeye(DimEl)) + &
               kronecker_product(Htmp_eph_ph,Htmp_eph_e)
          deallocate(Htmp_ph,Htmp_eph_e,Htmp_eph_ph)
       else
          Hmat = Htmp_e
       endif       
#endif
       !
       deallocate(Htmp_e)
    endif
    deallocate(diag_hybr,bath_diag)
    return
    !
  end subroutine ed_buildH_superc_main










  !####################################################################
  !        SPARSE MAT-VEC PRODUCT USING STORED SPARSE MATRIX 
  !####################################################################
  !+------------------------------------------------------------------+
  !PURPOSE: Perform the matrix-vector product H*v used in the
  ! - serial cmplx(H)*cmplx(V)
  !+------------------------------------------------------------------+
#ifdef _MPI
  subroutine spMatVec_MPI_superc_main(Nloc,v,Hv)
    USE ED_MPI, only: collect_fock_MPI
    integer                :: Nloc
    complex(8)             :: v(Nloc),Hv(Nloc)
    integer                :: ir,p
    !
    if(.not.Hsector%status.or.DimPh/=1)error stop "spMatVec_MPI_superc_main: invalid sector"
    if(Nloc/=MpiIend-MpiIstart+1.or.MpiIshift/=MpiIstart-1)&
         error stop "spMatVec_MPI_superc_main: invalid local range"
    if(.not.associated(spH0%loc).or.spH0%Nrow/=Nloc)error stop "stored MPI: wrong CSR layout"
    !
    call collect_fock_MPI(MpiFock,v)
    Hv = zero
    do ir=1,Nloc
       associate(local=>spH0%loc(ir),remote=>spH0%row(ir))
         do p=1,local%Size
            Hv(ir) = Hv(ir)+local%cvals(p)*MpiFock%cvec(local%cols(p))
         enddo
         do p=1,remote%Size
            Hv(ir) = Hv(ir)+remote%cvals(p)*MpiFock%cvec(remote%cols(p))
         enddo
       end associate
    enddo
  end subroutine spMatVec_MPI_superc_main
#endif


  subroutine spMatVec_superc_main(Nloc,v,Hv)
    !
    ! Serial version of the matrix-vector product :math:`\vec{w}=H\times\vec{v}` used in Arpack/Lanczos algorithm.
    ! This procedures applies one by one each term of the global Hamiltonian to an input vector using the stored sparse matrices.  
    !
    integer                         :: Nloc !Global dimension of the problem. :code:`size(v)=Nloc=size(Hv)`
    complex(8),dimension(Nloc)      :: v    !input vector (passed by Arpack/Lanczos) :math:`\vec{v}`
    complex(8),dimension(Nloc)      :: Hv   !output vector (required by Arpack/Lanczos) :math:`\vec{w}`
    complex(8)                      :: val
    integer                         :: i,j,iph,jp, i_el,j_el
    !
    Hv=zero
    ! Electron Part
    do i=1,Nloc
       iph  = (i-1)/DimEl+1
       i_el = mod(i-1,DimEl) +1
       matmul: do j_el=1, spH0%row(i_el)%Size
          val = spH0%row(i_el)%cvals(j_el)
          j   = spH0%row(i_el)%cols(j_el) + (iph-1)*DimEl
          Hv(i) = Hv(i) + val*v(j)
       end do matmul
    end do
    !
    ! Phononic Part
    if(DimPh>1)then
       do iph=1,DimPh
          do i_el=1,DimEl
             i =i_el + (iph-1)*DimEl
             !
             !PHONON
             do jp=1,spH0_ph%row(iph)%size
                val = spH0_ph%row(iph)%cvals(jp)
                j = i_el + (spH0_ph%row(iph)%cols(jp)-1)*DimEl
                Hv(i) = Hv(i) +val*v(j)
             enddo
             !
             !ELECTRON-PHONON
             do j_el =1,spH0e_eph%row(i_el)%size
                do jp=1,spH0ph_eph%row(iph)%size
                   val = spH0e_eph%row(i_el)%cvals(j_el)*&
                        spH0ph_eph%row(iph)%cvals(jp)
                   j   = spH0e_eph%row(i_el)%cols(j_el)+&
                        (spH0ph_eph%row(iph)%cols(jp)-1)*DimEl
                   Hv(i) = Hv(i) + val*v(j)
                enddo
             enddo
          enddo
       enddo
    endif
    !
  end subroutine spMatVec_superc_main














end MODULE ED_HAMILTONIAN_SUPERC_STORED_HXV
