!KSC=Krylov-state complexity
!KOC=Krylov-operator complexity
MODULE ED_KRYLOV_NORMAL
  !:synopsis: Low-level Krylov routines, :code:`NORMAL` case
  USE SCIFOR, only: str,to_lower,start_timer,stop_timer,eta
  USE ED_INPUT_VARS
  USE ED_VARS_GLOBAL
  USE ED_EIGENSPACE
  USE ED_AUX_FUNX, only: c,cdg,bdecomp,binary_search
  USE ED_SECTOR
  USE ED_SPARSE_MATRIX
  USE ED_HAMILTONIAN_NORMAL
  implicit none
  private

  public :: KSC_Krylov_Basis_normal
  public :: KOC_Krylov_Basis_normal
  public :: KSC_apply_P_normal

  !KOC symmetry blocks of a given operator O to be used in Liouvillian evolution:
  ! L O = [H,O] = H^{qLeft}.O - O.H^{qRight}
  ! where qLeft and qRight are the sector indices associate to the action 
  ! of the operator O. 
  type koc_block_normal
     integer                 :: left_sector=0
     integer                 :: right_sector=0
     type(sparse_matrix_csr) :: mat
  end type koc_block_normal
  !
  ! KOC as a vector
  type koc_vector_normal
     type(koc_block_normal),dimension(:),allocatable :: block
  end type koc_vector_normal

  type koc_hblock_cache_normal
     integer                 :: sector=0
     type(sparse_matrix_csr) :: H
  end type koc_hblock_cache_normal

  real(8),parameter                                      :: OpTol=1d-14
  type(koc_hblock_cache_normal),dimension(:),allocatable :: KOC_Hcache

contains

  !Aim: reduce the sector Hamiltonian to the state Krylov chain seeded by vvinit.
  !The input vector is typically O|psi> in isector; its squared norm is returned
  !in norm2, while the existing H*v Lanczos routine performs normalization and
  !constructs the tridiagonal coefficients. vvinit may be modified by that routine.
  !alanc(1:N) contains the diagonal, blanc(1)=0, and blanc(2:N) the hoppings.
  !This wrapper uses the same sector Hamiltonian and termination rules as the GF.
  subroutine KSC_Krylov_Basis_normal(isector,vvinit,alanc,blanc,norm2)
    integer,intent(in)                 :: isector
    real(8),dimension(:),intent(inout) :: vvinit
    real(8),dimension(:),allocatable   :: alanc
    real(8),dimension(:),allocatable   :: blanc
    real(8)                            :: norm2
    call tridiag_Hv_sector_normal(isector,vvinit,alanc,blanc,norm2)
  end subroutine KSC_Krylov_Basis_normal





  !Aim: build the T=0 operator Krylov chain for the selected impurity channel.
  !Construct the sparse seed O, retain its initial metric norm in norm2, and
  !normalize it using the equal-weight ground-state anticommutator inner product.
  !For normalized Q_n, the three-term recursion uses a_n=(Q_n|[H,Q_n]) and
  !R_n=[H,Q_n]-a_n*Q_n-b_n*Q_(n-1), with b_(n+1)=sqrt((R_n|R_n)).
  !The output uses one-based storage: alanc(n+1)=a_n, blanc(1)=0, and
  !blanc(n+2)=b_(n+1). Stop at residual norm squared <=1d-24 or lanc_nGFiter.
  !A zero seed returns norm2=0 and one zero coefficient pair for the caller
  !to handle. The Hamiltonian cache is owned by this call and cleared on exit.
  !The caller guarantees that state_list contains the T=0 ground-state manifold.
  !P is dispatched separately: its generator is Q[.,H]Q, not [H,.].
  subroutine KOC_Krylov_Basis_normal(op,iorb,ispin,alanc,blanc,norm2)
    character(len=*),intent(in)        :: op
    integer,intent(in)                 :: iorb,ispin
    real(8),dimension(:),allocatable   :: alanc
    real(8),dimension(:),allocatable   :: blanc
    real(8)                            :: norm2
    type(koc_vector_normal)            :: qprev,qcurr,w
    real(8),dimension(:),allocatable   :: atmp,btmp
    real(8)                            :: beta,beta_prev,wnorm
    integer                            :: n,Nlanc,Nmax
    !
    if(to_lower(trim(op))=="p")then
       call KOC_Krylov_Basis_P_normal(iorb,ispin,alanc,blanc,norm2)
       return
    endif
    !
    Nmax = max(1,lanc_nGFiter)
    if(allocated(atmp))deallocate(atmp)
    if(allocated(btmp))deallocate(btmp)
    allocate(atmp(Nmax))
    allocate(btmp(Nmax))
    atmp=0d0
    btmp=0d0
    !
    if(MpiMaster)write(LOGfile,*)'Evaluating Krylov basis for operator: ',op
    call KOC_init_hamiltonian_cache()
    !
    !Build the initial vector |Op)
    call KOC_build_seed_normal(op,iorb,ispin,qcurr)
    !
    norm2 = KOC_inner_product_normal(qcurr,qcurr)
    if(norm2<=0d0)then
       allocate(alanc(1));alanc=0d0
       allocate(blanc(1));blanc=0d0
       call KOC_delete_vector(qcurr)
       call KOC_clear_hamiltonian_cache()
       deallocate(atmp,btmp)
       return
    endif
    call KOC_scale_vector(1d0/sqrt(norm2),qcurr)
    !
    !Start the Krylov basis construction
    beta_prev = 0d0
    Nlanc     = 1
    call start_timer()
    do n=1,Nmax
      !L|Op_n)=|Op_{n+1}>
      call KOC_apply_liouvillian_normal(qcurr,w)
      !a_n=(Op_n,Op_{n+1})
      atmp(n) = KOC_inner_product_normal(qcurr,w)
      !|Op_{n+1})= -a_n|Op_n)+|Op_{n+1})
      call KOC_axpy_vector(-atmp(n),qcurr,w)
      !b_n:-b_{n-1}|Op_{n-1})+|Op_{n+1})
      if(n>1)call koc_axpy_vector(-beta_prev,qprev,w)
      !(Op_{n+1},Op_{n+1})
      wnorm = koc_inner_product_normal(w,w)
      if(wnorm<0d0.AND.abs(wnorm)<1d-12)wnorm=0d0
      if(wnorm<=1d-24.OR.n==Nmax)then
        Nlanc = n
        exit
      endif
      !
      beta = sqrt(wnorm)
      btmp(n+1) = beta
      call koc_copy_vector(qcurr,qprev)
      call koc_copy_vector(w,qcurr)
      call koc_scale_vector(1d0/beta,qcurr)
      call koc_delete_vector(w)
      beta_prev = beta
      Nlanc = n+1
      call eta(n,Nlanc,LOGfile)
    enddo
    call stop_timer()
    !
    allocate(alanc(Nlanc),blanc(Nlanc))
    alanc = atmp(1:Nlanc)
    blanc = btmp(1:Nlanc)
    !
    call koc_delete_vector(qprev)
    call koc_delete_vector(qcurr)
    call koc_delete_vector(w)
    call KOC_clear_hamiltonian_cache()
    deallocate(atmp,btmp)
  end subroutine KOC_Krylov_Basis_normal








  !############################################################
  !
  !        KRYLOV BUILD COMPUTATIONAL ROUTINES
  !
  !############################################################
  !
  !Aim: assemble the symmetry blocks of the unnormalized initial operator.
  !For each ground-state sector, include both blocks that act on |GS> and
  !blocks whose transpose acts on |GS>, as required by the operator metric.
  !cdg raises the selected spin occupation; c lowers it. g1=d^dagger+d
  !contains both sets. Repeated sector pairs from degenerate states are added
  !only once. Because H preserves the sector labels, commutators remain within
  !these rectangular blocks throughout Lanczos. O replaces any previous seed.
  subroutine KOC_build_seed_normal(op,iorb,ispin,O)
    character(len=*),intent(in) :: op
    integer,intent(in)          :: iorb,ispin
    type(koc_vector_normal)     :: O
    integer                     :: istate,isector,lsector,rsector,ialfa
    !
    call KOC_delete_vector(O)
    !
    ialfa=1
    if(.not.ed_total_ud)ialfa=iorb
    !
    do istate=1,state_list%size
       isector = es_return_sector(state_list,istate)
       select case(to_lower(trim(op)))
       case default;stop "KOC_Krylov_Basis_normal error: unknown operator"
       case("cdg")
          lsector = getCDGsector(ialfa,ispin,isector)
          rsector = isector
          if(lsector/=0)call koc_append_seed_block("cdg",iorb,ispin,lsector,rsector,O)
          lsector = isector
          rsector = getCsector(ialfa,ispin,isector)
          if(rsector/=0)call koc_append_seed_block("cdg",iorb,ispin,lsector,rsector,O)
       case("c")
          lsector = getCsector(ialfa,ispin,isector)
          rsector = isector
          if(lsector/=0)call koc_append_seed_block(op,iorb,ispin,lsector,rsector,O)
          lsector = isector
          rsector = getCDGsector(ialfa,ispin,isector)
          if(rsector/=0)call koc_append_seed_block(op,iorb,ispin,lsector,rsector,O)
       case("g1")
          lsector = getCDGsector(ialfa,ispin,isector)
          rsector = isector
          if(lsector/=0)call koc_append_seed_block("cdg",iorb,ispin,lsector,rsector,O)
          lsector = isector
          rsector = getCsector(ialfa,ispin,isector)
          if(rsector/=0)call koc_append_seed_block("cdg",iorb,ispin,lsector,rsector,O)
          lsector = getCsector(ialfa,ispin,isector)
          rsector = isector
          if(lsector/=0)call koc_append_seed_block("c",iorb,ispin,lsector,rsector,O)
          lsector = isector
          rsector = getCDGsector(ialfa,ispin,isector)
          if(rsector/=0)call koc_append_seed_block("c",iorb,ispin,lsector,rsector,O)
       end select
    enddo
  end subroutine KOC_build_seed_normal


  !Aim: apply the full Liouvillian L A=[H,A] to each operator symmetry block.
  !For A_(qLeft,qRight), compute H_qLeft*A-A*H_qRight using sparse products
  !and subtraction with OpTol. Hamiltonians are retrieved from the per-basis
  !cache as caller-owned copies; local deletion leaves the cache intact.
  !A is unchanged, while LA replaces its previous contents and retains the
  !same sector pairs. The P helper negates and projects this full commutator.
  subroutine KOC_apply_liouvillian_normal(A,LA)
    type(koc_vector_normal),intent(in) :: A
    type(koc_vector_normal)            :: LA
    type(sparse_matrix_csr)            :: Hl,Hr,HlA,AHr
    integer                            :: ib
    !
    call koc_delete_vector(LA)
    !
    if(.not.allocated(A%block))return
    !
    allocate(LA%block(size(A%block)))
    do ib=1,size(A%block)
      LA%block(ib)%left_sector  = A%block(ib)%left_sector
      LA%block(ib)%right_sector = A%block(ib)%right_sector
      !
      !Build the H^{qLeft/qRight} operator matrices
      call KOC_get_hamiltonian_block(A%block(ib)%left_sector,Hl)
      call KOC_get_hamiltonian_block(A%block(ib)%right_sector,Hr)
      !H^{qLeft} @ A
      call sp_matmul_matrix(Hl,A%block(ib)%mat,HlA,OpTol)
      !A @ H^{qRight}
      call sp_matmul_matrix(A%block(ib)%mat,Hr,AHr,OpTol)
      !H^{qLeft} @ A - A@ H^{qRight}
      call sp_axpy_matrix(1d0,HlA,-1d0,AHr,LA%block(ib)%mat,OpTol)
      !
      !Free memory
      call sp_delete_matrix(Hl)
      call sp_delete_matrix(Hr)
      call sp_delete_matrix(HlA)
      call sp_delete_matrix(AHr)
    enddo
  end subroutine koc_apply_liouvillian_normal


  !Aim: start an empty Hamiltonian cache for one operator Lanczos calculation.
  !Delete any earlier cache before allocating a zero-length entry array.
  !Restricting its lifetime to one basis prevents reusing matrices after a
  !bath or local-Hamiltonian update; entries are populated lazily by sector.
  subroutine KOC_init_hamiltonian_cache()
    call KOC_clear_hamiltonian_cache()
    allocate(KOC_Hcache(0))
  end subroutine KOC_init_hamiltonian_cache


  !Aim: retrieve H_isector without rebuilding it at every Liouvillian step.
  !On a cache hit, deep-copy the stored sparse matrix into H. On a miss,
  !construct the matrix once, append a deep copy to the cache, and return
  !another copy in H. All sparse pointer storage is independent, so the
  !caller can modify or delete H without invalidating the cached matrix.
  !Initialize the cache on demand if this helper is called outside its setup.
  subroutine KOC_get_hamiltonian_block(isector,H)
    integer,intent(in)                    :: isector
    type(sparse_matrix_csr),intent(inout) :: H
    type(koc_hblock_cache_normal),allocatable :: tmp(:)
    type(sparse_matrix_csr)               :: Hnew
    integer                               :: icache,Nold
    !
    if(.not.allocated(KOC_Hcache))call KOC_init_hamiltonian_cache()
    !
    do icache=1,size(KOC_Hcache)
       if(KOC_Hcache(icache)%sector==isector)then
          call sp_copy_matrix(KOC_Hcache(icache)%H,H)
          return
       endif
    enddo
    !
    call KOC_build_hamiltonian_block(isector,Hnew)
    if(ed_verbose>2.AND.MpiMaster)write(LOGfile,"(A,I8)")&
         "KOC Hamiltonian cache miss, building sector ",isector
    !
    Nold=size(KOC_Hcache)
    allocate(tmp(Nold+1))
    do icache=1,Nold
       tmp(icache)%sector = KOC_Hcache(icache)%sector
       call sp_copy_matrix(KOC_Hcache(icache)%H,tmp(icache)%H)
       call sp_delete_matrix(KOC_Hcache(icache)%H)
    enddo
    if(allocated(KOC_Hcache))deallocate(KOC_Hcache)
    call move_alloc(tmp,KOC_Hcache)
    !
    KOC_Hcache(Nold+1)%sector = isector
    call sp_copy_matrix(Hnew,KOC_Hcache(Nold+1)%H)
    call sp_copy_matrix(Hnew,H)
    call sp_delete_matrix(Hnew)
  end subroutine KOC_get_hamiltonian_block


  !Aim: release all Hamiltonian blocks owned by the operator-basis cache.
  !Delete each sparse matrix before deallocating the entry array, including
  !its pointer-backed row storage. Calling this on an empty or unallocated
  !cache is safe; separately copied matrices remain owned by their callers.
  subroutine KOC_clear_hamiltonian_cache()
    integer :: icache
    if(.not.allocated(KOC_Hcache))return
    do icache=1,size(KOC_Hcache)
       call sp_delete_matrix(KOC_Hcache(icache)%H)
    enddo
    deallocate(KOC_Hcache)
  end subroutine KOC_clear_hamiltonian_cache


  !Aim: materialize the sector Hamiltonian as a sparse matrix for KOC products.
  !Build the usual sector H*v operation, apply it to each coordinate vector
  !e_j, and insert H_ij=(H*e_j)_i when its magnitude exceeds OpTol.
  !This keeps the matrix consistent with the solver's selected Hamiltonian
  !implementation. H replaces any previous matrix and has shape (Dim,Dim).
  !Temporary vectors and the active H*v sector are released before returning;
  !the cache helper owns the reuse of this relatively expensive construction.
  subroutine koc_build_hamiltonian_block(isector,H)
    integer,intent(in)                    :: isector
    type(sparse_matrix_csr),intent(inout) :: H
    real(8),dimension(:),allocatable      :: vin,Hv
    integer                               :: i,j,Dim
    !
    Dim=getDim(isector)
    !
    if(H%status)call sp_delete_matrix(H)
    !
    call sp_init_matrix(H,Dim,Dim)
    call build_Hv_sector_normal(isector)
    allocate(vin(Dim),Hv(Dim))
    do j=1,Dim
       vin=0d0;vin(j)=1d0;Hv=0d0
       call spHtimesV_p(Dim,vin,Hv)
       do i=1,Dim
          if(abs(Hv(i))<=OpTol)cycle
          if(allocated(normal_permutation))then
             ! Undo the signed change of basis on both matrix indices.
             associate(row=>normal_permutation(i),col=>normal_permutation(j))
               call sp_insert_element(H,Hv(i)*sign(1,row)*sign(1,col),abs(row),abs(col))
             end associate
          else
             call sp_insert_element(H,Hv(i),i,j)
          endif
       enddo
    enddo
    deallocate(vin,Hv)
    call delete_Hv_sector_normal()
  end subroutine koc_build_hamiltonian_block






  !Aim: append one valid, distinct rectangular operator block to the seed O.
  !Skip invalid sector indices and sector pairs already present, so repeated
  !ground-state sectors do not multiply the seed amplitude. When extending
  !the block array, deep-copy sparse matrices and delete the old storage
  !before move_alloc transfers the new array. Build the new block through
  !the channel dispatcher; O owns every matrix in the resulting block list.
  subroutine koc_append_seed_block(op,iorb,ispin,lsector,rsector,O)
    character(len=*),intent(in)        :: op
    integer,intent(in)                 :: iorb,ispin,lsector,rsector
    type(koc_vector_normal)            :: O
    type(koc_block_normal),allocatable :: tmp(:)
    integer                            :: ib,Nold
    !
    if(lsector<=0.OR.rsector<=0)return
    !
    if(allocated(O%block))then
      !Check if this block already exists:
      do ib=1,size(O%block)
        if(O%block(ib)%left_sector==lsector.AND.&
        O%block(ib)%right_sector==rsector)return
      enddo
      !Extend the block array: (this is not the most efficient way)
      Nold=size(O%block)
      allocate(tmp(Nold+1))
      do ib=1,Nold
        tmp(ib)%left_sector  = O%block(ib)%left_sector
        tmp(ib)%right_sector = O%block(ib)%right_sector
        call sp_copy_matrix(O%block(ib)%mat,tmp(ib)%mat)
        call sp_delete_matrix(O%block(ib)%mat)
      enddo
      deallocate(O%block)
      call move_alloc(tmp,O%block)
    else
      allocate(O%block(1))
      Nold=0
    endif
    !Actual append:
    ib=Nold+1
    O%block(ib)%left_sector  = lsector
    O%block(ib)%right_sector = rsector
    call koc_build_operator_block(op,iorb,ispin,lsector,rsector,O%block(ib)%mat)
    !
  end subroutine koc_append_seed_block

  !Aim: dispatch a single symmetry block to its explicit operator constructor.
  !cdg and c select creation and annihilation; names are case-insensitive.
  !Projected P is constructed by its own seed routine. g1 is assembled by the
  !seed builder from separate cdg and c blocks rather than dispatched here.
  !Omat is replaced by a matrix with rows in lsector and columns in rsector.
  subroutine KOC_build_operator_block(op,iorb,ispin,lsector,rsector,Omat)
    character(len=*),intent(in)          :: op
    integer,intent(in)                   :: iorb,ispin,lsector,rsector
    type(sparse_matrix_csr),intent(inout):: Omat
    !
    select case(to_lower(trim(op)))
    case("cdg")
       call KOC_build_operator_cdg_block(iorb,ispin,lsector,rsector,Omat)
    case("c")
       call KOC_build_operator_c_block(iorb,ispin,lsector,rsector,Omat)
    case default
       stop "KOC_build_operator_block error: unknown operator"
    end select
  end subroutine koc_build_operator_block


  !Aim: construct the sparse d^dagger_(iorb,ispin) block for the KOC seed.
  !Loop over right-sector Fock states, create the selected impurity fermion
  !when its occupation is zero, and locate the resulting left-sector state.
  !Insert its fermionic sign at (left row,right column). Sector maps respect
  !both total-spin and orbital-resolved number conservation; phonon indices
  !are carried unchanged. Omat replaces prior storage and the temporary
  !sector maps are deleted on return. The caller supplies compatible sectors.
  subroutine KOC_build_operator_cdg_block(iorb,ispin,lsector,rsector,Omat)
    integer,intent(in)                    :: iorb,ispin,lsector,rsector
    type(sparse_matrix_csr),intent(inout) :: Omat
    type(sector)                          :: sectorI,sectorJ
    real(8)                               :: sgn
    integer                               :: ialfa,ibeta,ipos
    integer                               :: i,j,r,iph,i_el,j_el
    integer,dimension(2*Ns_Ud)            :: Indices,Jndices
    integer,dimension(2,Ns_Orb)           :: Nud
    integer,dimension(2)                  :: Iud
    !
    if(Omat%status)call sp_delete_matrix(Omat)
    call sp_init_matrix(Omat,getDim(lsector),getDim(rsector))
    !
    if(ed_total_ud)then
       ialfa = 1
       ipos  = iorb
    else
       ialfa = iorb
       ipos  = 1
    endif
    ibeta = ialfa + (ispin-1)*Ns_Ud
    !
    call build_sector(rsector,sectorI)
    call build_sector(lsector,sectorJ)
    !
    do i=1,sectorI%Dim
       iph  = (i-1)/(sectorI%DimEl) + 1
       i_el = mod(i-1,sectorI%DimEl) + 1
       call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
       iud(1)   = sectorI%H(ialfa)%map(Indices(ialfa))
       iud(2)   = sectorI%H(ialfa+Ns_Ud)%map(Indices(ialfa+Ns_Ud))
       nud(1,:) = Bdecomp(iud(1),Ns_Orb)
       nud(2,:) = Bdecomp(iud(2),Ns_Orb)
       if(Nud(ispin,ipos)/=0)cycle
       call cdg(ipos,iud(ispin),r,sgn)
       Jndices        = Indices
       Jndices(ibeta) = binary_search(sectorJ%H(ibeta)%map,r)
       call indices2state(Jndices,[sectorJ%DimUps,sectorJ%DimDws],j_el)
       j = j_el + (iph-1)*sectorJ%DimEl
       if(abs(sgn)>OpTol)call sp_insert_element(Omat,sgn,j,i)
    enddo
    !
    call delete_sector(sectorI)
    call delete_sector(sectorJ)
  end subroutine KOC_build_operator_cdg_block


  !Aim: construct the sparse d_(iorb,ispin) block for the KOC seed.
  !Loop over right-sector Fock states, annihilate the selected impurity
  !fermion only when occupied, and map the result into the left sector.
  !Each surviving entry is the fermionic sign, with no interaction factor.
  !Handle both total-spin and orbital-resolved sector maps and leave the
  !phonon index unchanged. Omat replaces previous storage and has dimensions
  !(Dim(lsector),Dim(rsector)); the caller supplies compatible sectors.
  subroutine KOC_build_operator_c_block(iorb,ispin,lsector,rsector,Omat)
    integer,intent(in)                    :: iorb,ispin,lsector,rsector
    type(sparse_matrix_csr),intent(inout) :: Omat
    type(sector)                          :: sectorI,sectorJ
    real(8)                               :: sgn
    integer                               :: ialfa,ibeta,ipos
    integer                               :: i,j,r,iph,i_el,j_el
    integer,dimension(2*Ns_Ud)            :: Indices,Jndices
    integer,dimension(2,Ns_Orb)           :: Nud
    integer,dimension(2)                  :: Iud
    !
    if(Omat%status)call sp_delete_matrix(Omat)
    call sp_init_matrix(Omat,getDim(lsector),getDim(rsector))
    !
    if(ed_total_ud)then
       ialfa = 1
       ipos  = iorb
    else
       ialfa = iorb
       ipos  = 1
    endif
    ibeta = ialfa + (ispin-1)*Ns_Ud
    !
    call build_sector(rsector,sectorI)
    call build_sector(lsector,sectorJ)
    do i=1,sectorI%Dim
       iph  = (i-1)/(sectorI%DimEl) + 1
       i_el = mod(i-1,sectorI%DimEl) + 1
       call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
       iud(1)   = sectorI%H(ialfa)%map(Indices(ialfa))
       iud(2)   = sectorI%H(ialfa+Ns_Ud)%map(Indices(ialfa+Ns_Ud))
       nud(1,:) = Bdecomp(iud(1),Ns_Orb)
       nud(2,:) = Bdecomp(iud(2),Ns_Orb)
       if(Nud(ispin,ipos)/=1)cycle
       call c(ipos,iud(ispin),r,sgn)
       Jndices        = Indices
       Jndices(ibeta) = binary_search(sectorJ%H(ibeta)%map,r)
       call indices2state(Jndices,[sectorJ%DimUps,sectorJ%DimDws],j_el)
       j = j_el + (iph-1)*sectorJ%DimEl
       if(abs(sgn)>OpTol)call sp_insert_element(Omat,sgn,j,i)
    enddo
    !
    call delete_sector(sectorI)
    call delete_sector(sectorJ)
  end subroutine KOC_build_operator_c_block


  !Aim: build the self-energy chain, not the full correlator of [H_int,d].
  !Use F=U*(n_opposite-<n_opposite>)*d and C=Q D Q, D A=[A,H].
  !Pi projects onto all impurity/bath annihilators and Q=1-Pi. The metric
  !is the same stationary T=0 anticommutator metric as ordinary KOC.
  !norm2=(F|F); the physical self-energy prefactor is lambda^2=2*norm2.
  !Lanczos storage/termination match ordinary KOC. All sparse vectors and
  !cached Hamiltonians belong to this call and are deleted on either exit.
  subroutine KOC_Krylov_Basis_P_normal(iorb,ispin,alanc,blanc,norm2)
    integer,intent(in) :: iorb,ispin
    real(8),allocatable :: alanc(:),blanc(:)
    real(8) :: norm2,beta,wnorm
    real(8),allocatable :: atmp(:),btmp(:)
    type(koc_vector_normal) :: qcurr,qprev,w
    type(koc_vector_normal),allocatable :: onebody(:)
    integer :: n,nmax,nlanc,k
    if(Nph/=0)stop "Projected P self-energy currently requires Nph=0"
    call KOC_init_hamiltonian_cache()
    call KOC_build_seed_P_normal(iorb,ispin,qcurr,onebody)
    norm2=KOC_inner_product_normal(qcurr,qcurr)
    nmax=max(1,lanc_nGFiter)
    allocate(atmp(nmax),btmp(nmax))
    atmp=0d0
    btmp=0d0
    nlanc=1
    if(norm2>0d0)then
       call KOC_scale_vector(1d0/sqrt(norm2),qcurr)
       do n=1,nmax
          call KOC_apply_liouvillian_P_normal(qcurr,onebody,w)
          atmp(n)=KOC_inner_product_normal(qcurr,w)
          call KOC_axpy_vector(-atmp(n),qcurr,w)
          if(n>1)call KOC_axpy_vector(-btmp(n),qprev,w)
          call KOC_project_P_normal(w,onebody)
          wnorm=KOC_inner_product_normal(w,w)
          nlanc=n
          if(wnorm<=1d-24.OR.n==nmax)exit
          beta=sqrt(wnorm)
          btmp(n+1)=beta
          call KOC_copy_vector(qcurr,qprev)
          call KOC_copy_vector(w,qcurr)
          call KOC_scale_vector(1d0/beta,qcurr)
          call KOC_delete_vector(w)
       enddo
    endif
    allocate(alanc(nlanc),blanc(nlanc))
    alanc=atmp(1:nlanc)
    blanc=btmp(1:nlanc)
    call KOC_delete_vector(qcurr)
    call KOC_delete_vector(qprev)
    call KOC_delete_vector(w)
    do k=1,size(onebody)
       call KOC_delete_vector(onebody(k))
    enddo
    deallocate(onebody,atmp,btmp)
    call KOC_clear_hamiltonian_cache()
  end subroutine KOC_Krylov_Basis_P_normal


  !Aim: assemble F and an orthonormal basis e_k=sqrt(2)*a_k of the
  !physical one-body subspace, including every bath orbital of this spin.
  !All vectors share the annihilation seed's sector pairs and ordering so
  !sparse axpy operations implement operator-space projection directly.
  !The opposite-spin mean is evaluated in the same equal-weight GS ensemble
  !as the metric, not taken from possibly stale global observable arrays.
  !HFMODE changes the Hartree term, but not this centered fluctuation seed.
  subroutine KOC_build_seed_P_normal(iorb,ispin,O,onebody)
    integer,intent(in) :: iorb,ispin
    type(koc_vector_normal) :: O
    type(koc_vector_normal),allocatable :: onebody(:)
    type(koc_vector_normal) :: seed
    type(sector) :: sectorI
    real(8),allocatable :: gs(:)
    real(8) :: nbar
    integer :: istate,isector,i,i_el,bits,k,ib
    integer :: Indices(2*Ns_Ud)
    if(Norb/=1.OR..not.ed_use_kanamori)stop "Projected P requires single-orbital Kanamori"
    if(state_list%size<1)stop "Projected P requires ground states"
    nbar=0d0
    do istate=1,state_list%size
       isector=es_return_sector(state_list,istate)
       gs=es_return_dvec(state_list,istate)
       call build_sector(isector,sectorI)
       do i=1,sectorI%Dim
          i_el=mod(i-1,sectorI%DimEl)+1
          call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
          bits=sectorI%H(3-ispin)%map(Indices(3-ispin))
          if(btest(bits,0))nbar=nbar+gs(i)**2
       enddo
       call delete_sector(sectorI)
       deallocate(gs)
    enddo
    nbar=nbar/dble(state_list%size)
    call KOC_build_seed_normal("c",iorb,ispin,seed)
    call KOC_copy_vector(seed,O)
    allocate(onebody(Nbath+1))
    call KOC_copy_vector(seed,onebody(1))
    call KOC_scale_vector(sqrt(2d0),onebody(1))
    do ib=1,size(O%block)
       call KOC_build_operator_P_block(iorb,ispin,O%block(ib)%left_sector, &
            O%block(ib)%right_sector,O%block(ib)%mat,nbar)
    enddo
    do k=1,Nbath
       call KOC_copy_vector(seed,onebody(k+1))
       do ib=1,size(seed%block)
          call KOC_build_operator_bath_block(k,ispin,seed%block(ib)%left_sector, &
               seed%block(ib)%right_sector,onebody(k+1)%block(ib)%mat)
       enddo
       call KOC_scale_vector(sqrt(2d0),onebody(k+1))
    enddo
    call KOC_project_P_normal(O,onebody)
    call KOC_delete_vector(seed)
  end subroutine KOC_build_seed_P_normal


  !Aim: remove the physical one-body part of an operator, A <- Q A.
  !The canonical anticommutation relations give (e_i|e_j)=delta_ij for
  !e_i=sqrt(2)*a_i even in the correlated GS ensemble. Compute all overlaps
  !before subtraction: Pi A=sum_i e_i*(e_i|A). This is an operator-space
  !projection, not a projection of many-body states or symmetry sectors.
  subroutine KOC_project_P_normal(A,onebody)
    type(koc_vector_normal) :: A
    type(koc_vector_normal),intent(in) :: onebody(:)
    real(8) :: overlap(size(onebody))
    integer :: k
    do k=1,size(onebody)
       overlap(k)=KOC_inner_product_normal(onebody(k),A)
    enddo
    do k=1,size(onebody)
       call KOC_axpy_vector(-overlap(k),onebody(k),A)
    enddo
  end subroutine KOC_project_P_normal


  !Aim: apply the irreducible generator C=Q D Q without forming its matrix.
  !Project a private copy of A, compute the cached full commutator [H,QA],
  !negate it to obtain D QA=[QA,H], then project again. Both projections
  !are required by the definition; the final one prevents a return to the
  !impurity/bath subspace that would otherwise regenerate Dyson feedback.
  !A is unchanged and CA owns its independently allocated sparse blocks.
  subroutine KOC_apply_liouvillian_P_normal(A,onebody,CA)
    type(koc_vector_normal),intent(in) :: A,onebody(:)
    type(koc_vector_normal) :: CA,tmp
    call KOC_copy_vector(A,tmp)
    call KOC_project_P_normal(tmp,onebody)
    call KOC_apply_liouvillian_normal(tmp,CA)
    call KOC_scale_vector(-1d0,CA)
    call KOC_project_P_normal(CA,onebody)
    call KOC_delete_vector(tmp)
  end subroutine KOC_apply_liouvillian_P_normal


  !Aim: construct the centered fluctuation F=U*(n_opposite-nbar)*d.
  !The independent sparse constructor retains the P channel name, but its
  !seed is now -Q[H_int,d]. Each annihilation entry includes its fermionic
  !sign and the centered occupation factor. The supplied nbar belongs to
  !the stationary GS ensemble; no HFMODE shift remains after centering.
  subroutine KOC_build_operator_P_block(iorb,ispin,lsector,rsector,Omat,nbar)
    integer,intent(in)                    :: iorb,ispin,lsector,rsector
    type(sparse_matrix_csr),intent(inout) :: Omat
    type(sector)                          :: sectorI,sectorJ
    real(8),intent(in)                    :: nbar
    real(8)                               :: sgn
    integer                               :: ialfa,ibeta,ipos
    integer                               :: i,j,r,iph,i_el,j_el
    integer,dimension(2*Ns_Ud)            :: Indices,Jndices
    integer,dimension(2,Ns_Orb)           :: Nud
    integer,dimension(2)                  :: Iud
    !
    if(Omat%status)call sp_delete_matrix(Omat)
    call sp_init_matrix(Omat,getDim(lsector),getDim(rsector))
    !
    if(ed_total_ud)then
       ialfa = 1
       ipos  = iorb
    else
       ialfa = iorb
       ipos  = 1
    endif
    ibeta = ialfa + (ispin-1)*Ns_Ud
    !
    call build_sector(rsector,sectorI)
    call build_sector(lsector,sectorJ)
    do i=1,sectorI%Dim
       iph  = (i-1)/(sectorI%DimEl) + 1
       i_el = mod(i-1,sectorI%DimEl) + 1
       call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
       iud(1)   = sectorI%H(ialfa)%map(Indices(ialfa))
       iud(2)   = sectorI%H(ialfa+Ns_Ud)%map(Indices(ialfa+Ns_Ud))
       nud(1,:) = Bdecomp(iud(1),Ns_Orb)
       nud(2,:) = Bdecomp(iud(2),Ns_Orb)
       if(Nud(ispin,ipos)/=1)cycle
       call c(ipos,iud(ispin),r,sgn)
       sgn=sgn*Uloc_internal(iorb)*(dble(Nud(3-ispin,ipos))-nbar)
       Jndices        = Indices
       Jndices(ibeta) = binary_search(sectorJ%H(ibeta)%map,r)
       call indices2state(Jndices,[sectorJ%DimUps,sectorJ%DimDws],j_el)
       j = j_el + (iph-1)*sectorJ%DimEl
       if(abs(sgn)>OpTol)call sp_insert_element(Omat,sgn,j,i)
    enddo
    !
    call delete_sector(sectorI)
    call delete_sector(sectorJ)
  end subroutine KOC_build_operator_P_block

  !Aim: construct one physical bath annihilator for the P projector.
  !Use getBathStride to locate the bath fermion in the single-orbital Fock
  !map for all supported bath layouts. Keep the same sector labels and
  !phonon index as the impurity annihilator; only the annihilated position
  !changes. Canonical normalization sqrt(2) is applied by the seed builder.
  subroutine KOC_build_operator_bath_block(ibath,ispin,lsector,rsector,Omat)
    integer,intent(in)                    :: ibath,ispin,lsector,rsector
    type(sparse_matrix_csr),intent(inout) :: Omat
    type(sector)                          :: sectorI,sectorJ
    real(8)                               :: sgn
    integer                               :: ialfa,ibeta,ipos
    integer                               :: i,j,r,iph,i_el,j_el
    integer,dimension(2*Ns_Ud)            :: Indices,Jndices
    integer,dimension(2,Ns_Orb)           :: Nud
    integer,dimension(2)                  :: Iud
    !
    if(Omat%status)call sp_delete_matrix(Omat)
    call sp_init_matrix(Omat,getDim(lsector),getDim(rsector))
    !
    ialfa=1
    ipos=getBathStride(1,ibath)
    ibeta = ialfa + (ispin-1)*Ns_Ud
    !
    call build_sector(rsector,sectorI)
    call build_sector(lsector,sectorJ)
    do i=1,sectorI%Dim
       iph  = (i-1)/(sectorI%DimEl) + 1
       i_el = mod(i-1,sectorI%DimEl) + 1
       call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
       iud(1)   = sectorI%H(ialfa)%map(Indices(ialfa))
       iud(2)   = sectorI%H(ialfa+Ns_Ud)%map(Indices(ialfa+Ns_Ud))
       nud(1,:) = Bdecomp(iud(1),Ns_Orb)
       nud(2,:) = Bdecomp(iud(2),Ns_Orb)
       if(Nud(ispin,ipos)/=1)cycle
       call c(ipos,iud(ispin),r,sgn)
       Jndices        = Indices
       Jndices(ibeta) = binary_search(sectorJ%H(ibeta)%map,r)
       call indices2state(Jndices,[sectorJ%DimUps,sectorJ%DimDws],j_el)
       j = j_el + (iph-1)*sectorJ%DimEl
       if(abs(sgn)>OpTol)call sp_insert_element(Omat,sgn,j,i)
    enddo
    !
    call delete_sector(sectorI)
    call delete_sector(sectorJ)
  end subroutine KOC_build_operator_bath_block


  !Retained reference: ordinary, unprojected P=[H_int,d] constructor.
!  !Aim: construct the sparse correlation-generator block P_(qLeft,qRight).
!  !P_sigma=[H_int,d_sigma]=-U*(n_opposite-shift)*d_sigma, with shift=1/2
!  !for HFMODE=T and zero otherwise. U is the solver's Uloc_internal.
!  !Each column is a Fock state in rsector; an occupied impurity spin-orbital
!  !is annihilated and mapped to a row in lsector with its fermionic sign,
!  !multiplied by -U*(n_opposite-shift). The phonon index is unchanged.
!  !This independent constructor keeps the P and c channel definitions explicit.
!  !Omat replaces any previous matrix and has shape (Dim(lsector),Dim(rsector)).
!  !The P definition currently supports the single-orbital Kanamori interaction.
!  subroutine KOC_build_operator_P_block_unprojected(iorb,ispin,lsector,rsector,Omat)
!    integer,intent(in)                    :: iorb,ispin,lsector,rsector
!    type(sparse_matrix_csr),intent(inout) :: Omat
!    type(sector)                          :: sectorI,sectorJ
!    real(8)                               :: sgn
!    integer                               :: ialfa,ibeta,ipos
!    integer                               :: i,j,r,iph,i_el,j_el
!    integer,dimension(2*Ns_Ud)            :: Indices,Jndices
!    integer,dimension(2,Ns_Orb)           :: Nud
!    integer,dimension(2)                  :: Iud
!    !
!    if(Norb/=1.OR..not.ed_use_kanamori)stop "Krylov P requires the single-orbital Kanamori interaction"
!    if(Omat%status)call sp_delete_matrix(Omat)
!    call sp_init_matrix(Omat,getDim(lsector),getDim(rsector))
!    !
!    if(ed_total_ud)then
!       ialfa = 1
!       ipos  = iorb
!    else
!       ialfa = iorb
!       ipos  = 1
!    endif
!    ibeta = ialfa + (ispin-1)*Ns_Ud
!    !
!    call build_sector(rsector,sectorI)
!    call build_sector(lsector,sectorJ)
!    do i=1,sectorI%Dim
!       iph  = (i-1)/(sectorI%DimEl) + 1
!       i_el = mod(i-1,sectorI%DimEl) + 1
!       call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
!       iud(1)   = sectorI%H(ialfa)%map(Indices(ialfa))
!       iud(2)   = sectorI%H(ialfa+Ns_Ud)%map(Indices(ialfa+Ns_Ud))
!       nud(1,:) = Bdecomp(iud(1),Ns_Orb)
!       nud(2,:) = Bdecomp(iud(2),Ns_Orb)
!       if(Nud(ispin,ipos)/=1)cycle
!       call c(ipos,iud(ispin),r,sgn)
!       sgn = sgn*P_factor_normal(iorb,Nud(3-ispin,ipos))
!       Jndices        = Indices
!       Jndices(ibeta) = binary_search(sectorJ%H(ibeta)%map,r)
!       call indices2state(Jndices,[sectorJ%DimUps,sectorJ%DimDws],j_el)
!       j = j_el + (iph-1)*sectorJ%DimEl
!       if(abs(sgn)>OpTol)call sp_insert_element(Omat,sgn,j,i)
!    enddo
!    !
!    call delete_sector(sectorI)
!    call delete_sector(sectorJ)
!  end subroutine KOC_build_operator_P_block_unprojected


  !Aim: give the occupation-dependent coefficient multiplying d_sigma in P.
  !For an opposite-spin occupation of zero or one, return -U*(n_opposite-h),
  !where h=1/2 for the Hartree-shifted interaction and h=0 for the bare one.
  !This is the ordinary KSC P_sigma=[H_int,d_sigma] definition. Projected
  !KOC P instead uses the centered F and does not call this helper.
  function P_factor_normal(iorb,nopposite) result(factor)
    integer,intent(in) :: iorb,nopposite
    real(8)            :: factor,shift
    if(Norb/=1.OR..not.ed_use_kanamori)stop "Krylov P requires the single-orbital Kanamori interaction"
    shift=0d0
    if(hfmode)shift=0.5d0
    factor=-Uloc_internal(iorb)*(dble(nopposite)-shift)
  end function P_factor_normal


  !Aim: form the initial KSC vector P_sigma|V> in the annihilation sector.
  !Weight each Fock component of V by -U*(n_opposite-shift), then apply the
  !existing d_sigma action. Since n_opposite commutes with d_sigma this is
  !exactly P_sigma=[H_int,d_sigma], distinct from the centered KOC seed F.
  !V is unchanged; OV is a newly allocated, unnormalized vector in jsector.
  !The caller chooses jsector=getCsector(...,isector); apply_op_C handles the
  !fermionic signs and the existing master/non-master vector convention.
  function KSC_apply_P_normal(V,iorb,ispin,isector,jsector) result(OV)
    real(8),dimension(:),intent(in)  :: V
    integer,intent(in)               :: iorb,ispin,isector,jsector
    real(8),dimension(:),allocatable :: OV,weighted
    type(sector)                     :: sectorI
    integer                          :: i,i_el,bits,nopposite
    integer,dimension(2*Ns_Ud)       :: Indices
    !
    weighted=V
    if(MpiMaster)then
       call build_sector(isector,sectorI)
       do i=1,sectorI%Dim
          i_el=mod(i-1,sectorI%DimEl)+1
          call state2indices(i_el,[sectorI%DimUps,sectorI%DimDws],Indices)
          bits=sectorI%H(3-ispin)%map(Indices(3-ispin))
          nopposite=0
          if(btest(bits,iorb-1))nopposite=1
          weighted(i)=V(i)*P_factor_normal(iorb,nopposite)
       enddo
       call delete_sector(sectorI)
    endif
    OV=apply_op_C(weighted,iorb,ispin,isector,jsector)
  end function KSC_apply_P_normal



  !################################################################
  !################################################################
  !
  !      AUXILIARY ROUTINES TO HANDLE KOC VECTORS 
  !
  !################################################################
  !################################################################
  




  !Aim: evaluate the T=0 anticommutator metric that defines operator Lanczos.
  !For g ground states, (A|B)=sum_m <GS_m|A^dagger*B+B*A^dagger|GS_m>/(2g).
  !For matching real symmetry blocks, the first term is the dot product of
  !A|GS> and B|GS>; the second is that of A^T|GS> and B^T|GS>.
  !Only blocks with a ground-state right or left sector contribute. Average
  !over every state in state_list, which the caller has restricted to T=0.
  !The same metric supplies seed norms, alphas, and residual norms. Neither
  !input is changed; missing block arrays contribute zero.
  function koc_inner_product_normal(A,B) result(dot)
    type(koc_vector_normal),intent(in) :: A,B
    real(8)                            :: dot
    real(8),dimension(:),allocatable   :: gs,Av,Bv
    integer                            :: istate,isector,ib,jb,ngs
    !
    dot=0d0
    if(.not.allocated(A%block).OR..not.allocated(B%block))return
    !
    ngs=0
    do istate=1,state_list%size
       ngs=ngs+1
       isector = es_return_sector(state_list,istate)
       gs      = es_return_dvec(state_list,istate)
       !There should be a better way to match the blocks but hey...
       do ib=1,size(A%block)
          do jb=1,size(B%block)
            !Check if the blocks match:
            if(A%block(ib)%left_sector/=B%block(jb)%left_sector)cycle
            if(A%block(ib)%right_sector/=B%block(jb)%right_sector)cycle
            !
            if(A%block(ib)%right_sector==isector)then
              allocate(Av(A%block(ib)%mat%Nrow),Bv(B%block(jb)%mat%Nrow))
              call sp_matvec_matrix(A%block(ib)%mat,gs,Av)
              call sp_matvec_matrix(B%block(jb)%mat,gs,Bv)
              dot = dot + 0.5d0*dot_product(Av,Bv)
              deallocate(Av,Bv)
            endif
            if(A%block(ib)%left_sector==isector)then
              allocate(Av(A%block(ib)%mat%Ncol),Bv(B%block(jb)%mat%Ncol))
              call sp_Tmatvec_matrix(A%block(ib)%mat,gs,Av)
              call sp_Tmatvec_matrix(B%block(jb)%mat,gs,Bv)
              dot = dot + 0.5d0*dot_product(Av,Bv)
              deallocate(Av,Bv)
            endif
          enddo
       enddo
       if(allocated(gs))deallocate(gs)
    enddo
    if(ngs>0)dot=dot/dble(ngs)
  end function koc_inner_product_normal




  !Aim: replace B by an independently owned copy of the operator vector A.
  !Delete B's previous blocks, copy sector labels in their existing order,
  !and deep-copy every sparse matrix. This is used to advance the Lanczos
  !vectors while allowing later deletion or scaling of either copy.
  !An unallocated A leaves B unallocated. A and B must be distinct objects.
  subroutine koc_copy_vector(A,B)
    type(koc_vector_normal),intent(in) :: A
    type(koc_vector_normal)            :: B
    integer                            :: ib
    !
    call koc_delete_vector(B)
    if(.not.allocated(A%block))return
    allocate(B%block(size(A%block)))
    do ib=1,size(A%block)
       B%block(ib)%left_sector  = A%block(ib)%left_sector
       B%block(ib)%right_sector = A%block(ib)%right_sector
       call sp_copy_matrix(A%block(ib)%mat,B%block(ib)%mat)
    enddo
  end subroutine koc_copy_vector


  !Aim: rescale an operator vector in place, A <- alpha*A.
  !Scale the stored values of each sparse block while retaining its sector
  !labels and block ordering. Lanczos uses this for seed and residual
  !normalization. An unallocated block list is treated as the zero vector.
  subroutine koc_scale_vector(alpha,A)
    real(8),intent(in)      :: alpha
    type(koc_vector_normal) :: A
    integer                 :: ib
    !
    if(.not.allocated(A%block))return
    !
    do ib=1,size(A%block)
       call sp_scale_matrix(alpha,A%block(ib)%mat)
    enddo
  end subroutine koc_scale_vector

  !Aim: update the Lanczos residual in place, Y <- alpha*X+Y.
  !Use the sparse in-place scaled addition for each matching sector block,
  !discarding entries below OpTol. An unallocated X contributes nothing;
  !an unallocated Y is initialized from an independent scaled copy of X.
  !Otherwise both vectors must have identical sector pairs in the same
  !order. X remains unchanged and must be distinct from Y.
  subroutine koc_axpy_vector(alpha,X,Y)
    real(8),intent(in)              :: alpha
    type(koc_vector_normal),intent(in) :: X
    type(koc_vector_normal)         :: Y
    integer                         :: ib
    !
    if(.not.allocated(X%block))return
    if(.not.allocated(Y%block))then
       call koc_copy_vector(X,Y)
       call koc_scale_vector(alpha,Y)
       return
    endif
    if(size(X%block)/=size(Y%block))stop "koc_axpy_vector error: block mismatch"
    do ib=1,size(Y%block)
       if(X%block(ib)%left_sector/=Y%block(ib)%left_sector.OR.&
          X%block(ib)%right_sector/=Y%block(ib)%right_sector)&
          stop "koc_axpy_vector error: sector mismatch"
       call sp_axpy_matrix_inplace(alpha,X%block(ib)%mat,Y%block(ib)%mat,OpTol)
    enddo
  end subroutine koc_axpy_vector


  !Aim: release all sparse matrices owned by an operator vector.
  !Delete each matrix before deallocating A's block array so pointer-backed
  !sparse storage is also freed. This is used when replacing Lanczos vectors
  !and on basis cleanup; calling it on an unallocated vector is safe.
  subroutine koc_delete_vector(A)
    type(koc_vector_normal) :: A
    integer                 :: ib
    if(.not.allocated(A%block))return
    do ib=1,size(A%block)
       call sp_delete_matrix(A%block(ib)%mat)
    enddo
    deallocate(A%block)
  end subroutine koc_delete_vector



end MODULE ED_KRYLOV_NORMAL
