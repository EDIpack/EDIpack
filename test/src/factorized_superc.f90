program factorized_superc
  USE ED_HAMILTONIAN_SUPERC_COMMON, only: Hsector,build_sector,delete_sector,&
       ed_mode,Nph,Norb,Nbath,Nspin,Nnambu,Nlevels,Ns,DimPh,bath_type,dmft_bath,&
       MpiStatus,MpiIstart,MpiIend,MpiIshift,spH0,sp_delete_matrix,&
       getSz,getDim,get_superc_sector_dimension,xmu,hfmode,pair_field,&
       impHloc,mfHloc,impHloc_anomalous,Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_HAMILTONIAN_SUPERC_DIRECT_HxV, only: directMatVec_superc_main
  USE ED_HAMILTONIAN_SUPERC_STORED_HxV, only: ed_buildH_superc_main,spMatVec_superc_main
  USE ED_BATH_REPLICA, only: Hb,allocate_Hreplica,deallocate_Hreplica
  USE ED_VARS_GLOBAL, only: getBathStride,spHtimesV_cc
#ifdef _MPI
  USE MPI
  USE ED_INPUT_VARS, only: lanc_ngfiter
  USE ED_VARS_GLOBAL, only: MpiComm,MpiComm_Global,MpiRank,MpiSize,MpiMaster
  USE ED_HAMILTONIAN_SUPERC, only: build_Hv_sector_superc,delete_Hv_sector_superc,&
       vecDim_Hv_sector_superc,superc_comm,tridiag_Hv_sector_superc
  USE ED_EIGENSPACE, only: sparse_espace,es_init_espace,es_add_state,es_return_cvector,es_delete_espace
  USE SF_SP_LINALG, only: sp_eigh
#endif
  USE ED_FACTORIZED_HxV
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: ed_mpi_cut
  USE ED_BLOCKS
  USE ED_OPERATORS, only: Hleft,Hright,init_operators,delete_operators,&
       factorL=>A,factorR=>B,Target,Nterms
  USE ED_OPERATORS_SUPERC
  implicit none
  character(8),parameter  :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter  :: cuts(*)=[character(8)::"imp_bath","balanced"]
  real(8),parameter       :: tol=1d-12
  type(block),allocatable :: blocks(:)
  integer                 :: ib,ic,isector,nl,nr,fixture,checks,p,a,n
  real(8)                 :: err(2),raw,residual,hi,hbim
  real(8)                 :: hv_errors(3,2,4)
  logical                 :: replicated
  complex(8),parameter    :: gap=(-0.2d0,0.17d0)
  !
#ifdef _MPI
  integer :: rank,ierr
  real(8) :: mpi_errors(3,2,4),max_residual=0d0,max_moment=0d0
  !
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  lanc_ngfiter = 5
  mpi_errors = 0
#endif
  ed_mode = "superc"
  Nph = 0
  DimPh = 1
  Norb = 2
  Nspin = 1
  Nnambu = 2
  MpiStatus = .false.
  MpiIshift = 0
  MpiIstart = 1
  allocate(impHloc(1,1,2,2),impHloc_anomalous(1,1,2,2),mfHloc(2,2,2,2))
  allocate(Uloc_internal(2),Ust_internal(2,2),Jh_internal(2,2),Jx_internal(2,2),Jp_internal(2,2))
  xmu = 0.13d0
  pair_field = 0d0
  pair_field(1) = 0.07d0
  impHloc = 0d0
  impHloc(1,1,1,1) = -0.5d0
  impHloc(1,1,2,2) = 0.2d0
  impHloc_anomalous = 0d0
  impHloc_anomalous(1,1,1,1) = (0.2d0,-0.3d0)
  impHloc_anomalous(1,1,1,2) = (-0.1d0,0.17d0)
  mfHloc = 0d0
  mfHloc(2,2,1,1) = 0.12d0
  Uloc_internal = [2d0,3d0]
  Ust_internal = 1.4d0
  Jh_internal = 0.3d0
  Jx_internal = 0.21d0
  Jp_internal = 0.19d0
  !
  hfmode = .true.
  print *, "bath case imp_bath balanced direct-stored residual"
  checks = 0
  hv_errors = 0d0
  do ib=1,size(baths)
     bath_type = baths(ib)
     replicated = ib>=3
     Nbath = merge(4,3,bath_type=="hybrid")
     Ns = Norb+merge(1,Norb,bath_type=="hybrid")*Nbath
     Nlevels = 2*Ns
     allocate(getSz(2*Ns+1),getDim(2*Ns+1),getBathStride(Norb,Nbath))
     call prepare_bath()
     !
     ! Independently enable imaginary hopping on impurity and bath.
     do fixture=0,merge(3,1,replicated)
        hi = merge(0.4d0,0d0,btest(fixture,0))
        hbim = merge(0.25d0,0d0,btest(fixture,1))
        impHloc(1,1,1,2) = cmplx(0.3d0,hi,8)
        impHloc(1,1,2,1) = conjg(impHloc(1,1,1,2))
        if(replicated)then
           Hb%basis(1)%O(1,1,1,2) = cmplx(0.3d0,hbim,8)
           Hb%basis(1)%O(1,1,2,1) = cmplx(0.3d0,-hbim,8)
           Hb%basis(1)%O(2,2,:,:) = -transpose(Hb%basis(1)%O(1,1,:,:))
        endif
        err = 0d0
        raw = 0d0
        residual = 0d0
        do isector=1,2*Ns+1
           getSz(isector) = isector-Ns-1
           n = get_superc_sector_dimension(getSz(isector))
           getDim(isector) = n
           MpiIend = n
           call build_sector(isector,Hsector)
           ! The stored builder writes its sector argument.
           a = isector
           call ed_buildH_superc_main(a)
           do ic=1,size(cuts)
              ed_mpi_cut = cuts(ic)
              call get_cut(nl,nr)
              if(ic==2.and.nl==Norb)error stop "degenerate balanced cut"
              call check_rows(.true.)
              checks = checks+1
           enddo
           call check_direct()
           if(abs(getSz(isector))==1)call check_elements()
           call sp_delete_matrix(spH0)
           if(fixture==0)then
              do ic=1,size(cuts)
                 ed_mpi_cut = cuts(ic)
                 call get_cut(nl,nr)
                 ! Limit only the global reference to internal links.
                 call set_links(nl)
                 call ed_buildH_superc_main(a)
                 call set_links(Ns)
                 call check_rows(.false.)
                 call sp_delete_matrix(spH0)
                 checks = checks+1
              enddo
              call set_links(Norb)
           endif
           ! Test the full Hamiltonian, including inter-block hopping.
           call set_links(Ns)
           call ed_buildH_superc_main(a)
           do ic=1,size(cuts)
              ed_mpi_cut = cuts(ic)
              call get_cut(nl,nr)
              call check_rows(.true.)
              checks = checks+1
           enddo
           call check_direct()
           call sp_delete_matrix(spH0)
           call delete_sector(Hsector)
#ifdef _MPI
           ! Near the edge, PARPACK often needs a reduced communicator.
           if(fixture==1.and.isector==2*Ns-1)then
              do ic=1,size(cuts)
                 call check_solver()
              enddo
           endif
#endif
           call set_links(Norb)
        enddo
        print '(a8,i2,4es13.4)',bath_type,fixture,err,raw,residual
        if(.not.all(err<=tol))error stop "factorization"
        if(.not.(residual<=tol))error stop "unexplained direct residual"
        if((raw>tol).neqv.(fixture/=0))error stop "unexpected direct discrepancy"
     enddo
     deallocate(getSz,getDim,getBathStride)
     if(replicated)then
        deallocate(dmft_bath%item)
        call deallocate_Hreplica()
     else
        deallocate(dmft_bath%e,dmft_bath%d,dmft_bath%v)
     endif
  enddo
#ifdef _MPI
  if(rank==0)then
     print *, "Max Fock residual and first Krylov moment error",max_residual,max_moment
     print *, "MPI relative serial, relative stored, absolute stored"
     do ib=1,size(baths)
        do ic=1,size(cuts)
           print '(2a10,3es14.5)',baths(ib),cuts(ic),mpi_errors(:,ic,ib)
        enddo
     enddo
  endif
  call MPI_Finalize(ierr)
#endif
  print *, "sector/cut checks",checks
  print *, "bath cut max-absolute relative-L2 Hermitian"
  do ib=1,size(baths)
     do ic=1,size(cuts)
        print '(2a10,3es14.5)',baths(ib),cuts(ic),hv_errors(:,ic,ib)
     enddo
  enddo
contains
#ifdef _MPI
  subroutine check_solver()
    type(sparse_espace)      :: states
    complex(8),allocatable   :: eig(:,:),v(:),seed(:)
    complex(8)               :: w(n)
    real(8),allocatable      :: alpha(:),beta(:)
    real(8)                  :: energy(1),weight,delta
    integer                  :: layout(2),nloc,i
    !
    MpiComm = MPI_COMM_WORLD
    MpiComm_Global = MpiComm
    MpiRank = rank
    MpiMaster = rank==0
    MpiStatus = .true.
    call MPI_Comm_size(MpiComm,MpiSize,ierr)
    ed_mpi_cut = cuts(ic)
    call build_Hv_sector_superc(isector,min_local=12,layout=layout)
    nloc = vecDim_Hv_sector_superc(isector)
    allocate(eig(nloc,1))
    eig = 0
    energy = 0
    if(superc_comm/=MPI_COMM_NULL)then
       if(nloc<12)error stop "invalid PARPACK size"
       call sp_eigh(superc_comm,spHtimesV_cc,energy,eig,12,1000,tol=1d-13)
    else
       if(nloc/=0)error stop "inactive rank"
    endif
    call delete_Hv_sector_superc()
    call MPI_Bcast(energy,1,MPI_DOUBLE_PRECISION,0,MpiComm,ierr)
    !
    ! Retrieve after cleanup, with the input cut deliberately changed.
    states = es_init_espace()
    call es_add_state(states,energy(1),eig(:,1),isector,layout=layout)
    ed_mpi_cut = cuts(3-ic)
    call es_return_cvector(MpiComm,states,1,v)
    call es_delete_espace(states)
    ed_mpi_cut = cuts(ic)
    allocate(seed(n))
    seed = [(cmplx(sin(dble(i)),cos(dble(i)),8),i=1,n)]
    call tridiag_Hv_sector_superc(isector,seed,alpha,beta,weight)
    !
    ! Compare with the serial stored operator in the original Fock basis.
    MpiStatus = .false.
    MpiIstart = 1
    MpiIend = n
    MpiIshift = 0
    if(rank==0)then
       call build_sector(isector,Hsector)
       call ed_buildH_superc_main(isector)
       call spMatVec_superc_main(n,v,w)
       delta = norm2(abs(w-energy(1)*v))/max(1d0,abs(energy(1)))
       if(.not.(delta<1d-10.and.abs(norm2(abs(v))-1d0)<tol))error stop "Fock residual"
       max_residual = max(max_residual,delta)
       call spMatVec_superc_main(n,seed,w)
       delta = abs(alpha(1)-real(dot_product(seed,w),8))
       if(.not.(delta<tol))error stop "Krylov seed"
       max_moment = max(max_moment,delta)
       call sp_delete_matrix(spH0)
       call delete_sector(Hsector)
    endif
    MpiMaster = .true.
  end subroutine check_solver
#endif

  subroutine set_links(last)
    integer,intent(in) :: last
    integer            :: j,t,site
    real(8)            :: v
    !
    do t=1,Nbath
       do j=1,Norb
          select case(bath_type)
          case("normal")
             site = Norb+(j-1)*Nbath+t
          case("hybrid")
             site = Norb+t
          case default
             site = Norb*t+j
          end select
          v = (-1)**(t+j)*(10*t+j)/32d0
          if(site>last.or.(j==2.and.t==2))v = 0d0
          select case(bath_type)
          case("normal","hybrid")
             dmft_bath%v(1,j,t) = v
          case("replica")
             if(j==1)dmft_bath%item(t)%v = v
          case("general")
             dmft_bath%item(t)%vg(j) = v
          end select
       enddo
    enddo
  end subroutine set_links

  subroutine prepare_bath()
    integer :: m
    if(replicated)then
       call allocate_Hreplica(1)
       Hb%basis(1)%O(1,1,1,1) = 1d0
       Hb%basis(1)%O(1,1,2,2) = 2d0
       Hb%basis(1)%O(1,2,:,:) = gap
       Hb%basis(1)%O(2,1,:,:) = conjg(gap)
       allocate(dmft_bath%item(Nbath))
       do p=1,Nbath
          getBathStride(:,p) = 2*p+[1,2]
          dmft_bath%item(p)%lambda = [dble(p)]
          dmft_bath%item(p)%v = 0d0
          dmft_bath%item(p)%vg = [0d0,0d0]
       enddo
    else
       m = merge(1,Norb,bath_type=="hybrid")
       allocate(dmft_bath%e(1,m,Nbath),dmft_bath%d(1,m,Nbath),dmft_bath%v(1,Norb,Nbath))
       dmft_bath%v = 0d0
       do p=1,Nbath
          do a=1,Norb
             getBathStride(a,p) = Norb+mod(a-1,m)*Nbath+p
          enddo
          do a=1,m
             dmft_bath%e(1,a,p) = 0.25d0*(10*a+p)
             dmft_bath%d(1,a,p) = -0.125d0*(a+p)
          enddo
       enddo
    endif
  end subroutine prepare_bath

  subroutine check_rows(cross)
    logical,intent(in) :: cross
    integer    :: lookup(0:2**Nlevels-1),perm(n),phase(n),touched(3*n+4*Norb*Nbath)
    integer    :: i,j,l,r,k,u,d,m,f,g,h,nt,q,it,jl,jr
    complex(8) :: diff(n)
    !
    call build_blocks(isector,nl,nr,blocks)
    call init_operators(blocks,Norb,ed_mode)
    call build_local_operators_superc(blocks,nl,nr)
    if(cross)call build_hybridization_operators_superc(blocks,nl,nr)
    lookup = 0
    lookup(Hsector%H(1)%map) = [(i,i=1,n)]
    perm = 0
    do k=1,size(blocks)
       associate(bl=>blocks(k))
         do r=1,bl%DimRight
            u = ibits(bl%Right(1)%map(r),0,nr)
            do l=1,bl%DimLeft
               d = ibits(bl%Left(1)%map(l),nl,nl)
               m = ibits(bl%Left(1)%map(l),0,nl)+shiftl(u,nl)+shiftl(d,Ns)&
                    +shiftl(ibits(bl%Right(1)%map(r),nr,nr),Ns+nl)
               f = bl%Offset+l+(r-1)*bl%DimLeft
               perm(f) = lookup(m)
               if(perm(f)==0)error stop "invalid sector state"
               lookup(m) = 0
               phase(f) = (-1)**(popcnt(u)*popcnt(d))
            enddo
         enddo
       end associate
    enddo
    if(any(perm==0).or.any(lookup/=0))error stop "incomplete signed permutation"
    !
    call check_product(perm,phase)
    !
    ! Compare the union of sparse supports, including inter-block entries.
    diff = 0d0
    do k=1,size(blocks)
       associate(bl=>blocks(k))
         do r=1,bl%DimRight
            do l=1,bl%DimLeft
               f = bl%Offset+l+(r-1)*bl%DimLeft
               i = perm(f)
               nt = 0
               associate(row=>spH0%row(i))
                 do j=1,row%size
                    h = row%cols(j)
                    diff(h) = diff(h)-row%cvals(j)
                    nt = nt+1
                    touched(nt) = h
                 enddo
               end associate
               associate(row=>Hleft(k)%row(l))
                 do j=1,row%size
                    g = f+row%cols(j)-l
                    h = perm(g)
                    diff(h) = diff(h)+phase(f)*phase(g)*row%cvals(j)
                    nt = nt+1
                    touched(nt) = h
                 enddo
               end associate
               associate(row=>Hright(k)%row(r))
                 do j=1,row%size
                    g = f+(row%cols(j)-r)*bl%DimLeft
                    h = perm(g)
                    diff(h) = diff(h)+phase(f)*phase(g)*row%cvals(j)
                    nt = nt+1
                    touched(nt) = h
                 enddo
               end associate
               ! Incoming factors have rows in k and columns in q.
               do q=1,size(blocks)
                  do it=1,Nterms
                     if(Target(it,q)/=k)cycle
                     if(.not.factorL(it,q)%status)cycle
                     associate(x=>factorL(it,q)%row(l),y=>factorR(it,q)%row(r))
                       do jl=1,x%size
                          do jr=1,y%size
                             g = blocks(q)%Offset+x%cols(jl)+(y%cols(jr)-1)*blocks(q)%DimLeft
                             h = perm(g)
                             diff(h) = diff(h)+phase(f)*phase(g)*x%cvals(jl)*y%cvals(jr)
                             nt = nt+1
                             touched(nt) = h
                          enddo
                       enddo
                     end associate
                  enddo
               enddo
               do j=1,nt
                  h = touched(j)
                  err(ic) = max(err(ic),abs(diff(h)))
                  diff(h) = 0d0
               enddo
            enddo
         enddo
       end associate
    enddo
    call delete_operators()
    call delete_blocks(blocks)
  end subroutine check_rows

  subroutine check_product(perm,phase)
    integer,intent(in) :: perm(:),phase(:)
    complex(8)         :: v(n),w(n),x(n,2),y(n,2),diff(n)
    real(8)            :: errors(3),normw
    integer            :: i,j
    !
#ifdef _MPI
    complex(8),allocatable :: local(:),result(:),global(:)
    real(8)               :: delta(3)
    !
    call init_blocks_MPI(blocks,MPI_COMM_WORLD)
    call init_factorized_HxV_MPI(blocks,is_complex=.true.)
    allocate(local(mpiVecDim),result(mpiVecDim),global(merge(n,0,rank==0)))
#endif
    ! P maps factored coefficients to global Fock order.
    call init_factorized_HxV(blocks,is_complex=.true.)
    spHtimesV_cc => spMatVec_factorized_c
    errors = 0d0
    y = (3d0,-4d0)
    do j=1,2
       do i=1,n
          v(i) = cmplx(sin(dble(i*j)),cos(dble(i+3*j)),8)
       enddo
       call spMatVec_superc_main(n,v,w)
       x(:,j) = phase*v(perm)
       if(j==1)then
          call apply_factorized_HxV(x(:,j),y(:,j))
       else
          call spHtimesV_cc(n,x(:,j),y(:,j))
       endif
       diff = y(:,j)-phase*w(perm)
       normw = max(norm2(abs(w)),epsilon(1d0))
#ifdef _MPI
       if(rank==0)global = x(:,j)
       call scatter_blocks_MPI(global,local)
       if(j==1)then
          call apply_factorized_HxV_MPI(local,result)
       else
          spHtimesV_cc => spMatVec_factorized_MPI_c
          call spHtimesV_cc(mpiVecDim,local,result)
          spHtimesV_cc => spMatVec_factorized_c
       endif
       call gather_blocks_MPI(result,global)
       if(rank==0)then
          delta(1) = norm2(abs(global-y(:,j)))/normw
          delta(2) = norm2(abs(global-phase*w(perm)))/normw
          delta(3) = maxval(abs(global-phase*w(perm)))
          if(.not.all(delta<=tol))then
             print *,bath_type,cuts(ic),fixture,isector,delta
             error stop "MPI factorized H*v"
          endif
          mpi_errors(:,ic,ib) = max(mpi_errors(:,ic,ib),delta)
       endif
#endif
       errors(1) = max(errors(1),maxval(abs(diff)))
       errors(2) = max(errors(2),norm2(abs(diff))/normw)
    enddo
    errors(3) = abs(dot_product(x(:,1),y(:,2))-dot_product(y(:,1),x(:,2)))/&
         max(1d0,norm2(abs(x(:,1)))*norm2(abs(y(:,2))),norm2(abs(y(:,1)))*norm2(abs(x(:,2))))
    if(.not.all(errors<=tol))then
       print *,bath_type,cuts(ic),fixture,isector,errors
       error stop "factorized H*v"
    endif
    hv_errors(:,ic,ib) = max(hv_errors(:,ic,ib),errors)
    !
    ! No contributions from a previous call may survive.
    v = 0d0
    call spHtimesV_cc(n,v,w)
    if(any(w/=0d0))error stop "stale H*v"
#ifdef _MPI
    local = 0
    call apply_factorized_HxV_MPI(local,result)
    if(any(result/=0d0))error stop "stale MPI H*v"
    call delete_factorized_HxV_MPI()
    call delete_blocks_MPI()
#endif
    nullify(spHtimesV_cc)
    call delete_factorized_HxV()
  end subroutine check_product

  subroutine check_elements()
    integer    :: off,t,i,j,b
    complex(8) :: v(n),w(n),y(n),expected
    !
    ! Single-electron columns fix the row/column and spin conventions.
    off = merge(0,Ns,getSz(isector)==1)
    do t=0,merge(Nbath,0,replicated)
       b = off+2*t
       i = findloc(Hsector%H(1)%map,ibset(0,b),dim=1)
       j = findloc(Hsector%H(1)%map,ibset(0,b+1),dim=1)
       if(min(i,j)==0)error stop "missing single electron"
       v = 0d0
       v(j) = 1d0
       call spMatVec_superc_main(n,v,w)
       call directMatVec_superc_main(n,v,y)
       expected = cmplx(0.3d0,hi,8)
       if(t>0)expected = t*cmplx(0.3d0,hbim,8)
       if(abs(w(i)-expected)>tol)error stop "stored hopping"
       if(t==0.or.off==Ns)expected = conjg(expected)
       if(abs(y(i)-expected)>tol)error stop "direct hopping"
    enddo
  end subroutine check_elements

  subroutine check_direct()
    integer    :: i,j
    complex(8) :: v(n),w(n),y(n)
    do j=1,2
       do i=1,n
          v(i) = cmplx(sin(dble(i*j)),cos(dble(i+3*j)),8)
       enddo
       call spMatVec_superc_main(n,v,w)
       call directMatVec_superc_main(n,v,y)
       raw = max(raw,maxval(abs(y-w)))
       ! Diagnostic only. Restore the original inputs after the call.
       call flip_hoppings()
       call directMatVec_superc_main(n,v,y)
       call flip_hoppings()
       residual = max(residual,maxval(abs(y-w)))
    enddo
  end subroutine check_direct

  subroutine flip_hoppings()
    impHloc = conjg(impHloc)
    if(replicated)Hb%basis(1)%O(2,2,:,:) = conjg(Hb%basis(1)%O(2,2,:,:))
  end subroutine flip_hoppings
end program factorized_superc
