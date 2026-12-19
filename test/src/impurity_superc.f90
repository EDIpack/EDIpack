program impurity_superc
  USE ED_HAMILTONIAN_SUPERC_COMMON, only: Hsector,build_sector,delete_sector,&
       ed_mode,Nph,Norb,Nbath,Nspin,Nnambu,Nlevels,Ns,DimPh,bath_type,dmft_bath,&
       MpiStatus,MpiIstart,MpiIend,MpiIshift,spH0,sp_delete_matrix,sp_dump_matrix,&
       getSz,getDim,get_superc_sector_dimension,xmu,hfmode,pair_field,&
       impHloc,mfHloc,impHloc_anomalous,Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_HAMILTONIAN_SUPERC_DIRECT_HxV, only: directMatVec_superc_main
  USE ED_HAMILTONIAN_SUPERC_STORED_HxV, only: ed_buildH_superc_main
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: ed_mpi_cut
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE ED_OPERATORS_SUPERC
  implicit none
  character(8),parameter  :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter  :: cuts(*)=[character(8)::"imp_bath","balanced"]
  real(8),parameter       :: tol=1d-12
  type(block),allocatable :: blocks(:)
  integer                 :: ib,ic,isector,nl,nr,k,fixture,checks
  complex(8)              :: atom(0:15,0:15),direct(0:15,0:15)
  real(8)                 :: err,delta
  !
  ed_mode = "superc"
  Nph = 0
  DimPh = 1
  Norb = 2
  Nspin = 1
  Nnambu = 2
  MpiStatus = .false.
  MpiIshift = 0
  MpiIstart = 1
  allocate(dmft_bath%e(1,2,0),dmft_bath%v(1,2,0),dmft_bath%d(1,2,0))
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
  do fixture=1,2
     hfmode = fixture==2
     impHloc(1,1,1,2) = cmplx(0.3d0,0.4d0*(fixture-1),8)
     impHloc(1,1,2,1) = conjg(impHloc(1,1,1,2))
     call atomic_reference()
     delta = maxval(abs(atom-direct))
     if(abs(atom(1,2)-impHloc(1,1,1,2))>tol)error stop "stored hopping"
     if(abs(direct(1,2)-conjg(atom(1,2)))>tol)error stop "direct hopping convention"
     if(abs(atom(5,0)-(0.27d0,-0.3d0))>tol)error stop "pair creation"
     if(abs(direct(5,0)-atom(5,0))>tol)error stop "direct pairing"
     if(abs(delta-0.8d0*(fixture-1))>tol)error stop "direct vs stored"
     if(abs(abs(atom(5,10))-0.19d0)>tol.or.abs(abs(atom(6,9))-0.21d0)>tol)error stop "Jp/Jx"
     !
     do ic=1,size(cuts)
        checks = 0
        err = 0d0
        do ib=1,size(baths)
           bath_type = baths(ib)
           Nbath = 3
           Ns = Norb+Norb*Nbath
           if(bath_type=="hybrid")then
              Nbath = 4
              Ns = Norb+Nbath
           endif
           Nlevels = 2*Ns
           ed_mpi_cut = cuts(ic)
           call get_cut(nl,nr)
           if(ic==2.and.nl==Norb)error stop "missing spectator sites"
           call dimensions()
           do isector=1,2*Ns+1
              call build_blocks(isector,nl,nr,blocks)
              call init_operators(blocks,Norb,ed_mode)
              ! Isolate the impurity on spectator sites without a physical bath.
              call init_local_operators(blocks)
              do k=1,size(blocks)
                 call add_impurity_superc(Hleft(k),blocks(k)%Left(1)%map,nl,1,blocks(k)%DimLeft)
                 call check_block(blocks(k)%Left(1)%map)
                 checks = checks+1
              enddo
              call delete_operators()
              call delete_blocks(blocks)
           enddo
           deallocate(getSz,getDim)
        enddo
        print *,cuts(ic),checks," max error, direct-stored",err,delta
        if(.not.(err<=tol))error stop "impurity block"
     enddo
  enddo
contains
  subroutine dimensions()
    integer :: s
    allocate(getSz(2*Ns+1),getDim(2*Ns+1))
    do s=1,2*Ns+1
       getSz(s) = s-Ns-1
       getDim(s) = get_superc_sector_dimension(getSz(s))
    enddo
  end subroutine dimensions

  subroutine atomic_reference()
    integer                :: s,n,j
    complex(8),allocatable :: mat(:,:),v(:),w(:),wc(:)
    !
    bath_type = "normal"
    Nbath = 0
    Ns = Norb
    Nlevels = 2*Ns
    call dimensions()
    atom = 0d0
    direct = 0d0
    do s=1,2*Ns+1
       call build_sector(s,Hsector)
       n = getDim(s)
       MpiIend = n
       allocate(mat(n,n),v(n),w(n),wc(n))
       isector = s
       call ed_buildH_superc_main(isector,mat)
       associate(map=>Hsector%H(1)%map)
         atom(map,map) = mat
         do j=1,n
            v = 0d0
            v(j) = 1d0
            call directMatVec_superc_main(n,v,w)
            direct(map,map(j)) = w
            ! Conjugate only the normal term, leaving complex pairing intact.
            impHloc = conjg(impHloc)
            call directMatVec_superc_main(n,v,wc)
            impHloc = conjg(impHloc)
            if(maxval(abs(wc-mat(:,j)))>tol)error stop "residual after hopping conjugation"
         enddo
       end associate
       call sp_delete_matrix(spH0)
       call delete_sector(Hsector)
       deallocate(mat,v,w,wc)
    enddo
    deallocate(getSz,getDim)
  end subroutine atomic_reference

  subroutine check_block(map)
    integer,intent(in)     :: map(:)
    integer                :: i,j,up,dw,idx(size(map)),env(size(map)),phase(size(map))
    complex(8),allocatable :: mat(:,:)
    complex(8)             :: expected
    !
    ! Move spectator up modes past impurity down modes.
    do i=1,size(map)
       up = ibits(map(i),Norb,nl-Norb)
       dw = ibits(map(i),nl,Norb)
       idx(i) = ibits(map(i),0,Norb)+shiftl(dw,Norb)
       env(i) = up+shiftl(ibits(map(i),nl+Norb,nl-Norb),nl-Norb)
       phase(i) = (-1)**(popcnt(up)*popcnt(dw))
    enddo
    allocate(mat(size(map),size(map)))
    call sp_dump_matrix(Hleft(k),mat)
    err = max(err,maxval(abs(mat-transpose(conjg(mat)))))
    do j=1,size(map)
       do i=1,size(map)
          expected = 0d0
          if(env(i)==env(j))expected = phase(i)*phase(j)*atom(idx(i),idx(j))
          err = max(err,abs(mat(i,j)-expected))
       enddo
    enddo
    if(any(Hright(k)%row%size/=0))error stop "nonempty Hright"
  end subroutine check_block
end program impurity_superc
