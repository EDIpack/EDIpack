program operators_superc
  USE ED_INPUT_VARS,  only: ed_mode,Nph,Norb,Nbath
  USE ED_VARS_GLOBAL, only: Ns,getSz,getDim
  USE ED_SETUP,       only: get_superc_sector_dimension
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_init_matrix,sp_insert_element,sp_hconjg_matrix
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: bath_type
  USE ED_BLOCKS
  USE ED_OPERATORS
  implicit none
  character(len=8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(len=8),parameter :: cuts(1)=[character(8)::"balanced"]
  type(block),allocatable    :: blocks(:)
  integer                    :: ib,ic,isector,nl,nr,checks,pairs
  !
  ed_mode = "superc"
  Nph = 0
  checks = 0
  pairs = 0
  do Norb=1,2
     do ib=1,size(baths)
        do Nbath=0,3
           Ns = Norb+Norb*Nbath
           if(baths(ib)=="hybrid")Ns = Norb+Nbath
           allocate(getSz(2*Ns+1),getDim(2*Ns+1))
           do isector=1,2*Ns+1
              getSz(isector) = isector-Ns-1
              getDim(isector) = get_superc_sector_dimension(getSz(isector))
              do ic=1,size(cuts)
                 bath_type  = baths(ib)
                 call get_cut(nl,nr)
                 call build_blocks(isector,nl,nr,blocks)
                 call check_sector()
                 checks = checks+1
              enddo
           enddo
           deallocate(getSz,getDim)
        enddo
     enddo
  enddo
  call delete_operators()
  call delete_operators()
  if(allocated(A).or.allocated(B).or.allocated(Target))error stop "pair cleanup"
  if(allocated(Hleft).or.allocated(Hright).or.Nso/=0.or.Nterms/=0)error stop "local cleanup"
  call delete_blocks(blocks)
  print *, "sector/cut checks, direct pairs:",checks,pairs
contains
  subroutine check_sector()
    integer    :: q,k,io,it,step,n,pass
    complex(8) :: val
    !
    n = size(blocks)
    call init_operators(blocks,Norb,ed_mode)
    if(Nso/=2*Norb.or.Nterms/=4*Norb)error stop "spin channels"
    if(any(shape(Target)/=[Nterms,n]))error stop "target shape"
    if(any(A%status).or.any(B%status))error stop "premature allocation"
    if(nr==0.and.any(Target/=0))error stop "empty bath"
    do q=1,n
       associate(bl=>blocks(q))
         call sp_init_matrix(Hleft(q),bl%DimLeft)
         call sp_init_matrix(Hright(q),bl%DimRight)
         call check_shape(Hleft(q),bl%DimLeft,bl%DimLeft)
         call check_shape(Hright(q),bl%DimRight,bl%DimRight)
         if(any((-1)**popcnt(bl%Left(1)%map)/=(-1)**modulo(bl%Qleft(1),2)))error stop "left parity"
         if(any((-1)**popcnt(bl%Right(1)%map)/=(-1)**modulo(bl%Qright(1),2)))error stop "right parity"
       end associate
       ! SUPERC blocks are ordered by consecutive Sz, independently of io.
       do it=1,Nterms
          step = merge(1,-1,mod(it-1,Nso)<Norb)
          if(it>Nso)step = -step
          k = q+step
          if(k<1.or.k>n)k = 0
          if(Target(it,q)/=k)error stop "target"
          if(k==0.or.it>Nso)cycle
          if(Target(it+Nso,k)/=q)error stop "reverse target"
          ! Leave some symmetry-allowed channels inactive.
          if(mod(q+it,3)==0)cycle
          call sp_init_matrix(A(it,q),blocks(k)%DimLeft,blocks(q)%DimLeft)
          call sp_init_matrix(B(it,q),blocks(k)%DimRight,blocks(q)%DimRight)
          call check_shape(A(it,q),blocks(k)%DimLeft,blocks(q)%DimLeft)
          call check_shape(B(it,q),blocks(k)%DimRight,blocks(q)%DimRight)
          val = cmplx(q,it,8)
          call sp_insert_element(A(it,q),val,blocks(k)%DimLeft,1)
          call sp_insert_element(B(it,q),-val,blocks(k)%DimRight,1)
          ! Rebuild each adjoint to exercise replacement of existing rows.
          do pass=1,2
             call sp_hconjg_matrix(A(it,q),A(it+Nso,k))
             call sp_hconjg_matrix(B(it,q),B(it+Nso,k))
          enddo
          pairs = pairs+1
       enddo
    enddo
    do q=1,n
       do io=1,Nso
          k = Target(io,q)
          if(k==0)cycle
          it = io+Nso
          if(mod(q+io,3)==0)then
             if(A(it,k)%status.or.B(it,k)%status)error stop "inactive adjoint"
             cycle
          endif
          val = cmplx(q,io,8)
          call check_shape(A(it,k),blocks(q)%DimLeft,blocks(k)%DimLeft)
          call check_shape(B(it,k),blocks(q)%DimRight,blocks(k)%DimRight)
          if(A(it,k)%row(1)%cols(1)/=blocks(k)%DimLeft)error stop "A column"
          if(B(it,k)%row(1)%cols(1)/=blocks(k)%DimRight)error stop "B column"
          if(A(it,k)%row(1)%cvals(1)/=conjg(val))error stop "A adjoint"
          if(B(it,k)%row(1)%cvals(1)/=-conjg(val))error stop "B adjoint"
       enddo
    enddo
  end subroutine check_sector
  !
  subroutine check_shape(H,nrow,ncol)
    type(sparse_matrix_csr),intent(in) :: H
    integer,intent(in)                 :: nrow,ncol
    if(.not.H%status)error stop "missing matrix"
    if(H%Nrow/=nrow.or.H%Ncol/=ncol)error stop "matrix shape"
  end subroutine check_shape
end program operators_superc
