program bath_superc
  USE ED_INPUT_VARS, only: ed_mode,bath_type,Norb,Nspin,Nbath,Nph,xmu,hfmode,pair_field
  USE ED_VARS_GLOBAL, only: dmft_bath,Nnambu,Ns,getDim,getSz,getBathStride,&
       impHloc,impHloc_anomalous,mfHloc,Uloc_internal,Ust_internal,Jh_internal,Jx_internal,Jp_internal
  USE ED_BATH_REPLICA, only: Hb,allocate_Hreplica,deallocate_Hreplica
  USE ED_SETUP, only: get_superc_sector_dimension
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr,sp_dump_matrix
  USE ED_AUX_FUNX, only: get_cut
  USE ED_INPUT_VARS, only: ed_mpi_cut
  USE ED_BLOCKS
  USE ED_OPERATORS
  USE ED_OPERATORS_SUPERC
  implicit none
  character(8),parameter  :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter  :: cuts(*)=[character(8)::"imp_bath","balanced"]
  type(block),allocatable :: blocks(:)
  integer                 :: ib,ic,nl,nr,s,k,checks
  real(8)                 :: err
  complex(8),parameter    :: hop=(0.3d0,0.4d0),gap=(-0.2d0,0.17d0)
  !
  ed_mode = "superc"
  Norb = 2
  Nspin = 1
  Nnambu = 2
  Nph = 0
  hfmode = .false.
  xmu = 0d0
  pair_field = 0d0
  allocate(impHloc(1,1,2,2),impHloc_anomalous(1,1,2,2),mfHloc(2,2,2,2))
  allocate(Uloc_internal(2),Ust_internal(2,2),Jh_internal(2,2),Jx_internal(2,2),Jp_internal(2,2))
  impHloc = 0d0
  impHloc(1,1,1,1) = 0.125d0
  impHloc_anomalous = 0d0
  mfHloc = 0d0
  Uloc_internal = [0.5d0,0d0]
  Ust_internal = 0d0
  Jh_internal = 0d0
  Jx_internal = 0d0
  Jp_internal = 0d0
  !
  do ib=1,size(baths)
     bath_type = baths(ib)
     do ic=1,size(cuts)
        checks = 0
        err = 0d0
        do Nbath=0,merge(4,3,bath_type=="hybrid")
           call prepare()
           ed_mpi_cut = cuts(ic)
           call get_cut(nl,nr)
           allocate(getSz(2*Ns+1),getDim(2*Ns+1))
           do s=1,2*Ns+1
              getSz(s) = s-Ns-1
              getDim(s) = get_superc_sector_dimension(getSz(s))
              call build_blocks(s,nl,nr,blocks)
              call init_operators(blocks,Norb,ed_mode)
              call build_local_operators_superc(blocks,nl,nr)
              do k=1,size(blocks)
                 call check_side(Hleft(k),blocks(k)%Left(1)%map,nl,0)
                 call check_side(Hright(k),blocks(k)%Right(1)%map,nr,nl)
                 checks = checks+1
              enddo
              call delete_operators()
              call delete_blocks(blocks)
           enddo
           deallocate(getSz,getDim,getBathStride)
           if(allocated(dmft_bath%e))deallocate(dmft_bath%e,dmft_bath%d,dmft_bath%v)
           if(allocated(dmft_bath%item))then
              deallocate(dmft_bath%item)
              call deallocate_Hreplica()
           endif
        enddo
        print *,bath_type,cuts(ic),checks,err
        if(.not.(err<=1d-12))error stop "local Hamiltonian mismatch"
     enddo
  enddo
contains
  subroutine prepare()
    integer :: p,a,n
    n = merge(1,Norb,bath_type=="hybrid")
    Ns = Norb+n*Nbath
    allocate(getBathStride(Norb,Nbath))
    if(Nbath==0)return
    select case(bath_type)
    case("normal","hybrid")
       allocate(dmft_bath%v(1,Norb,Nbath),source=0d0)
       allocate(dmft_bath%e(1,n,Nbath),dmft_bath%d(1,n,Nbath))
       do p=1,Nbath
          do a=1,Norb
             getBathStride(a,p) = Norb+mod(a-1,n)*Nbath+p
          enddo
          do a=1,n
             dmft_bath%e(1,a,p) = 0.25d0*(10*a+p)
             dmft_bath%d(1,a,p) = -0.125d0*(a+p)
          enddo
       enddo
    case("replica","general")
       call allocate_Hreplica(1)
       Hb%basis(1)%O(1,1,1,1) = 1d0
       Hb%basis(1)%O(1,1,2,2) = 2d0
       Hb%basis(1)%O(1,1,1,2) = hop
       Hb%basis(1)%O(1,1,2,1) = conjg(hop)
       Hb%basis(1)%O(2,2,:,:) = -transpose(Hb%basis(1)%O(1,1,:,:))
       Hb%basis(1)%O(1,2,:,:) = gap
       Hb%basis(1)%O(2,1,:,:) = conjg(gap)
       allocate(dmft_bath%item(Nbath))
       do p=1,Nbath
          getBathStride(:,p) = 2*p+[1,2]
          dmft_bath%item(p)%v = 0d0
          dmft_bath%item(p)%vg = [0d0,0d0]
          dmft_bath%item(p)%lambda = [dble(p)]
       enddo
    end select
  end subroutine prepare

  subroutine check_side(h,map,n,offset)
    type(sparse_matrix_csr),intent(in) :: h
    integer,intent(in)                 :: map(:),n,offset
    integer                            :: j,l,g,a,p,u,d
    complex(8)                         :: mat(size(map),size(map)),ref(size(map),size(map))
    !
    ! Decode physical labels from positions independently of the stride maps.
    call sp_dump_matrix(h,mat)
    ref = 0d0
    do j=1,size(map)
       do l=1,n
          g = offset+l-Norb
          u = ibits(map(j),l-1,1)
          d = ibits(map(j),l+n-1,1)
          if(g<=0)then
             if(l==1)ref(j,j) = ref(j,j)+0.125d0*(u+d)+0.5d0*u*d
             cycle
          endif
          select case(bath_type)
          case("normal","hybrid")
             a = (g-1)/Nbath+1
             p = mod(g-1,Nbath)+1
             ref(j,j) = ref(j,j)+0.25d0*(10*a+p)*(u+d)
             call transition(map,ref,j,l,l+n,.true.,cmplx(-0.125d0*(a+p),0d0,8))
          case("replica","general")
             a = mod(g-1,2)+1
             p = (g+1)/2
             ref(j,j) = ref(j,j)+p*a*(u+d)
             if(a==1)then
                call transition(map,ref,j,l,l+1,.false.,p*hop)
                call transition(map,ref,j,l+n,l+n+1,.false.,p*hop)
             endif
             call transition(map,ref,j,l,l+n,.true.,p*gap)
             call transition(map,ref,j,l,l+n+3-2*a,.true.,p*gap)
          end select
       enddo
    enddo
    err = max(err,maxval(abs(mat-ref)),maxval(abs(mat-transpose(conjg(mat)))))
  end subroutine check_side

  subroutine transition(map,ref,j,a,b,pair,coeff)
    integer,intent(in)       :: map(:),j,a,b
    logical,intent(in)       :: pair
    complex(8),intent(in)    :: coeff
    complex(8),intent(inout) :: ref(:,:)
    integer                  :: i,m,sg
    !
    ! Apply creation at a and creation/annihilation at b to column j.
    ! Only occupied modes strictly between a and b affect the sign.
    m = map(j)
    if(btest(m,a-1).or.(btest(m,b-1).eqv.pair))return
    sg = (-1)**popcnt(ibits(m,a,b-a-1))
    i = findloc(map,ibset(ieor(m,ibset(0,b-1)),a-1),dim=1)
    if(i==0)error stop "missing final state"
    ref(i,j) = ref(i,j)+sg*coeff
    ref(j,i) = ref(j,i)+sg*conjg(coeff)
  end subroutine transition
end program bath_superc
