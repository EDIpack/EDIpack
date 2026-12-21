program test_setup_bath_superc
  USE ED_INPUT_VARS, only: ed_mode,bath_type,Norb,Nspin,Nbath
  USE ED_VARS_GLOBAL, only: dmft_bath,Nnambu
  USE ED_BATH_REPLICA, only: Hb,allocate_Hreplica,deallocate_Hreplica
  USE ED_HAMILTONIAN_SUPERC_COMMON, only: setup_bath_superc
  implicit none
  character(8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8)           :: invalid
  complex(8),allocatable :: h(:,:,:,:,:),diag(:,:,:)
  complex(8)             :: ref(2,2,2,2)
  real(8)                :: x,y,err
  integer                :: ib,p,a,s,n
  !
  ! Pass upper or lower to exercise the two singlet error paths.
  call get_command_argument(1,invalid)
  ed_mode = "superc"
  Nnambu = 2
  Nspin = 1
  Norb = 2
  err = 0d0
  do ib=1,size(baths)
     bath_type = baths(ib)
     Nbath = 0
     call setup_bath_superc(h,diag)
     if(size(h)/=0.or.size(diag)/=0)error stop "empty bath"
     !
     Nbath = 3
     select case(bath_type)
     case("normal","hybrid")
        n = merge(1,Norb,bath_type=="hybrid")
        allocate(dmft_bath%e(1,n,Nbath))
        do p=1,Nbath
           do a=1,n
              dmft_bath%e(1,a,p) = 10*p-a
           enddo
        enddo
        call setup_bath_superc(h,diag)
        if(size(h)/=0.or.any(shape(diag)/=[1,n,Nbath]))error stop "energy shape"
        err = max(err,maxval(abs(diag-dmft_bath%e)))
        deallocate(dmft_bath%e)
     case("replica","general")
        call allocate_Hreplica(2)
        allocate(dmft_bath%item(Nbath))
        Hb%basis(1)%O(1,1,1,1) = 1d0
        Hb%basis(1)%O(1,1,2,2) = -2d0
        Hb%basis(1)%O(1,1,1,2) = (0.25d0,0.5d0)
        Hb%basis(1)%O(1,1,2,1) = (0.25d0,-0.5d0)
        Hb%basis(1)%O(2,2,:,:) = -transpose(Hb%basis(1)%O(1,1,:,:))
        Hb%basis(2)%O(1,2,1,2) = (1d0,0.5d0)
        Hb%basis(2)%O(1,2,2,1) = (1d0,0.5d0)
        Hb%basis(2)%O(2,1,:,:) = conjg(Hb%basis(2)%O(1,2,:,:))
        if(invalid=="upper")Hb%basis(2)%O(1,2,2,1) = 0d0
        if(invalid=="lower")Hb%basis(2)%O(2,1,2,1) = 0d0
        do p=1,Nbath
           dmft_bath%item(p)%lambda = [0.2d0*p,0.3d0-p]
        enddo
        call setup_bath_superc(h,diag)
        if(any(shape(h)/=[2,2,2,2,Nbath]))error stop "Nambu shape"
        if(any(shape(diag)/=[2,2,Nbath]))error stop "diagonal shape"
        do p=1,Nbath
           x = 0.2d0*p
           y = 0.3d0-p
           ref = 0d0
           ref(1,1,1,1) = x
           ref(1,1,2,2) = -2*x
           ref(1,1,1,2) = cmplx(x/4,x/2,8)
           ref(1,1,2,1) = conjg(ref(1,1,1,2))
           ref(2,2,:,:) = -conjg(ref(1,1,:,:))
           ref(1,2,1,2) = cmplx(y,y/2,8)
           ref(1,2,2,1) = ref(1,2,1,2)
           ref(2,1,:,:) = conjg(ref(1,2,:,:))
           err = max(err,maxval(abs(h(:,:,:,:,p)-ref)))
           do s=1,2
              do a=1,2
                 err = max(err,abs(diag(s,a,p)-ref(s,s,a,a)))
              enddo
           enddo
        enddo
        deallocate(dmft_bath%item)
        call deallocate_Hreplica()
     end select
     if(.not.(err<=1d-12))error stop "bath coefficients"
     print *,bath_type," maximum error",err
  enddo
end program test_setup_bath_superc
