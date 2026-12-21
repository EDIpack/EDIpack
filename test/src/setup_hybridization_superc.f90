program test_setup_hybridization_superc
  USE ED_INPUT_VARS, only: ed_mode,bath_type,Norb,Nspin,Nbath
  USE ED_VARS_GLOBAL, only: dmft_bath,Nnambu
  USE ED_HAMILTONIAN_SUPERC_COMMON, only: setup_hybridization_superc
  implicit none
  character(8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  complex(8),allocatable :: amplitudes(:,:,:)
  real(8),allocatable    :: expected(:,:)
  integer                :: ib,p,a,checks
  !
  ed_mode = "superc"
  Nspin = 1
  Nnambu = 2
  do ib=1,size(baths)
     bath_type = baths(ib)
     checks = 0
     do Norb=1,4
        do Nbath=0,5
           ! Distinguish orbitals and levels with signed and zero entries.
           allocate(expected(Norb,Nbath))
           do p=1,Nbath
              do a=1,Norb
                 expected(a,p) = (-1)**(a+p)*(10*p+a)/8d0
              enddo
              if(p==2)expected(1,p) = 0d0
              if(bath_type=="replica")expected(:,p) = expected(1,p)
           enddo
           !
           ! Leave unrelated bath parameters unallocated.
           if(Nbath>0)then
              select case(bath_type)
              case("normal","hybrid")
                 allocate(dmft_bath%v(1,Norb,Nbath))
                 dmft_bath%v(1,:,:) = expected
              case("replica","general")
                 allocate(dmft_bath%item(Nbath))
                 do p=1,Nbath
                    if(bath_type=="replica")then
                       dmft_bath%item(p)%v = expected(1,p)
                    else
                       dmft_bath%item(p)%vg = expected(:,p)
                    endif
                 enddo
              end select
           endif
           !
           ! Reuse the same output through changes of shape and bath type.
           call setup_hybridization_superc(amplitudes)
           if(.not.allocated(amplitudes))error stop "missing output"
           if(any(shape(amplitudes)/=[1,Norb,Nbath]))error stop "wrong amplitude shape"
           if(any(amplitudes(1,:,:)/=expected))error stop "incorrect hybridization"
           checks = checks+1
           deallocate(expected)
           if(allocated(dmft_bath%v))deallocate(dmft_bath%v)
           if(allocated(dmft_bath%item))deallocate(dmft_bath%item)
        enddo
     enddo
     print *,bath_type,checks," exact matches"
  enddo
end program test_setup_hybridization_superc
