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
             dmft_bath%v(:,j,t) = [v,-v]
             dmft_bath%u(:,j,t) = [v/3,v/7]
          case("replica")
             if(j==1)dmft_bath%item(t)%v = v
          case("general")
             dmft_bath%item(t)%vg(j) = v
             dmft_bath%item(t)%vg(j+Norb) = -v
          end select
       enddo
    enddo
  end subroutine set_links

  subroutine prepare_bath()
    integer :: m
    if(replicated)then
       call allocate_Hreplica(1)
       Hb%basis(1)%O = 0d0
       Hb%basis(1)%O(1,1,1,1) = 1d0
       Hb%basis(1)%O(1,1,2,2) = 2d0
       Hb%basis(1)%O(1,2,:,:) = gap
       Hb%basis(1)%O(2,1,:,:) = conjg(gap)
       allocate(dmft_bath%item(Nbath))
       do p=1,Nbath
          getBathStride(:,p) = 2*p+[1,2]
          dmft_bath%item(p)%lambda = [dble(p)]
          dmft_bath%item(p)%v = 0d0
          dmft_bath%item(p)%vg = [0d0,0d0,0d0,0d0]
       enddo
    else
       m = merge(1,Norb,bath_type=="hybrid")
       allocate(dmft_bath%e(2,m,Nbath),dmft_bath%u(2,Norb,Nbath),dmft_bath%v(2,Norb,Nbath))
       dmft_bath%v = 0d0
       do p=1,Nbath
          do a=1,Norb
             getBathStride(a,p) = Norb+mod(a-1,m)*Nbath+p
          enddo
          do a=1,m
             dmft_bath%e(1,a,p) = 0.25d0*(10*a+p)
             dmft_bath%e(2,a,p) = -0.125d0*(a+p)
          enddo
       enddo
    endif
  end subroutine prepare_bath
