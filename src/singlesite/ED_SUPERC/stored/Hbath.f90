  do i=MpiIstart,MpiIend
     m  = Map(i)
     ib = bdecomp(m,2*Ns)
     !
     !diagonal bath hamiltonian: +energy of the bath=\sum_a=1,Norb\sum_{l=1,Nbath}\e^a_l n^a_l
     select case(bath_type)
     case default 
        htmp=zero
        do iorb=1,size(bath_diag,2)
           do kp=1,Nbath
              ialfa=BathStride(iorb,kp)
              if(ialfa==0)cycle
              htmp =htmp + bath_diag(1,iorb,kp)*ib(ialfa)        !UP
              htmp =htmp + bath_diag(Nspin,iorb,kp)*ib(ialfa+Ns) !DW  ( + sign because dmft_bath has +, and cc+ = 1-c+c. So we have (- coming from Nambu)(+ coming from bath)(- coming from cc+))
           enddo
        enddo
        !
        call sp_insert_element(spH0,htmp,i,i)
        !
     case ("replica","general")
        htmp=zero
        do kp=1,Nbath
           if(BathStride(1,kp)==0)cycle
           do iorb=1,Norb
              ialfa = BathStride(iorb,kp)
              htmp = htmp + bath_diag(1          ,iorb,kp)*ib(ialfa)     !UP
              htmp = htmp - bath_diag(Nnambu*Nspin,iorb,kp)*ib(ialfa+Ns) !DW  ( - sign because dmft_bath has -, and cc+ = 1-c+c. So we have (- coming from Nambu)(- coming from bath)(- coming from cc+))
           enddo
        enddo
        !
        call sp_insert_element(spH0,htmp,i,i)
        !
        !off-diagonal elements
        do kp=1,Nbath
           if(BathStride(1,kp)==0)cycle
           do iorb=1,Norb
              do jorb=1,Norb
                 !UP
                 ialfa = BathStride(iorb,kp)
                 ibeta = BathStride(jorb,kp)
                 Jcondition = &
                      (hbath_tmp(1,1,iorb,jorb,kp)/=zero)   .AND. &
                      (ib(ibeta)==1) .AND. (ib(ialfa)==0)
                 if (Jcondition)then
                    call c(ibeta,m,k1,sg1)
                    call cdg(ialfa,k1,k2,sg2)
                    j = binary_search(Map,k2)
                    htmp = conjg(hbath_tmp(1,1,iorb,jorb,kp))*sg1*sg2
                    !
                    call sp_insert_element(spH0,htmp,i,j)
                    !
                 endif
                 !DW
                 ialfa = BathStride(iorb,kp) + Ns
                 ibeta = BathStride(jorb,kp) + Ns
                 Jcondition = &
                      (hbath_tmp(Nnambu*Nspin,Nnambu*Nspin,iorb,jorb,kp)/=zero) .AND. &
                      (ib(ibeta)==0).AND. (ib(ialfa)==1)
                 if (Jcondition)then
                    call cdg(ibeta,m,k1,sg1)
                    call c(ialfa,k1,k2,sg2)
                    j = binary_search(Map,k2)
                    htmp = conjg(hbath_tmp(Nnambu*Nspin,Nnambu*Nspin,iorb,jorb,kp))*sg1*sg2
                    call sp_insert_element(spH0,htmp,i,j)
                    !
                 endif
              enddo
           enddo
        enddo
        !
     end select


     !anomalous pair-creation/destruction
     select case(bath_type)
     case default 
        do iorb=1,size(bath_diag,2)
           do kp=1,Nbath
              ms=BathStride(iorb,kp)
              if(ms==0)cycle
              !\Delta_l c_{\dw,ms} c_{\up,ms}
              if( (dmft_bath%d(1,iorb,kp)/=0d0) .AND. (ib(ms)==1) .AND. (ib(ms+Ns)==1) )then
                 call c(ms,m,k1,sg1)
                 call c(ms+Ns,k1,k2,sg2)
                 j=binary_search(Map,k2)
                 htmp=one*dmft_bath%d(1,iorb,kp)*sg1*sg2
                 !
                 call sp_insert_element(spH0,htmp,i,j)
                 !
              endif
              !\Delta_l cdg_{\up,ms} cdg_{\dw,ms}
              if( (dmft_bath%d(1,iorb,kp)/=0d0) .AND. (ib(ms)==0) .AND. (ib(ms+Ns)==0) )then
                 call cdg(ms+Ns,m,k1,sg1)
                 call cdg(ms,k1,k2,sg2)
                 j=binary_search(Map,k2)
                 htmp=one*dmft_bath%d(1,iorb,kp)*sg1*sg2 !
                 !
                 call sp_insert_element(spH0,htmp,i,j)
                 !
              endif
           enddo
        enddo

     case ("replica","general")

        do kp=1,Nbath
           if(BathStride(1,kp)==0)cycle
           !
           do iorb=1,Norb
              do jorb=1,Norb
                 !
                 !UP-DW \Delta_l cdg_{\up,a} cdg_{\dw,b}
                 ialfa = BathStride(iorb,kp)
                 ibeta = BathStride(jorb,kp) + Ns
                 Jcondition = &
                      (hbath_tmp(1,Nnambu,iorb,jorb,kp)/=zero) .AND. &
                      (ib(ibeta)==0) .AND. (ib(ialfa)==0)
                 if(Jcondition)then
                    call cdg(ibeta,m,k1,sg1)
                    call cdg(ialfa,k1,k2,sg2)
                    j=binary_search(Map,k2)
                    htmp=conjg(hbath_tmp(1,Nnambu,iorb,jorb,kp))*sg1*sg2
                    !
                    call sp_insert_element(spH0,htmp,i,j)
                 endif
                 !DW-UP \Delta_l c_{\dw,a} c_{\up,b}
                 ialfa = BathStride(iorb,kp) + Ns
                 ibeta = BathStride(jorb,kp)
                 Jcondition = &
                      (hbath_tmp(Nnambu,1,iorb,jorb,kp)/=zero) .AND. &
                      (ib(ibeta)==1) .AND. (ib(ialfa)==1)
                 if(Jcondition)then
                    call c(ibeta,m,k1,sg1)
                    call c(ialfa,k1,k2,sg2)
                    j=binary_search(Map,k2)
                    htmp=conjg(hbath_tmp(Nnambu,1,iorb,jorb,kp))*sg1*sg2
                    !
                    call sp_insert_element(spH0,htmp,i,j)
                 endif
                 !
              enddo
           enddo
           !
        enddo
        !
     end select
     !
  enddo
