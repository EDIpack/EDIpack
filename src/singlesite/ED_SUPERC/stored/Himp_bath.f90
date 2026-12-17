  do i=MpiIstart,MpiIend
     m  = Map(i)
     ib = bdecomp(m,2*Ns)
     !
     !diagonal, spin conserving:
     do iorb=1,Norb
        do kp=1,Nbath
           ms = BathStride(iorb,kp)
           if(ms==0)cycle
           !
           ! IMP UP <--> BATH UP
           if( (diag_hybr(1,iorb,kp)/=0d0) .AND. (ib(iorb)==1) .AND. (ib(ms)==0) )then
              call c(iorb,m,k1,sg1)
              call cdg(ms,k1,k2,sg2)
              j = binary_search(Map,k2)
              htmp = conjg(diag_hybr(1,iorb,kp))*sg1*sg2
              call sp_insert_element(spH0,htmp,i,j)
           endif
           if( (diag_hybr(1,iorb,kp)/=0d0) .AND. (ib(iorb)==0) .AND. (ib(ms)==1) )then
              call c(ms,m,k1,sg1)
              call cdg(iorb,k1,k2,sg2)
              j = binary_search(Map,k2)
              htmp = conjg(diag_hybr(1,iorb,kp))*sg1*sg2
              call sp_insert_element(spH0,htmp,i,j)
           endif
           !
           !IMP DW <--> BATH DW
           if( (diag_hybr(Nspin,iorb,kp)/=0d0) .AND. (ib(iorb+Ns)==1) .AND. (ib(ms+Ns)==0) )then
              call c(iorb+Ns,m,k1,sg1)
              call cdg(ms+Ns,k1,k2,sg2)
              j = binary_search(Map,k2)
              htmp=conjg(diag_hybr(Nspin,iorb,kp))*sg1*sg2
              call sp_insert_element(spH0,htmp,i,j)
           endif
           if( (diag_hybr(Nspin,iorb,kp)/=0d0) .AND. (ib(iorb+Ns)==0) .AND. (ib(ms+Ns)==1) )then
              call c(ms+Ns,m,k1,sg1)
              call cdg(iorb+Ns,k1,k2,sg2)
              j = binary_search(Map,k2)
              htmp=conjg(diag_hybr(Nspin,iorb,kp))*sg1*sg2
              call sp_insert_element(spH0,htmp,i,j)
           endif
        enddo
     enddo
     !
  enddo
