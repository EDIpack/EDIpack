  !We build the electronic part of the electron-phonon interaction:
  do i=1,Nloc
     i_el = mod(i-1,DimUp*MpiQdw) + 1
     iph = (i-1)/(DimUp*MpiQdw) + 1
     !
     iup = iup_index(i_el+mpiIshift,DimUp)
     idw = idw_index(i_el+mpiIshift,DimUp)
     !
     mup = Hsector%H(1)%map(iup)
     mdw = Hsector%H(2)%map(idw)
     !
     nup = bdecomp(mup,Ns)
     ndw = bdecomp(mdw,Ns)
     !
     ! Diagonal terms: Sum_iorb g_iorb,iorb n_iorb*(bdg + b)
     htmp=one*A_ph
     do iorb=1,Norb
        htmp = htmp + g_ph(iorb,iorb)*(nup(iorb)+ndw(iorb))
     enddo
     !
     if( iph<DimPh )then !bdg
        j     = i_el + (iph  )*DimUp*MpiQdw
        Hv(j) = Hv(j) + htmp*sqrt(dble(iph))*vin(i)
     endif
     if(iph>1) then  !b
        j     = i_el + (iph-2)*DimUp*MpiQdw
        Hv(j) = Hv(j) + htmp*sqrt(dble(iph-1))*vin(i)
     endif
     !
     ! Traverse owned output rows and read the adjoint hop from
     ! the gathered input. Its oscillator stride is global.
     if(.not.mixed_ph)cycle
     do iorb=1,Norb
        do jorb=1,Norb
           if(g_ph(iorb,jorb)==zero)cycle
           do ispin=1,2
              if(ispin==1)then
                 if(nup(jorb)==0.or.nup(iorb)==1)cycle
                 call c(jorb,mup,k1,sg1)
                 call cdg(iorb,k1,k2,sg2)
                 jup = binary_search(Hsector%H(1)%map,k2)
                 jdw = idw
              else
                 if(ndw(jorb)==0.or.ndw(iorb)==1)cycle
                 call c(jorb,mdw,k1,sg1)
                 call cdg(iorb,k1,k2,sg2)
                 jup = iup
                 jdw = binary_search(Hsector%H(2)%map,k2)
              endif
              j_el = jup+(jdw-1)*DimUp
              htmp = one*g_ph(jorb,iorb)*sg1*sg2
              if(iph<DimPh)Hv(i) = Hv(i)+sqrt(dble(iph))*htmp*vt(j_el+iph*DimUp*DimDw)
              if(iph>1)Hv(i) = Hv(i)+sqrt(dble(iph-1))*htmp*vt(j_el+(iph-2)*DimUp*DimDw)
           enddo
        enddo
     enddo
  enddo
