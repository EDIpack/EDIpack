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
  enddo
