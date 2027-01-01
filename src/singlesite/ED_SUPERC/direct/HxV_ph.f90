!HAMILTONIAN OF PHONONS: W0*(number of phonons)
  htmp = w0_ph*(iph - 1)
  Hv(i-MpiIshift) = Hv(i-MpiIshift) + htmp*vin(i)


  if(A_ph/=0.d0)then
    if(iph < DimPh) then !b acting on |iph+1>
        htmp = A_ph*sqrt(dble(iph))
        j = i_el + (iph)*DimEl
        hv(i-MpiIshift) = hv(i-MpiIshift) + htmp*vin(j)

    endif
    if(iph > 1) then !bdg acting on |iph-1>
        htmp = A_ph*sqrt(dble(iph-1))
        j = i_el + (iph-2)*DimEl
        hv(i-MpiIshift) = hv(i-MpiIshift) + htmp*vin(j)
    endif
  end if