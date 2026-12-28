!---------------------------------------------------------------------------------
! modules: aurora, fx100, fugaku, xeon6900p, amdgpu (MI300A), x86cpu
! contain optimized subroutines: push, density, moments, density_gyro, emf_gyro, moments_gyro
! 2020-07-11
! 2020-11-22: module fugaku is created
! 2025-07-11: module xeon6900p is created for subsystem A of new Plasma Simulator
! 2025-09-03: module amdgpu is created for subsystem B of new Plasma Simulator
! 2026-02-22: module amdgpu: density(_gyro) and moment(_gyro) are furhter optimized
! 2026-06-06: module amdgpu: density(_gyro), moment(_gyro), emf_gyro are furhter optimized
! 2026-10-07: module amdgpu: bug fixed in density(_gyro), moment(_gyro) on "map(tofrom:imrk_dead)"
! 2026-12-18: module amdgpu: optimized base on Hanzheng Li's suggestion
! 2026-12-27: module x86cpu: created by Jialei Wang
!             module x86cpu is created for x86 CPUs with AVX-512 (Subsystem A of Plasma Simulator)
!             push_particle, density_particle, order_particle, com_particle, mhd, e_field,
!             mhd_kti, e_field_kti and gradmg
!             module x86cpu: rank_x86 is added, density_particle and the communications are
!             further optimized
! 2027-12-27: module amdgpu: density(_gyro) and moments(_gyro) are corrected based on Jialei Wang's suggestion
!                            for the cells with more markers than marker_local_max
!             module x86cpu: available for MPI + OpenMP
!---------------------------------------------------------------------------------

!----------------------------------------------------------------------------
module aurora
contains
!--------------------------------------------------------------------
subroutine push(marker_num,amassp,ep &
               ,type,temp,valpha,deltav,clambda0,dclambda & !2012-06-17
               ,gc,dgc,v &
               ,cf_pphi,pphi_min,pphi_max &
               ,flp,ispecies,igyro)
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width !2012-06-17
! igyro=0: w/o FLR, igyro=1: w/ FLR
! modified for NEC SX-Aurora TSUBASA 2020-07-10
!   gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use field
      use grid
!      use equi_sol, only:raxis
      use particle, only:nu_krook !2024-04-23
      implicit none

      integer::marker_num,type
      integer::ispecies,igyro
      real(8)::amassp,ep
      real(8)::gc(ngc2,marker_num)
      real(8)::dgc(ngc1,marker_num)
      real(8)::v(marker_num)
      real(8)::cf_pphi(0:lcfpphi),pphi_min,pphi_max !2016-02-04
      real(8)::temp,valpha,deltav
      real(8)::dr1,dz1,dphi1,ep1,amsp1
      integer::n,ia,ia1,ja,ja1,ka,ka1,i
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8

!2015-06-04s
!      integer::ijk_a(3,marker_each)
!      real(8)::aaa(8,marker_each)
!2015-06-04e

      real(8)::flp(nflp,marker_num),detotal
      real(8)::b2,babse,babs0e,b21,bre,bze,bphie
      real(8)::b1,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi
      real(8)::rhopar,orbpr,orbpz,orbpphi,denom1
      real(8)::wvnmlr,wvnmlz,wvnmlphi
      real(8)::dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2 !2012-08-31
      real(8)::pvpar,w1nmlr,w1nmlz,w1nmlphi
      real(8)::psinrm,pactive,prof,dprofdpsi,energy0,pphi_n,rminor,bmax
      real(8)::dpphi_n,vpara,vpara0,dvpara,sigma
      real(8)::vlcpart,dvlcpart,vnrm,sd_factor
      real(8)::sqr_pi1
      real(8)::nudt,coef,vrat !2016-01-09
      real(8)::nu_krook_dt !2024-04-23

      integer::kr,kz,kphi
      real(8)::ma_mi_r
      integer::kfl_start,kfl

      real(8)::pt_factor,energy,clambda0,dclambda,clambda(marker_each) !2012-06-17
      real(8)::dwpsi(marker_each),dwenrc(marker_each) !2015-06-23
!      real(8)::psip(marker_each)
!      real(8)::dpsi_dr(marker_each),dpsi_dz(marker_each),dpsi_dphi(marker_each)
      real(8)::bphi1e(marker_each) !2016-01-09

      integer,parameter::nblkp=1024 !NEC
!2021-01-11s
      integer::ijk_a(nblkp,3)
      real(8)::aaa(nblkp,8)
      integer::nn,nsta,nend,ivect
!2021-01-11e


! time derivative of particle position and velocity

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/ep
      amsp1 = 1.0d0/amassp
      sqr_pi1=1.0d0/sqrt(pi)

      nu_krook_dt = nu_krook * dt !2024-04-23

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      if(igyro.eq.0)then
        kfl_start = 1
      else
        kfl_start = nflp_gyro + 1
      end if

!      call ftrace_region_begin('push0')

!$omp parallel
      if(igyro.eq.0)then !w/o FLR
!$omp workshare
        fld(1,:,:,:) = er(:,:,:)
        fld(2,:,:,:) = ez(:,:,:)
        fld(3,:,:,:) = ephi(:,:,:)
        fld(4,:,:,:) = epara(:,:,:)
        fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
        fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
        fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
      end if

!2025-02-05      
!$omp workshare
      fld(11,:,:,:)= gradbr(:,:,:)
      fld(12,:,:,:)= gradbz(:,:,:)
      fld(13,:,:,:)= gradbphi(:,:,:)
      fld(14,:,:,:)= curvbr(:,:,:)
      fld(15,:,:,:)= curvbz(:,:,:)
      fld(16,:,:,:)= curvbphi(:,:,:)
!$omp end workshare

      if(ispecies.eq.0)then
!$omp workshare
        fld(23,:,:,:)= dns_e0(:,:,:)
        fld(24,:,:,:)= dns_e0_r(:,:,:)
        fld(25,:,:,:)= dns_e0_z(:,:,:)
        fld(26,:,:,:)= dns_e0_phi(:,:,:)
        fld(27,:,:,:)= temp_e0(:,:,:)
        fld(28,:,:,:)= temp_e0_r(:,:,:)
        fld(29,:,:,:)= temp_e0_z(:,:,:)
        fld(30,:,:,:)= temp_e0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.1)then
!$omp workshare
        fld(23,:,:,:)= dns_i0(:,:,:)
        fld(24,:,:,:)= dns_i0_r(:,:,:)
        fld(25,:,:,:)= dns_i0_z(:,:,:)
        fld(26,:,:,:)= dns_i0_phi(:,:,:)
        fld(27,:,:,:)= temp_i0(:,:,:)
        fld(28,:,:,:)= temp_i0_r(:,:,:)
        fld(29,:,:,:)= temp_i0_z(:,:,:)
        fld(30,:,:,:)= temp_i0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.2)then
!$omp workshare
        fld(23,:,:,:)= dns_a0(:,:,:)
        fld(24,:,:,:)= dns_a0_r(:,:,:)
        fld(25,:,:,:)= dns_a0_z(:,:,:)
        fld(26,:,:,:)= dns_a0_phi(:,:,:)
        fld(27,:,:,:)= temp_a0(:,:,:)
        fld(28,:,:,:)= temp_a0_r(:,:,:)
        fld(29,:,:,:)= temp_a0_z(:,:,:)
        fld(30,:,:,:)= temp_a0_phi(:,:,:)
!$omp end workshare
      end if
!$omp end parallel

!      call ftrace_region_end('push0')

!$omp parallel private(nsta,nend,n,ivect,kfl,ijk_a,ia,ja,ka &
!$omp& ,aaa,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a &
!$omp& ,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi &
!$omp& ,wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar2,dppar1,pvpar &
!$omp& ,w1nmlr,w1nmlz,w1nmlphi,detotal,energy &
!$omp& ,rminor,bmax,energy0,sigma,vpara0,vpara,dvpara &
!$omp& ,pphi_n,dpphi_n,prof,dprofdpsi &
!$omp& ,vlcpart,dvlcpart,vnrm,sd_factor,pt_factor,nudt,vrat,coef)
!$omp do schedule(dynamic,1000)
      do nn = 1, marker_num, nblkp
        nsta = nn
        nend = min(nn+nblkp-1,marker_num)

!      call ftrace_region_begin('push1')

      do n = nsta, nend
        ivect = n - nsta + 1

        ijk_a(ivect,1)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(ivect,2)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(ivect,3)=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(ivect,1) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ijk_a(ivect,2) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ijk_a(ivect,3) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(ivect,1) = ar *az *aphi
        aaa(ivect,2) = ar1*az *aphi
        aaa(ivect,3) = ar *az1*aphi
        aaa(ivect,4) = ar1*az1*aphi
        aaa(ivect,5) = ar *az *aphi1
        aaa(ivect,6) = ar1*az *aphi1
        aaa(ivect,7) = ar *az1*aphi1
        aaa(ivect,8) = ar1*az1*aphi1
      end do


! fields at each particle position
! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em

!      call ftrace_region_end('push1')
!      call ftrace_region_begin('push2')

!NEC$ outerloop_unroll(4)
      do kfl = kfl_start, nflp

      do n = nsta, nend
        ivect = n - nsta + 1

        ia=ijk_a(ivect,1)
        ja=ijk_a(ivect,2)
        ka=ijk_a(ivect,3)

        flp(kfl,n) = fld(kfl, ia, ja,  ka  )*aaa(ivect,1) + fld(kfl, ia+1,ja,  ka  )*aaa(ivect,2) &
                   + fld(kfl, ia, ja+1,ka  )*aaa(ivect,3) + fld(kfl, ia+1,ja+1,ka  )*aaa(ivect,4) &
                   + fld(kfl, ia, ja,  ka+1)*aaa(ivect,5) + fld(kfl, ia+1,ja,  ka+1)*aaa(ivect,6) &
                   + fld(kfl, ia, ja+1,ka+1)*aaa(ivect,7) + fld(kfl, ia+1,ja+1,ka+1)*aaa(ivect,8)
        end do

      end do

!      call ftrace_region_end('push2')
!      call ftrace_region_begin('push3')

      do n = nsta, nend

! flp(5:7,n): delta_br(z,phi)
        bre = flp(5,n) + flp(8,n)
        bze = flp(6,n) + flp(9,n)
        bphie = flp(7,n) + flp(10,n)

        b2  = bre**2 + bze**2 + bphie**2
        babse= max(eps_b, sqrt(b2) )
        babs0e= max(eps_b, sqrt(flp(8,n)**2 + flp(9,n)**2 + flp(10,n)**2) )
        b1 = 1.0d0/babse
        b21= 1.0d0/b2
        br1a = bre*b1
        bz1a = bze*b1
        bphi1a = bphie*b1
        bphi1e(n) = bphi1a !2016-02-4

        b10 = 1.0d0/babs0e
        br10 = flp(8,n)*b10
        bz10 = flp(9,n)*b10
        bphi10 = flp(10,n)*b10

        dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
        dbpr  = br1a  - br10*dbpar
        dbpz  = bz1a  - bz10*dbpar
        dbpphi= bphi1a- bphi10*dbpar

! guiding center motion

        rhopar = gc(4,n)*ep1*b1

        denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*flp(14,n) + bz1a*flp(15,n) + bphi1a*flp(16,n)))

        orbpr = (br1a + rhopar*flp(14,n))*denom1
        orbpz = (bz1a + rhopar*flp(15,n))*denom1
        orbpphi = (bphi1a + rhopar*flp(16,n))*denom1

! e x b drift

        wvnmlr = (flp(3,n)*bze-flp(2,n)*bphie)*b21*denom1
        wvnmlz = (flp(1,n)*bphie-flp(3,n)*bre)*b21*denom1
        wvnmlphi = (flp(2,n)*bre-flp(1,n)*bze)*b21*denom1

! grad-b drift

        dgrdbr = gc(5,n)*(bphie*flp(12,n) - bze*flp(13,n))*ep1*b21*denom1
        dgrdbz = gc(5,n)*(bre*flp(13,n) - bphie*flp(11,n))*ep1*b21*denom1
        dgrdbphi = gc(5,n)*(bze*flp(11,n) - bre*flp(12,n))*ep1*b21*denom1

! mirror force

        dppar =-gc(5,n)*( flp(11,n)*orbpr &
                      + flp(12,n)*orbpz &
                      + flp(13,n)*orbpphi &
                      )*dt

!2012-08-31
        dppar2=-gc(5,n)*( flp(11,n)*dbpr*denom1 &
                      + flp(12,n)*dbpz*denom1 &
                      + flp(13,n)*orbpphi &
                      )*dt
!2012-08-31 end

! aceeleration due to electric field and curvature drift

!2012-07-07
        dppar1 = ep*((flp(1,n)*flp(14,n) + flp(2,n)*flp(15,n) + flp(3,n)*flp(16,n) &
                      )*rhopar &
                    + flp(4,n) &
                     )*dt*denom1
!2012-07-07 end

! total drift velocity

        pvpar = gc(4,n)*amsp1
        dgc(1,n) = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*gc(7,n)
        dgc(2,n) = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*gc(7,n)
        dgc(3,n) = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/gc(1,n)*gc(7,n)
        dgc(4,n) =(dppar + dppar1)*gc(7,n)

! temporal evolution of weight of high-energy ion particle

        w1nmlr = wvnmlr + pvpar*dbpr*denom1
        w1nmlz = wvnmlz + pvpar*dbpz*denom1
        w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

        dgc(8,n) =(ep*(w1nmlr*flp(18,n) + w1nmlz*flp(19,n) + w1nmlphi*flp(20,n))*dt &
                  + bphi1a*(w1nmlr*gc(4,n)*dt + gc(1,n)*(dppar1 + dppar2) ) & !2012-08-31
                  )*gc(7,n)

        detotal =(  ep*(flp(1,n)*dgrdbr + flp(2,n)*dgrdbz + flp(3,n)*dgrdbphi)*dt &
                + dppar1*pvpar )*gc(7,n) &
! the following term considers 'mu* v * grad(B0 - B)', 2025-04-04
                + gc(5,n)*(dgc(1,n)*(flp(31,n)-flp(11,n) ) &
                          +dgc(2,n)*(flp(32,n)-flp(12,n) ) &
                          +dgc(3,n)*(flp(33,n)-flp(13,n) )*gc(1,n) &
                          )
!2025-04-27s
        energy0 = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babs0e)
        clambda(n) = gc(5,n)*b0/energy0
        v(n) = sqrt(2.0d0*energy0*amsp1)

!        energy = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babse)
!        clambda(n) = gc(5,n)*b0/energy
!        v(n) = sqrt(2.0d0*energy*amsp1)
!2025-04-27e

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
! f0 = f_nrml*prof(psinrm)/(v**3 + flp(21,n)**3)*0.50*erfc((v(n)-valpha)/deltav)

!        rminor = sqrt( (gc(1,n)-raxis)**2 &
!                     + ((gc(2,n)-0.50d0*zleng) )**2 &
!                     )
!        bmax = b0*raxis/(raxis-rminor)
!        energy0 = 0.50d0*amsp1*gc(4,n)**2 + gc(5,n)*babs0e
!        sigma = 0.50d0*(1.0d0 + sign(1.0d0, energy0-gc(5,n)*bmax) ) &
!                      *sign(1.0d0,gc(4,n) )
!        vpara0 = sqrt(2.0d0*(energy0-gc(5,n)*bmin)*amsp1)
!        vpara = vpara0*sigma
!        dvpara = sigma/vpara0*gc(4,n)*dppar1*amsp1**2

!        pphi_n = gc(8,n) - amassp*raxis*vpara
!        dpphi_n= dgc(8,n) - amassp*raxis*dvpara

!        prof = exp(pphi_n/(ep*psimax*0.37d0) )
!        dprofdpsi = prof/(ep*psimax*0.37d0)

!        dwpsi(n) = dpphi_n*dprofdpsi*gc(10,n)
!        dwenrc(n)= detotal/(amassp*v(n) )*prof*gc(10,n)

!2016-08-05s
        dwpsi(n) = ( w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n) &
                    +(w1nmlr*flp(28,n) + w1nmlz*flp(29,n) + w1nmlphi*flp(30,n) ) &
                    *0.50d0*(amassp*v(n)**2/flp(27,n) - 3.0d0)*flp(23,n)/flp(27,n) &
                   )*dt*gc(7,n)*gc(10,n)

!        dwpsi(n) = (w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n))*dt & !2016-01-09
!                   *gc(7,n)*gc(10,n)
!2016-08-05e

        dwenrc(n)= detotal/(amassp*v(n) )*flp(23,n)*gc(10,n) !2016-01-09

      end do

!      call ftrace_region_end('push3')
!      call ftrace_region_begin('push4')

      if(type.eq.0)then

        do n = nsta, nend
!2016-08-05s
          vlcpart = exp(-0.50d0*amassp*v(n)**2/flp(27,n) )*flp(27,n)**(-1.5d0) !2013-07-17
          dvlcpart = -amassp*v(n)/flp(27,n)*vlcpart 
!          vlcpart = exp(-0.50d0*amassp*v(n)**2/temp)
!          dvlcpart = -amassp*v(n)/temp*vlcpart 
!2016-08-05e
          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

      else if(type.eq.1.or.type.eq.2)then

        do n = nsta, nend
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          vlcpart = 0.50d0*erfc(vnrm)*sd_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav &
                     )*sd_factor

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

!2012-06-17
      else if(type.eq.3)then

        do n = nsta, nend
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          pt_factor = exp(-(clambda(n)-clambda0)**2/dclambda**2)

          vlcpart = 0.50d0*erfc(vnrm)*sd_factor*pt_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                     )*sd_factor &
                  + 4.0d0*vlcpart*clambda(n)*(clambda(n)-clambda0) &
                         /(v(n)*dclambda**2)

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do
!2012-06-17 end

      end if

! slowing down
      if(type.eq.-5)then
        do n = nsta, nend
            dgc(6,n) = 0.0d0 !full-f
            nudt = flp(22,n)*dt*gc(7,n)
            vrat = flp(21,n)/v(n)
            coef =(1.0d0 + vrat**3)*nudt
            dgc(10,n) =-3.0d0*nudt*gc(10,n)
            dgc(5,n)= -2.0d0*gc(5,n)*coef
            dgc(4,n) = dgc(4,n)- gc(4,n)*coef
            dgc(8,n) = dgc(8,n) - gc(4,n)*coef*gc(1,n)*bphi1e(n)
        end do
      end if

!      call ftrace_region_end('push4')

      end do !nn
!$omp end parallel

end subroutine push
!--------------------------------------------------------------------
subroutine density(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! calculate pressure
! modified for NEC SX-Aurora TSUBASA 2020-07-10
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
!NEC      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
!NEC      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
!NEC      integer::ijk_a(3,marker_each)
!NEC      real(8)::aaa(8,marker_each)
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1
      integer::n_min,n_max !2013-05-22

!NEC start
!      integer,parameter::nblkd=255 !20NOV
      integer,parameter::nblkd=15
      real(8)::wkdns(nblkd,lr,lz,lphi,lpara),wkmom(nblkd,lr,lz,lphi,lpara)
      real(8)::wkpar(nblkd,lr,lz,lphi,lpara),wkprp(nblkd,lr,lz,lphi,lpara)
      integer::nvec0,nmod

!$omp parallel do
        do l = 1, lpara
          do i = 1, lrzphi
            do k = 1, nblkd
              wkdns(k,i,1,1,l)=0.0d0
              wkmom(k,i,1,1,l)=0.0d0
              wkpar(k,i,1,1,l)=0.0d0
              wkprp(k,i,1,1,l)=0.0d0
            end do
          end do
        end do
!NEC end

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp parallel do
        do i = 1, lrzphi
          dns(i,1,1) = 0.0d0
          mom(i,1,1) = 0.0d0
          ppara(i,1,1) = 0.0d0
          pperp(i,1,1) = 0.0d0
        end do

      nvec = marker_num/lpara
      nvec0 = marker_num/lpara
      nmod  = mod(marker_num,lpara)

!$omp parallel private(ar1,ar,az1,az,aphi1,aphi &
!$omp& ,nvec,n,m,k,ia,ja,ka,p0,p1,p2,mu1 &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)

      do m = 1, nvec, nblkd

       do k = 1, min(nblkd, nvec-m+1)
        n = m + k - 1 + nvec0*(l-1) + min(l-1,nmod)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        wkdns(k,ia,  ja,  ka,  l) = wkdns(k,ia,  ja,  ka,  l) + aaa1*p0
        wkdns(k,ia+1,ja,  ka,  l) = wkdns(k,ia+1,ja,  ka,  l) + aaa2*p0
        wkdns(k,ia,  ja+1,ka,  l) = wkdns(k,ia,  ja+1,ka,  l) + aaa3*p0
        wkdns(k,ia+1,ja+1,ka,  l) = wkdns(k,ia+1,ja+1,ka,  l) + aaa4*p0
        wkdns(k,ia,  ja,  ka+1,l) = wkdns(k,ia,  ja,  ka+1,l) + aaa5*p0
        wkdns(k,ia+1,ja,  ka+1,l) = wkdns(k,ia+1,ja,  ka+1,l) + aaa6*p0
        wkdns(k,ia,  ja+1,ka+1,l) = wkdns(k,ia,  ja+1,ka+1,l) + aaa7*p0
        wkdns(k,ia+1,ja+1,ka+1,l) = wkdns(k,ia+1,ja+1,ka+1,l) + aaa8*p0

        wkmom(k,ia,  ja,  ka,  l) = wkmom(k,ia,  ja,  ka,  l) + aaa1*p1
        wkmom(k,ia+1,ja,  ka,  l) = wkmom(k,ia+1,ja,  ka,  l) + aaa2*p1
        wkmom(k,ia,  ja+1,ka,  l) = wkmom(k,ia,  ja+1,ka,  l) + aaa3*p1
        wkmom(k,ia+1,ja+1,ka,  l) = wkmom(k,ia+1,ja+1,ka,  l) + aaa4*p1
        wkmom(k,ia,  ja,  ka+1,l) = wkmom(k,ia,  ja,  ka+1,l) + aaa5*p1
        wkmom(k,ia+1,ja,  ka+1,l) = wkmom(k,ia+1,ja,  ka+1,l) + aaa6*p1
        wkmom(k,ia,  ja+1,ka+1,l) = wkmom(k,ia,  ja+1,ka+1,l) + aaa7*p1
        wkmom(k,ia+1,ja+1,ka+1,l) = wkmom(k,ia+1,ja+1,ka+1,l) + aaa8*p1

        wkpar(k,ia,  ja,  ka,  l) = wkpar(k,ia,  ja,  ka,  l) + aaa1*p2
        wkpar(k,ia+1,ja,  ka,  l) = wkpar(k,ia+1,ja,  ka,  l) + aaa2*p2
        wkpar(k,ia,  ja+1,ka,  l) = wkpar(k,ia,  ja+1,ka,  l) + aaa3*p2
        wkpar(k,ia+1,ja+1,ka,  l) = wkpar(k,ia+1,ja+1,ka,  l) + aaa4*p2
        wkpar(k,ia,  ja,  ka+1,l) = wkpar(k,ia,  ja,  ka+1,l) + aaa5*p2
        wkpar(k,ia+1,ja,  ka+1,l) = wkpar(k,ia+1,ja,  ka+1,l) + aaa6*p2
        wkpar(k,ia,  ja+1,ka+1,l) = wkpar(k,ia,  ja+1,ka+1,l) + aaa7*p2
        wkpar(k,ia+1,ja+1,ka+1,l) = wkpar(k,ia+1,ja+1,ka+1,l) + aaa8*p2

        wkprp(k,ia,  ja,  ka,  l) = wkprp(k,ia,  ja,  ka,  l) + aaa1*mu1
        wkprp(k,ia+1,ja,  ka,  l) = wkprp(k,ia+1,ja,  ka,  l) + aaa2*mu1
        wkprp(k,ia,  ja+1,ka,  l) = wkprp(k,ia,  ja+1,ka,  l) + aaa3*mu1
        wkprp(k,ia+1,ja+1,ka,  l) = wkprp(k,ia+1,ja+1,ka,  l) + aaa4*mu1
        wkprp(k,ia,  ja,  ka+1,l) = wkprp(k,ia,  ja,  ka+1,l) + aaa5*mu1
        wkprp(k,ia+1,ja,  ka+1,l) = wkprp(k,ia+1,ja,  ka+1,l) + aaa6*mu1
        wkprp(k,ia,  ja+1,ka+1,l) = wkprp(k,ia,  ja+1,ka+1,l) + aaa7*mu1
        wkprp(k,ia+1,ja+1,ka+1,l) = wkprp(k,ia+1,ja+1,ka+1,l) + aaa8*mu1

       end do
      end do
      end do
!$omp end parallel

        do l = 1, lpara
!$omp parallel do
          do i = 1, lrzphi
            do k = 1, nblkd
              dns(i,1,1) = dns(i,1,1) + wkdns(k,i,1,1,l)
              mom(i,1,1) = mom(i,1,1) + wkmom(k,i,1,1,l)
              ppara(i,1,1) = ppara(i,1,1) + wkpar(k,i,1,1,l)
              pperp(i,1,1) = pperp(i,1,1) + wkprp(k,i,1,1,l)
            end do
          end do
        end do

! smoothing
      cwwa = 0.5d0
!      cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
      call periodic_particle_mlt4b(dns,mom,ppara,pperp)
      call partsm1wopf(dns,cwwa)
      call partsm1wopf(mom,cwwa)

      call partsm1wopf(ppara,cwwa)
      call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2 
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      end if


!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine density
!--------------------------------------------------------------------
subroutine moments(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! calculate pressure
! modified for NEC SX-Aurora TSUBASA 2020-07-10
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:marker_each_gyro
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)

!NEC      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
!      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
!      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!      integer::ijk_a(3,marker_each_gyro)
!NEC      real(8)::aaa(8,marker_each_gyro)

      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
!NEC start
!      integer,parameter::nblkd=255 !20NOV
      integer,parameter::nblkd=15
      real(8)::wkdns(nblkd,lr,lz,lphi,lpara),wkmom(nblkd,lr,lz,lphi,lpara)
      real(8)::wkpar(nblkd,lr,lz,lphi,lpara),wkprp(nblkd,lr,lz,lphi,lpara)
      real(8)::wkqar(nblkd,lr,lz,lphi,lpara),wkqrp(nblkd,lr,lz,lphi,lpara)
      integer::nvec0,nmod

!$omp parallel do
        do l = 1, lpara
          do i = 1, lrzphi
            do k = 1, nblkd
              wkdns(k,i,1,1,l)=0.0d0
              wkmom(k,i,1,1,l)=0.0d0
              wkpar(k,i,1,1,l)=0.0d0
              wkprp(k,i,1,1,l)=0.0d0
              wkqar(k,i,1,1,l)=0.0d0
              wkqrp(k,i,1,1,l)=0.0d0
            end do
          end do
        end do
!NEC end

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r


!$omp parallel do
        do i = 1, lrzphi
          dns(i,1,1) = 0.0d0
          mom(i,1,1) = 0.0d0
          ppara(i,1,1) = 0.0d0
          pperp(i,1,1) = 0.0d0
          qpara(i,1,1) = 0.0d0
          qperp(i,1,1) = 0.0d0
        end do


      nvec = marker_num/lpara
      nvec0 = marker_num/lpara
      nmod  = mod(marker_num,lpara)

!$omp parallel private(ar1,ar,az1,az,aphi1,aphi &
!$omp& ,nvec,n,m,k,ia,ja,ka,p0,p1,p2,mu1,p3,p1mu &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)

      do m = 1, nvec, nblkd

       do k = 1, min(nblkd, nvec-m+1)
        n = m + k - 1 + nvec0*(l-1) + min(l-1,nmod)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        wkdns(k,ia,  ja,  ka,  l) = wkdns(k,ia,  ja,  ka,  l) + aaa1*p0
        wkdns(k,ia+1,ja,  ka,  l) = wkdns(k,ia+1,ja,  ka,  l) + aaa2*p0
        wkdns(k,ia,  ja+1,ka,  l) = wkdns(k,ia,  ja+1,ka,  l) + aaa3*p0
        wkdns(k,ia+1,ja+1,ka,  l) = wkdns(k,ia+1,ja+1,ka,  l) + aaa4*p0
        wkdns(k,ia,  ja,  ka+1,l) = wkdns(k,ia,  ja,  ka+1,l) + aaa5*p0
        wkdns(k,ia+1,ja,  ka+1,l) = wkdns(k,ia+1,ja,  ka+1,l) + aaa6*p0
        wkdns(k,ia,  ja+1,ka+1,l) = wkdns(k,ia,  ja+1,ka+1,l) + aaa7*p0
        wkdns(k,ia+1,ja+1,ka+1,l) = wkdns(k,ia+1,ja+1,ka+1,l) + aaa8*p0

        wkmom(k,ia,  ja,  ka,  l) = wkmom(k,ia,  ja,  ka,  l) + aaa1*p1
        wkmom(k,ia+1,ja,  ka,  l) = wkmom(k,ia+1,ja,  ka,  l) + aaa2*p1
        wkmom(k,ia,  ja+1,ka,  l) = wkmom(k,ia,  ja+1,ka,  l) + aaa3*p1
        wkmom(k,ia+1,ja+1,ka,  l) = wkmom(k,ia+1,ja+1,ka,  l) + aaa4*p1
        wkmom(k,ia,  ja,  ka+1,l) = wkmom(k,ia,  ja,  ka+1,l) + aaa5*p1
        wkmom(k,ia+1,ja,  ka+1,l) = wkmom(k,ia+1,ja,  ka+1,l) + aaa6*p1
        wkmom(k,ia,  ja+1,ka+1,l) = wkmom(k,ia,  ja+1,ka+1,l) + aaa7*p1
        wkmom(k,ia+1,ja+1,ka+1,l) = wkmom(k,ia+1,ja+1,ka+1,l) + aaa8*p1

        wkpar(k,ia,  ja,  ka,  l) = wkpar(k,ia,  ja,  ka,  l) + aaa1*p2
        wkpar(k,ia+1,ja,  ka,  l) = wkpar(k,ia+1,ja,  ka,  l) + aaa2*p2
        wkpar(k,ia,  ja+1,ka,  l) = wkpar(k,ia,  ja+1,ka,  l) + aaa3*p2
        wkpar(k,ia+1,ja+1,ka,  l) = wkpar(k,ia+1,ja+1,ka,  l) + aaa4*p2
        wkpar(k,ia,  ja,  ka+1,l) = wkpar(k,ia,  ja,  ka+1,l) + aaa5*p2
        wkpar(k,ia+1,ja,  ka+1,l) = wkpar(k,ia+1,ja,  ka+1,l) + aaa6*p2
        wkpar(k,ia,  ja+1,ka+1,l) = wkpar(k,ia,  ja+1,ka+1,l) + aaa7*p2
        wkpar(k,ia+1,ja+1,ka+1,l) = wkpar(k,ia+1,ja+1,ka+1,l) + aaa8*p2

        wkprp(k,ia,  ja,  ka,  l) = wkprp(k,ia,  ja,  ka,  l) + aaa1*mu1
        wkprp(k,ia+1,ja,  ka,  l) = wkprp(k,ia+1,ja,  ka,  l) + aaa2*mu1
        wkprp(k,ia,  ja+1,ka,  l) = wkprp(k,ia,  ja+1,ka,  l) + aaa3*mu1
        wkprp(k,ia+1,ja+1,ka,  l) = wkprp(k,ia+1,ja+1,ka,  l) + aaa4*mu1
        wkprp(k,ia,  ja,  ka+1,l) = wkprp(k,ia,  ja,  ka+1,l) + aaa5*mu1
        wkprp(k,ia+1,ja,  ka+1,l) = wkprp(k,ia+1,ja,  ka+1,l) + aaa6*mu1
        wkprp(k,ia,  ja+1,ka+1,l) = wkprp(k,ia,  ja+1,ka+1,l) + aaa7*mu1
        wkprp(k,ia+1,ja+1,ka+1,l) = wkprp(k,ia+1,ja+1,ka+1,l) + aaa8*mu1

        wkqar(k,ia,  ja,  ka,  l) = wkqar(k,ia,  ja,  ka,  l) + aaa1*p3
        wkqar(k,ia+1,ja,  ka,  l) = wkqar(k,ia+1,ja,  ka,  l) + aaa2*p3
        wkqar(k,ia,  ja+1,ka,  l) = wkqar(k,ia,  ja+1,ka,  l) + aaa3*p3
        wkqar(k,ia+1,ja+1,ka,  l) = wkqar(k,ia+1,ja+1,ka,  l) + aaa4*p3
        wkqar(k,ia,  ja,  ka+1,l) = wkqar(k,ia,  ja,  ka+1,l) + aaa5*p3
        wkqar(k,ia+1,ja,  ka+1,l) = wkqar(k,ia+1,ja,  ka+1,l) + aaa6*p3
        wkqar(k,ia,  ja+1,ka+1,l) = wkqar(k,ia,  ja+1,ka+1,l) + aaa7*p3
        wkqar(k,ia+1,ja+1,ka+1,l) = wkqar(k,ia+1,ja+1,ka+1,l) + aaa8*p3

        wkqrp(k,ia,  ja,  ka,  l) = wkqrp(k,ia,  ja,  ka,  l) + aaa1*p1mu
        wkqrp(k,ia+1,ja,  ka,  l) = wkqrp(k,ia+1,ja,  ka,  l) + aaa2*p1mu
        wkqrp(k,ia,  ja+1,ka,  l) = wkqrp(k,ia,  ja+1,ka,  l) + aaa3*p1mu
        wkqrp(k,ia+1,ja+1,ka,  l) = wkqrp(k,ia+1,ja+1,ka,  l) + aaa4*p1mu
        wkqrp(k,ia,  ja,  ka+1,l) = wkqrp(k,ia,  ja,  ka+1,l) + aaa5*p1mu
        wkqrp(k,ia+1,ja,  ka+1,l) = wkqrp(k,ia+1,ja,  ka+1,l) + aaa6*p1mu
        wkqrp(k,ia,  ja+1,ka+1,l) = wkqrp(k,ia,  ja+1,ka+1,l) + aaa7*p1mu
        wkqrp(k,ia+1,ja+1,ka+1,l) = wkqrp(k,ia+1,ja+1,ka+1,l) + aaa8*p1mu

       end do
      end do
      end do
!$omp end parallel

        do l = 1, lpara
!$omp parallel do
          do i = 1, lrzphi
            do k = 1, nblkd
              dns(i,1,1) = dns(i,1,1) + wkdns(k,i,1,1,l)
              mom(i,1,1) = mom(i,1,1) + wkmom(k,i,1,1,l)
              ppara(i,1,1) = ppara(i,1,1) + wkpar(k,i,1,1,l)
              pperp(i,1,1) = pperp(i,1,1) + wkprp(k,i,1,1,l)
              qpara(i,1,1) = qpara(i,1,1) + wkqar(k,i,1,1,l)
              qperp(i,1,1) = qperp(i,1,1) + wkqrp(k,i,1,1,l)
            end do
          end do
        end do


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do

! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2 
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments
!--------------------------------------------------------------------
subroutine emf_gyro(marker_num,marker_num_gyro,gc,gyro_phys &
                   ,flp,flp_gyro)
! modified for GK simulation on NEC SX-Aurora TSUBASA 2022-01-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
! flp(nflp, marker_num); nflp=30, nflp_gyro=7
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0,er,ez,ephi,epara,br,bz,bphi,br0,bz0,bphi0,fld
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::flp(nflp,marker_num) !2015-07-08
      real(8)::flp_gyro(nflp_gyro,marker_num_gyro)
      integer::i,j,k,l,m,n,ia,ja,ka,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      integer::nc,in
      real(8)::rngr1,rngr1_ac

!NEC start
      integer::nn,nsta,nend
      integer,parameter::nblkp=1024
!2021-01-11s
      integer::ijk_a(marker_each_gyro,3)
      real(8)::aaa(marker_each_gyro,8)
      integer::nvec0,nmod
!2021-01-11e


      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r


!$omp parallel
!$omp workshare

! for subroutine extract_em

!      flp_gyro = 0.0d0

      fld(1,:,:,:) = er(:,:,:)
      fld(2,:,:,:) = ez(:,:,:)
      fld(3,:,:,:) = ephi(:,:,:)
      fld(4,:,:,:) = epara(:,:,:)
      fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
      fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
      fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
!$omp end parallel

!$omp parallel private(nsta,nend,n,in,nc &
!$omp&  ,ia,ja,ka &
!$omp&  ,ar1,ar,az1,az,aphi1,aphi &
!$omp&  ,rngr1_ac)
!$omp do schedule(dynamic,1000)
      do nn = 1, marker_num_gyro, nblkp
        nsta = nn
        nend = min(nn+nblkp-1,marker_num_gyro)

      do n = nsta, nend

        nc =(n-1)/ngyro + 1
        ijk_a(n,1)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(n,2)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(n,3)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(n,1) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(n,2) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(n,3) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(n,1) = ar *az *aphi
        aaa(n,2) = ar1*az *aphi
        aaa(n,3) = ar *az1*aphi
        aaa(n,4) = ar1*az1*aphi
        aaa(n,5) = ar *az *aphi1
        aaa(n,6) = ar1*az *aphi1
        aaa(n,7) = ar *az1*aphi1
        aaa(n,8) = ar1*az1*aphi1
      end do

!NEC$ outerloop_unroll(4)
      do in = 1, nflp_gyro

        do n = nsta, nend

          ia=ijk_a(n,1)
          ja=ijk_a(n,2)
          ka=ijk_a(n,3)

          flp_gyro(in,n) = fld(in, ia, ja,  ka  )*aaa(n,1) + fld(in, ia+1,ja,  ka  )*aaa(n,2) &
                         + fld(in, ia, ja+1,ka  )*aaa(n,3) + fld(in, ia+1,ja+1,ka  )*aaa(n,4) &
                         + fld(in, ia, ja,  ka+1)*aaa(n,5) + fld(in, ia+1,ja,  ka+1)*aaa(n,6) &
                         + fld(in, ia, ja+1,ka+1)*aaa(n,7) + fld(in, ia+1,ja+1,ka+1)*aaa(n,8)
        end do

      end do

!NEC$ outerloop_unroll(4)
       do in = 1, nflp_gyro

       do nc =(nsta-1)/ngyro+1, nend/ngyro
          rngr1_ac = rngr1*gc(7,nc)
          flp(in,nc) =(flp_gyro(in,ngyro*(nc-1)+1) &
                      +flp_gyro(in,ngyro*(nc-1)+2) &
                      +flp_gyro(in,ngyro*(nc-1)+3) &
                      +flp_gyro(in,ngyro*(nc-1)+4) &
                      )*rngr1_ac
       end do
       end do

      end do !nn
!$omp end parallel

end subroutine emf_gyro
!--------------------------------------------------------------------
subroutine density_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                       ,dns,mom,ppara,pperp &
                       ,dns0,mom0,ppara0,pperp0)
! 2022-01-11, for FLR case
! modified for NEC SX-Aurora TSUBASA 2020-07-10
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
      integer::nvec0,nmod
!NEC start
!      integer,parameter::nblkd=255 !20NOV
!      integer,parameter::nblkd=127 !21JAN
      integer,parameter::nblkd=15
      real(8)::wkdns(nblkd,lr,lz,lphi,lpara),wkmom(nblkd,lr,lz,lphi,lpara)
      real(8)::wkpar(nblkd,lr,lz,lphi,lpara),wkprp(nblkd,lr,lz,lphi,lpara)

        do l = 1, lpara
!$omp parallel do
          do i = 1, lrzphi
            do k = 1, nblkd
              wkdns(k,i,1,1,l)=0.0d0
              wkmom(k,i,1,1,l)=0.0d0
              wkpar(k,i,1,1,l)=0.0d0
              wkprp(k,i,1,1,l)=0.0d0
            end do
          end do
        end do
!NEC end

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp parallel do
        do i = 1, lrzphi
          dns(i,1,1) = 0.0d0
          mom(i,1,1) = 0.0d0
          ppara(i,1,1) = 0.0d0
          pperp(i,1,1) = 0.0d0
        end do


      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

!$omp parallel private(ar1,ar,az1,az,aphi1,aphi &
!$omp& ,nvec,m,k,n,nc,ia,ja,ka,p0,p1,p2,mu1 &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)

      do m = 1, nvec, nblkd

       do k = 1, min(nblkd, nvec-m+1)
        n = m + k - 1 + nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        ia=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,nc)        *dphi1) + kphi))

        ar1 = (gyro_phys(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gyro_phys(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,nc)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        wkdns(k,ia,  ja,  ka,  l) = wkdns(k,ia,  ja,  ka,  l) + aaa1*p0
        wkdns(k,ia+1,ja,  ka,  l) = wkdns(k,ia+1,ja,  ka,  l) + aaa2*p0
        wkdns(k,ia,  ja+1,ka,  l) = wkdns(k,ia,  ja+1,ka,  l) + aaa3*p0
        wkdns(k,ia+1,ja+1,ka,  l) = wkdns(k,ia+1,ja+1,ka,  l) + aaa4*p0
        wkdns(k,ia,  ja,  ka+1,l) = wkdns(k,ia,  ja,  ka+1,l) + aaa5*p0
        wkdns(k,ia+1,ja,  ka+1,l) = wkdns(k,ia+1,ja,  ka+1,l) + aaa6*p0
        wkdns(k,ia,  ja+1,ka+1,l) = wkdns(k,ia,  ja+1,ka+1,l) + aaa7*p0
        wkdns(k,ia+1,ja+1,ka+1,l) = wkdns(k,ia+1,ja+1,ka+1,l) + aaa8*p0

        wkmom(k,ia,  ja,  ka,  l) = wkmom(k,ia,  ja,  ka,  l) + aaa1*p1
        wkmom(k,ia+1,ja,  ka,  l) = wkmom(k,ia+1,ja,  ka,  l) + aaa2*p1
        wkmom(k,ia,  ja+1,ka,  l) = wkmom(k,ia,  ja+1,ka,  l) + aaa3*p1
        wkmom(k,ia+1,ja+1,ka,  l) = wkmom(k,ia+1,ja+1,ka,  l) + aaa4*p1
        wkmom(k,ia,  ja,  ka+1,l) = wkmom(k,ia,  ja,  ka+1,l) + aaa5*p1
        wkmom(k,ia+1,ja,  ka+1,l) = wkmom(k,ia+1,ja,  ka+1,l) + aaa6*p1
        wkmom(k,ia,  ja+1,ka+1,l) = wkmom(k,ia,  ja+1,ka+1,l) + aaa7*p1
        wkmom(k,ia+1,ja+1,ka+1,l) = wkmom(k,ia+1,ja+1,ka+1,l) + aaa8*p1

        wkpar(k,ia,  ja,  ka,  l) = wkpar(k,ia,  ja,  ka,  l) + aaa1*p2
        wkpar(k,ia+1,ja,  ka,  l) = wkpar(k,ia+1,ja,  ka,  l) + aaa2*p2
        wkpar(k,ia,  ja+1,ka,  l) = wkpar(k,ia,  ja+1,ka,  l) + aaa3*p2
        wkpar(k,ia+1,ja+1,ka,  l) = wkpar(k,ia+1,ja+1,ka,  l) + aaa4*p2
        wkpar(k,ia,  ja,  ka+1,l) = wkpar(k,ia,  ja,  ka+1,l) + aaa5*p2
        wkpar(k,ia+1,ja,  ka+1,l) = wkpar(k,ia+1,ja,  ka+1,l) + aaa6*p2
        wkpar(k,ia,  ja+1,ka+1,l) = wkpar(k,ia,  ja+1,ka+1,l) + aaa7*p2
        wkpar(k,ia+1,ja+1,ka+1,l) = wkpar(k,ia+1,ja+1,ka+1,l) + aaa8*p2

        wkprp(k,ia,  ja,  ka,  l) = wkprp(k,ia,  ja,  ka,  l) + aaa1*mu1
        wkprp(k,ia+1,ja,  ka,  l) = wkprp(k,ia+1,ja,  ka,  l) + aaa2*mu1
        wkprp(k,ia,  ja+1,ka,  l) = wkprp(k,ia,  ja+1,ka,  l) + aaa3*mu1
        wkprp(k,ia+1,ja+1,ka,  l) = wkprp(k,ia+1,ja+1,ka,  l) + aaa4*mu1
        wkprp(k,ia,  ja,  ka+1,l) = wkprp(k,ia,  ja,  ka+1,l) + aaa5*mu1
        wkprp(k,ia+1,ja,  ka+1,l) = wkprp(k,ia+1,ja,  ka+1,l) + aaa6*mu1
        wkprp(k,ia,  ja+1,ka+1,l) = wkprp(k,ia,  ja+1,ka+1,l) + aaa7*mu1
        wkprp(k,ia+1,ja+1,ka+1,l) = wkprp(k,ia+1,ja+1,ka+1,l) + aaa8*mu1
       end do
      end do
      end do
!$omp end parallel

        do l = 1, lpara
!$omp parallel do
          do i = 1, lrzphi
            do k = 1, nblkd
              dns(i,1,1) = dns(i,1,1) + wkdns(k,i,1,1,l)
              mom(i,1,1) = mom(i,1,1) + wkmom(k,i,1,1,l)
              ppara(i,1,1) = ppara(i,1,1) + wkpar(k,i,1,1,l)
              pperp(i,1,1) = pperp(i,1,1) + wkprp(k,i,1,1,l)
            end do
          end do
        end do

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt4b(dns,mom,ppara,pperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2 
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

end subroutine density_gyro
!--------------------------------------------------------------------
subroutine moments_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! 2016-02-04, for FLR case
! modified for NEC SX-Aurora TSUBASA 2020-07-10
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
      integer::nvec0,nmod
!NEC start
!      integer,parameter::nblkd=255 !20NOV
!      integer,parameter::nblkd=127 !21JAN
      integer,parameter::nblkd=15
      real(8)::wkdns(nblkd,lr,lz,lphi,lpara),wkmom(nblkd,lr,lz,lphi,lpara)
      real(8)::wkpar(nblkd,lr,lz,lphi,lpara),wkprp(nblkd,lr,lz,lphi,lpara)
      real(8)::wkqar(nblkd,lr,lz,lphi,lpara),wkqrp(nblkd,lr,lz,lphi,lpara)

        do l = 1, lpara
!$omp parallel do
          do i = 1, lrzphi
            do k = 1, nblkd
              wkdns(k,i,1,1,l)=0.0d0
              wkmom(k,i,1,1,l)=0.0d0
              wkpar(k,i,1,1,l)=0.0d0
              wkprp(k,i,1,1,l)=0.0d0
              wkqar(k,i,1,1,l)=0.0d0
              wkqrp(k,i,1,1,l)=0.0d0
            end do
          end do
        end do
!NEC end

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp parallel do
        do i = 1, lrzphi
          dns(i,1,1) = 0.0d0
          mom(i,1,1) = 0.0d0
          ppara(i,1,1) = 0.0d0
          pperp(i,1,1) = 0.0d0
          qpara(i,1,1) = 0.0d0
          qperp(i,1,1) = 0.0d0
        end do


      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

!$omp parallel private(ar1,ar,az1,az,aphi1,aphi &
!$omp& ,nvec,m,k,n,nc,ia,ja,ka,p0,p1,p2,mu1,p3,p1mu &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)

      do m = 1, nvec, nblkd

       do k = 1, min(nblkd, nvec-m+1)
        n = m + k - 1 + nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        ia=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,nc)        *dphi1) + kphi))

        ar1 = (gyro_phys(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gyro_phys(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,nc)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        wkdns(k,ia,  ja,  ka,  l) = wkdns(k,ia,  ja,  ka,  l) + aaa1*p0
        wkdns(k,ia+1,ja,  ka,  l) = wkdns(k,ia+1,ja,  ka,  l) + aaa2*p0
        wkdns(k,ia,  ja+1,ka,  l) = wkdns(k,ia,  ja+1,ka,  l) + aaa3*p0
        wkdns(k,ia+1,ja+1,ka,  l) = wkdns(k,ia+1,ja+1,ka,  l) + aaa4*p0
        wkdns(k,ia,  ja,  ka+1,l) = wkdns(k,ia,  ja,  ka+1,l) + aaa5*p0
        wkdns(k,ia+1,ja,  ka+1,l) = wkdns(k,ia+1,ja,  ka+1,l) + aaa6*p0
        wkdns(k,ia,  ja+1,ka+1,l) = wkdns(k,ia,  ja+1,ka+1,l) + aaa7*p0
        wkdns(k,ia+1,ja+1,ka+1,l) = wkdns(k,ia+1,ja+1,ka+1,l) + aaa8*p0

        wkmom(k,ia,  ja,  ka,  l) = wkmom(k,ia,  ja,  ka,  l) + aaa1*p1
        wkmom(k,ia+1,ja,  ka,  l) = wkmom(k,ia+1,ja,  ka,  l) + aaa2*p1
        wkmom(k,ia,  ja+1,ka,  l) = wkmom(k,ia,  ja+1,ka,  l) + aaa3*p1
        wkmom(k,ia+1,ja+1,ka,  l) = wkmom(k,ia+1,ja+1,ka,  l) + aaa4*p1
        wkmom(k,ia,  ja,  ka+1,l) = wkmom(k,ia,  ja,  ka+1,l) + aaa5*p1
        wkmom(k,ia+1,ja,  ka+1,l) = wkmom(k,ia+1,ja,  ka+1,l) + aaa6*p1
        wkmom(k,ia,  ja+1,ka+1,l) = wkmom(k,ia,  ja+1,ka+1,l) + aaa7*p1
        wkmom(k,ia+1,ja+1,ka+1,l) = wkmom(k,ia+1,ja+1,ka+1,l) + aaa8*p1

        wkpar(k,ia,  ja,  ka,  l) = wkpar(k,ia,  ja,  ka,  l) + aaa1*p2
        wkpar(k,ia+1,ja,  ka,  l) = wkpar(k,ia+1,ja,  ka,  l) + aaa2*p2
        wkpar(k,ia,  ja+1,ka,  l) = wkpar(k,ia,  ja+1,ka,  l) + aaa3*p2
        wkpar(k,ia+1,ja+1,ka,  l) = wkpar(k,ia+1,ja+1,ka,  l) + aaa4*p2
        wkpar(k,ia,  ja,  ka+1,l) = wkpar(k,ia,  ja,  ka+1,l) + aaa5*p2
        wkpar(k,ia+1,ja,  ka+1,l) = wkpar(k,ia+1,ja,  ka+1,l) + aaa6*p2
        wkpar(k,ia,  ja+1,ka+1,l) = wkpar(k,ia,  ja+1,ka+1,l) + aaa7*p2
        wkpar(k,ia+1,ja+1,ka+1,l) = wkpar(k,ia+1,ja+1,ka+1,l) + aaa8*p2

        wkprp(k,ia,  ja,  ka,  l) = wkprp(k,ia,  ja,  ka,  l) + aaa1*mu1
        wkprp(k,ia+1,ja,  ka,  l) = wkprp(k,ia+1,ja,  ka,  l) + aaa2*mu1
        wkprp(k,ia,  ja+1,ka,  l) = wkprp(k,ia,  ja+1,ka,  l) + aaa3*mu1
        wkprp(k,ia+1,ja+1,ka,  l) = wkprp(k,ia+1,ja+1,ka,  l) + aaa4*mu1
        wkprp(k,ia,  ja,  ka+1,l) = wkprp(k,ia,  ja,  ka+1,l) + aaa5*mu1
        wkprp(k,ia+1,ja,  ka+1,l) = wkprp(k,ia+1,ja,  ka+1,l) + aaa6*mu1
        wkprp(k,ia,  ja+1,ka+1,l) = wkprp(k,ia,  ja+1,ka+1,l) + aaa7*mu1
        wkprp(k,ia+1,ja+1,ka+1,l) = wkprp(k,ia+1,ja+1,ka+1,l) + aaa8*mu1

        wkqar(k,ia,  ja,  ka,  l) = wkqar(k,ia,  ja,  ka,  l) + aaa1*p3
        wkqar(k,ia+1,ja,  ka,  l) = wkqar(k,ia+1,ja,  ka,  l) + aaa2*p3
        wkqar(k,ia,  ja+1,ka,  l) = wkqar(k,ia,  ja+1,ka,  l) + aaa3*p3
        wkqar(k,ia+1,ja+1,ka,  l) = wkqar(k,ia+1,ja+1,ka,  l) + aaa4*p3
        wkqar(k,ia,  ja,  ka+1,l) = wkqar(k,ia,  ja,  ka+1,l) + aaa5*p3
        wkqar(k,ia+1,ja,  ka+1,l) = wkqar(k,ia+1,ja,  ka+1,l) + aaa6*p3
        wkqar(k,ia,  ja+1,ka+1,l) = wkqar(k,ia,  ja+1,ka+1,l) + aaa7*p3
        wkqar(k,ia+1,ja+1,ka+1,l) = wkqar(k,ia+1,ja+1,ka+1,l) + aaa8*p3

        wkqrp(k,ia,  ja,  ka,  l) = wkqrp(k,ia,  ja,  ka,  l) + aaa1*p1mu
        wkqrp(k,ia+1,ja,  ka,  l) = wkqrp(k,ia+1,ja,  ka,  l) + aaa2*p1mu
        wkqrp(k,ia,  ja+1,ka,  l) = wkqrp(k,ia,  ja+1,ka,  l) + aaa3*p1mu
        wkqrp(k,ia+1,ja+1,ka,  l) = wkqrp(k,ia+1,ja+1,ka,  l) + aaa4*p1mu
        wkqrp(k,ia,  ja,  ka+1,l) = wkqrp(k,ia,  ja,  ka+1,l) + aaa5*p1mu
        wkqrp(k,ia+1,ja,  ka+1,l) = wkqrp(k,ia+1,ja,  ka+1,l) + aaa6*p1mu
        wkqrp(k,ia,  ja+1,ka+1,l) = wkqrp(k,ia,  ja+1,ka+1,l) + aaa7*p1mu
        wkqrp(k,ia+1,ja+1,ka+1,l) = wkqrp(k,ia+1,ja+1,ka+1,l) + aaa8*p1mu

       end do
      end do
      end do
!$omp end parallel

        do l = 1, lpara
!$omp parallel do
          do i = 1, lrzphi
            do k = 1, nblkd
              dns(i,1,1) = dns(i,1,1) + wkdns(k,i,1,1,l)
              mom(i,1,1) = mom(i,1,1) + wkmom(k,i,1,1,l)
              ppara(i,1,1) = ppara(i,1,1) + wkpar(k,i,1,1,l)
              pperp(i,1,1) = pperp(i,1,1) + wkprp(k,i,1,1,l)
              qpara(i,1,1) = qpara(i,1,1) + wkqar(k,i,1,1,l)
              qperp(i,1,1) = qperp(i,1,1) + wkqrp(k,i,1,1,l)
            end do
          end do
        end do

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do



! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments_gyro

end module aurora
!----------------------------------------------------------------------------


!----------------------------------------------------------------------------
module fx100
contains
!--------------------------------------------------------------------
subroutine push(marker_num,amassp,ep &
               ,type,temp,valpha,deltav,clambda0,dclambda & !2012-06-17
               ,gc,dgc,v &
               ,cf_pphi,pphi_min,pphi_max &
               ,flp,ispecies,igyro)
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width !2012-06-17
! igyro=0: w/o FLR, igyro=1: w/ FLR
! modified on 2015-06-23
!   gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use field
      use grid
!      use equi_sol, only:raxis
      use particle, only:nu_krook !2024-04-23
      implicit none

      integer::marker_num,type
      integer::ispecies,igyro
      real(8)::amassp,ep
      real(8)::gc(ngc2,marker_num)
      real(8)::dgc(ngc1,marker_num)
      real(8)::v(marker_num)
      real(8)::cf_pphi(0:lcfpphi),pphi_min,pphi_max !2016-02-04
      real(8)::temp,valpha,deltav
      real(8)::dr1,dz1,dphi1,ep1,amsp1
      integer::n,ia,ia1,ja,ja1,ka,ka1,i
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8

!2015-06-04s
      integer::ijk_a(3,marker_each)
      real(8)::aaa(8,marker_each)
!2015-06-04e

      real(8)::flp(nflp,marker_num),detotal
      real(8)::b2,babse,babs0e,b21,bre,bze,bphie
      real(8)::b1,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi
      real(8)::rhopar,orbpr,orbpz,orbpphi,denom1
      real(8)::wvnmlr,wvnmlz,wvnmlphi
      real(8)::dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2 !2012-08-31
      real(8)::pvpar,w1nmlr,w1nmlz,w1nmlphi
      real(8)::psinrm,pactive,prof,dprofdpsi,energy0,pphi_n,rminor,bmax
      real(8)::dpphi_n,vpara,vpara0,dvpara,sigma
      real(8)::vlcpart,dvlcpart,vnrm,sd_factor
      real(8)::sqr_pi1
      real(8)::nudt,coef,vrat !2016-01-09
      real(8)::nu_krook_dt !2024-04-23

      integer::kr,kz,kphi
      real(8)::ma_mi_r
      integer::kfl_start,kfl

      real(8)::pt_factor,energy,clambda0,dclambda,clambda(marker_each) !2012-06-17
      real(8)::dwpsi(marker_each),dwenrc(marker_each) !2015-06-23
!      real(8)::psip(marker_each)
!      real(8)::dpsi_dr(marker_each),dpsi_dz(marker_each),dpsi_dphi(marker_each)
      real(8)::bphi1e(marker_each) !2016-01-09

! time derivative of particle position and velocity

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/ep
      amsp1 = 1.0d0/amassp
      sqr_pi1=1.0d0/sqrt(pi)

      nu_krook_dt = nu_krook * dt !2024-04-23

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      if(igyro.eq.0)then
        kfl_start = 1
      else
        kfl_start = nflp_gyro + 1
      end if

!$omp parallel private(ar1,ar,az1,az,aphi1,aphi)

      if(igyro.eq.0)then !w/o FLR
!$omp workshare
        fld(1,:,:,:) = er(:,:,:)
        fld(2,:,:,:) = ez(:,:,:)
        fld(3,:,:,:) = ephi(:,:,:)
        fld(4,:,:,:) = epara(:,:,:)
        fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
        fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
        fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
      end if

!2025-02-05      
!$omp workshare
      fld(11,:,:,:)= gradbr(:,:,:)
      fld(12,:,:,:)= gradbz(:,:,:)
      fld(13,:,:,:)= gradbphi(:,:,:)
      fld(14,:,:,:)= curvbr(:,:,:)
      fld(15,:,:,:)= curvbz(:,:,:)
      fld(16,:,:,:)= curvbphi(:,:,:)
!$omp end workshare

      if(ispecies.eq.0)then
!$omp workshare
        fld(23,:,:,:)= dns_e0(:,:,:)
        fld(24,:,:,:)= dns_e0_r(:,:,:)
        fld(25,:,:,:)= dns_e0_z(:,:,:)
        fld(26,:,:,:)= dns_e0_phi(:,:,:)
        fld(27,:,:,:)= temp_e0(:,:,:)
        fld(28,:,:,:)= temp_e0_r(:,:,:)
        fld(29,:,:,:)= temp_e0_z(:,:,:)
        fld(30,:,:,:)= temp_e0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.1)then
!$omp workshare
        fld(23,:,:,:)= dns_i0(:,:,:)
        fld(24,:,:,:)= dns_i0_r(:,:,:)
        fld(25,:,:,:)= dns_i0_z(:,:,:)
        fld(26,:,:,:)= dns_i0_phi(:,:,:)
        fld(27,:,:,:)= temp_i0(:,:,:)
        fld(28,:,:,:)= temp_i0_r(:,:,:)
        fld(29,:,:,:)= temp_i0_z(:,:,:)
        fld(30,:,:,:)= temp_i0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.2)then
!$omp workshare
        fld(23,:,:,:)= dns_a0(:,:,:)
        fld(24,:,:,:)= dns_a0_r(:,:,:)
        fld(25,:,:,:)= dns_a0_z(:,:,:)
        fld(26,:,:,:)= dns_a0_phi(:,:,:)
        fld(27,:,:,:)= temp_a0(:,:,:)
        fld(28,:,:,:)= temp_a0_r(:,:,:)
        fld(29,:,:,:)= temp_a0_z(:,:,:)
        fld(30,:,:,:)= temp_a0_phi(:,:,:)
!$omp end workshare
      end if


!poption parallel,schedule(dynamic,1000)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ia,ja,ka)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! fields at each particle position
! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
        do kfl = kfl_start, nflp

        flp(kfl,n) = fld(kfl, ia, ja,  ka  )*aaa(1,n) + fld(kfl, ia+1,ja,  ka  )*aaa(2,n) &
                   + fld(kfl, ia, ja+1,ka  )*aaa(3,n) + fld(kfl, ia+1,ja+1,ka  )*aaa(4,n) &
                   + fld(kfl, ia, ja,  ka+1)*aaa(5,n) + fld(kfl, ia+1,ja,  ka+1)*aaa(6,n) &
                   + fld(kfl, ia, ja+1,ka+1)*aaa(7,n) + fld(kfl, ia+1,ja+1,ka+1)*aaa(8,n)
        end do

      end do
!$omp end parallel


!$omp parallel private(bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a &
!$omp& ,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi &
!$omp& ,wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar2,dppar1,pvpar &
!$omp& ,w1nmlr,w1nmlz,w1nmlphi,detotal,energy &
!$omp& ,rminor,bmax,energy0,sigma,vpara0,vpara,dvpara &
!$omp& ,pphi_n,dpphi_n,prof,dprofdpsi)
!$omp do
      do n = 1, marker_num
! flp(5:7,n): delta_br(z,phi)
        bre = flp(5,n) + flp(8,n)
        bze = flp(6,n) + flp(9,n)
        bphie = flp(7,n) + flp(10,n)

        b2  = bre**2 + bze**2 + bphie**2
        babse= max(eps_b, sqrt(b2) )
        babs0e= max(eps_b, sqrt(flp(8,n)**2 + flp(9,n)**2 + flp(10,n)**2) )
        b1 = 1.0d0/babse
        b21= 1.0d0/b2
        br1a = bre*b1
        bz1a = bze*b1
        bphi1a = bphie*b1
        bphi1e(n) = bphi1a !2016-02-4

        b10 = 1.0d0/babs0e
        br10 = flp(8,n)*b10
        bz10 = flp(9,n)*b10
        bphi10 = flp(10,n)*b10

        dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
        dbpr  = br1a  - br10*dbpar
        dbpz  = bz1a  - bz10*dbpar
        dbpphi= bphi1a- bphi10*dbpar

! guiding center motion

        rhopar = gc(4,n)*ep1*b1

        denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*flp(14,n) + bz1a*flp(15,n) + bphi1a*flp(16,n)))

        orbpr = (br1a + rhopar*flp(14,n))*denom1
        orbpz = (bz1a + rhopar*flp(15,n))*denom1
        orbpphi = (bphi1a + rhopar*flp(16,n))*denom1

! e x b drift

        wvnmlr = (flp(3,n)*bze-flp(2,n)*bphie)*b21*denom1
        wvnmlz = (flp(1,n)*bphie-flp(3,n)*bre)*b21*denom1
        wvnmlphi = (flp(2,n)*bre-flp(1,n)*bze)*b21*denom1

! grad-b drift

        dgrdbr = gc(5,n)*(bphie*flp(12,n) - bze*flp(13,n))*ep1*b21*denom1
        dgrdbz = gc(5,n)*(bre*flp(13,n) - bphie*flp(11,n))*ep1*b21*denom1
        dgrdbphi = gc(5,n)*(bze*flp(11,n) - bre*flp(12,n))*ep1*b21*denom1

! mirror force

        dppar =-gc(5,n)*( flp(11,n)*orbpr &
                      + flp(12,n)*orbpz &
                      + flp(13,n)*orbpphi &
                      )*dt

!2012-08-31
        dppar2=-gc(5,n)*( flp(11,n)*dbpr*denom1 &
                      + flp(12,n)*dbpz*denom1 &
                      + flp(13,n)*orbpphi &
                      )*dt
!2012-08-31 end

! aceeleration due to electric field and curvature drift

!2012-07-07
        dppar1 = ep*((flp(1,n)*flp(14,n) + flp(2,n)*flp(15,n) + flp(3,n)*flp(16,n) &
                      )*rhopar &
                    + flp(4,n) &
                     )*dt*denom1
!2012-07-07 end

! total drift velocity

        pvpar = gc(4,n)*amsp1
        dgc(1,n) = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*gc(7,n)
        dgc(2,n) = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*gc(7,n)
        dgc(3,n) = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/gc(1,n)*gc(7,n)
        dgc(4,n) =(dppar + dppar1)*gc(7,n)

! temporal evolution of weight of high-energy ion particle

        w1nmlr = wvnmlr + pvpar*dbpr*denom1
        w1nmlz = wvnmlz + pvpar*dbpz*denom1
        w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

        dgc(8,n) =(ep*(w1nmlr*flp(18,n) + w1nmlz*flp(19,n) + w1nmlphi*flp(20,n))*dt &
                  + bphi1a*(w1nmlr*gc(4,n)*dt + gc(1,n)*(dppar1 + dppar2) ) & !2012-08-31
                  )*gc(7,n)

        detotal =(  ep*(flp(1,n)*dgrdbr + flp(2,n)*dgrdbz + flp(3,n)*dgrdbphi)*dt &
                  + dppar1*pvpar )*gc(7,n) &
! the following term considers 'mu* v * grad(B0 - B)', 2025-04-04
                + gc(5,n)*(dgc(1,n)*(flp(31,n)-flp(11,n) ) &
                          +dgc(2,n)*(flp(32,n)-flp(12,n) ) &
                          +dgc(3,n)*(flp(33,n)-flp(13,n) )*gc(1,n) &
                          )
!2025-04-27s
        energy0 = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babs0e)
        clambda(n) = gc(5,n)*b0/energy0
        v(n) = sqrt(2.0d0*energy0*amsp1)

!        energy = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babse)
!        clambda(n) = gc(5,n)*b0/energy
!        v(n) = sqrt(2.0d0*energy*amsp1)
!2025-04-27e

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
! f0 = f_nrml*prof(psinrm)/(v**3 + flp(21,n)**3)*0.50*erfc((v(n)-valpha)/deltav)

!        rminor = sqrt( (gc(1,n)-raxis)**2 &
!                     + ((gc(2,n)-0.50d0*zleng) )**2 &
!                     )
!        bmax = b0*raxis/(raxis-rminor)
!        energy0 = 0.50d0*amsp1*gc(4,n)**2 + gc(5,n)*babs0e
!        sigma = 0.50d0*(1.0d0 + sign(1.0d0, energy0-gc(5,n)*bmax) ) &
!                      *sign(1.0d0,gc(4,n) )
!        vpara0 = sqrt(2.0d0*(energy0-gc(5,n)*bmin)*amsp1)
!        vpara = vpara0*sigma
!        dvpara = sigma/vpara0*gc(4,n)*dppar1*amsp1**2

!        pphi_n = gc(8,n) - amassp*raxis*vpara
!        dpphi_n= dgc(8,n) - amassp*raxis*dvpara

!        prof = exp(pphi_n/(ep*psimax*0.37d0) )
!        dprofdpsi = prof/(ep*psimax*0.37d0)

!        dwpsi(n) = dpphi_n*dprofdpsi*gc(10,n)
!        dwenrc(n)= detotal/(amassp*v(n) )*prof*gc(10,n)

!2016-08-05s
        dwpsi(n) = ( w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n) &
                    +(w1nmlr*flp(28,n) + w1nmlz*flp(29,n) + w1nmlphi*flp(30,n) ) &
                    *0.50d0*(amassp*v(n)**2/flp(27,n) - 3.0d0)*flp(23,n)/flp(27,n) &
                   )*dt*gc(7,n)*gc(10,n)

!        dwpsi(n) = (w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n))*dt & !2016-01-09
!                   *gc(7,n)*gc(10,n)
!2016-08-05e

        dwenrc(n)= detotal/(amassp*v(n) )*flp(23,n)*gc(10,n) !2016-01-09

      end do
!$omp end parallel


      if(type.eq.0)then

!$omp parallel do private(vlcpart,dvlcpart)
        do n = 1, marker_num
!2016-08-05s
          vlcpart = exp(-0.50d0*amassp*v(n)**2/flp(27,n) )*flp(27,n)**(-1.5d0) !2013-07-17
          dvlcpart = -amassp*v(n)/flp(27,n)*vlcpart 
!          vlcpart = exp(-0.50d0*amassp*v(n)**2/temp)
!          dvlcpart = -amassp*v(n)/temp*vlcpart 
!2016-08-05e
          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

      else if(type.eq.1.or.type.eq.2)then

!$omp parallel do private(vnrm,sd_factor,vlcpart,dvlcpart)
        do n = 1, marker_num
! for itpa benchmark Oct11, 2009

          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          vlcpart = 0.50d0*erfc(vnrm)*sd_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav &
                     )*sd_factor

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

!2012-06-17
      else if(type.eq.3)then

!$omp parallel do private(vnrm,sd_factor,pt_factor,vlcpart,dvlcpart)
        do n = 1, marker_num
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          pt_factor = exp(-(clambda(n)-clambda0)**2/dclambda**2)

          vlcpart = 0.50d0*erfc(vnrm)*sd_factor*pt_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                     )*sd_factor &
                  + 4.0d0*vlcpart*clambda(n)*(clambda(n)-clambda0) &
                         /(v(n)*dclambda**2)

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do
!2012-06-17 end

      end if

! slowing down
      if(type.eq.-5)then
!$omp parallel do private(nudt,vrat,coef)
        do n = 1, marker_num
            dgc(6,n) = 0.0d0 !full-f
            nudt = flp(22,n)*dt*gc(7,n)
            vrat = flp(21,n)/v(n)
            coef =(1.0d0 + vrat**3)*nudt
            dgc(10,n) =-3.0d0*nudt*gc(10,n)
            dgc(5,n)= -2.0d0*gc(5,n)*coef
            dgc(4,n) = dgc(4,n)- gc(4,n)*coef
            dgc(8,n) = dgc(8,n) - gc(4,n)*coef*gc(1,n)*bphi1e(n)
        end do
      end if

end subroutine push
!--------------------------------------------------------------------
subroutine density(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! calculate pressure
! modified on 2015-06-26
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      integer::ijk_a(3,marker_each)
      real(8)::aaa(8,marker_each)
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1
      integer::n_min,n_max !2013-05-22
      integer::nvec0
      integer::nmod

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then

!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
      end do


!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ar1,ar,az1,az,aphi1,aphi)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      nvec = marker_num/lpara
      nvec0 = marker_num/lpara
      nmod  = mod(marker_num,lpara)

      if(lpara.ge.2)then

!$omp parallel private(nvec,m,n,ia,ja,ka,p0,p1,p2,mu1)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa(1,n)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa(2,n)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa(3,n)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa(4,n)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa(5,n)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa(6,n)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa(7,n)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa(8,n)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa(1,n)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa(2,n)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa(3,n)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa(4,n)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa(5,n)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa(6,n)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa(7,n)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa(8,n)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa(1,n)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa(2,n)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa(3,n)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa(4,n)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa(5,n)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa(6,n)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa(7,n)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa(8,n)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa(1,n)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa(2,n)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa(3,n)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa(4,n)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa(5,n)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa(6,n)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa(7,n)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa(8,n)*mu1
      end do
      end do
!$omp end parallel


      else

      do n = 1, marker_num

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1
      end do

      end if


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
      end do
      end do

      end if

!2016-12-24s

! smoothing
      cwwa = 0.5d0
!      cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
      call periodic_particle_mlt4b(dns,mom,ppara,pperp)
      call partsm1wopf(dns,cwwa)
      call partsm1wopf(mom,cwwa)

      call partsm1wopf(ppara,cwwa)
      call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do

!2016-12-24e


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      end if


!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine density
!--------------------------------------------------------------------
subroutine moments(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! calculate pressure
! modified on 2015-06-26
! 2016-01-09, modified similar to subroutine density
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:marker_each_gyro
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!2015-09-21s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      integer::nvec0
      integer::nmod

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
          wqar(i,1,1,k) = 0.0d0
          wqrp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
      end do

!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ar1,ar,az1,az,aphi1,aphi)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      nvec = marker_num/lpara
      nvec0 = marker_num/lpara
      nmod  = mod(marker_num,lpara)

      if(lpara.ge.2)then

!poption parallel
!poption indep(wdns,wmom,wpar,wprp,wqar,wqrp)
!$omp parallel private(nvec,m,n,ia,ja,ka,p0,p1,p2,mu1,p3,p1mu)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa(1,n)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa(2,n)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa(3,n)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa(4,n)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa(5,n)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa(6,n)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa(7,n)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa(8,n)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa(1,n)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa(2,n)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa(3,n)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa(4,n)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa(5,n)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa(6,n)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa(7,n)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa(8,n)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa(1,n)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa(2,n)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa(3,n)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa(4,n)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa(5,n)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa(6,n)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa(7,n)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa(8,n)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa(1,n)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa(2,n)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa(3,n)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa(4,n)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa(5,n)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa(6,n)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa(7,n)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa(8,n)*mu1

        wqar(ia,  ja,  ka,  l) = wqar(ia,  ja,  ka,  l) + aaa(1,n)*p3
        wqar(ia+1,ja,  ka,  l) = wqar(ia+1,ja,  ka,  l) + aaa(2,n)*p3
        wqar(ia,  ja+1,ka,  l) = wqar(ia,  ja+1,ka,  l) + aaa(3,n)*p3
        wqar(ia+1,ja+1,ka,  l) = wqar(ia+1,ja+1,ka,  l) + aaa(4,n)*p3
        wqar(ia,  ja,  ka+1,l) = wqar(ia,  ja,  ka+1,l) + aaa(5,n)*p3
        wqar(ia+1,ja,  ka+1,l) = wqar(ia+1,ja,  ka+1,l) + aaa(6,n)*p3
        wqar(ia,  ja+1,ka+1,l) = wqar(ia,  ja+1,ka+1,l) + aaa(7,n)*p3
        wqar(ia+1,ja+1,ka+1,l) = wqar(ia+1,ja+1,ka+1,l) + aaa(8,n)*p3

        wqrp(ia,  ja,  ka,  l) = wqrp(ia,  ja,  ka,  l) + aaa(1,n)*p1mu
        wqrp(ia+1,ja,  ka,  l) = wqrp(ia+1,ja,  ka,  l) + aaa(2,n)*p1mu
        wqrp(ia,  ja+1,ka,  l) = wqrp(ia,  ja+1,ka,  l) + aaa(3,n)*p1mu
        wqrp(ia+1,ja+1,ka,  l) = wqrp(ia+1,ja+1,ka,  l) + aaa(4,n)*p1mu
        wqrp(ia,  ja,  ka+1,l) = wqrp(ia,  ja,  ka+1,l) + aaa(5,n)*p1mu
        wqrp(ia+1,ja,  ka+1,l) = wqrp(ia+1,ja,  ka+1,l) + aaa(6,n)*p1mu
        wqrp(ia,  ja+1,ka+1,l) = wqrp(ia,  ja+1,ka+1,l) + aaa(7,n)*p1mu
        wqrp(ia+1,ja+1,ka+1,l) = wqrp(ia+1,ja+1,ka+1,l) + aaa(8,n)*p1mu

      end do
      end do
!$omp end parallel

      else

      do n = 1, marker_num

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1

        qpara(ia,  ja,  ka  ) = qpara(ia,  ja,  ka  ) + aaa(1,n)*p3
        qpara(ia+1,ja,  ka  ) = qpara(ia+1,ja,  ka  ) + aaa(2,n)*p3
        qpara(ia,  ja+1,ka  ) = qpara(ia,  ja+1,ka  ) + aaa(3,n)*p3
        qpara(ia+1,ja+1,ka  ) = qpara(ia+1,ja+1,ka  ) + aaa(4,n)*p3
        qpara(ia,  ja,  ka+1) = qpara(ia,  ja,  ka+1) + aaa(5,n)*p3
        qpara(ia+1,ja,  ka+1) = qpara(ia+1,ja,  ka+1) + aaa(6,n)*p3
        qpara(ia,  ja+1,ka+1) = qpara(ia,  ja+1,ka+1) + aaa(7,n)*p3
        qpara(ia+1,ja+1,ka+1) = qpara(ia+1,ja+1,ka+1) + aaa(8,n)*p3

        qperp(ia,  ja,  ka  ) = qperp(ia,  ja,  ka  ) + aaa(1,n)*p1mu
        qperp(ia+1,ja,  ka  ) = qperp(ia+1,ja,  ka  ) + aaa(2,n)*p1mu
        qperp(ia,  ja+1,ka  ) = qperp(ia,  ja+1,ka  ) + aaa(3,n)*p1mu
        qperp(ia+1,ja+1,ka  ) = qperp(ia+1,ja+1,ka  ) + aaa(4,n)*p1mu
        qperp(ia,  ja,  ka+1) = qperp(ia,  ja,  ka+1) + aaa(5,n)*p1mu
        qperp(ia+1,ja,  ka+1) = qperp(ia+1,ja,  ka+1) + aaa(6,n)*p1mu
        qperp(ia,  ja+1,ka+1) = qperp(ia,  ja+1,ka+1) + aaa(7,n)*p1mu
        qperp(ia+1,ja+1,ka+1) = qperp(ia+1,ja+1,ka+1) + aaa(8,n)*p1mu

      end do

      end if


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
        qpara(i,1,1) = qpara(i,1,1) + wqar(i,1,1,k)
        qperp(i,1,1) = qperp(i,1,1) + wqrp(i,1,1,k)
      end do
      end do

      end if

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do

! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments
!--------------------------------------------------------------------
subroutine emf_gyro(marker_num,marker_num_gyro,gc,gyro_phys &
                   ,flp,flp_gyro)
! modified for GK simulation on Fugaku 2022-01-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
! flp(nflp, marker_num); nflp=30, nflp_gyro=7
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0,er,ez,ephi,epara,br,bz,bphi,br0,bz0,bphi0,fld
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::flp(nflp,marker_num) !2015-07-08
      real(8)::flp_gyro(nflp_gyro,marker_num_gyro)
      integer::i,j,k,l,m,n,ia,ja,ka,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      integer::nc,in
      real(8)::rngr1,rngr1_ac
      integer::nvec0
      integer::nmod

!2015-07-08s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-07-08e

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r


!$omp parallel
!$omp workshare

! for subroutine extract_em

!      flp_gyro = 0.0d0

      fld(1,:,:,:) = er(:,:,:)
      fld(2,:,:,:) = ez(:,:,:)
      fld(3,:,:,:) = ephi(:,:,:)
      fld(4,:,:,:) = epara(:,:,:)
      fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
      fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
      fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
!$omp end parallel


!$omp parallel private(nc,ar1,ar,az1,az,aphi1,aphi)

!poption parallel,schedule(dynamic,1000)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel


!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ia,ja,ka)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

        do in = 1, nflp_gyro
          flp_gyro(in,n) = fld(in, ia, ja,  ka  )*aaa(1,n) + fld(in, ia+1,ja,  ka  )*aaa(2,n) &
                         + fld(in, ia, ja+1,ka  )*aaa(3,n) + fld(in, ia+1,ja+1,ka  )*aaa(4,n) &
                         + fld(in, ia, ja,  ka+1)*aaa(5,n) + fld(in, ia+1,ja,  ka+1)*aaa(6,n) &
                         + fld(in, ia, ja+1,ka+1)*aaa(7,n) + fld(in, ia+1,ja+1,ka+1)*aaa(8,n)
        end do

      end do
!$omp end parallel


!$omp parallel do private(rngr1_ac,in)
      do nc = 1, marker_num
        rngr1_ac = rngr1*gc(7,nc)
        do in = 1, nflp_gyro
          flp(in,nc) =(flp_gyro(in,ngyro*(nc-1)+1) &
                      +flp_gyro(in,ngyro*(nc-1)+2) &
                      +flp_gyro(in,ngyro*(nc-1)+3) &
                      +flp_gyro(in,ngyro*(nc-1)+4) &
                      )*rngr1_ac
        end do
      end do

end subroutine emf_gyro
!--------------------------------------------------------------------
subroutine density_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                       ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! 2022-01-11, for FLR case
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
!2015-09-21s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
      integer::nvec0
      integer::nmod

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
      end do

!$omp parallel private(nc,ar1,ar,az1,az,aphi1,aphi)
!poption parallel,schedule(dynamic,1000)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

      if(lpara.ge.2)then

!2017-02-10
!$omp parallel private(nvec,m,n,nc,ia,ja,ka,p0,p1,p2,mu1)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa(1,n)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa(2,n)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa(3,n)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa(4,n)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa(5,n)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa(6,n)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa(7,n)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa(8,n)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa(1,n)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa(2,n)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa(3,n)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa(4,n)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa(5,n)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa(6,n)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa(7,n)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa(8,n)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa(1,n)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa(2,n)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa(3,n)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa(4,n)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa(5,n)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa(6,n)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa(7,n)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa(8,n)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa(1,n)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa(2,n)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa(3,n)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa(4,n)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa(5,n)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa(6,n)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa(7,n)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa(8,n)*mu1
      end do
      end do
!$omp end parallel

      else

      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1
      end do

      end if


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
      end do
      end do

      end if


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt4b(dns,mom,ppara,pperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

end subroutine density_gyro
!--------------------------------------------------------------------
subroutine moments_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! 2016-02-04, for FLR case
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!2015-09-21s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
      integer::nvec0
      integer::nmod

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
          wqar(i,1,1,k) = 0.0d0
          wqrp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
      end do

!$omp parallel private(nc,ar1,ar,az1,az,aphi1,aphi)
!poption parallel,schedule(dynamic,1000)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

      if(lpara.ge.2)then

!2017-02-10
!$omp parallel private(nvec,m,n,nc,ia,ja,ka,p0,p1,p2,mu1,p3,p1mu)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa(1,n)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa(2,n)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa(3,n)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa(4,n)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa(5,n)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa(6,n)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa(7,n)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa(8,n)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa(1,n)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa(2,n)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa(3,n)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa(4,n)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa(5,n)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa(6,n)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa(7,n)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa(8,n)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa(1,n)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa(2,n)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa(3,n)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa(4,n)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa(5,n)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa(6,n)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa(7,n)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa(8,n)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa(1,n)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa(2,n)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa(3,n)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa(4,n)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa(5,n)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa(6,n)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa(7,n)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa(8,n)*mu1

        wqar(ia,  ja,  ka,  l) = wqar(ia,  ja,  ka,  l) + aaa(1,n)*p3
        wqar(ia+1,ja,  ka,  l) = wqar(ia+1,ja,  ka,  l) + aaa(2,n)*p3
        wqar(ia,  ja+1,ka,  l) = wqar(ia,  ja+1,ka,  l) + aaa(3,n)*p3
        wqar(ia+1,ja+1,ka,  l) = wqar(ia+1,ja+1,ka,  l) + aaa(4,n)*p3
        wqar(ia,  ja,  ka+1,l) = wqar(ia,  ja,  ka+1,l) + aaa(5,n)*p3
        wqar(ia+1,ja,  ka+1,l) = wqar(ia+1,ja,  ka+1,l) + aaa(6,n)*p3
        wqar(ia,  ja+1,ka+1,l) = wqar(ia,  ja+1,ka+1,l) + aaa(7,n)*p3
        wqar(ia+1,ja+1,ka+1,l) = wqar(ia+1,ja+1,ka+1,l) + aaa(8,n)*p3

        wqrp(ia,  ja,  ka,  l) = wqrp(ia,  ja,  ka,  l) + aaa(1,n)*p1mu
        wqrp(ia+1,ja,  ka,  l) = wqrp(ia+1,ja,  ka,  l) + aaa(2,n)*p1mu
        wqrp(ia,  ja+1,ka,  l) = wqrp(ia,  ja+1,ka,  l) + aaa(3,n)*p1mu
        wqrp(ia+1,ja+1,ka,  l) = wqrp(ia+1,ja+1,ka,  l) + aaa(4,n)*p1mu
        wqrp(ia,  ja,  ka+1,l) = wqrp(ia,  ja,  ka+1,l) + aaa(5,n)*p1mu
        wqrp(ia+1,ja,  ka+1,l) = wqrp(ia+1,ja,  ka+1,l) + aaa(6,n)*p1mu
        wqrp(ia,  ja+1,ka+1,l) = wqrp(ia,  ja+1,ka+1,l) + aaa(7,n)*p1mu
        wqrp(ia+1,ja+1,ka+1,l) = wqrp(ia+1,ja+1,ka+1,l) + aaa(8,n)*p1mu

      end do
      end do
!$omp end parallel

      else

      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1

        qpara(ia,  ja,  ka  ) = qpara(ia,  ja,  ka  ) + aaa(1,n)*p3
        qpara(ia+1,ja,  ka  ) = qpara(ia+1,ja,  ka  ) + aaa(2,n)*p3
        qpara(ia,  ja+1,ka  ) = qpara(ia,  ja+1,ka  ) + aaa(3,n)*p3
        qpara(ia+1,ja+1,ka  ) = qpara(ia+1,ja+1,ka  ) + aaa(4,n)*p3
        qpara(ia,  ja,  ka+1) = qpara(ia,  ja,  ka+1) + aaa(5,n)*p3
        qpara(ia+1,ja,  ka+1) = qpara(ia+1,ja,  ka+1) + aaa(6,n)*p3
        qpara(ia,  ja+1,ka+1) = qpara(ia,  ja+1,ka+1) + aaa(7,n)*p3
        qpara(ia+1,ja+1,ka+1) = qpara(ia+1,ja+1,ka+1) + aaa(8,n)*p3

        qperp(ia,  ja,  ka  ) = qperp(ia,  ja,  ka  ) + aaa(1,n)*p1mu
        qperp(ia+1,ja,  ka  ) = qperp(ia+1,ja,  ka  ) + aaa(2,n)*p1mu
        qperp(ia,  ja+1,ka  ) = qperp(ia,  ja+1,ka  ) + aaa(3,n)*p1mu
        qperp(ia+1,ja+1,ka  ) = qperp(ia+1,ja+1,ka  ) + aaa(4,n)*p1mu
        qperp(ia,  ja,  ka+1) = qperp(ia,  ja,  ka+1) + aaa(5,n)*p1mu
        qperp(ia+1,ja,  ka+1) = qperp(ia+1,ja,  ka+1) + aaa(6,n)*p1mu
        qperp(ia,  ja+1,ka+1) = qperp(ia,  ja+1,ka+1) + aaa(7,n)*p1mu
        qperp(ia+1,ja+1,ka+1) = qperp(ia+1,ja+1,ka+1) + aaa(8,n)*p1mu

      end do

      end if


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
        qpara(i,1,1) = qpara(i,1,1) + wqar(i,1,1,k)
        qperp(i,1,1) = qperp(i,1,1) + wqrp(i,1,1,k)
      end do
      end do

      end if


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do



! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments_gyro

end module fx100
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
module fugaku
contains
!--------------------------------------------------------------------
subroutine push(marker_num,amassp,ep &
               ,type,temp,valpha,deltav,clambda0,dclambda & !2012-06-17
               ,gc,dgc,v &
               ,cf_pphi,pphi_min,pphi_max &
               ,flp,ispecies,igyro)
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width !2012-06-17
! igyro=0: w/o FLR, igyro=1: w/ FLR
! modified on 2015-06-23
!   gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use field
      use grid
!      use equi_sol, only:raxis
      use particle, only:nu_krook !2024-04-23
      implicit none

      integer::marker_num,type
      integer::ispecies,igyro
      real(8)::amassp,ep
      real(8)::gc(ngc2,marker_num)
      real(8)::dgc(ngc1,marker_num)
      real(8)::v(marker_num)
      real(8)::cf_pphi(0:lcfpphi),pphi_min,pphi_max !2016-02-04
      real(8)::temp,valpha,deltav
      real(8)::dr1,dz1,dphi1,ep1,amsp1
      integer::n,ia,ia1,ja,ja1,ka,ka1,i
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8

!2015-06-04s
!      integer::ijk_a(3,marker_each)
!      real(8)::aaa(8,marker_each)
!2015-06-04e

      real(8)::flp(nflp,marker_num),detotal
      real(8)::b2,babse,babs0e,b21,bre,bze,bphie
      real(8)::b1,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi
      real(8)::rhopar,orbpr,orbpz,orbpphi,denom1
      real(8)::wvnmlr,wvnmlz,wvnmlphi
      real(8)::dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2 !2012-08-31
      real(8)::pvpar,w1nmlr,w1nmlz,w1nmlphi
      real(8)::psinrm,pactive,prof,dprofdpsi,energy0,pphi_n,rminor,bmax
      real(8)::dpphi_n,vpara,vpara0,dvpara,sigma
      real(8)::vlcpart,dvlcpart,vnrm,sd_factor
      real(8)::sqr_pi1
      real(8)::nudt,coef,vrat !2016-01-09
      real(8)::nu_krook_dt !2024-04-23

      integer::kr,kz,kphi
      real(8)::ma_mi_r
      integer::kfl_start,kfl

      real(8)::pt_factor,energy,clambda0,dclambda,clambda(marker_each) !2012-06-17
      real(8)::dwpsi(marker_each),dwenrc(marker_each) !2015-06-23
!      real(8)::psip(marker_each)
!      real(8)::dpsi_dr(marker_each),dpsi_dz(marker_each),dpsi_dphi(marker_each)
      real(8)::bphi1e(marker_each) !2016-01-09

!2020-11-22s
      integer,parameter:: NB=320
      integer:: in, ib
      integer:: ijk_b(NB,3)
      real(8):: bbb(NB,8)
!2020-11-22e

! time derivative of particle position and velocity

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/ep
      amsp1 = 1.0d0/amassp
      sqr_pi1=1.0d0/sqrt(pi)

      nu_krook_dt = nu_krook * dt !2024-04-23

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      if(igyro.eq.0)then
        kfl_start = 1
      else
        kfl_start = nflp_gyro + 1
      end if

!$omp parallel

      if(igyro.eq.0)then !w/o FLR
!$omp workshare
        fld(1,:,:,:) = er(:,:,:)
        fld(2,:,:,:) = ez(:,:,:)
        fld(3,:,:,:) = ephi(:,:,:)
        fld(4,:,:,:) = epara(:,:,:)
        fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
        fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
        fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
      end if

!2025-02-05      
!$omp workshare
      fld(11,:,:,:)= gradbr(:,:,:)
      fld(12,:,:,:)= gradbz(:,:,:)
      fld(13,:,:,:)= gradbphi(:,:,:)
      fld(14,:,:,:)= curvbr(:,:,:)
      fld(15,:,:,:)= curvbz(:,:,:)
      fld(16,:,:,:)= curvbphi(:,:,:)
!$omp end workshare

      if(ispecies.eq.0)then
!$omp workshare
        fld(23,:,:,:)= dns_e0(:,:,:)
        fld(24,:,:,:)= dns_e0_r(:,:,:)
        fld(25,:,:,:)= dns_e0_z(:,:,:)
        fld(26,:,:,:)= dns_e0_phi(:,:,:)
        fld(27,:,:,:)= temp_e0(:,:,:)
        fld(28,:,:,:)= temp_e0_r(:,:,:)
        fld(29,:,:,:)= temp_e0_z(:,:,:)
        fld(30,:,:,:)= temp_e0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.1)then
!$omp workshare
        fld(23,:,:,:)= dns_i0(:,:,:)
        fld(24,:,:,:)= dns_i0_r(:,:,:)
        fld(25,:,:,:)= dns_i0_z(:,:,:)
        fld(26,:,:,:)= dns_i0_phi(:,:,:)
        fld(27,:,:,:)= temp_i0(:,:,:)
        fld(28,:,:,:)= temp_i0_r(:,:,:)
        fld(29,:,:,:)= temp_i0_z(:,:,:)
        fld(30,:,:,:)= temp_i0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.2)then
!$omp workshare
        fld(23,:,:,:)= dns_a0(:,:,:)
        fld(24,:,:,:)= dns_a0_r(:,:,:)
        fld(25,:,:,:)= dns_a0_z(:,:,:)
        fld(26,:,:,:)= dns_a0_phi(:,:,:)
        fld(27,:,:,:)= temp_a0(:,:,:)
        fld(28,:,:,:)= temp_a0_r(:,:,:)
        fld(29,:,:,:)= temp_a0_z(:,:,:)
        fld(30,:,:,:)= temp_a0_phi(:,:,:)
!$omp end workshare
      end if
!$omp end parallel


!2020-11-22s
      if(igyro.eq.0)then
!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ia,ja,ka,ar1,ar,az1,az,aphi1,aphi,in,ib,n,ijk_b,bbb)
!$omp do
      do in = 1, marker_num, NB
      do ib=1, min(NB, marker_num-in+1)
        n = in+ib-1

        ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(ib,1) = ar *az *aphi
        bbb(ib,2) = ar1*az *aphi
        bbb(ib,3) = ar *az1*aphi
        bbb(ib,4) = ar1*az1*aphi
        bbb(ib,5) = ar *az *aphi1
        bbb(ib,6) = ar1*az *aphi1
        bbb(ib,7) = ar *az1*aphi1
        bbb(ib,8) = ar1*az1*aphi1
        ijk_b(ib,1) = ia
        ijk_b(ib,2) = ja
        ijk_b(ib,3) = ka
      end do

! fields at each particle position
! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      do ib=1, min(NB, marker_num-in+1)
        n = in+ib-1
        ia = ijk_b(ib,1)
        ja = ijk_b(ib,2)
        ka = ijk_b(ib,3)
        do kfl = 1, nflp

        flp(kfl,n) = fld(kfl, ia, ja,  ka  )*bbb(ib,1) + fld(kfl, ia+1,ja,    ka)*bbb(ib,2) &
                   + fld(kfl, ia, ja+1,ka  )*bbb(ib,3) + fld(kfl, ia+1,ja+1,  ka)*bbb(ib,4) &
                   + fld(kfl, ia, ja,  ka+1)*bbb(ib,5) + fld(kfl, ia+1,ja,  ka+1)*bbb(ib,6) &
                   + fld(kfl, ia, ja+1,ka+1)*bbb(ib,7) + fld(kfl, ia+1,ja+1,ka+1)*bbb(ib,8)
        end do

      end do
      end do
!$omp end parallel
      else
!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ia,ja,ka,ar1,ar,az1,az,aphi1,aphi,in,ib,n,ijk_b,bbb)
!$omp do
      do in = 1, marker_num, NB
      do ib=1, min(NB, marker_num-in+1)
        n = in+ib-1

        ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(ib,1) = ar *az *aphi
        bbb(ib,2) = ar1*az *aphi
        bbb(ib,3) = ar *az1*aphi
        bbb(ib,4) = ar1*az1*aphi
        bbb(ib,5) = ar *az *aphi1
        bbb(ib,6) = ar1*az *aphi1
        bbb(ib,7) = ar *az1*aphi1
        bbb(ib,8) = ar1*az1*aphi1
        ijk_b(ib,1) = ia
        ijk_b(ib,2) = ja
        ijk_b(ib,3) = ka
      enddo

! fields at each particle position
! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      do ib=1, min(NB, marker_num-in+1)
        n = in+ib-1
        ia = ijk_b(ib,1)
        ja = ijk_b(ib,2)
        ka = ijk_b(ib,3)
        do kfl = nflp_gyro + 1, nflp

        flp(kfl,n) = fld(kfl, ia, ja,  ka  )*bbb(ib,1) + fld(kfl, ia+1,ja,    ka)*bbb(ib,2) &
                   + fld(kfl, ia, ja+1,ka  )*bbb(ib,3) + fld(kfl, ia+1,ja+1,  ka)*bbb(ib,4) &
                   + fld(kfl, ia, ja,  ka+1)*bbb(ib,5) + fld(kfl, ia+1,ja,  ka+1)*bbb(ib,6) &
                   + fld(kfl, ia, ja+1,ka+1)*bbb(ib,7) + fld(kfl, ia+1,ja+1,ka+1)*bbb(ib,8)
        end do

      end do
      end do
!$omp end parallel
      endif

!2020-11-22e

!$omp parallel private(bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a &
!$omp& ,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi &
!$omp& ,wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar2,dppar1,pvpar &
!$omp& ,w1nmlr,w1nmlz,w1nmlphi,detotal,energy &
!$omp& ,rminor,bmax,energy0,sigma,vpara0,vpara,dvpara &
!$omp& ,pphi_n,dpphi_n,prof,dprofdpsi)
!$omp do
      do n = 1, marker_num
! flp(5:7,n): delta_br(z,phi)
        bre = flp(5,n) + flp(8,n)
        bze = flp(6,n) + flp(9,n)
        bphie = flp(7,n) + flp(10,n)

        b2  = bre**2 + bze**2 + bphie**2
        babse= max(eps_b, sqrt(b2) )
        babs0e= max(eps_b, sqrt(flp(8,n)**2 + flp(9,n)**2 + flp(10,n)**2) )
        b1 = 1.0d0/babse
        b21= 1.0d0/b2
        br1a = bre*b1
        bz1a = bze*b1
        bphi1a = bphie*b1
        bphi1e(n) = bphi1a !2016-02-4

        b10 = 1.0d0/babs0e
        br10 = flp(8,n)*b10
        bz10 = flp(9,n)*b10
        bphi10 = flp(10,n)*b10

        dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
        dbpr  = br1a  - br10*dbpar
        dbpz  = bz1a  - bz10*dbpar
        dbpphi= bphi1a- bphi10*dbpar

! guiding center motion

        rhopar = gc(4,n)*ep1*b1

        denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*flp(14,n) + bz1a*flp(15,n) + bphi1a*flp(16,n)))

        orbpr = (br1a + rhopar*flp(14,n))*denom1
        orbpz = (bz1a + rhopar*flp(15,n))*denom1
        orbpphi = (bphi1a + rhopar*flp(16,n))*denom1

! e x b drift

        wvnmlr = (flp(3,n)*bze-flp(2,n)*bphie)*b21*denom1
        wvnmlz = (flp(1,n)*bphie-flp(3,n)*bre)*b21*denom1
        wvnmlphi = (flp(2,n)*bre-flp(1,n)*bze)*b21*denom1

! grad-b drift

        dgrdbr = gc(5,n)*(bphie*flp(12,n) - bze*flp(13,n))*ep1*b21*denom1
        dgrdbz = gc(5,n)*(bre*flp(13,n) - bphie*flp(11,n))*ep1*b21*denom1
        dgrdbphi = gc(5,n)*(bze*flp(11,n) - bre*flp(12,n))*ep1*b21*denom1

! mirror force

        dppar =-gc(5,n)*( flp(11,n)*orbpr &
                      + flp(12,n)*orbpz &
                      + flp(13,n)*orbpphi &
                      )*dt

!2012-08-31
        dppar2=-gc(5,n)*( flp(11,n)*dbpr*denom1 &
                      + flp(12,n)*dbpz*denom1 &
                      + flp(13,n)*orbpphi &
                      )*dt
!2012-08-31 end

! aceeleration due to electric field and curvature drift

!2012-07-07
        dppar1 = ep*((flp(1,n)*flp(14,n) + flp(2,n)*flp(15,n) + flp(3,n)*flp(16,n) &
                      )*rhopar &
                    + flp(4,n) &
                     )*dt*denom1
!2012-07-07 end

! total drift velocity

        pvpar = gc(4,n)*amsp1
        dgc(1,n) = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*gc(7,n)
        dgc(2,n) = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*gc(7,n)
        dgc(3,n) = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/gc(1,n)*gc(7,n)
        dgc(4,n) =(dppar + dppar1)*gc(7,n)

! temporal evolution of weight of high-energy ion particle

        w1nmlr = wvnmlr + pvpar*dbpr*denom1
        w1nmlz = wvnmlz + pvpar*dbpz*denom1
        w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

        dgc(8,n) =(ep*(w1nmlr*flp(18,n) + w1nmlz*flp(19,n) + w1nmlphi*flp(20,n))*dt &
                  + bphi1a*(w1nmlr*gc(4,n)*dt + gc(1,n)*(dppar1 + dppar2) ) & !2012-08-31
                  )*gc(7,n)

        detotal =(  ep*(flp(1,n)*dgrdbr + flp(2,n)*dgrdbz + flp(3,n)*dgrdbphi)*dt &
                + dppar1*pvpar )*gc(7,n) &
! the following term considers 'mu* v * grad(B0 - B)', 2025-04-04
                + gc(5,n)*(dgc(1,n)*(flp(31,n)-flp(11,n) ) &
                          +dgc(2,n)*(flp(32,n)-flp(12,n) ) &
                          +dgc(3,n)*(flp(33,n)-flp(13,n) )*gc(1,n) &
                          )
!2025-04-27s
        energy0 = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babs0e)
        clambda(n) = gc(5,n)*b0/energy0
        v(n) = sqrt(2.0d0*energy0*amsp1)

!        energy = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babse)
!        clambda(n) = gc(5,n)*b0/energy
!        v(n) = sqrt(2.0d0*energy*amsp1)
!2025-04-27e

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
! f0 = f_nrml*prof(psinrm)/(v**3 + flp(21,n)**3)*0.50*erfc((v(n)-valpha)/deltav)

!        rminor = sqrt( (gc(1,n)-raxis)**2 &
!                     + ((gc(2,n)-0.50d0*zleng) )**2 &
!                     )
!        bmax = b0*raxis/(raxis-rminor)
!        energy0 = 0.50d0*amsp1*gc(4,n)**2 + gc(5,n)*babs0e
!        sigma = 0.50d0*(1.0d0 + sign(1.0d0, energy0-gc(5,n)*bmax) ) &
!                      *sign(1.0d0,gc(4,n) )
!        vpara0 = sqrt(2.0d0*(energy0-gc(5,n)*bmin)*amsp1)
!        vpara = vpara0*sigma
!        dvpara = sigma/vpara0*gc(4,n)*dppar1*amsp1**2

!        pphi_n = gc(8,n) - amassp*raxis*vpara
!        dpphi_n= dgc(8,n) - amassp*raxis*dvpara

!        prof = exp(pphi_n/(ep*psimax*0.37d0) )
!        dprofdpsi = prof/(ep*psimax*0.37d0)

!        dwpsi(n) = dpphi_n*dprofdpsi*gc(10,n)
!        dwenrc(n)= detotal/(amassp*v(n) )*prof*gc(10,n)

!2016-08-05s
        dwpsi(n) = ( w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n) &
                    +(w1nmlr*flp(28,n) + w1nmlz*flp(29,n) + w1nmlphi*flp(30,n) ) &
                    *0.50d0*(amassp*v(n)**2/flp(27,n) - 3.0d0)*flp(23,n)/flp(27,n) &
                   )*dt*gc(7,n)*gc(10,n)

!        dwpsi(n) = (w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n))*dt & !2016-01-09
!                   *gc(7,n)*gc(10,n)
!2016-08-05e

        dwenrc(n)= detotal/(amassp*v(n) )*flp(23,n)*gc(10,n) !2016-01-09

      end do
!$omp end parallel


      if(type.eq.0)then

!$omp parallel do private(vlcpart,dvlcpart)
        do n = 1, marker_num
!2016-08-05s
          vlcpart = exp(-0.50d0*amassp*v(n)**2/flp(27,n) )*flp(27,n)**(-1.5d0) !2013-07-17
          dvlcpart = -amassp*v(n)/flp(27,n)*vlcpart 
!          vlcpart = exp(-0.50d0*amassp*v(n)**2/temp)
!          dvlcpart = -amassp*v(n)/temp*vlcpart 
!2016-08-05e
          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

      else if(type.eq.1.or.type.eq.2)then

!$omp parallel do private(vnrm,sd_factor,vlcpart,dvlcpart)
        do n = 1, marker_num
! for itpa benchmark Oct11, 2009

          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
!          vlcpart = 0.50d0*erfc(vnrm)*sd_factor
          vlcpart = 0.50d0*max(0.0d0, min(2.0d0, 1.0d0 - vnrm))*sd_factor !linear function
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
!                     + exp(-vnrm**2)*sqr_pi1/deltav &
                     + (0.25d0 - sign(0.25d0, (vnrm+1.0d0)*(vnrm-1.0d0)))/deltav & !linear function
                     )*sd_factor

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

!2012-06-17
      else if(type.eq.3)then

!$omp parallel do private(vnrm,sd_factor,pt_factor,vlcpart,dvlcpart)
        do n = 1, marker_num
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          pt_factor = exp(-(clambda(n)-clambda0)**2/dclambda**2)

!          vlcpart = 0.50d0*erfc(vnrm)*sd_factor*pt_factor
          vlcpart = 0.50d0*max(0.0d0, min(2.0d0, 1.0d0 - vnrm))*sd_factor*pt_factor !linear function
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
!                     + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                     + (0.25d0 - sign(0.25d0, (vnrm+1.0d0)*(vnrm-1.0d0)))/deltav*pt_factor & !linear function
                     )*sd_factor &
                  + 4.0d0*vlcpart*clambda(n)*(clambda(n)-clambda0) &
                         /(v(n)*dclambda**2)

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do
!2012-06-17 end

      end if

! slowing down
      if(type.eq.-5)then
!$omp parallel do private(nudt,vrat,coef)
        do n = 1, marker_num
            dgc(6,n) = 0.0d0 !full-f
            nudt = flp(22,n)*dt*gc(7,n)
            vrat = flp(21,n)/v(n)
            coef =(1.0d0 + vrat**3)*nudt
            dgc(10,n) =-3.0d0*nudt*gc(10,n)
            dgc(5,n)= -2.0d0*gc(5,n)*coef
            dgc(4,n) = dgc(4,n)- gc(4,n)*coef
            dgc(8,n) = dgc(8,n) - gc(4,n)*coef*gc(1,n)*bphi1e(n)
        end do
      end if

end subroutine push
!--------------------------------------------------------------------
subroutine density(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! calculate pressure
! modified for Fugaku 2020-11-22
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      integer::ijk_a(3,marker_each)
      real(8)::aaa(8,marker_each)
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1
      integer::n_min,n_max !2013-05-22
!2020-11-22s
      integer::nvec0
      integer::nmod
      integer,parameter:: NB=320
      real(8):: bbb(NB,8)
      integer::ijk_b(3,NB)
!2020-11-22e

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then

!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!2020-11-22s

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
      end do

      nvec = marker_num/lpara
      nvec0 = marker_num/lpara
      nmod  = mod(marker_num,lpara)

      if(lpara.ge.2)then

!$omp parallel private(n,ia,ja,ka,p0,p1,p2,mu1,nvec) &
!$omp& private(ar1,ar,az1,az,aphi1,aphi,ijk_b,bbb)
!$omp do
      do l = 1, lpara

        nvec = nvec0 + min(1,nmod/l)
        do m = 1, nvec, NB

        do i=1, min(NB, nvec-m+1)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)

        ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))
        ar1 = (gc(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(i,1) = ar *az *aphi
        bbb(i,2) = ar1*az *aphi
        bbb(i,3) = ar *az1*aphi
        bbb(i,4) = ar1*az1*aphi
        bbb(i,5) = ar *az *aphi1
        bbb(i,6) = ar1*az *aphi1
        bbb(i,7) = ar *az1*aphi1
        bbb(i,8) = ar1*az1*aphi1

        ijk_b(1,i)=ia
        ijk_b(2,i)=ja
        ijk_b(3,i)=ka
      enddo

      do i=1, min(NB, nvec-m+1)
        ia=ijk_b(1,i)
        ja=ijk_b(2,i)
        ka=ijk_b(3,i)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + bbb(i,1)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + bbb(i,2)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + bbb(i,3)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + bbb(i,4)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + bbb(i,5)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + bbb(i,6)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + bbb(i,7)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + bbb(i,8)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + bbb(i,1)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + bbb(i,2)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + bbb(i,3)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + bbb(i,4)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + bbb(i,5)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + bbb(i,6)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + bbb(i,7)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + bbb(i,8)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + bbb(i,1)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + bbb(i,2)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + bbb(i,3)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + bbb(i,4)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + bbb(i,5)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + bbb(i,6)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + bbb(i,7)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + bbb(i,8)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + bbb(i,1)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + bbb(i,2)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + bbb(i,3)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + bbb(i,4)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + bbb(i,5)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + bbb(i,6)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + bbb(i,7)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + bbb(i,8)*mu1
      enddo

      end do
      end do
!$omp end parallel

      else
!2020-11-22e

!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ar1,ar,az1,az,aphi1,aphi)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      do n = 1, marker_num

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1
      end do

      end if


!2020-11-22s
      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
      end do
      end do

      end if
!2020-11-22e


!2016-12-24s

! smoothing
      cwwa = 0.5d0
!      cwwc =-1.d0/6.d0

!2024-12-21s, correction suggested by Panith Adulsiriswad
      call periodic_particle_mlt4b(dns,mom,ppara,pperp)
      call partsm1wopf(dns,cwwa)
      call partsm1wopf(mom,cwwa)

      call partsm1wopf(ppara,cwwa)
      call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do

!2016-12-24e


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      end if


!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine density
!--------------------------------------------------------------------
subroutine moments(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! calculate pressure
! modified for Fugaku 2020-11-22
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:marker_each_gyro
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!2015-09-21s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
!2020-11-22s
      integer::nvec0
      integer::nmod
      integer,parameter:: NB=320
      real(8):: bbb(NB,8)
      integer::ijk_b(3,NB)
!2020-11-22e

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
          wqar(i,1,1,k) = 0.0d0
          wqrp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!2020-11-22s

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
      end do

      nvec = marker_num/lpara
      nvec0 = marker_num/lpara
      nmod  = mod(marker_num,lpara)

      if(lpara.ge.2)then

!$omp parallel private(n,ia,ja,ka,p0,p1,p2,mu1,p3,p1mu,nvec) &
!$omp& private(ar1,ar,az1,az,aphi1,aphi,ijk_b,bbb)
!$omp do
      do l = 1, lpara

        nvec = nvec0 + min(1,nmod/l)
        do m = 1, nvec, NB

        do i=1, min(NB, nvec-m+1)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)

        ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))
        ar1 = (gc(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(i,1) = ar *az *aphi
        bbb(i,2) = ar1*az *aphi
        bbb(i,3) = ar *az1*aphi
        bbb(i,4) = ar1*az1*aphi
        bbb(i,5) = ar *az *aphi1
        bbb(i,6) = ar1*az *aphi1
        bbb(i,7) = ar *az1*aphi1
        bbb(i,8) = ar1*az1*aphi1

        ijk_b(1,i)=ia
        ijk_b(2,i)=ja
        ijk_b(3,i)=ka
      enddo

      do i=1, min(NB, nvec-m+1)
        ia=ijk_b(1,i)
        ja=ijk_b(2,i)
        ka=ijk_b(3,i)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + bbb(i,1)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + bbb(i,2)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + bbb(i,3)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + bbb(i,4)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + bbb(i,5)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + bbb(i,6)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + bbb(i,7)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + bbb(i,8)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + bbb(i,1)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + bbb(i,2)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + bbb(i,3)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + bbb(i,4)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + bbb(i,5)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + bbb(i,6)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + bbb(i,7)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + bbb(i,8)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + bbb(i,1)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + bbb(i,2)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + bbb(i,3)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + bbb(i,4)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + bbb(i,5)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + bbb(i,6)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + bbb(i,7)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + bbb(i,8)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + bbb(i,1)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + bbb(i,2)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + bbb(i,3)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + bbb(i,4)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + bbb(i,5)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + bbb(i,6)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + bbb(i,7)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + bbb(i,8)*mu1

        wqar(ia,  ja,  ka,  l) = wqar(ia,  ja,  ka,  l) + bbb(i,1)*p3
        wqar(ia+1,ja,  ka,  l) = wqar(ia+1,ja,  ka,  l) + bbb(i,2)*p3
        wqar(ia,  ja+1,ka,  l) = wqar(ia,  ja+1,ka,  l) + bbb(i,3)*p3
        wqar(ia+1,ja+1,ka,  l) = wqar(ia+1,ja+1,ka,  l) + bbb(i,4)*p3
        wqar(ia,  ja,  ka+1,l) = wqar(ia,  ja,  ka+1,l) + bbb(i,5)*p3
        wqar(ia+1,ja,  ka+1,l) = wqar(ia+1,ja,  ka+1,l) + bbb(i,6)*p3
        wqar(ia,  ja+1,ka+1,l) = wqar(ia,  ja+1,ka+1,l) + bbb(i,7)*p3
        wqar(ia+1,ja+1,ka+1,l) = wqar(ia+1,ja+1,ka+1,l) + bbb(i,8)*p3

        wqrp(ia,  ja,  ka,  l) = wqrp(ia,  ja,  ka,  l) + bbb(i,1)*p1mu
        wqrp(ia+1,ja,  ka,  l) = wqrp(ia+1,ja,  ka,  l) + bbb(i,2)*p1mu
        wqrp(ia,  ja+1,ka,  l) = wqrp(ia,  ja+1,ka,  l) + bbb(i,3)*p1mu
        wqrp(ia+1,ja+1,ka,  l) = wqrp(ia+1,ja+1,ka,  l) + bbb(i,4)*p1mu
        wqrp(ia,  ja,  ka+1,l) = wqrp(ia,  ja,  ka+1,l) + bbb(i,5)*p1mu
        wqrp(ia+1,ja,  ka+1,l) = wqrp(ia+1,ja,  ka+1,l) + bbb(i,6)*p1mu
        wqrp(ia,  ja+1,ka+1,l) = wqrp(ia,  ja+1,ka+1,l) + bbb(i,7)*p1mu
        wqrp(ia+1,ja+1,ka+1,l) = wqrp(ia+1,ja+1,ka+1,l) + bbb(i,8)*p1mu
      enddo

      end do
      end do
!$omp end parallel

      else
!2020-11-22e

!poption parallel,schedule(dynamic,1000)
!$omp parallel private(ar1,ar,az1,az,aphi1,aphi)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      do n = 1, marker_num

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1

        qpara(ia,  ja,  ka  ) = qpara(ia,  ja,  ka  ) + aaa(1,n)*p3
        qpara(ia+1,ja,  ka  ) = qpara(ia+1,ja,  ka  ) + aaa(2,n)*p3
        qpara(ia,  ja+1,ka  ) = qpara(ia,  ja+1,ka  ) + aaa(3,n)*p3
        qpara(ia+1,ja+1,ka  ) = qpara(ia+1,ja+1,ka  ) + aaa(4,n)*p3
        qpara(ia,  ja,  ka+1) = qpara(ia,  ja,  ka+1) + aaa(5,n)*p3
        qpara(ia+1,ja,  ka+1) = qpara(ia+1,ja,  ka+1) + aaa(6,n)*p3
        qpara(ia,  ja+1,ka+1) = qpara(ia,  ja+1,ka+1) + aaa(7,n)*p3
        qpara(ia+1,ja+1,ka+1) = qpara(ia+1,ja+1,ka+1) + aaa(8,n)*p3

        qperp(ia,  ja,  ka  ) = qperp(ia,  ja,  ka  ) + aaa(1,n)*p1mu
        qperp(ia+1,ja,  ka  ) = qperp(ia+1,ja,  ka  ) + aaa(2,n)*p1mu
        qperp(ia,  ja+1,ka  ) = qperp(ia,  ja+1,ka  ) + aaa(3,n)*p1mu
        qperp(ia+1,ja+1,ka  ) = qperp(ia+1,ja+1,ka  ) + aaa(4,n)*p1mu
        qperp(ia,  ja,  ka+1) = qperp(ia,  ja,  ka+1) + aaa(5,n)*p1mu
        qperp(ia+1,ja,  ka+1) = qperp(ia+1,ja,  ka+1) + aaa(6,n)*p1mu
        qperp(ia,  ja+1,ka+1) = qperp(ia,  ja+1,ka+1) + aaa(7,n)*p1mu
        qperp(ia+1,ja+1,ka+1) = qperp(ia+1,ja+1,ka+1) + aaa(8,n)*p1mu

      end do

      end if


!2020-11-22s
      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
        qpara(i,1,1) = qpara(i,1,1) + wqar(i,1,1,k)
        qperp(i,1,1) = qperp(i,1,1) + wqrp(i,1,1,k)
      end do
      end do

      end if
!2020-11-22e

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do

! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments
!--------------------------------------------------------------------
subroutine emf_gyro(marker_num,marker_num_gyro,gc,gyro_phys &
                   ,flp,flp_gyro)
! modified for GK simulation on Fugaku 2022-01-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
! flp(nflp, marker_num); nflp=30, nflp_gyro=7
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0,er,ez,ephi,epara,br,bz,bphi,br0,bz0,bphi0,fld
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::flp(nflp,marker_num) !2015-07-08
      real(8)::flp_gyro(nflp_gyro,marker_num_gyro)
      integer::i,j,k,l,m,n,ia,ja,ka,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      integer::nc,in
      real(8)::rngr1,rngr1_ac

!2015-07-08s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-07-08e

!2020-11-22s
      integer::nvec0
      integer::nmod
      integer,parameter:: NB=320
      real(8):: bbb(NB,8)
      integer::ijk_b(3,NB)
!2020-11-22e

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp parallel
!$omp workshare

!      flp_gyro = 0.0d0

      fld(1,:,:,:) = er(:,:,:)
      fld(2,:,:,:) = ez(:,:,:)
      fld(3,:,:,:) = ephi(:,:,:)
      fld(4,:,:,:) = epara(:,:,:)
      fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
      fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
      fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
!$omp end parallel


!2020-11-22s
      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

      if(lpara.ge.2)then

!$omp parallel private(n,nc,ia,ja,ka,nvec) &
!$omp& private(ar1,ar,az1,az,aphi1,aphi,ijk_b,bbb)
!$omp do
      do l = 1, lpara

        nvec = nvec0 + min(1,nmod/l)
        do m = 1, nvec, NB

        do i=1, min(NB, nvec-m+1)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,nc)        *dphi1) + kphi))
        ar1 = (gyro_phys(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gyro_phys(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,nc)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(i,1) = ar *az *aphi
        bbb(i,2) = ar1*az *aphi
        bbb(i,3) = ar *az1*aphi
        bbb(i,4) = ar1*az1*aphi
        bbb(i,5) = ar *az *aphi1
        bbb(i,6) = ar1*az *aphi1
        bbb(i,7) = ar *az1*aphi1
        bbb(i,8) = ar1*az1*aphi1

        ijk_b(1,i)=ia
        ijk_b(2,i)=ja
        ijk_b(3,i)=ka
        enddo

        do i=1, min(NB, nvec-m+1)
        ia=ijk_b(1,i)
        ja=ijk_b(2,i)
        ka=ijk_b(3,i)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)

          do in = 1, nflp_gyro
          flp_gyro(in,n) = fld(in, ia, ja,  ka  )*bbb(i,1) + fld(in, ia+1,ja,  ka  )*bbb(i,2) &
                         + fld(in, ia, ja+1,ka  )*bbb(i,3) + fld(in, ia+1,ja+1,ka  )*bbb(i,4) &
                         + fld(in, ia, ja,  ka+1)*bbb(i,5) + fld(in, ia+1,ja,  ka+1)*bbb(i,6) &
                         + fld(in, ia, ja+1,ka+1)*bbb(i,7) + fld(in, ia+1,ja+1,ka+1)*bbb(i,8)
          end do
        end do

     end do
     end do
!$omp end parallel

      else

      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do

      do n = 1, marker_num_gyro
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

        do in = 1, nflp_gyro
          flp_gyro(in,n) = fld(in, ia, ja,  ka  )*aaa(1,n) + fld(in, ia+1,ja,  ka  )*aaa(2,n) &
                         + fld(in, ia, ja+1,ka  )*aaa(3,n) + fld(in, ia+1,ja+1,ka  )*aaa(4,n) &
                         + fld(in, ia, ja,  ka+1)*aaa(5,n) + fld(in, ia+1,ja,  ka+1)*aaa(6,n) &
                         + fld(in, ia, ja+1,ka+1)*aaa(7,n) + fld(in, ia+1,ja+1,ka+1)*aaa(8,n)
        end do

      end do

      end if

!$omp parallel do private(rngr1_ac)
      do nc = 1, marker_num
        rngr1_ac = rngr1*gc(7,nc)
        do in = 1, nflp_gyro
          flp(in,nc) =(flp_gyro(in,ngyro*(nc-1)+1) &
                      +flp_gyro(in,ngyro*(nc-1)+2) &
                      +flp_gyro(in,ngyro*(nc-1)+3) &
                      +flp_gyro(in,ngyro*(nc-1)+4) &
                      )*rngr1_ac
        end do
      end do

end subroutine emf_gyro
!--------------------------------------------------------------------
subroutine density_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                       ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! 2022-01-11, for FLR case
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
!2015-09-21s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
!2020-11-22s
      integer::nvec0
      integer::nmod
      integer,parameter:: NB=320
      real(8):: bbb(NB,8)
      integer::ijk_b(3,NB)
!2020-11-22e

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!2020-11-22s

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
      end do

      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

      if(lpara.ge.2)then

!$omp parallel private(n,nc,ia,ja,ka,p0,p1,p2,mu1,nvec) &
!$omp& private(ar1,ar,az1,az,aphi1,aphi,ijk_b,bbb)
!$omp do
      do l = 1, lpara

        nvec = nvec0 + min(1,nmod/l)
        do m = 1, nvec, NB

        do i=1, min(NB, nvec-m+1)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,nc)        *dphi1) + kphi))
        ar1 = (gyro_phys(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gyro_phys(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,nc)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(i,1) = ar *az *aphi
        bbb(i,2) = ar1*az *aphi
        bbb(i,3) = ar *az1*aphi
        bbb(i,4) = ar1*az1*aphi
        bbb(i,5) = ar *az *aphi1
        bbb(i,6) = ar1*az *aphi1
        bbb(i,7) = ar *az1*aphi1
        bbb(i,8) = ar1*az1*aphi1

        ijk_b(1,i)=ia
        ijk_b(2,i)=ja
        ijk_b(3,i)=ka
      enddo

      do i=1, min(NB, nvec-m+1)
        ia=ijk_b(1,i)
        ja=ijk_b(2,i)
        ka=ijk_b(3,i)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + bbb(i,1)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + bbb(i,2)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + bbb(i,3)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + bbb(i,4)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + bbb(i,5)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + bbb(i,6)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + bbb(i,7)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + bbb(i,8)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + bbb(i,1)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + bbb(i,2)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + bbb(i,3)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + bbb(i,4)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + bbb(i,5)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + bbb(i,6)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + bbb(i,7)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + bbb(i,8)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + bbb(i,1)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + bbb(i,2)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + bbb(i,3)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + bbb(i,4)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + bbb(i,5)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + bbb(i,6)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + bbb(i,7)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + bbb(i,8)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + bbb(i,1)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + bbb(i,2)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + bbb(i,3)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + bbb(i,4)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + bbb(i,5)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + bbb(i,6)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + bbb(i,7)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + bbb(i,8)*mu1
      enddo

      end do
      end do
!$omp end parallel

      else
!2020-11-22e


!$omp parallel private(nc,ar1,ar,az1,az,aphi1,aphi)
!poption parallel,schedule(dynamic,1000)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      do n = 1, marker_num_gyro

        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1
      end do

      end if


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
      end do
      end do

      end if


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt4b(dns,mom,ppara,pperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

end subroutine density_gyro
!--------------------------------------------------------------------
subroutine moments_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! 2016-02-04, for FLR case
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!2015-09-21s
      integer::ijk_a(3,marker_each_gyro)
      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::www,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
!2020-11-22s
      integer::nvec0
      integer::nmod
      integer,parameter:: NB=320
      real(8):: bbb(NB,8)
      integer::ijk_b(3,NB)
!2020-11-22e

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
          wqar(i,1,1,k) = 0.0d0
          wqrp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!2020-11-22s

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
      end do

      nvec = marker_num_gyro/lpara
      nvec0 = marker_num_gyro/lpara
      nmod  = mod(marker_num_gyro,lpara)

      if(lpara.ge.2)then

!$omp parallel private(n,nc,ia,ja,ka,p0,p1,p2,mu1,p3,p1mu,nvec) &
!$omp& private(ar1,ar,az1,az,aphi1,aphi,ijk_b,bbb)
!$omp do
      do l = 1, lpara

        nvec = nvec0 + min(1,nmod/l)
        do m = 1, nvec, NB

        do i=1, min(NB, nvec-m+1)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka=max(1,min(lphi-1,int(gc(3,nc)        *dphi1) + kphi))
        ar1 = (gyro_phys(1,n)-grr(ia,ja,ka ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gyro_phys(2,n)-gzz(ia,ja,ka ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,nc)-gphi(ia,ja,ka ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        bbb(i,1) = ar *az *aphi
        bbb(i,2) = ar1*az *aphi
        bbb(i,3) = ar *az1*aphi
        bbb(i,4) = ar1*az1*aphi
        bbb(i,5) = ar *az *aphi1
        bbb(i,6) = ar1*az *aphi1
        bbb(i,7) = ar *az1*aphi1
        bbb(i,8) = ar1*az1*aphi1

        ijk_b(1,i)=ia
        ijk_b(2,i)=ja
        ijk_b(3,i)=ka
      enddo

      do i=1, min(NB, nvec-m+1)
        ia=ijk_b(1,i)
        ja=ijk_b(2,i)
        ka=ijk_b(3,i)
        n = m+i-1 +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + bbb(i,1)*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + bbb(i,2)*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + bbb(i,3)*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + bbb(i,4)*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + bbb(i,5)*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + bbb(i,6)*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + bbb(i,7)*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + bbb(i,8)*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + bbb(i,1)*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + bbb(i,2)*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + bbb(i,3)*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + bbb(i,4)*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + bbb(i,5)*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + bbb(i,6)*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + bbb(i,7)*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + bbb(i,8)*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + bbb(i,1)*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + bbb(i,2)*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + bbb(i,3)*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + bbb(i,4)*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + bbb(i,5)*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + bbb(i,6)*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + bbb(i,7)*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + bbb(i,8)*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + bbb(i,1)*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + bbb(i,2)*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + bbb(i,3)*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + bbb(i,4)*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + bbb(i,5)*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + bbb(i,6)*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + bbb(i,7)*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + bbb(i,8)*mu1

        wqar(ia,  ja,  ka,  l) = wqar(ia,  ja,  ka,  l) + bbb(i,1)*p3
        wqar(ia+1,ja,  ka,  l) = wqar(ia+1,ja,  ka,  l) + bbb(i,2)*p3
        wqar(ia,  ja+1,ka,  l) = wqar(ia,  ja+1,ka,  l) + bbb(i,3)*p3
        wqar(ia+1,ja+1,ka,  l) = wqar(ia+1,ja+1,ka,  l) + bbb(i,4)*p3
        wqar(ia,  ja,  ka+1,l) = wqar(ia,  ja,  ka+1,l) + bbb(i,5)*p3
        wqar(ia+1,ja,  ka+1,l) = wqar(ia+1,ja,  ka+1,l) + bbb(i,6)*p3
        wqar(ia,  ja+1,ka+1,l) = wqar(ia,  ja+1,ka+1,l) + bbb(i,7)*p3
        wqar(ia+1,ja+1,ka+1,l) = wqar(ia+1,ja+1,ka+1,l) + bbb(i,8)*p3

        wqrp(ia,  ja,  ka,  l) = wqrp(ia,  ja,  ka,  l) + bbb(i,1)*p1mu
        wqrp(ia+1,ja,  ka,  l) = wqrp(ia+1,ja,  ka,  l) + bbb(i,2)*p1mu
        wqrp(ia,  ja+1,ka,  l) = wqrp(ia,  ja+1,ka,  l) + bbb(i,3)*p1mu
        wqrp(ia+1,ja+1,ka,  l) = wqrp(ia+1,ja+1,ka,  l) + bbb(i,4)*p1mu
        wqrp(ia,  ja,  ka+1,l) = wqrp(ia,  ja,  ka+1,l) + bbb(i,5)*p1mu
        wqrp(ia+1,ja,  ka+1,l) = wqrp(ia+1,ja,  ka+1,l) + bbb(i,6)*p1mu
        wqrp(ia,  ja+1,ka+1,l) = wqrp(ia,  ja+1,ka+1,l) + bbb(i,7)*p1mu
        wqrp(ia+1,ja+1,ka+1,l) = wqrp(ia+1,ja+1,ka+1,l) + bbb(i,8)*p1mu
      enddo

      end do
      end do
!$omp end parallel

      else
!2020-11-22e


!$omp parallel private(nc,ar1,ar,az1,az,aphi1,aphi)
!poption parallel,schedule(dynamic,1000)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
!$omp end parallel

      do n = 1, marker_num_gyro

        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa(1,n)*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa(2,n)*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa(3,n)*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa(4,n)*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa(5,n)*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa(6,n)*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa(7,n)*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa(8,n)*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa(1,n)*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa(2,n)*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa(3,n)*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa(4,n)*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa(5,n)*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa(6,n)*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa(7,n)*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa(8,n)*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa(1,n)*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa(2,n)*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa(3,n)*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa(4,n)*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa(5,n)*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa(6,n)*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa(7,n)*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa(8,n)*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa(1,n)*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa(2,n)*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa(3,n)*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa(4,n)*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa(5,n)*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa(6,n)*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa(7,n)*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa(8,n)*mu1

        qpara(ia,  ja,  ka  ) = qpara(ia,  ja,  ka  ) + aaa(1,n)*p3
        qpara(ia+1,ja,  ka  ) = qpara(ia+1,ja,  ka  ) + aaa(2,n)*p3
        qpara(ia,  ja+1,ka  ) = qpara(ia,  ja+1,ka  ) + aaa(3,n)*p3
        qpara(ia+1,ja+1,ka  ) = qpara(ia+1,ja+1,ka  ) + aaa(4,n)*p3
        qpara(ia,  ja,  ka+1) = qpara(ia,  ja,  ka+1) + aaa(5,n)*p3
        qpara(ia+1,ja,  ka+1) = qpara(ia+1,ja,  ka+1) + aaa(6,n)*p3
        qpara(ia,  ja+1,ka+1) = qpara(ia,  ja+1,ka+1) + aaa(7,n)*p3
        qpara(ia+1,ja+1,ka+1) = qpara(ia+1,ja+1,ka+1) + aaa(8,n)*p3

        qperp(ia,  ja,  ka  ) = qperp(ia,  ja,  ka  ) + aaa(1,n)*p1mu
        qperp(ia+1,ja,  ka  ) = qperp(ia+1,ja,  ka  ) + aaa(2,n)*p1mu
        qperp(ia,  ja+1,ka  ) = qperp(ia,  ja+1,ka  ) + aaa(3,n)*p1mu
        qperp(ia+1,ja+1,ka  ) = qperp(ia+1,ja+1,ka  ) + aaa(4,n)*p1mu
        qperp(ia,  ja,  ka+1) = qperp(ia,  ja,  ka+1) + aaa(5,n)*p1mu
        qperp(ia+1,ja,  ka+1) = qperp(ia+1,ja,  ka+1) + aaa(6,n)*p1mu
        qperp(ia,  ja+1,ka+1) = qperp(ia,  ja+1,ka+1) + aaa(7,n)*p1mu
        qperp(ia+1,ja+1,ka+1) = qperp(ia+1,ja+1,ka+1) + aaa(8,n)*p1mu

      end do

      end if


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
        qpara(i,1,1) = qpara(i,1,1) + wqar(i,1,1,k)
        qperp(i,1,1) = qperp(i,1,1) + wqrp(i,1,1,k)
      end do
      end do

      end if


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do



! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments_gyro

end module fugaku
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
module xeon6900p
contains
!--------------------------------------------------------------------
subroutine push(marker_num,amassp,ep &
               ,type,temp,valpha,deltav,clambda0,dclambda & !2012-06-17
               ,gc,dgc,v &
               ,cf_pphi,pphi_min,pphi_max &
               ,flp,ispecies,igyro)
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width !2012-06-17
! igyro=0: w/o FLR, igyro=1: w/ FLR
! modified for Subsystem A of Plasma Simulator with Xeon 6900P, 2025-07-11
!   gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use field
      use grid
!      use equi_sol, only:raxis
      use particle, only:nu_krook !2024-04-23
      implicit none

      integer::marker_num,type
      integer::ispecies,igyro
      real(8)::amassp,ep
      real(8)::gc(ngc2,marker_num)
      real(8)::dgc(ngc1,marker_num)
      real(8)::v(marker_num)
      real(8)::cf_pphi(0:lcfpphi),pphi_min,pphi_max !2016-02-04
      real(8)::temp,valpha,deltav
      real(8)::dr1,dz1,dphi1,ep1,amsp1
      integer::n,ia,ia1,ja,ja1,ka,ka1,i
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 !2025-07-11

!2015-06-04s
!      integer::ijk_a(3,marker_each)
!      real(8)::aaa(8,marker_each)
!2015-06-04e

      real(8)::flp(nflp,marker_num),detotal
      real(8)::b2,babse,babs0e,b21,bre,bze,bphie
      real(8)::b1,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi
      real(8)::rhopar,orbpr,orbpz,orbpphi,denom1
      real(8)::wvnmlr,wvnmlz,wvnmlphi
      real(8)::dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2 !2012-08-31
      real(8)::pvpar,w1nmlr,w1nmlz,w1nmlphi
      real(8)::psinrm,pactive,prof,dprofdpsi,energy0,pphi_n,rminor,bmax
      real(8)::dpphi_n,vpara,vpara0,dvpara,sigma
      real(8)::vlcpart,dvlcpart,vnrm,sd_factor
      real(8)::sqr_pi1
      real(8)::nudt,coef,vrat !2016-01-09
      real(8)::nu_krook_dt !2024-04-23

      integer::kr,kz,kphi
      real(8)::ma_mi_r
      integer::kfl_start,kfl

      real(8)::pt_factor,energy,clambda0,dclambda,clambda(marker_each) !2012-06-17
      real(8)::dwpsi(marker_each),dwenrc(marker_each) !2015-06-23
!      real(8)::psip(marker_each)
!      real(8)::dpsi_dr(marker_each),dpsi_dz(marker_each),dpsi_dphi(marker_each)
      real(8)::bphi1e(marker_each) !2016-01-09

      integer,parameter::nblkp=1024 !NEC
!2021-01-11s
!      integer::ijk_a(nblkp,3)
!      real(8)::aaa(nblkp,8)
!      integer::nn,nsta,nend,ivect
      integer::nn,nsta,nend !2025-07-11
!2021-01-11e


! time derivative of particle position and velocity

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/ep
      amsp1 = 1.0d0/amassp
      sqr_pi1=1.0d0/sqrt(pi)

      nu_krook_dt = nu_krook * dt !2024-04-23

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      if(igyro.eq.0)then
        kfl_start = 1
      else
        kfl_start = nflp_gyro + 1
      end if

!      call ftrace_region_begin('push0')

!$omp parallel
      if(igyro.eq.0)then !w/o FLR
!$omp workshare
        fld(1,:,:,:) = er(:,:,:)
        fld(2,:,:,:) = ez(:,:,:)
        fld(3,:,:,:) = ephi(:,:,:)
        fld(4,:,:,:) = epara(:,:,:)
        fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
        fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
        fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
      end if

!2025-02-05      
!$omp workshare
      fld(11,:,:,:)= gradbr(:,:,:)
      fld(12,:,:,:)= gradbz(:,:,:)
      fld(13,:,:,:)= gradbphi(:,:,:)
      fld(14,:,:,:)= curvbr(:,:,:)
      fld(15,:,:,:)= curvbz(:,:,:)
      fld(16,:,:,:)= curvbphi(:,:,:)
!$omp end workshare

      if(ispecies.eq.0)then
!$omp workshare
        fld(23,:,:,:)= dns_e0(:,:,:)
        fld(24,:,:,:)= dns_e0_r(:,:,:)
        fld(25,:,:,:)= dns_e0_z(:,:,:)
        fld(26,:,:,:)= dns_e0_phi(:,:,:)
        fld(27,:,:,:)= temp_e0(:,:,:)
        fld(28,:,:,:)= temp_e0_r(:,:,:)
        fld(29,:,:,:)= temp_e0_z(:,:,:)
        fld(30,:,:,:)= temp_e0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.1)then
!$omp workshare
        fld(23,:,:,:)= dns_i0(:,:,:)
        fld(24,:,:,:)= dns_i0_r(:,:,:)
        fld(25,:,:,:)= dns_i0_z(:,:,:)
        fld(26,:,:,:)= dns_i0_phi(:,:,:)
        fld(27,:,:,:)= temp_i0(:,:,:)
        fld(28,:,:,:)= temp_i0_r(:,:,:)
        fld(29,:,:,:)= temp_i0_z(:,:,:)
        fld(30,:,:,:)= temp_i0_phi(:,:,:)
!$omp end workshare
      else if(ispecies.eq.2)then
!$omp workshare
        fld(23,:,:,:)= dns_a0(:,:,:)
        fld(24,:,:,:)= dns_a0_r(:,:,:)
        fld(25,:,:,:)= dns_a0_z(:,:,:)
        fld(26,:,:,:)= dns_a0_phi(:,:,:)
        fld(27,:,:,:)= temp_a0(:,:,:)
        fld(28,:,:,:)= temp_a0_r(:,:,:)
        fld(29,:,:,:)= temp_a0_z(:,:,:)
        fld(30,:,:,:)= temp_a0_phi(:,:,:)
!$omp end workshare
      end if
!$omp end parallel

!      call ftrace_region_end('push0')

! !$omp parallel private(nsta,nend,n,ivect,kfl,ijk_a,ia,ja,ka &
!$omp parallel private(nsta,nend,n,kfl,ia,ja,ka & !2025-07-11
! !$omp& ,aaa,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 & !2025-07-11
!$omp& ,bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a &
!$omp& ,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi &
!$omp& ,wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar2,dppar1,pvpar &
!$omp& ,w1nmlr,w1nmlz,w1nmlphi,detotal,energy &
!$omp& ,rminor,bmax,energy0,sigma,vpara0,vpara,dvpara &
!$omp& ,pphi_n,dpphi_n,prof,dprofdpsi &
!$omp& ,vlcpart,dvlcpart,vnrm,sd_factor,pt_factor,nudt,vrat,coef)
!$omp do schedule(dynamic,1000)
      do nn = 1, marker_num, nblkp
        nsta = nn
        nend = min(nn+nblkp-1,marker_num)

!      call ftrace_region_begin('push1')

!2025-07-11s
      do n = nsta, nend
        ia = max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! fields at each particle position
! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em

!      call ftrace_region_end('push1')
!      call ftrace_region_begin('push2')

        do kfl = kfl_start, nflp
        flp(kfl,n) = fld(kfl, ia, ja,  ka  )*aaa1 + fld(kfl, ia+1,ja,  ka  )*aaa2 &
                   + fld(kfl, ia, ja+1,ka  )*aaa3 + fld(kfl, ia+1,ja+1,ka  )*aaa4 &
                   + fld(kfl, ia, ja,  ka+1)*aaa5 + fld(kfl, ia+1,ja,  ka+1)*aaa6 &
                   + fld(kfl, ia, ja+1,ka+1)*aaa7 + fld(kfl, ia+1,ja+1,ka+1)*aaa8
        end do

      end do
!2025-07-11e

!      call ftrace_region_end('push2')
!      call ftrace_region_begin('push3')

      do n = nsta, nend

! flp(5:7,n): delta_br(z,phi)
        bre = flp(5,n) + flp(8,n)
        bze = flp(6,n) + flp(9,n)
        bphie = flp(7,n) + flp(10,n)

        b2  = bre**2 + bze**2 + bphie**2
        babse= max(eps_b, sqrt(b2) )
        babs0e= max(eps_b, sqrt(flp(8,n)**2 + flp(9,n)**2 + flp(10,n)**2) )
        b1 = 1.0d0/babse
        b21= 1.0d0/b2
        br1a = bre*b1
        bz1a = bze*b1
        bphi1a = bphie*b1
        bphi1e(n) = bphi1a !2016-02-4

        b10 = 1.0d0/babs0e
        br10 = flp(8,n)*b10
        bz10 = flp(9,n)*b10
        bphi10 = flp(10,n)*b10

        dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
        dbpr  = br1a  - br10*dbpar
        dbpz  = bz1a  - bz10*dbpar
        dbpphi= bphi1a- bphi10*dbpar

! guiding center motion

        rhopar = gc(4,n)*ep1*b1

        denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*flp(14,n) + bz1a*flp(15,n) + bphi1a*flp(16,n)))

        orbpr = (br1a + rhopar*flp(14,n))*denom1
        orbpz = (bz1a + rhopar*flp(15,n))*denom1
        orbpphi = (bphi1a + rhopar*flp(16,n))*denom1

! e x b drift

        wvnmlr = (flp(3,n)*bze-flp(2,n)*bphie)*b21*denom1
        wvnmlz = (flp(1,n)*bphie-flp(3,n)*bre)*b21*denom1
        wvnmlphi = (flp(2,n)*bre-flp(1,n)*bze)*b21*denom1

! grad-b drift

        dgrdbr = gc(5,n)*(bphie*flp(12,n) - bze*flp(13,n))*ep1*b21*denom1
        dgrdbz = gc(5,n)*(bre*flp(13,n) - bphie*flp(11,n))*ep1*b21*denom1
        dgrdbphi = gc(5,n)*(bze*flp(11,n) - bre*flp(12,n))*ep1*b21*denom1

! mirror force

        dppar =-gc(5,n)*( flp(11,n)*orbpr &
                      + flp(12,n)*orbpz &
                      + flp(13,n)*orbpphi &
                      )*dt

!2012-08-31
        dppar2=-gc(5,n)*( flp(11,n)*dbpr*denom1 &
                      + flp(12,n)*dbpz*denom1 &
                      + flp(13,n)*orbpphi &
                      )*dt
!2012-08-31 end

! aceeleration due to electric field and curvature drift

!2012-07-07
        dppar1 = ep*((flp(1,n)*flp(14,n) + flp(2,n)*flp(15,n) + flp(3,n)*flp(16,n) &
                      )*rhopar &
                    + flp(4,n) &
                     )*dt*denom1
!2012-07-07 end

! total drift velocity

        pvpar = gc(4,n)*amsp1
        dgc(1,n) = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*gc(7,n)
        dgc(2,n) = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*gc(7,n)
        dgc(3,n) = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/gc(1,n)*gc(7,n)
        dgc(4,n) =(dppar + dppar1)*gc(7,n)

! temporal evolution of weight of high-energy ion particle

        w1nmlr = wvnmlr + pvpar*dbpr*denom1
        w1nmlz = wvnmlz + pvpar*dbpz*denom1
        w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

        dgc(8,n) =(ep*(w1nmlr*flp(18,n) + w1nmlz*flp(19,n) + w1nmlphi*flp(20,n))*dt &
                  + bphi1a*(w1nmlr*gc(4,n)*dt + gc(1,n)*(dppar1 + dppar2) ) & !2012-08-31
                  )*gc(7,n)

        detotal =(  ep*(flp(1,n)*dgrdbr + flp(2,n)*dgrdbz + flp(3,n)*dgrdbphi)*dt &
                + dppar1*pvpar )*gc(7,n) &
! the following term considers 'mu* v * grad(B0 - B)', 2025-04-04
                + gc(5,n)*(dgc(1,n)*(flp(31,n)-flp(11,n) ) &
                          +dgc(2,n)*(flp(32,n)-flp(12,n) ) &
                          +dgc(3,n)*(flp(33,n)-flp(13,n) )*gc(1,n) &
                          )
!2025-04-27s
        energy0 = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babs0e)
        clambda(n) = gc(5,n)*b0/energy0
        v(n) = sqrt(2.0d0*energy0*amsp1)

!        energy = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babse)
!        clambda(n) = gc(5,n)*b0/energy
!        v(n) = sqrt(2.0d0*energy*amsp1)
!2025-04-27e

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
! f0 = f_nrml*prof(psinrm)/(v**3 + flp(21,n)**3)*0.50*erfc((v(n)-valpha)/deltav)

!        rminor = sqrt( (gc(1,n)-raxis)**2 &
!                     + ((gc(2,n)-0.50d0*zleng) )**2 &
!                     )
!        bmax = b0*raxis/(raxis-rminor)
!        energy0 = 0.50d0*amsp1*gc(4,n)**2 + gc(5,n)*babs0e
!        sigma = 0.50d0*(1.0d0 + sign(1.0d0, energy0-gc(5,n)*bmax) ) &
!                      *sign(1.0d0,gc(4,n) )
!        vpara0 = sqrt(2.0d0*(energy0-gc(5,n)*bmin)*amsp1)
!        vpara = vpara0*sigma
!        dvpara = sigma/vpara0*gc(4,n)*dppar1*amsp1**2

!        pphi_n = gc(8,n) - amassp*raxis*vpara
!        dpphi_n= dgc(8,n) - amassp*raxis*dvpara

!        prof = exp(pphi_n/(ep*psimax*0.37d0) )
!        dprofdpsi = prof/(ep*psimax*0.37d0)

!        dwpsi(n) = dpphi_n*dprofdpsi*gc(10,n)
!        dwenrc(n)= detotal/(amassp*v(n) )*prof*gc(10,n)

!2016-08-05s
        dwpsi(n) = ( w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n) &
                    +(w1nmlr*flp(28,n) + w1nmlz*flp(29,n) + w1nmlphi*flp(30,n) ) &
                    *0.50d0*(amassp*v(n)**2/flp(27,n) - 3.0d0)*flp(23,n)/flp(27,n) &
                   )*dt*gc(7,n)*gc(10,n)

!        dwpsi(n) = (w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n))*dt & !2016-01-09
!                   *gc(7,n)*gc(10,n)
!2016-08-05e

        dwenrc(n)= detotal/(amassp*v(n) )*flp(23,n)*gc(10,n) !2016-01-09

      end do

!      call ftrace_region_end('push3')
!      call ftrace_region_begin('push4')

      if(type.eq.0)then

        do n = nsta, nend
!2016-08-05s
          vlcpart = exp(-0.50d0*amassp*v(n)**2/flp(27,n) )*flp(27,n)**(-1.5d0) !2013-07-17
          dvlcpart = -amassp*v(n)/flp(27,n)*vlcpart 
!          vlcpart = exp(-0.50d0*amassp*v(n)**2/temp)
!          dvlcpart = -amassp*v(n)/temp*vlcpart 
!2016-08-05e
          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

      else if(type.eq.1.or.type.eq.2)then

        do n = nsta, nend
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          vlcpart = 0.50d0*erfc(vnrm)*sd_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav &
                     )*sd_factor

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

!2012-06-17
      else if(type.eq.3)then

        do n = nsta, nend
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          pt_factor = exp(-(clambda(n)-clambda0)**2/dclambda**2)

          vlcpart = 0.50d0*erfc(vnrm)*sd_factor*pt_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                     )*sd_factor &
                  + 4.0d0*vlcpart*clambda(n)*(clambda(n)-clambda0) &
                         /(v(n)*dclambda**2)

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do
!2012-06-17 end

      end if

! slowing down
      if(type.eq.-5)then
        do n = nsta, nend
            dgc(6,n) = 0.0d0 !full-f
            nudt = flp(22,n)*dt*gc(7,n)
            vrat = flp(21,n)/v(n)
            coef =(1.0d0 + vrat**3)*nudt
            dgc(10,n) =-3.0d0*nudt*gc(10,n)
            dgc(5,n)= -2.0d0*gc(5,n)*coef
            dgc(4,n) = dgc(4,n)- gc(4,n)*coef
            dgc(8,n) = dgc(8,n) - gc(4,n)*coef*gc(1,n)*bphi1e(n)
        end do
      end if

!      call ftrace_region_end('push4')

      end do !nn
!$omp end parallel

end subroutine push
!--------------------------------------------------------------------
subroutine density(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! calculate pressure
! modified for Subsystem A of Plasma Simulator with Xeon 6900P, 2025-07-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
!      integer::ijk_a(3,marker_each)
!      real(8)::aaa(8,marker_each)
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 !2025-07-11
      real(8)::vol,cwwa,cwwc
      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1
      integer::n_min,n_max !2013-05-22
      integer::nvec0
      integer::nmod

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then

!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
      end do

!2025-07-11s      
      if(lpara.ge.2)then

        nvec = marker_num/lpara
        nvec0 = marker_num/lpara
        nmod  = mod(marker_num,lpara)

!$omp parallel private(nvec,l,m,n,p0,p1,p2,mu1 &
!$omp& ,ia,ja,ka,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)

        ia = max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa1*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa2*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa3*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa4*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa5*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa6*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa7*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa8*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa1*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa2*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa3*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa4*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa5*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa6*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa7*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa8*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa1*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa2*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa3*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa4*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa5*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa6*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa7*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa8*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa1*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa2*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa3*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa4*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa5*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa6*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa7*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa8*mu1
      end do
      end do
!$omp end parallel


      else

      do n = 1, marker_num
        ia = max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1
        
        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa1*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa2*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa3*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa4*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa5*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa6*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa7*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa8*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa1*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa2*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa3*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa4*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa5*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa6*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa7*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa8*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa1*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa2*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa3*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa4*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa5*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa6*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa7*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa8*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa1*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa2*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa3*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa4*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa5*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa6*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa7*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa8*mu1
      end do

      end if
!2025-07-11e

      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
      end do
      end do

      end if

!2016-12-24s

! smoothing
      cwwa = 0.5d0
!      cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
      call periodic_particle_mlt4b(dns,mom,ppara,pperp)
!      call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18
      call partsm1wopf(dns,cwwa)
      call partsm1wopf(mom,cwwa)

      call partsm1wopf(ppara,cwwa)
      call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do

!2016-12-24e


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      end if


!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine density
!--------------------------------------------------------------------
subroutine moments(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! calculate pressure
! modified for Subsystem A of Plasma Simulator with Xeon 6900P, 2025-07-11
! 2016-01-09, modified similar to subroutine density
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:marker_each_gyro
      implicit none

      integer::marker_num,nvec
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!2015-09-21s
!      integer::ijk_a(3,marker_each_gyro)
!      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 !2025-07-11
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      integer::nvec0
      integer::nmod

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
          wqar(i,1,1,k) = 0.0d0
          wqrp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
      end do

!2025-07-11s      
      if(lpara.ge.2)then

        nvec = marker_num/lpara
        nvec0 = marker_num/lpara
        nmod  = mod(marker_num,lpara)

!$omp parallel private(nvec,l,m,n,p0,p1,p2,mu1,p3,p1mu &
!$omp& ,ia,ja,ka,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)

        ia = max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa1*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa2*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa3*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa4*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa5*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa6*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa7*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa8*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa1*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa2*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa3*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa4*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa5*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa6*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa7*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa8*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa1*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa2*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa3*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa4*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa5*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa6*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa7*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa8*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa1*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa2*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa3*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa4*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa5*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa6*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa7*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa8*mu1

        wqar(ia,  ja,  ka,  l) = wqar(ia,  ja,  ka,  l) + aaa1*p3
        wqar(ia+1,ja,  ka,  l) = wqar(ia+1,ja,  ka,  l) + aaa2*p3
        wqar(ia,  ja+1,ka,  l) = wqar(ia,  ja+1,ka,  l) + aaa3*p3
        wqar(ia+1,ja+1,ka,  l) = wqar(ia+1,ja+1,ka,  l) + aaa4*p3
        wqar(ia,  ja,  ka+1,l) = wqar(ia,  ja,  ka+1,l) + aaa5*p3
        wqar(ia+1,ja,  ka+1,l) = wqar(ia+1,ja,  ka+1,l) + aaa6*p3
        wqar(ia,  ja+1,ka+1,l) = wqar(ia,  ja+1,ka+1,l) + aaa7*p3
        wqar(ia+1,ja+1,ka+1,l) = wqar(ia+1,ja+1,ka+1,l) + aaa8*p3

        wqrp(ia,  ja,  ka,  l) = wqrp(ia,  ja,  ka,  l) + aaa1*p1mu
        wqrp(ia+1,ja,  ka,  l) = wqrp(ia+1,ja,  ka,  l) + aaa2*p1mu
        wqrp(ia,  ja+1,ka,  l) = wqrp(ia,  ja+1,ka,  l) + aaa3*p1mu
        wqrp(ia+1,ja+1,ka,  l) = wqrp(ia+1,ja+1,ka,  l) + aaa4*p1mu
        wqrp(ia,  ja,  ka+1,l) = wqrp(ia,  ja,  ka+1,l) + aaa5*p1mu
        wqrp(ia+1,ja,  ka+1,l) = wqrp(ia+1,ja,  ka+1,l) + aaa6*p1mu
        wqrp(ia,  ja+1,ka+1,l) = wqrp(ia,  ja+1,ka+1,l) + aaa7*p1mu
        wqrp(ia+1,ja+1,ka+1,l) = wqrp(ia+1,ja+1,ka+1,l) + aaa8*p1mu
      end do
      end do
!$omp end parallel

      else

      do n = 1, marker_num
        ia = max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1
        
        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa1*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa2*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa3*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa4*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa5*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa6*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa7*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa8*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa1*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa2*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa3*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa4*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa5*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa6*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa7*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa8*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa1*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa2*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa3*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa4*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa5*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa6*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa7*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa8*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa1*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa2*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa3*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa4*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa5*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa6*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa7*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa8*mu1

        qpara(ia,  ja,  ka  ) = qpara(ia,  ja,  ka  ) + aaa1*p3
        qpara(ia+1,ja,  ka  ) = qpara(ia+1,ja,  ka  ) + aaa2*p3
        qpara(ia,  ja+1,ka  ) = qpara(ia,  ja+1,ka  ) + aaa3*p3
        qpara(ia+1,ja+1,ka  ) = qpara(ia+1,ja+1,ka  ) + aaa4*p3
        qpara(ia,  ja,  ka+1) = qpara(ia,  ja,  ka+1) + aaa5*p3
        qpara(ia+1,ja,  ka+1) = qpara(ia+1,ja,  ka+1) + aaa6*p3
        qpara(ia,  ja+1,ka+1) = qpara(ia,  ja+1,ka+1) + aaa7*p3
        qpara(ia+1,ja+1,ka+1) = qpara(ia+1,ja+1,ka+1) + aaa8*p3

        qperp(ia,  ja,  ka  ) = qperp(ia,  ja,  ka  ) + aaa1*p1mu
        qperp(ia+1,ja,  ka  ) = qperp(ia+1,ja,  ka  ) + aaa2*p1mu
        qperp(ia,  ja+1,ka  ) = qperp(ia,  ja+1,ka  ) + aaa3*p1mu
        qperp(ia+1,ja+1,ka  ) = qperp(ia+1,ja+1,ka  ) + aaa4*p1mu
        qperp(ia,  ja,  ka+1) = qperp(ia,  ja,  ka+1) + aaa5*p1mu
        qperp(ia+1,ja,  ka+1) = qperp(ia+1,ja,  ka+1) + aaa6*p1mu
        qperp(ia,  ja+1,ka+1) = qperp(ia,  ja+1,ka+1) + aaa7*p1mu
        qperp(ia+1,ja+1,ka+1) = qperp(ia+1,ja+1,ka+1) + aaa8*p1mu
      end do

      end if
!2025-07-11e

      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
        qpara(i,1,1) = qpara(i,1,1) + wqar(i,1,1,k)
        qperp(i,1,1) = qperp(i,1,1) + wqrp(i,1,1,k)
      end do
      end do

      end if

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
!       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do

! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments
!--------------------------------------------------------------------
subroutine emf_gyro(marker_num,marker_num_gyro,gc,gyro_phys &
                   ,flp,flp_gyro)
! modified for GK simulation on Fugaku 2022-01-11
! modified for Subsystem A of Plasma Simulator with Xeon 6900P, 2025-07-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
! flp(nflp, marker_num); nflp=30, nflp_gyro=7
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0,er,ez,ephi,epara,br,bz,bphi,br0,bz0,bphi0,fld
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::flp(nflp,marker_num) !2015-07-08
      real(8)::flp_gyro(nflp_gyro,marker_num_gyro)
      integer::i,j,k,l,m,n,ia,ja,ka,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 !2025-07-11
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      integer::nc,in
      real(8)::rngr1,rngr1_ac
      integer::nvec0
      integer::nmod

!2015-07-08s
!      integer::ijk_a(3,marker_each_gyro)
!      real(8)::aaa(8,marker_each_gyro)
!2015-07-08e

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r


!$omp parallel
!$omp workshare

! for subroutine extract_em

!      flp_gyro = 0.0d0

      fld(1,:,:,:) = er(:,:,:)
      fld(2,:,:,:) = ez(:,:,:)
      fld(3,:,:,:) = ephi(:,:,:)
      fld(4,:,:,:) = epara(:,:,:)
      fld(5,:,:,:) = br(:,:,:) - br0(:,:,:)
      fld(6,:,:,:) = bz(:,:,:) - bz0(:,:,:)
      fld(7,:,:,:) = bphi(:,:,:) - bphi0(:,:,:)
!$omp end workshare
!$omp end parallel

!2025-07-11s
!$omp parallel private(n,nc,in,ia,ja,ka,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do schedule(dynamic,1000)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1

        ia = max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

        do in = 1, nflp_gyro
          flp_gyro(in,n) = fld(in, ia, ja,  ka  )*aaa1 + fld(in, ia+1,ja,  ka  )*aaa2 &
                         + fld(in, ia, ja+1,ka  )*aaa3 + fld(in, ia+1,ja+1,ka  )*aaa4 &
                         + fld(in, ia, ja,  ka+1)*aaa5 + fld(in, ia+1,ja,  ka+1)*aaa6 &
                         + fld(in, ia, ja+1,ka+1)*aaa7 + fld(in, ia+1,ja+1,ka+1)*aaa8
        end do

      end do
!$omp end parallel
!2025-07-11e

!$omp parallel do private(rngr1_ac,in)
      do nc = 1, marker_num
        rngr1_ac = rngr1*gc(7,nc)
        do in = 1, nflp_gyro
          flp(in,nc) =(flp_gyro(in,ngyro*(nc-1)+1) &
                      +flp_gyro(in,ngyro*(nc-1)+2) &
                      +flp_gyro(in,ngyro*(nc-1)+3) &
                      +flp_gyro(in,ngyro*(nc-1)+4) &
                      )*rngr1_ac
        end do
      end do

end subroutine emf_gyro
!--------------------------------------------------------------------
subroutine density_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                       ,dns,mom,ppara,pperp,dns0,mom0,ppara0,pperp0)
! 2022-01-11, for FLR case
! modified for Subsystem A of Plasma Simulator with Xeon 6900P, 2025-07-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
!2015-09-21s
!      integer::ijk_a(3,marker_each_gyro)
!      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 !2025-07-11
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
      integer::nvec0
      integer::nmod

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
      end do

!2025-07-11s
      if(lpara.ge.2)then
        nvec = marker_num_gyro/lpara
        nvec0 = marker_num_gyro/lpara
        nmod  = mod(marker_num_gyro,lpara)

!$omp parallel private(nvec,l,m,n,nc,p0,p1,p2,mu1 &
!$omp& ,ia,ja,ka,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia = max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa1*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa2*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa3*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa4*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa5*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa6*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa7*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa8*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa1*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa2*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa3*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa4*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa5*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa6*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa7*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa8*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa1*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa2*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa3*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa4*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa5*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa6*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa7*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa8*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa1*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa2*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa3*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa4*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa5*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa6*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa7*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa8*mu1
      end do
      end do
!$omp end parallel

      else

      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1

        ia = max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa1*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa2*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa3*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa4*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa5*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa6*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa7*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa8*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa1*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa2*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa3*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa4*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa5*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa6*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa7*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa8*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa1*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa2*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa3*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa4*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa5*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa6*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa7*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa8*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa1*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa2*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa3*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa4*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa5*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa6*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa7*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa8*mu1
      end do

      end if
!2025-07-11e


      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
      end do
      end do

      end if


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt4b(dns,mom,ppara,pperp)
!       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)
      
! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

end subroutine density_gyro
!--------------------------------------------------------------------
subroutine moments_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! 2016-02-04, for FLR case
! modified for Subsystem A of Plasma Simulator with Xeon 6900P, 2025-07-11
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
      real(8)::wdns(lr,lz,lphi,lpara),wmom(lr,lz,lphi,lpara)
      real(8)::wpar(lr,lz,lphi,lpara),wprp(lr,lz,lphi,lpara)
      real(8)::wqar(lr,lz,lphi,lpara),wqrp(lr,lz,lphi,lpara)
!2015-09-21s
!      integer::ijk_a(3,marker_each_gyro)
!      real(8)::aaa(8,marker_each_gyro)
!2015-09-21e
      integer::i,j,k,l,m,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8 !2025-07-11e
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
      integer::nvec0
      integer::nmod

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      if(lpara.ge.2)then
!$omp parallel do
      do k = 1, lpara
        do i = 1, lrzphi
          wdns(i,1,1,k) = 0.0d0
          wmom(i,1,1,k) = 0.0d0
          wpar(i,1,1,k) = 0.0d0
          wprp(i,1,1,k) = 0.0d0
          wqar(i,1,1,k) = 0.0d0
          wqrp(i,1,1,k) = 0.0d0
        end do
      end do

      end if

!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
      end do

!2025-07-11s
      if(lpara.ge.2)then
        nvec = marker_num_gyro/lpara
        nvec0 = marker_num_gyro/lpara
        nmod  = mod(marker_num_gyro,lpara)

!$omp parallel private(nvec,l,m,n,nc,p0,p1,p2,mu1,p3,p1mu &
!$omp& ,ia,ja,ka,ar1,ar,az1,az,aphi1,aphi &
!$omp& ,aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
!$omp do
      do l = 1, lpara
        nvec = nvec0 + min(1,nmod/l)
      do m = 1, nvec
        n = m +  nvec0*(l-1) + min(l-1,nmod)
        nc =(n-1)/ngyro + 1

        ia = max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        wdns(ia,  ja,  ka,  l) = wdns(ia,  ja,  ka,  l) + aaa1*p0
        wdns(ia+1,ja,  ka,  l) = wdns(ia+1,ja,  ka,  l) + aaa2*p0
        wdns(ia,  ja+1,ka,  l) = wdns(ia,  ja+1,ka,  l) + aaa3*p0
        wdns(ia+1,ja+1,ka,  l) = wdns(ia+1,ja+1,ka,  l) + aaa4*p0
        wdns(ia,  ja,  ka+1,l) = wdns(ia,  ja,  ka+1,l) + aaa5*p0
        wdns(ia+1,ja,  ka+1,l) = wdns(ia+1,ja,  ka+1,l) + aaa6*p0
        wdns(ia,  ja+1,ka+1,l) = wdns(ia,  ja+1,ka+1,l) + aaa7*p0
        wdns(ia+1,ja+1,ka+1,l) = wdns(ia+1,ja+1,ka+1,l) + aaa8*p0

        wmom(ia,  ja,  ka,  l) = wmom(ia,  ja,  ka,  l) + aaa1*p1
        wmom(ia+1,ja,  ka,  l) = wmom(ia+1,ja,  ka,  l) + aaa2*p1
        wmom(ia,  ja+1,ka,  l) = wmom(ia,  ja+1,ka,  l) + aaa3*p1
        wmom(ia+1,ja+1,ka,  l) = wmom(ia+1,ja+1,ka,  l) + aaa4*p1
        wmom(ia,  ja,  ka+1,l) = wmom(ia,  ja,  ka+1,l) + aaa5*p1
        wmom(ia+1,ja,  ka+1,l) = wmom(ia+1,ja,  ka+1,l) + aaa6*p1
        wmom(ia,  ja+1,ka+1,l) = wmom(ia,  ja+1,ka+1,l) + aaa7*p1
        wmom(ia+1,ja+1,ka+1,l) = wmom(ia+1,ja+1,ka+1,l) + aaa8*p1

        wpar(ia,  ja,  ka,  l) = wpar(ia,  ja,  ka,  l) + aaa1*p2
        wpar(ia+1,ja,  ka,  l) = wpar(ia+1,ja,  ka,  l) + aaa2*p2
        wpar(ia,  ja+1,ka,  l) = wpar(ia,  ja+1,ka,  l) + aaa3*p2
        wpar(ia+1,ja+1,ka,  l) = wpar(ia+1,ja+1,ka,  l) + aaa4*p2
        wpar(ia,  ja,  ka+1,l) = wpar(ia,  ja,  ka+1,l) + aaa5*p2
        wpar(ia+1,ja,  ka+1,l) = wpar(ia+1,ja,  ka+1,l) + aaa6*p2
        wpar(ia,  ja+1,ka+1,l) = wpar(ia,  ja+1,ka+1,l) + aaa7*p2
        wpar(ia+1,ja+1,ka+1,l) = wpar(ia+1,ja+1,ka+1,l) + aaa8*p2

        wprp(ia,  ja,  ka,  l) = wprp(ia,  ja,  ka,  l) + aaa1*mu1
        wprp(ia+1,ja,  ka,  l) = wprp(ia+1,ja,  ka,  l) + aaa2*mu1
        wprp(ia,  ja+1,ka,  l) = wprp(ia,  ja+1,ka,  l) + aaa3*mu1
        wprp(ia+1,ja+1,ka,  l) = wprp(ia+1,ja+1,ka,  l) + aaa4*mu1
        wprp(ia,  ja,  ka+1,l) = wprp(ia,  ja,  ka+1,l) + aaa5*mu1
        wprp(ia+1,ja,  ka+1,l) = wprp(ia+1,ja,  ka+1,l) + aaa6*mu1
        wprp(ia,  ja+1,ka+1,l) = wprp(ia,  ja+1,ka+1,l) + aaa7*mu1
        wprp(ia+1,ja+1,ka+1,l) = wprp(ia+1,ja+1,ka+1,l) + aaa8*mu1

        wqar(ia,  ja,  ka,  l) = wqar(ia,  ja,  ka,  l) + aaa1*p3
        wqar(ia+1,ja,  ka,  l) = wqar(ia+1,ja,  ka,  l) + aaa2*p3
        wqar(ia,  ja+1,ka,  l) = wqar(ia,  ja+1,ka,  l) + aaa3*p3
        wqar(ia+1,ja+1,ka,  l) = wqar(ia+1,ja+1,ka,  l) + aaa4*p3
        wqar(ia,  ja,  ka+1,l) = wqar(ia,  ja,  ka+1,l) + aaa5*p3
        wqar(ia+1,ja,  ka+1,l) = wqar(ia+1,ja,  ka+1,l) + aaa6*p3
        wqar(ia,  ja+1,ka+1,l) = wqar(ia,  ja+1,ka+1,l) + aaa7*p3
        wqar(ia+1,ja+1,ka+1,l) = wqar(ia+1,ja+1,ka+1,l) + aaa8*p3

        wqrp(ia,  ja,  ka,  l) = wqrp(ia,  ja,  ka,  l) + aaa1*p1mu
        wqrp(ia+1,ja,  ka,  l) = wqrp(ia+1,ja,  ka,  l) + aaa2*p1mu
        wqrp(ia,  ja+1,ka,  l) = wqrp(ia,  ja+1,ka,  l) + aaa3*p1mu
        wqrp(ia+1,ja+1,ka,  l) = wqrp(ia+1,ja+1,ka,  l) + aaa4*p1mu
        wqrp(ia,  ja,  ka+1,l) = wqrp(ia,  ja,  ka+1,l) + aaa5*p1mu
        wqrp(ia+1,ja,  ka+1,l) = wqrp(ia+1,ja,  ka+1,l) + aaa6*p1mu
        wqrp(ia,  ja+1,ka+1,l) = wqrp(ia,  ja+1,ka+1,l) + aaa7*p1mu
        wqrp(ia+1,ja+1,ka+1,l) = wqrp(ia+1,ja+1,ka+1,l) + aaa8*p1mu

      end do
      end do
!$omp end parallel

      else

      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1

        ia = max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) + aaa1*p0
        dns(ia+1,ja,  ka  ) = dns(ia+1,ja,  ka  ) + aaa2*p0
        dns(ia,  ja+1,ka  ) = dns(ia,  ja+1,ka  ) + aaa3*p0
        dns(ia+1,ja+1,ka  ) = dns(ia+1,ja+1,ka  ) + aaa4*p0
        dns(ia,  ja,  ka+1) = dns(ia,  ja,  ka+1) + aaa5*p0
        dns(ia+1,ja,  ka+1) = dns(ia+1,ja,  ka+1) + aaa6*p0
        dns(ia,  ja+1,ka+1) = dns(ia,  ja+1,ka+1) + aaa7*p0
        dns(ia+1,ja+1,ka+1) = dns(ia+1,ja+1,ka+1) + aaa8*p0

        mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) + aaa1*p1
        mom(ia+1,ja,  ka  ) = mom(ia+1,ja,  ka  ) + aaa2*p1
        mom(ia,  ja+1,ka  ) = mom(ia,  ja+1,ka  ) + aaa3*p1
        mom(ia+1,ja+1,ka  ) = mom(ia+1,ja+1,ka  ) + aaa4*p1
        mom(ia,  ja,  ka+1) = mom(ia,  ja,  ka+1) + aaa5*p1
        mom(ia+1,ja,  ka+1) = mom(ia+1,ja,  ka+1) + aaa6*p1
        mom(ia,  ja+1,ka+1) = mom(ia,  ja+1,ka+1) + aaa7*p1
        mom(ia+1,ja+1,ka+1) = mom(ia+1,ja+1,ka+1) + aaa8*p1

        ppara(ia,  ja,  ka  ) = ppara(ia,  ja,  ka  ) + aaa1*p2
        ppara(ia+1,ja,  ka  ) = ppara(ia+1,ja,  ka  ) + aaa2*p2
        ppara(ia,  ja+1,ka  ) = ppara(ia,  ja+1,ka  ) + aaa3*p2
        ppara(ia+1,ja+1,ka  ) = ppara(ia+1,ja+1,ka  ) + aaa4*p2
        ppara(ia,  ja,  ka+1) = ppara(ia,  ja,  ka+1) + aaa5*p2
        ppara(ia+1,ja,  ka+1) = ppara(ia+1,ja,  ka+1) + aaa6*p2
        ppara(ia,  ja+1,ka+1) = ppara(ia,  ja+1,ka+1) + aaa7*p2
        ppara(ia+1,ja+1,ka+1) = ppara(ia+1,ja+1,ka+1) + aaa8*p2

        pperp(ia,  ja,  ka  ) = pperp(ia,  ja,  ka  ) + aaa1*mu1
        pperp(ia+1,ja,  ka  ) = pperp(ia+1,ja,  ka  ) + aaa2*mu1
        pperp(ia,  ja+1,ka  ) = pperp(ia,  ja+1,ka  ) + aaa3*mu1
        pperp(ia+1,ja+1,ka  ) = pperp(ia+1,ja+1,ka  ) + aaa4*mu1
        pperp(ia,  ja,  ka+1) = pperp(ia,  ja,  ka+1) + aaa5*mu1
        pperp(ia+1,ja,  ka+1) = pperp(ia+1,ja,  ka+1) + aaa6*mu1
        pperp(ia,  ja+1,ka+1) = pperp(ia,  ja+1,ka+1) + aaa7*mu1
        pperp(ia+1,ja+1,ka+1) = pperp(ia+1,ja+1,ka+1) + aaa8*mu1

        qpara(ia,  ja,  ka  ) = qpara(ia,  ja,  ka  ) + aaa1*p3
        qpara(ia+1,ja,  ka  ) = qpara(ia+1,ja,  ka  ) + aaa2*p3
        qpara(ia,  ja+1,ka  ) = qpara(ia,  ja+1,ka  ) + aaa3*p3
        qpara(ia+1,ja+1,ka  ) = qpara(ia+1,ja+1,ka  ) + aaa4*p3
        qpara(ia,  ja,  ka+1) = qpara(ia,  ja,  ka+1) + aaa5*p3
        qpara(ia+1,ja,  ka+1) = qpara(ia+1,ja,  ka+1) + aaa6*p3
        qpara(ia,  ja+1,ka+1) = qpara(ia,  ja+1,ka+1) + aaa7*p3
        qpara(ia+1,ja+1,ka+1) = qpara(ia+1,ja+1,ka+1) + aaa8*p3

        qperp(ia,  ja,  ka  ) = qperp(ia,  ja,  ka  ) + aaa1*p1mu
        qperp(ia+1,ja,  ka  ) = qperp(ia+1,ja,  ka  ) + aaa2*p1mu
        qperp(ia,  ja+1,ka  ) = qperp(ia,  ja+1,ka  ) + aaa3*p1mu
        qperp(ia+1,ja+1,ka  ) = qperp(ia+1,ja+1,ka  ) + aaa4*p1mu
        qperp(ia,  ja,  ka+1) = qperp(ia,  ja,  ka+1) + aaa5*p1mu
        qperp(ia+1,ja,  ka+1) = qperp(ia+1,ja,  ka+1) + aaa6*p1mu
        qperp(ia,  ja+1,ka+1) = qperp(ia,  ja+1,ka+1) + aaa7*p1mu
        qperp(ia+1,ja+1,ka+1) = qperp(ia+1,ja+1,ka+1) + aaa8*p1mu

      end do

      end if
!2025-07-11e

      if(lpara.ge.2)then

      do k = 1, lpara
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1)   = dns(i,1,1)   + wdns(i,1,1,k)
        mom(i,1,1)   = mom(i,1,1)   + wmom(i,1,1,k)
        ppara(i,1,1) = ppara(i,1,1) + wpar(i,1,1,k)
        pperp(i,1,1) = pperp(i,1,1) + wprp(i,1,1,k)
        qpara(i,1,1) = qpara(i,1,1) + wqar(i,1,1,k)
        qperp(i,1,1) = qperp(i,1,1) + wqrp(i,1,1,k)
      end do
      end do

      end if


! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
!       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18
       call partsm1wopf(dns,cwwa)
       call partsm1wopf(mom,cwwa)

       call partsm1wopf(ppara,cwwa)
       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp parallel do private(vol)
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do



! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp parallel do
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp parallel do
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

!      if(.not.flag_stored)then
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!      end if

!2014-08-28s
!$omp parallel do
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments_gyro

end module xeon6900p
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
module amdgpu
contains
!--------------------------------------------------------------------
subroutine push(marker_num,amassp,ep &
               ,type,temp,valpha,deltav,clambda0,dclambda & !2012-06-17
               ,gc,dgc,v &
               ,cf_pphi,pphi_min,pphi_max &
               ,flp,ispecies,igyro)
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width !2012-06-17
! igyro=0: w/o FLR, igyro=1: w/ FLR
!   gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use field
      use grid
!      use equi_sol, only:raxis
      use particle, only:nu_krook !2024-04-23
      implicit none

      integer::marker_num,type
      integer::ispecies,igyro
      real(8)::amassp,ep
      real(8)::gc(ngc2,marker_num)
      real(8)::dgc(ngc1,marker_num)
      real(8)::v(marker_num)
      real(8)::cf_pphi(0:lcfpphi),pphi_min,pphi_max !2016-02-04
      real(8)::temp,valpha,deltav
      real(8)::dr1,dz1,dphi1,ep1,amsp1
      integer::n,ia,ia1,ja,ja1,ka,ka1,i
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8

!2015-06-04s
!      integer::ijk_a(3,marker_each)
!      real(8)::aaa(8,marker_each)
!2015-06-04e

      real(8)::flp(nflp,marker_num),detotal
      real(8)::b2,babse,babs0e,b21,bre,bze,bphie
      real(8)::b1,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi
      real(8)::rhopar,orbpr,orbpz,orbpphi,denom1
      real(8)::wvnmlr,wvnmlz,wvnmlphi
      real(8)::dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2 !2012-08-31
      real(8)::pvpar,w1nmlr,w1nmlz,w1nmlphi
      real(8)::psinrm,pactive,prof,dprofdpsi,energy0,pphi_n,rminor,bmax
      real(8)::dpphi_n,vpara,vpara0,dvpara,sigma
      real(8)::vlcpart,dvlcpart,vnrm,sd_factor
      real(8)::sqr_pi1
      real(8)::nudt,coef,vrat !2016-01-09
      real(8)::nu_krook_dt !2024-04-23

      integer::kr,kz,kphi
      real(8)::ma_mi_r
      integer::kfl_start,kfl

      real(8)::pt_factor,energy,clambda0,dclambda,clambda(marker_each) !2012-06-17
      real(8)::dwpsi(marker_each),dwenrc(marker_each) !2015-06-23
!      real(8)::psip(marker_each)
!      real(8)::dpsi_dr(marker_each),dpsi_dz(marker_each),dpsi_dphi(marker_each)
      real(8)::bphi1e(marker_each) !2016-01-09

      integer,parameter::nblkp=1024*1024 !NEC
!2021-01-11s
      integer::ijk_a(nblkp,3)
      real(8)::aaa(nblkp,8)
      integer::nn,nsta,nend,ivect
!2021-01-11e
      integer::j,k


! time derivative of particle position and velocity

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/ep
      amsp1 = 1.0d0/amassp
      sqr_pi1=1.0d0/sqrt(pi)

      nu_krook_dt = nu_krook * dt !2024-04-23

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em
      if(igyro.eq.0)then
        kfl_start = 1
      else
        kfl_start = nflp_gyro + 1
      end if

!      call ftrace_region_begin('push0')

      if(igyro.eq.0)then !w/o FLR
!$omp target teams distribute parallel do collapse(3) private(k,j,i)
        do k=1,lphi
        do j=1,lz
        do i=1,lr
        fld(1,i,j,k) = er(i,j,k)
        fld(2,i,j,k) = ez(i,j,k)
        fld(3,i,j,k) = ephi(i,j,k)
        fld(4,i,j,k) = epara(i,j,k)
        fld(5,i,j,k) = br(i,j,k) - br0(i,j,k)
        fld(6,i,j,k) = bz(i,j,k) - bz0(i,j,k)
        fld(7,i,j,k) = bphi(i,j,k) - bphi0(i,j,k)
        end do
        end do
        end do
      end if

!2025-09-03
!$omp target teams distribute parallel do collapse(3) private(k,j,i)
        do k=1,lphi
        do j=1,lz
        do i=1,lr
        fld(11,i,j,k) = gradbr(i,j,k)
        fld(12,i,j,k) = gradbz(i,j,k)
        fld(13,i,j,k) = gradbphi(i,j,k)
        fld(14,i,j,k) = curvbr(i,j,k)
        fld(15,i,j,k) = curvbz(i,j,k)
        fld(16,i,j,k) = curvbphi(i,j,k)
        end do
        end do
        end do

      if(ispecies.eq.0)then
!$omp target teams distribute parallel do collapse(3) private(k,j,i)
        do k=1,lphi
        do j=1,lz
        do i=1,lr
        fld(23,i,j,k)= dns_e0(i,j,k)
        fld(24,i,j,k)= dns_e0_r(i,j,k)
        fld(25,i,j,k)= dns_e0_z(i,j,k)
        fld(26,i,j,k)= dns_e0_phi(i,j,k)
        fld(27,i,j,k)= temp_e0(i,j,k)
        fld(28,i,j,k)= temp_e0_r(i,j,k)
        fld(29,i,j,k)= temp_e0_z(i,j,k)
        fld(30,i,j,k)= temp_e0_phi(i,j,k)
        end do
        end do
        end do
      else if(ispecies.eq.1)then
!$omp target teams distribute parallel do collapse(3) private(k,j,i)
        do k=1,lphi
        do j=1,lz
        do i=1,lr
        fld(23,i,j,k)= dns_i0(i,j,k)
        fld(24,i,j,k)= dns_i0_r(i,j,k)
        fld(25,i,j,k)= dns_i0_z(i,j,k)
        fld(26,i,j,k)= dns_i0_phi(i,j,k)
        fld(27,i,j,k)= temp_i0(i,j,k)
        fld(28,i,j,k)= temp_i0_r(i,j,k)
        fld(29,i,j,k)= temp_i0_z(i,j,k)
        fld(30,i,j,k)= temp_i0_phi(i,j,k)
        end do
        end do
        end do
      else if(ispecies.eq.2)then
!$omp target teams distribute parallel do collapse(3) private(k,j,i)
        do k=1,lphi
        do j=1,lz
        do i=1,lr
        fld(23,i,j,k)= dns_a0(i,j,k)
        fld(24,i,j,k)= dns_a0_r(i,j,k)
        fld(25,i,j,k)= dns_a0_z(i,j,k)
        fld(26,i,j,k)= dns_a0_phi(i,j,k)
        fld(27,i,j,k)= temp_a0(i,j,k)
        fld(28,i,j,k)= temp_a0_r(i,j,k)
        fld(29,i,j,k)= temp_a0_z(i,j,k)
        fld(30,i,j,k)= temp_a0_phi(i,j,k)
        end do
        end do
        end do
      end if

!      call ftrace_region_end('push0')

      do nn = 1, marker_num, nblkp
        nsta = nn
        nend = min(nn+nblkp-1,marker_num)

!      call ftrace_region_begin('push1')

!$omp target teams distribute parallel do private(n,ivect,ar1,ar,az1,az,aphi1,aphi)
      do n = nsta, nend
        ivect = n - nsta + 1

        ijk_a(ivect,1)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(ivect,2)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(ivect,3)=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gc(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(ivect,1) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ijk_a(ivect,2) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ijk_a(ivect,3) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(ivect,1) = ar *az *aphi
        aaa(ivect,2) = ar1*az *aphi
        aaa(ivect,3) = ar *az1*aphi
        aaa(ivect,4) = ar1*az1*aphi
        aaa(ivect,5) = ar *az *aphi1
        aaa(ivect,6) = ar1*az *aphi1
        aaa(ivect,7) = ar *az1*aphi1
        aaa(ivect,8) = ar1*az1*aphi1
      end do


! fields at each particle position
! igyro=0: w/o FLR, igyro/=0: flp(1:7,:) is given in subr. extract_em

!      call ftrace_region_end('push1')
!      call ftrace_region_begin('push2')

!NEC$ outerloop_unroll(4)
!$omp target teams distribute parallel do collapse(2) private(kfl,n,ivect,ia,ja,ka)
      do n = nsta, nend

      do kfl = kfl_start, nflp
        ivect = n - nsta + 1

        ia=ijk_a(ivect,1)
        ja=ijk_a(ivect,2)
        ka=ijk_a(ivect,3)

        flp(kfl,n) = fld(kfl, ia, ja,  ka  )*aaa(ivect,1) + fld(kfl, ia+1,ja,  ka  )*aaa(ivect,2) &
                   + fld(kfl, ia, ja+1,ka  )*aaa(ivect,3) + fld(kfl, ia+1,ja+1,ka  )*aaa(ivect,4) &
                   + fld(kfl, ia, ja,  ka+1)*aaa(ivect,5) + fld(kfl, ia+1,ja,  ka+1)*aaa(ivect,6) &
                   + fld(kfl, ia, ja+1,ka+1)*aaa(ivect,7) + fld(kfl, ia+1,ja+1,ka+1)*aaa(ivect,8)
        end do

      end do

!      call ftrace_region_end('push2')
!      call ftrace_region_begin('push3')

!$omp  target teams distribute parallel do &
!$omp& private(n,bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10,dbpar,dbpr,dbpz,dbpphi) &
!$omp& private(rhopar,denom1,orbpr,orbpz,orbpphi,wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar2) &
!$omp& private(dppar1,pvpar,w1nmlr,w1nmlz,w1nmlphi,detotal,energy0)
      do n = nsta, nend

! flp(5:7,n): delta_br(z,phi)
        bre = flp(5,n) + flp(8,n)
        bze = flp(6,n) + flp(9,n)
        bphie = flp(7,n) + flp(10,n)

        b2  = bre**2 + bze**2 + bphie**2
        babse= max(eps_b, sqrt(b2) )
        babs0e= max(eps_b, sqrt(flp(8,n)**2 + flp(9,n)**2 + flp(10,n)**2) )
        b1 = 1.0d0/babse
        b21= 1.0d0/b2
        br1a = bre*b1
        bz1a = bze*b1
        bphi1a = bphie*b1
        bphi1e(n) = bphi1a !2016-02-4

        b10 = 1.0d0/babs0e
        br10 = flp(8,n)*b10
        bz10 = flp(9,n)*b10
        bphi10 = flp(10,n)*b10

        dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
        dbpr  = br1a  - br10*dbpar
        dbpz  = bz1a  - bz10*dbpar
        dbpphi= bphi1a- bphi10*dbpar

! guiding center motion

        rhopar = gc(4,n)*ep1*b1

        denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*flp(14,n) + bz1a*flp(15,n) + bphi1a*flp(16,n)))

        orbpr = (br1a + rhopar*flp(14,n))*denom1
        orbpz = (bz1a + rhopar*flp(15,n))*denom1
        orbpphi = (bphi1a + rhopar*flp(16,n))*denom1

! e x b drift

        wvnmlr = (flp(3,n)*bze-flp(2,n)*bphie)*b21*denom1
        wvnmlz = (flp(1,n)*bphie-flp(3,n)*bre)*b21*denom1
        wvnmlphi = (flp(2,n)*bre-flp(1,n)*bze)*b21*denom1

! grad-b drift

        dgrdbr = gc(5,n)*(bphie*flp(12,n) - bze*flp(13,n))*ep1*b21*denom1
        dgrdbz = gc(5,n)*(bre*flp(13,n) - bphie*flp(11,n))*ep1*b21*denom1
        dgrdbphi = gc(5,n)*(bze*flp(11,n) - bre*flp(12,n))*ep1*b21*denom1

! mirror force

        dppar =-gc(5,n)*( flp(11,n)*orbpr &
                      + flp(12,n)*orbpz &
                      + flp(13,n)*orbpphi &
                      )*dt

!2012-08-31
        dppar2=-gc(5,n)*( flp(11,n)*dbpr*denom1 &
                      + flp(12,n)*dbpz*denom1 &
                      + flp(13,n)*orbpphi &
                      )*dt
!2012-08-31 end

! aceeleration due to electric field and curvature drift

!2012-07-07
        dppar1 = ep*((flp(1,n)*flp(14,n) + flp(2,n)*flp(15,n) + flp(3,n)*flp(16,n) &
                      )*rhopar &
                    + flp(4,n) &
                     )*dt*denom1
!2012-07-07 end

! total drift velocity

        pvpar = gc(4,n)*amsp1
        dgc(1,n) = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*gc(7,n)
        dgc(2,n) = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*gc(7,n)
        dgc(3,n) = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/gc(1,n)*gc(7,n)
        dgc(4,n) =(dppar + dppar1)*gc(7,n)

! temporal evolution of weight of high-energy ion particle

        w1nmlr = wvnmlr + pvpar*dbpr*denom1
        w1nmlz = wvnmlz + pvpar*dbpz*denom1
        w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

        dgc(8,n) =(ep*(w1nmlr*flp(18,n) + w1nmlz*flp(19,n) + w1nmlphi*flp(20,n))*dt &
                  + bphi1a*(w1nmlr*gc(4,n)*dt + gc(1,n)*(dppar1 + dppar2) ) & !2012-08-31
                  )*gc(7,n)

        detotal =(  ep*(flp(1,n)*dgrdbr + flp(2,n)*dgrdbz + flp(3,n)*dgrdbphi)*dt &
                + dppar1*pvpar )*gc(7,n) &
! the following term considers 'mu* v * grad(B0 - B)', 2025-04-04
                + gc(5,n)*(dgc(1,n)*(flp(31,n)-flp(11,n) ) &
                          +dgc(2,n)*(flp(32,n)-flp(12,n) ) &
                          +dgc(3,n)*(flp(33,n)-flp(13,n) )*gc(1,n) &
                          )
!2025-04-27s
        energy0 = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babs0e)
        clambda(n) = gc(5,n)*b0/energy0
        v(n) = sqrt(2.0d0*energy0*amsp1)

!        energy = max(1.0d-30, 0.50d0*amassp*pvpar**2 + gc(5,n)*babse)
!        clambda(n) = gc(5,n)*b0/energy
!        v(n) = sqrt(2.0d0*energy*amsp1)
!2025-04-27e

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
! f0 = f_nrml*prof(psinrm)/(v**3 + flp(21,n)**3)*0.50*erfc((v(n)-valpha)/deltav)

!        rminor = sqrt( (gc(1,n)-raxis)**2 &
!                     + ((gc(2,n)-0.50d0*zleng) )**2 &
!                     )
!        bmax = b0*raxis/(raxis-rminor)
!        energy0 = 0.50d0*amsp1*gc(4,n)**2 + gc(5,n)*babs0e
!        sigma = 0.50d0*(1.0d0 + sign(1.0d0, energy0-gc(5,n)*bmax) ) &
!                      *sign(1.0d0,gc(4,n) )
!        vpara0 = sqrt(2.0d0*(energy0-gc(5,n)*bmin)*amsp1)
!        vpara = vpara0*sigma
!        dvpara = sigma/vpara0*gc(4,n)*dppar1*amsp1**2

!        pphi_n = gc(8,n) - amassp*raxis*vpara
!        dpphi_n= dgc(8,n) - amassp*raxis*dvpara

!        prof = exp(pphi_n/(ep*psimax*0.37d0) )
!        dprofdpsi = prof/(ep*psimax*0.37d0)

!        dwpsi(n) = dpphi_n*dprofdpsi*gc(10,n)
!        dwenrc(n)= detotal/(amassp*v(n) )*prof*gc(10,n)

!2016-08-05s
        dwpsi(n) = ( w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n) &
                    +(w1nmlr*flp(28,n) + w1nmlz*flp(29,n) + w1nmlphi*flp(30,n) ) &
                    *0.50d0*(amassp*v(n)**2/flp(27,n) - 3.0d0)*flp(23,n)/flp(27,n) &
                   )*dt*gc(7,n)*gc(10,n)

!        dwpsi(n) = (w1nmlr*flp(24,n) + w1nmlz*flp(25,n) + w1nmlphi*flp(26,n))*dt & !2016-01-09
!                   *gc(7,n)*gc(10,n)
!2016-08-05e

        dwenrc(n)= detotal/(amassp*v(n) )*flp(23,n)*gc(10,n) !2016-01-09

      end do

!      call ftrace_region_end('push3')
!      call ftrace_region_begin('push4')

      if(type.eq.0)then

!$omp target teams distribute parallel do private(n,vlcpart,dvlcpart)
        do n = nsta, nend
!2016-08-05s
          vlcpart = exp(-0.50d0*amassp*v(n)**2/flp(27,n) )*flp(27,n)**(-1.5d0) !2013-07-17
          dvlcpart = -amassp*v(n)/flp(27,n)*vlcpart 
!          vlcpart = exp(-0.50d0*amassp*v(n)**2/temp)
!          dvlcpart = -amassp*v(n)/temp*vlcpart 
!2016-08-05e
          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

      else if(type.eq.1.or.type.eq.2)then

!$omp target teams distribute parallel do private(n,vnrm,sd_factor,vlcpart,dvlcpart)
        do n = nsta, nend
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          vlcpart = 0.50d0*derfc(vnrm)*sd_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav &
                     )*sd_factor

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do

!2012-06-17
      else if(type.eq.3)then

!$omp target teams distribute parallel do private(n,vnrm,sd_factor,pt_factor,vlcpart,dvlcpart)
        do n = nsta, nend
          vnrm =(v(n)-valpha)/deltav
          sd_factor = 1.0d0/(v(n)**3 + flp(21,n)**3)
          pt_factor = exp(-(clambda(n)-clambda0)**2/dclambda**2)

          vlcpart = 0.50d0*derfc(vnrm)*sd_factor*pt_factor
          dvlcpart= -( 3.0d0*v(n)**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                     )*sd_factor &
                  + 4.0d0*vlcpart*clambda(n)*(clambda(n)-clambda0) &
                         /(v(n)*dclambda**2)

          dwpsi(n) = dwpsi(n)*vlcpart
          dwenrc(n) = dwenrc(n)*dvlcpart
          dgc(6,n) = - dwpsi(n) - dwenrc(n) &
                     - gc(6,n)*nu_krook_dt & !Krook operator at normalized psi > psi_edge, flp(17)=psi
                     *(0.50d0 + sign(0.50d0, 1.0d0 - flp(17,n)/psimax - psi_edge) ) !2024-04-23
        end do
!2012-06-17 end

      end if

! slowing down
      if(type.eq.-5)then
!$omp target teams distribute parallel do private(n,nudt,vrat,coef)
        do n = nsta, nend
            dgc(6,n) = 0.0d0 !full-f
            nudt = flp(22,n)*dt*gc(7,n)
            vrat = flp(21,n)/v(n)
            coef =(1.0d0 + vrat**3)*nudt
            dgc(10,n) =-3.0d0*nudt*gc(10,n)
            dgc(5,n)= -2.0d0*gc(5,n)*coef
            dgc(4,n) = dgc(4,n)- gc(4,n)*coef
            dgc(8,n) = dgc(8,n) - gc(4,n)*coef*gc(1,n)*bphi1e(n)
        end do
      end if

!      call ftrace_region_end('push4')

      end do !nn

end subroutine push
!--------------------------------------------------------------------
subroutine density(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp &
                  ,dns0,mom0,ppara0,pperp0)
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
!      use mod_timer ! NEC TIMER
      implicit none

      integer::marker_num
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
!2026-12-27s
      integer, save::ijk_a(3,marker_each)
      real(8), save::aaa(8,marker_each)
!2026-12-27e
      real(8), save::work(8,4,0:lr,0:lz,0:lphi) !2026-12-27
      integer::i,j,k,l,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,mass1
      integer::n_min,n_max
!2026-06-06s
      integer, save::marker_index(marker_local_max,lr,lz,lphi),imrk_grid(lr,lz,lphi)
      integer::marker_index_dead(marker_each),imrk_dead
      integer::m,idx,idx_dead
      real(8)::s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8
      real(8)::v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8
      real(8)::t0,t1,t2
!2026-06-06e
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        imrk_grid(i,1,1) = 0 !2026-06-06
      end do
      imrk_dead = 0 !2026-06-06

!2026-06-06s
!$omp target teams distribute parallel do private(i,j,k) collapse(3)
      do k = 0, lphi
      do j = 0, lz
      do i = 0, lr
        work(1,1,i,j,k) = 0.0d0
        work(2,1,i,j,k) = 0.0d0
        work(3,1,i,j,k) = 0.0d0
        work(4,1,i,j,k) = 0.0d0
        work(5,1,i,j,k) = 0.0d0
        work(6,1,i,j,k) = 0.0d0
        work(7,1,i,j,k) = 0.0d0
        work(8,1,i,j,k) = 0.0d0

        work(1,2,i,j,k) = 0.0d0
        work(2,2,i,j,k) = 0.0d0
        work(3,2,i,j,k) = 0.0d0
        work(4,2,i,j,k) = 0.0d0
        work(5,2,i,j,k) = 0.0d0
        work(6,2,i,j,k) = 0.0d0
        work(7,2,i,j,k) = 0.0d0
        work(8,2,i,j,k) = 0.0d0

        work(1,3,i,j,k) = 0.0d0
        work(2,3,i,j,k) = 0.0d0
        work(3,3,i,j,k) = 0.0d0
        work(4,3,i,j,k) = 0.0d0
        work(5,3,i,j,k) = 0.0d0
        work(6,3,i,j,k) = 0.0d0
        work(7,3,i,j,k) = 0.0d0
        work(8,3,i,j,k) = 0.0d0

        work(1,4,i,j,k) = 0.0d0
        work(2,4,i,j,k) = 0.0d0
        work(3,4,i,j,k) = 0.0d0
        work(4,4,i,j,k) = 0.0d0
        work(5,4,i,j,k) = 0.0d0
        work(6,4,i,j,k) = 0.0d0
        work(7,4,i,j,k) = 0.0d0
        work(8,4,i,j,k) = 0.0d0
      end do
      end do
      end do
!2026-06-06e

!$omp target teams distribute parallel do &
!$omp& private(n,ar1,ar,az1,az,aphi1,aphi)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do

! 2026-06-06s      
! 2026-10-07, bug fixed by Hanzheng Li, "map(tofrom:imrk_dead)"
!$omp  target teams distribute parallel do map(tofrom:imrk_dead) &
!$omp& private(n,ia,ja,ka,idx,idx_dead)
      do n = 1, marker_num
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)
!$omp atomic capture
        imrk_grid(ia,ja,ka) = imrk_grid(ia,ja,ka) + 1
        idx = imrk_grid(ia,ja,ka)
!$omp end atomic

        if(idx.le.marker_local_max)then
          marker_index(idx,ia,ja,ka) = n
        else
!$omp atomic write
        imrk_grid(ia,ja,ka) = marker_local_max

!$omp atomic capture
        imrk_dead = imrk_dead + 1
        idx_dead = imrk_dead
!$omp end atomic
        
        marker_index_dead(idx_dead) = n
        end if
      end do

!$omp  target teams distribute parallel do collapse(3) thread_limit(256) &
!$omp& private(n,ia,ja,ka,m,p0,p1,p2,mu1) &
!$omp& private(s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8) &
!$omp& private(v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8)
      do ka = 1, lphi-1
      do ja = 1, lz-1
      do ia = 1, lr-1

        s1 = 0.0d0; s2 = 0.0d0; s3 = 0.0d0; s4 = 0.0d0
        s5 = 0.0d0; s6 = 0.0d0; s7 = 0.0d0; s8 = 0.0d0
        u1 = 0.0d0; u2 = 0.0d0; u3 = 0.0d0; u4 = 0.0d0
        u5 = 0.0d0; u6 = 0.0d0; u7 = 0.0d0; u8 = 0.0d0
        v1 = 0.0d0; v2 = 0.0d0; v3 = 0.0d0; v4 = 0.0d0
        v5 = 0.0d0; v6 = 0.0d0; v7 = 0.0d0; v8 = 0.0d0
        w1 = 0.0d0; w2 = 0.0d0; w3 = 0.0d0; w4 = 0.0d0
        w5 = 0.0d0; w6 = 0.0d0; w7 = 0.0d0; w8 = 0.0d0

      do m = 1, imrk_grid(ia,ja,ka)
        
        n = marker_index(m,ia,ja,ka)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

        s1 = s1 + aaa(1,n)*p0
        s2 = s2 + aaa(2,n)*p0
        s3 = s3 + aaa(3,n)*p0
        s4 = s4 + aaa(4,n)*p0
        s5 = s5 + aaa(5,n)*p0
        s6 = s6 + aaa(6,n)*p0
        s7 = s7 + aaa(7,n)*p0
        s8 = s8 + aaa(8,n)*p0
        
        u1 = u1 + aaa(1,n)*p1
        u2 = u2 + aaa(2,n)*p1
        u3 = u3 + aaa(3,n)*p1
        u4 = u4 + aaa(4,n)*p1
        u5 = u5 + aaa(5,n)*p1
        u6 = u6 + aaa(6,n)*p1
        u7 = u7 + aaa(7,n)*p1
        u8 = u8 + aaa(8,n)*p1
        
        v1 = v1 + aaa(1,n)*p2
        v2 = v2 + aaa(2,n)*p2
        v3 = v3 + aaa(3,n)*p2
        v4 = v4 + aaa(4,n)*p2
        v5 = v5 + aaa(5,n)*p2
        v6 = v6 + aaa(6,n)*p2
        v7 = v7 + aaa(7,n)*p2
        v8 = v8 + aaa(8,n)*p2
        
        w1 = w1 + aaa(1,n)*mu1
        w2 = w2 + aaa(2,n)*mu1
        w3 = w3 + aaa(3,n)*mu1
        w4 = w4 + aaa(4,n)*mu1
        w5 = w5 + aaa(5,n)*mu1
        w6 = w6 + aaa(6,n)*mu1
        w7 = w7 + aaa(7,n)*mu1
        w8 = w8 + aaa(8,n)*mu1
      end do
        
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + s1
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + s2
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + s3
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + s4
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + s5
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + s6
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + s7
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + s8

        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + u1
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + u2
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + u3
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + u4
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + u5
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + u6
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + u7
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + u8

        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + v1
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + v2
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + v3
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + v4
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + v5
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + v6
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + v7
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + v8

        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + w1
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + w2
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + w3
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + w4
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + w5
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + w6
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + w7
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + w8
      end do
      end do
      end do

! !$omp  target teams distribute parallel do &
!$omp  parallel do &  !2026-12-18, overflow markers are few and summed on the host
!$omp& private(m,n,ia,ja,ka) &
!$omp& private(p0,p1,p2,mu1)
       do m = 1, imrk_dead
        n =  marker_index_dead(m)

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0

!$omp atomic update
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + aaa(1,n)*p0
!$omp atomic update
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + aaa(2,n)*p0
!$omp atomic update
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + aaa(3,n)*p0
!$omp atomic update
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + aaa(4,n)*p0
!$omp atomic update
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + aaa(5,n)*p0
!$omp atomic update
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + aaa(6,n)*p0
!$omp atomic update
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + aaa(7,n)*p0
!$omp atomic update
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + aaa(8,n)*p0

!$omp atomic update
        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + aaa(1,n)*p1
!$omp atomic update
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + aaa(2,n)*p1
!$omp atomic update
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + aaa(3,n)*p1
!$omp atomic update
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + aaa(4,n)*p1
!$omp atomic update
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + aaa(5,n)*p1
!$omp atomic update
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + aaa(6,n)*p1
!$omp atomic update
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + aaa(7,n)*p1
!$omp atomic update
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + aaa(8,n)*p1

!$omp atomic update
        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + aaa(1,n)*p2
!$omp atomic update
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + aaa(2,n)*p2
!$omp atomic update
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + aaa(3,n)*p2
!$omp atomic update
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + aaa(4,n)*p2
!$omp atomic update
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + aaa(5,n)*p2
!$omp atomic update
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + aaa(6,n)*p2
!$omp atomic update
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + aaa(7,n)*p2
!$omp atomic update
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + aaa(8,n)*p2

!$omp atomic update
        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + aaa(1,n)*mu1
!$omp atomic update
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + aaa(2,n)*mu1
!$omp atomic update
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + aaa(3,n)*mu1
!$omp atomic update
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + aaa(4,n)*mu1
!$omp atomic update
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + aaa(5,n)*mu1
!$omp atomic update
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + aaa(6,n)*mu1
!$omp atomic update
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + aaa(7,n)*mu1
!$omp atomic update
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + aaa(8,n)*mu1
       end do

!$omp target teams distribute parallel do private(ia,ja,ka) collapse(3)
       do ka = 1, lphi
       do ja = 1, lz
       do ia = 1, lr
         dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) &
                             + work(8,1,ia-1,ja-1,ka-1) + work(7,1,ia,  ja-1,ka-1) &
                             + work(6,1,ia-1,ja,  ka-1) + work(5,1,ia,  ja,  ka-1) &
                             + work(4,1,ia-1,ja-1,ka  ) + work(3,1,ia,  ja-1,ka  ) &
                             + work(2,1,ia-1,ja,  ka  ) + work(1,1,ia,  ja,  ka  )
         mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) &
                             + work(8,2,ia-1,ja-1,ka-1) + work(7,2,ia,  ja-1,ka-1) &
                             + work(6,2,ia-1,ja,  ka-1) + work(5,2,ia,  ja,  ka-1) &
                             + work(4,2,ia-1,ja-1,ka  ) + work(3,2,ia,  ja-1,ka  ) &
                             + work(2,2,ia-1,ja,  ka  ) + work(1,2,ia,  ja,  ka  )
         ppara(ia,  ja,  ka) = ppara(ia,  ja,  ka) &
                             + work(8,3,ia-1,ja-1,ka-1) + work(7,3,ia,  ja-1,ka-1) &
                             + work(6,3,ia-1,ja,  ka-1) + work(5,3,ia,  ja,  ka-1) &
                             + work(4,3,ia-1,ja-1,ka  ) + work(3,3,ia,  ja-1,ka  ) &
                             + work(2,3,ia-1,ja,  ka  ) + work(1,3,ia,  ja,  ka  )
         pperp(ia,  ja,  ka) = pperp(ia,  ja,  ka) &
                             + work(8,4,ia-1,ja-1,ka-1) + work(7,4,ia,  ja-1,ka-1) &
                             + work(6,4,ia-1,ja,  ka-1) + work(5,4,ia,  ja,  ka-1) &
                             + work(4,4,ia-1,ja-1,ka  ) + work(3,4,ia,  ja-1,ka  ) &
                             + work(2,4,ia-1,ja,  ka  ) + work(1,4,ia,  ja,  ka  )
       end do
       end do
       end do

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt4b(dns,mom,ppara,pperp)
       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18

!       call partsm1wopf(dns,cwwa)
!       call partsm1wopf(mom,cwwa)

!       call partsm1wopf(ppara,cwwa)
!       call partsm1wopf(pperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp target teams distribute parallel do private(i,vol) !corrected by R. Seki
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2 
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

end subroutine density
!--------------------------------------------------------------------
subroutine moments(marker_num,mass,gc &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
!      use mod_timer ! NEC TIMER
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
!2026-12-27s
      integer, save::ijk_a(3,marker_each)
      real(8), save::aaa(8,marker_each)
!2026-12-27e
      real(8), save::work(8,6,0:lr,0:lz,0:lphi) !2026-12-27
      integer::i,j,k,l,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
!      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
!2026-06-06s
      integer, save::marker_index(marker_local_max,lr,lz,lphi),imrk_grid(lr,lz,lphi)
      integer::marker_index_dead(marker_each),imrk_dead
      integer::m,idx,idx_dead
      real(8)::s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8
      real(8)::v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8
      real(8)::x1,x2,x3,x4,x5,x6,x7,x8,y1,y2,y3,y4,y5,y6,y7,y8
!2026-06-06e
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
        imrk_grid(i,1,1) = 0 !2026-06-06
      end do
      imrk_dead = 0 !2026-06-06

!2026-06-06s
!$omp target teams distribute parallel do private(i,j,k) collapse(3)
      do k = 0, lphi
      do j = 0, lz
      do i = 0, lr
        work(1,1,i,j,k) = 0.0d0
        work(2,1,i,j,k) = 0.0d0
        work(3,1,i,j,k) = 0.0d0
        work(4,1,i,j,k) = 0.0d0
        work(5,1,i,j,k) = 0.0d0
        work(6,1,i,j,k) = 0.0d0
        work(7,1,i,j,k) = 0.0d0
        work(8,1,i,j,k) = 0.0d0

        work(1,2,i,j,k) = 0.0d0
        work(2,2,i,j,k) = 0.0d0
        work(3,2,i,j,k) = 0.0d0
        work(4,2,i,j,k) = 0.0d0
        work(5,2,i,j,k) = 0.0d0
        work(6,2,i,j,k) = 0.0d0
        work(7,2,i,j,k) = 0.0d0
        work(8,2,i,j,k) = 0.0d0

        work(1,3,i,j,k) = 0.0d0
        work(2,3,i,j,k) = 0.0d0
        work(3,3,i,j,k) = 0.0d0
        work(4,3,i,j,k) = 0.0d0
        work(5,3,i,j,k) = 0.0d0
        work(6,3,i,j,k) = 0.0d0
        work(7,3,i,j,k) = 0.0d0
        work(8,3,i,j,k) = 0.0d0

        work(1,4,i,j,k) = 0.0d0
        work(2,4,i,j,k) = 0.0d0
        work(3,4,i,j,k) = 0.0d0
        work(4,4,i,j,k) = 0.0d0
        work(5,4,i,j,k) = 0.0d0
        work(6,4,i,j,k) = 0.0d0
        work(7,4,i,j,k) = 0.0d0
        work(8,4,i,j,k) = 0.0d0

        work(1,5,i,j,k) = 0.0d0
        work(2,5,i,j,k) = 0.0d0
        work(3,5,i,j,k) = 0.0d0
        work(4,5,i,j,k) = 0.0d0
        work(5,5,i,j,k) = 0.0d0
        work(6,5,i,j,k) = 0.0d0
        work(7,5,i,j,k) = 0.0d0
        work(8,5,i,j,k) = 0.0d0

        work(1,6,i,j,k) = 0.0d0
        work(2,6,i,j,k) = 0.0d0
        work(3,6,i,j,k) = 0.0d0
        work(4,6,i,j,k) = 0.0d0
        work(5,6,i,j,k) = 0.0d0
        work(6,6,i,j,k) = 0.0d0
        work(7,6,i,j,k) = 0.0d0
        work(8,6,i,j,k) = 0.0d0
      end do
      end do
      end do
!2026-06-06e

!$omp target teams distribute parallel do &
!$omp& private(n,ar1,ar,az1,az,aphi1,aphi)
      do n = 1, marker_num
        ijk_a(1,n)=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,n)        *dphi1) + kphi))

        ar1 = (gc(1,n)-grr(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dr1
        ar  = 1.0d0 - ar1
        az1 = (gc(2,n)-gzz(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dz1
        az  = 1.0d0 - az1
        aphi1 = (gc(3,n)-gphi(ijk_a(1,n),ijk_a(2,n),ijk_a(3,n) ) ) *dphi1
        aphi  = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do

! 2026-06-06s      

! 2026-10-07, bug fixed by Hanzheng Li, "map(tofrom:imrk_dead)"
!$omp  target teams distribute parallel do map(tofrom:imrk_dead) &
!$omp& private(n,ia,ja,ka,idx,idx_dead)
      do n = 1, marker_num
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)
!$omp atomic capture
        imrk_grid(ia,ja,ka) = imrk_grid(ia,ja,ka) + 1
        idx = imrk_grid(ia,ja,ka)
!$omp end atomic

        if(idx.le.marker_local_max)then
          marker_index(idx,ia,ja,ka) = n
        else
!$omp atomic write
        imrk_grid(ia,ja,ka) = marker_local_max

!$omp atomic capture
        imrk_dead = imrk_dead + 1
        idx_dead = imrk_dead
!$omp end atomic
        
        marker_index_dead(idx_dead) = n
        end if
      end do

!$omp  target teams distribute parallel do collapse(3) thread_limit(256) &
!$omp& private(n,ia,ja,ka,m,p0,p1,p2,mu1,p3,p1mu) &
!$omp& private(s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8) &
!$omp& private(v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8) &
!$omp& private(x1,x2,x3,x4,x5,x6,x7,x8,y1,y2,y3,y4,y5,y6,y7,y8)
      do ka = 1, lphi-1
      do ja = 1, lz-1
      do ia = 1, lr-1

        s1 = 0.0d0; s2 = 0.0d0; s3 = 0.0d0; s4 = 0.0d0
        s5 = 0.0d0; s6 = 0.0d0; s7 = 0.0d0; s8 = 0.0d0
        u1 = 0.0d0; u2 = 0.0d0; u3 = 0.0d0; u4 = 0.0d0
        u5 = 0.0d0; u6 = 0.0d0; u7 = 0.0d0; u8 = 0.0d0
        v1 = 0.0d0; v2 = 0.0d0; v3 = 0.0d0; v4 = 0.0d0
        v5 = 0.0d0; v6 = 0.0d0; v7 = 0.0d0; v8 = 0.0d0
        w1 = 0.0d0; w2 = 0.0d0; w3 = 0.0d0; w4 = 0.0d0
        w5 = 0.0d0; w6 = 0.0d0; w7 = 0.0d0; w8 = 0.0d0
        x1 = 0.0d0; x2 = 0.0d0; x3 = 0.0d0; x4 = 0.0d0
        x5 = 0.0d0; x6 = 0.0d0; x7 = 0.0d0; x8 = 0.0d0
        y1 = 0.0d0; y2 = 0.0d0; y3 = 0.0d0; y4 = 0.0d0
        y5 = 0.0d0; y6 = 0.0d0; y7 = 0.0d0; y8 = 0.0d0

      do m = 1, imrk_grid(ia,ja,ka)
        
        n = marker_index(m,ia,ja,ka)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

        s1 = s1 + aaa(1,n)*p0
        s2 = s2 + aaa(2,n)*p0
        s3 = s3 + aaa(3,n)*p0
        s4 = s4 + aaa(4,n)*p0
        s5 = s5 + aaa(5,n)*p0
        s6 = s6 + aaa(6,n)*p0
        s7 = s7 + aaa(7,n)*p0
        s8 = s8 + aaa(8,n)*p0
        
        u1 = u1 + aaa(1,n)*p1
        u2 = u2 + aaa(2,n)*p1
        u3 = u3 + aaa(3,n)*p1
        u4 = u4 + aaa(4,n)*p1
        u5 = u5 + aaa(5,n)*p1
        u6 = u6 + aaa(6,n)*p1
        u7 = u7 + aaa(7,n)*p1
        u8 = u8 + aaa(8,n)*p1
        
        v1 = v1 + aaa(1,n)*p2
        v2 = v2 + aaa(2,n)*p2
        v3 = v3 + aaa(3,n)*p2
        v4 = v4 + aaa(4,n)*p2
        v5 = v5 + aaa(5,n)*p2
        v6 = v6 + aaa(6,n)*p2
        v7 = v7 + aaa(7,n)*p2
        v8 = v8 + aaa(8,n)*p2
        
        w1 = w1 + aaa(1,n)*mu1
        w2 = w2 + aaa(2,n)*mu1
        w3 = w3 + aaa(3,n)*mu1
        w4 = w4 + aaa(4,n)*mu1
        w5 = w5 + aaa(5,n)*mu1
        w6 = w6 + aaa(6,n)*mu1
        w7 = w7 + aaa(7,n)*mu1
        w8 = w8 + aaa(8,n)*mu1
        
        x1 = x1 + aaa(1,n)*p3
        x2 = x2 + aaa(2,n)*p3
        x3 = x3 + aaa(3,n)*p3
        x4 = x4 + aaa(4,n)*p3
        x5 = x5 + aaa(5,n)*p3
        x6 = x6 + aaa(6,n)*p3
        x7 = x7 + aaa(7,n)*p3
        x8 = x8 + aaa(8,n)*p3
        
        y1 = y1 + aaa(1,n)*p1mu
        y2 = y2 + aaa(2,n)*p1mu
        y3 = y3 + aaa(3,n)*p1mu
        y4 = y4 + aaa(4,n)*p1mu
        y5 = y5 + aaa(5,n)*p1mu
        y6 = y6 + aaa(6,n)*p1mu
        y7 = y7 + aaa(7,n)*p1mu
        y8 = y8 + aaa(8,n)*p1mu
      end do
        
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + s1
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + s2
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + s3
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + s4
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + s5
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + s6
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + s7
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + s8

        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + u1
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + u2
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + u3
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + u4
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + u5
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + u6
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + u7
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + u8

        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + v1
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + v2
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + v3
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + v4
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + v5
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + v6
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + v7
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + v8

        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + w1
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + w2
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + w3
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + w4
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + w5
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + w6
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + w7
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + w8

        work(1, 5, ia, ja, ka ) = work(1, 5, ia, ja, ka ) + x1
        work(2, 5, ia, ja, ka ) = work(2, 5, ia, ja, ka ) + x2
        work(3, 5, ia, ja, ka ) = work(3, 5, ia, ja, ka ) + x3
        work(4, 5, ia, ja, ka ) = work(4, 5, ia, ja, ka ) + x4
        work(5, 5, ia, ja, ka ) = work(5, 5, ia, ja, ka ) + x5
        work(6, 5, ia, ja, ka ) = work(6, 5, ia, ja, ka ) + x6
        work(7, 5, ia, ja, ka ) = work(7, 5, ia, ja, ka ) + x7
        work(8, 5, ia, ja, ka ) = work(8, 5, ia, ja, ka ) + x8

        work(1, 6, ia, ja, ka ) = work(1, 6, ia, ja, ka ) + y1
        work(2, 6, ia, ja, ka ) = work(2, 6, ia, ja, ka ) + y2
        work(3, 6, ia, ja, ka ) = work(3, 6, ia, ja, ka ) + y3
        work(4, 6, ia, ja, ka ) = work(4, 6, ia, ja, ka ) + y4
        work(5, 6, ia, ja, ka ) = work(5, 6, ia, ja, ka ) + y5
        work(6, 6, ia, ja, ka ) = work(6, 6, ia, ja, ka ) + y6
        work(7, 6, ia, ja, ka ) = work(7, 6, ia, ja, ka ) + y7
        work(8, 6, ia, ja, ka ) = work(8, 6, ia, ja, ka ) + y8
      end do
      end do
      end do
        
! !$omp  target teams distribute parallel do &
!$omp  parallel do &  !2026-12-18, overflow markers are few and summed on the host
!$omp& private(m,n,ia,ja,ka) &
!$omp& private(p0,p1,p2,mu1,p3,p1mu)
       do m = 1, imrk_dead
        n =  marker_index_dead(m)

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,n)*gc(7,n)
        p1 =  gc(4,n)*p0
        p2 =  gc(4,n)*p1
        mu1 = gc(5,n)*p0
        p3  = gc(4,n)*p2
        p1mu= gc(4,n)*mu1

!$omp atomic update
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + aaa(1,n)*p0
!$omp atomic update
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + aaa(2,n)*p0
!$omp atomic update
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + aaa(3,n)*p0
!$omp atomic update
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + aaa(4,n)*p0
!$omp atomic update
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + aaa(5,n)*p0
!$omp atomic update
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + aaa(6,n)*p0
!$omp atomic update
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + aaa(7,n)*p0
!$omp atomic update
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + aaa(8,n)*p0

!$omp atomic update
        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + aaa(1,n)*p1
!$omp atomic update
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + aaa(2,n)*p1
!$omp atomic update
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + aaa(3,n)*p1
!$omp atomic update
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + aaa(4,n)*p1
!$omp atomic update
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + aaa(5,n)*p1
!$omp atomic update
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + aaa(6,n)*p1
!$omp atomic update
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + aaa(7,n)*p1
!$omp atomic update
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + aaa(8,n)*p1

!$omp atomic update
        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + aaa(1,n)*p2
!$omp atomic update
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + aaa(2,n)*p2
!$omp atomic update
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + aaa(3,n)*p2
!$omp atomic update
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + aaa(4,n)*p2
!$omp atomic update
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + aaa(5,n)*p2
!$omp atomic update
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + aaa(6,n)*p2
!$omp atomic update
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + aaa(7,n)*p2
!$omp atomic update
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + aaa(8,n)*p2

!$omp atomic update
        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + aaa(1,n)*mu1
!$omp atomic update
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + aaa(2,n)*mu1
!$omp atomic update
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + aaa(3,n)*mu1
!$omp atomic update
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + aaa(4,n)*mu1
!$omp atomic update
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + aaa(5,n)*mu1
!$omp atomic update
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + aaa(6,n)*mu1
!$omp atomic update
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + aaa(7,n)*mu1
!$omp atomic update
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + aaa(8,n)*mu1

!$omp atomic update
        work(1, 5, ia, ja, ka ) = work(1, 5, ia, ja, ka ) + aaa(1,n)*p3
!$omp atomic update
        work(2, 5, ia, ja, ka ) = work(2, 5, ia, ja, ka ) + aaa(2,n)*p3
!$omp atomic update
        work(3, 5, ia, ja, ka ) = work(3, 5, ia, ja, ka ) + aaa(3,n)*p3
!$omp atomic update
        work(4, 5, ia, ja, ka ) = work(4, 5, ia, ja, ka ) + aaa(4,n)*p3
!$omp atomic update
        work(5, 5, ia, ja, ka ) = work(5, 5, ia, ja, ka ) + aaa(5,n)*p3
!$omp atomic update
        work(6, 5, ia, ja, ka ) = work(6, 5, ia, ja, ka ) + aaa(6,n)*p3
!$omp atomic update
        work(7, 5, ia, ja, ka ) = work(7, 5, ia, ja, ka ) + aaa(7,n)*p3
!$omp atomic update
        work(8, 5, ia, ja, ka ) = work(8, 5, ia, ja, ka ) + aaa(8,n)*p3

!$omp atomic update
        work(1, 6, ia, ja, ka ) = work(1, 6, ia, ja, ka ) + aaa(1,n)*p1mu
!$omp atomic update
        work(2, 6, ia, ja, ka ) = work(2, 6, ia, ja, ka ) + aaa(2,n)*p1mu
!$omp atomic update
        work(3, 6, ia, ja, ka ) = work(3, 6, ia, ja, ka ) + aaa(3,n)*p1mu
!$omp atomic update
        work(4, 6, ia, ja, ka ) = work(4, 6, ia, ja, ka ) + aaa(4,n)*p1mu
!$omp atomic update
        work(5, 6, ia, ja, ka ) = work(5, 6, ia, ja, ka ) + aaa(5,n)*p1mu
!$omp atomic update
        work(6, 6, ia, ja, ka ) = work(6, 6, ia, ja, ka ) + aaa(6,n)*p1mu
!$omp atomic update
        work(7, 6, ia, ja, ka ) = work(7, 6, ia, ja, ka ) + aaa(7,n)*p1mu
!$omp atomic update
        work(8, 6, ia, ja, ka ) = work(8, 6, ia, ja, ka ) + aaa(8,n)*p1mu
       end do

!$omp target teams distribute parallel do private(ia,ja,ka) collapse(3)
       do ka = 1, lphi
       do ja = 1, lz
       do ia = 1, lr
         dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) &
                             + work(8,1,ia-1,ja-1,ka-1) + work(7,1,ia,  ja-1,ka-1) &
                             + work(6,1,ia-1,ja,  ka-1) + work(5,1,ia,  ja,  ka-1) &
                             + work(4,1,ia-1,ja-1,ka  ) + work(3,1,ia,  ja-1,ka  ) &
                             + work(2,1,ia-1,ja,  ka  ) + work(1,1,ia,  ja,  ka  )
         mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) &
                             + work(8,2,ia-1,ja-1,ka-1) + work(7,2,ia,  ja-1,ka-1) &
                             + work(6,2,ia-1,ja,  ka-1) + work(5,2,ia,  ja,  ka-1) &
                             + work(4,2,ia-1,ja-1,ka  ) + work(3,2,ia,  ja-1,ka  ) &
                             + work(2,2,ia-1,ja,  ka  ) + work(1,2,ia,  ja,  ka  )
         ppara(ia,  ja,  ka) = ppara(ia,  ja,  ka) &
                             + work(8,3,ia-1,ja-1,ka-1) + work(7,3,ia,  ja-1,ka-1) &
                             + work(6,3,ia-1,ja,  ka-1) + work(5,3,ia,  ja,  ka-1) &
                             + work(4,3,ia-1,ja-1,ka  ) + work(3,3,ia,  ja-1,ka  ) &
                             + work(2,3,ia-1,ja,  ka  ) + work(1,3,ia,  ja,  ka  )
         pperp(ia,  ja,  ka) = pperp(ia,  ja,  ka) &
                             + work(8,4,ia-1,ja-1,ka-1) + work(7,4,ia,  ja-1,ka-1) &
                             + work(6,4,ia-1,ja,  ka-1) + work(5,4,ia,  ja,  ka-1) &
                             + work(4,4,ia-1,ja-1,ka  ) + work(3,4,ia,  ja-1,ka  ) &
                             + work(2,4,ia-1,ja,  ka  ) + work(1,4,ia,  ja,  ka  )
         qpara(ia,  ja,  ka) = qpara(ia,  ja,  ka) &
                             + work(8,5,ia-1,ja-1,ka-1) + work(7,5,ia,  ja-1,ka-1) &
                             + work(6,5,ia-1,ja,  ka-1) + work(5,5,ia,  ja,  ka-1) &
                             + work(4,5,ia-1,ja-1,ka  ) + work(3,5,ia,  ja-1,ka  ) &
                             + work(2,5,ia-1,ja,  ka  ) + work(1,5,ia,  ja,  ka  )
         qperp(ia,  ja,  ka) = qperp(ia,  ja,  ka) &
                             + work(8,6,ia-1,ja-1,ka-1) + work(7,6,ia,  ja-1,ka-1) &
                             + work(6,6,ia-1,ja,  ka-1) + work(5,6,ia,  ja,  ka-1) &
                             + work(4,6,ia-1,ja-1,ka  ) + work(3,6,ia,  ja-1,ka  ) &
                             + work(2,6,ia-1,ja,  ka  ) + work(1,6,ia,  ja,  ka  )
       end do
       end do
       end do

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18

!       call partsm1wopf(dns,cwwa)
!       call partsm1wopf(mom,cwwa)

!       call partsm1wopf(ppara,cwwa)
!       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp target teams distribute parallel do private(i,vol) !corrected by R. Seki
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do

! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

      if(.not.flag_stored)then !2012-05-02
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!2013-05-22 end

      end if !2012-05-02

!2014-08-28s
!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

end subroutine moments
!--------------------------------------------------------------------
subroutine emf_gyro(marker_num,marker_num_gyro,gc,gyro_phys &
                   ,flp,flp_gyro)
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
! flp(nflp, marker_num); nflp=30, nflp_gyro=7
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0,er,ez,ephi,epara,br,bz,bphi,br0,bz0,bphi0,fld
      use gyro, only:ngyro,marker_each_gyro
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::flp(nflp,marker_num) !2015-07-08
      real(8)::flp_gyro(nflp_gyro,marker_num_gyro)
      integer::i,j,k,l,m,n,ia,ja,ka,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      integer::nc,in
      real(8)::rngr1
!      real(8)::t1,t2
      
      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
!      kphi = 3 - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!      call wall_clock(t1)

!$omp target teams distribute parallel do collapse(3) private(k,j,i)
      do k=1,lphi
      do j=1,lz
      do i=1,lr
        fld(1,i,j,k) = er(i,j,k)
        fld(2,i,j,k) = ez(i,j,k)
        fld(3,i,j,k) = ephi(i,j,k)
        fld(4,i,j,k) = epara(i,j,k)
        fld(5,i,j,k) = br(i,j,k) - br0(i,j,k)
        fld(6,i,j,k) = bz(i,j,k) - bz0(i,j,k)
        fld(7,i,j,k) = bphi(i,j,k) - bphi0(i,j,k)
      end do
      end do
      end do

!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'emf_gyro 0',t2-t1
!      endif
!      call wall_clock(t1)

!$omp target teams distribute parallel do &
!$omp& private(n,nc,in,ia,ja,ka,ar1,ar,az1,az,aphi1,aphi) &
!$omp& private(aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1

        ia = max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ia - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ja - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ka - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa1 = ar *az *aphi
        aaa2 = ar1*az *aphi
        aaa3 = ar *az1*aphi
        aaa4 = ar1*az1*aphi
        aaa5 = ar *az *aphi1
        aaa6 = ar1*az *aphi1
        aaa7 = ar *az1*aphi1
        aaa8 = ar1*az1*aphi1

        do in = 1, nflp_gyro
          flp_gyro(in,n) = fld(in, ia, ja,  ka  )*aaa1 + fld(in, ia+1,ja,  ka  )*aaa2 &
                         + fld(in, ia, ja+1,ka  )*aaa3 + fld(in, ia+1,ja+1,ka  )*aaa4 &
                         + fld(in, ia, ja,  ka+1)*aaa5 + fld(in, ia+1,ja,  ka+1)*aaa6 &
                         + fld(in, ia, ja+1,ka+1)*aaa7 + fld(in, ia+1,ja+1,ka+1)*aaa8
        end do
      end do

!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'emf_gyro 1',t2-t1
!      endif
!      call wall_clock(t1)

!$omp target teams distribute parallel do collapse(2) private(in,nc)
      do nc = 1, marker_num
        do in = 1, nflp_gyro
          flp(in,nc) =(flp_gyro(in,ngyro*(nc-1)+1) &
                      +flp_gyro(in,ngyro*(nc-1)+2) &
                      +flp_gyro(in,ngyro*(nc-1)+3) &
                      +flp_gyro(in,ngyro*(nc-1)+4) &
                      )*rngr1*gc(7,nc)
        end do
      end do

!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'emf_gyro 2',t2-t1
!      endif

end subroutine emf_gyro
!--------------------------------------------------------------------
subroutine density_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                       ,dns,mom,ppara,pperp &
                       ,dns0,mom0,ppara0,pperp0)
! 2022-01-11, for FLR case
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
!      use mod_timer ! NEC TIMER
      implicit none

      integer::marker_num,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
!2026-12-27s
      integer, save::ijk_a(3,marker_each_gyro)
      real(8), save::aaa(8,marker_each_gyro)
!2026-12-27e
      real(8), save::work(8,4,0:lr,0:lz,0:lphi) !2026-12-27
      integer::i,j,k,l,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
!2026-06-06s
      integer, save::marker_index(marker_local_max,lr,lz,lphi),imrk_grid(lr,lz,lphi)
      integer::marker_index_dead(marker_each_gyro),imrk_dead
      integer::m,idx,idx_dead
      real(8)::s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8
      real(8)::v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8
      real(8)::t0,t1,t2
!2026-06-06e

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!timer
!      call wall_clock(t1)

!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        imrk_grid(i,1,1) = 0 !2026-06-06
      end do
      imrk_dead = 0 !2026-06-06

!2026-06-06s
!$omp target teams distribute parallel do private(i,j,k) collapse(3)
      do k = 0, lphi
      do j = 0, lz
      do i = 0, lr
        work(1,1,i,j,k) = 0.0d0
        work(2,1,i,j,k) = 0.0d0
        work(3,1,i,j,k) = 0.0d0
        work(4,1,i,j,k) = 0.0d0
        work(5,1,i,j,k) = 0.0d0
        work(6,1,i,j,k) = 0.0d0
        work(7,1,i,j,k) = 0.0d0
        work(8,1,i,j,k) = 0.0d0

        work(1,2,i,j,k) = 0.0d0
        work(2,2,i,j,k) = 0.0d0
        work(3,2,i,j,k) = 0.0d0
        work(4,2,i,j,k) = 0.0d0
        work(5,2,i,j,k) = 0.0d0
        work(6,2,i,j,k) = 0.0d0
        work(7,2,i,j,k) = 0.0d0
        work(8,2,i,j,k) = 0.0d0

        work(1,3,i,j,k) = 0.0d0
        work(2,3,i,j,k) = 0.0d0
        work(3,3,i,j,k) = 0.0d0
        work(4,3,i,j,k) = 0.0d0
        work(5,3,i,j,k) = 0.0d0
        work(6,3,i,j,k) = 0.0d0
        work(7,3,i,j,k) = 0.0d0
        work(8,3,i,j,k) = 0.0d0

        work(1,4,i,j,k) = 0.0d0
        work(2,4,i,j,k) = 0.0d0
        work(3,4,i,j,k) = 0.0d0
        work(4,4,i,j,k) = 0.0d0
        work(5,4,i,j,k) = 0.0d0
        work(6,4,i,j,k) = 0.0d0
        work(7,4,i,j,k) = 0.0d0
        work(8,4,i,j,k) = 0.0d0
      end do
      end do
      end do
!2026-06-06e

!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'density_gyro 0',t2-t1
!      endif
!      call wall_clock(t1)
        
!$omp target teams distribute parallel do &
!$omp& private(n,nc,ar1,ar,az1,az,aphi1,aphi)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do
        
!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'density_gyro 1',t2-t1
!      endif
!      call wall_clock(t1)

! 2026-06-06s      

! 2026-10-07, bug fixed by Hanzheng Li, "map(tofrom:imrk_dead)"
!$omp  target teams distribute parallel do map(tofrom:imrk_dead) &
!$omp& private(n,ia,ja,ka,idx,idx_dead)
      do n = 1, marker_num_gyro
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)
!$omp atomic capture
        imrk_grid(ia,ja,ka) = imrk_grid(ia,ja,ka) + 1
        idx = imrk_grid(ia,ja,ka)
!$omp end atomic

        if(idx.le.marker_local_max)then
          marker_index(idx,ia,ja,ka) = n
        else
!$omp atomic write
        imrk_grid(ia,ja,ka) = marker_local_max

!$omp atomic capture
        imrk_dead = imrk_dead + 1
        idx_dead = imrk_dead
!$omp end atomic
        
        marker_index_dead(idx_dead) = n
        end if
      end do

!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'density_gyro index',t2-t1
!      endif
!      call wall_clock(t1)

!$omp  target teams distribute parallel do collapse(3) thread_limit(256) &
!$omp& private(n,nc,ia,ja,ka,m,p0,p1,p2,mu1) &
!$omp& private(s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8) &
!$omp& private(v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8)
      do ka = 1, lphi-1
      do ja = 1, lz-1
      do ia = 1, lr-1

        s1 = 0.0d0; s2 = 0.0d0; s3 = 0.0d0; s4 = 0.0d0
        s5 = 0.0d0; s6 = 0.0d0; s7 = 0.0d0; s8 = 0.0d0
        u1 = 0.0d0; u2 = 0.0d0; u3 = 0.0d0; u4 = 0.0d0
        u5 = 0.0d0; u6 = 0.0d0; u7 = 0.0d0; u8 = 0.0d0
        v1 = 0.0d0; v2 = 0.0d0; v3 = 0.0d0; v4 = 0.0d0
        v5 = 0.0d0; v6 = 0.0d0; v7 = 0.0d0; v8 = 0.0d0
        w1 = 0.0d0; w2 = 0.0d0; w3 = 0.0d0; w4 = 0.0d0
        w5 = 0.0d0; w6 = 0.0d0; w7 = 0.0d0; w8 = 0.0d0

! !$omp  simd reduction(+:s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8) &
! !$omp& simd reduction(+:v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8)
      do m = 1, imrk_grid(ia,ja,ka)
        
        n = marker_index(m,ia,ja,ka)
        nc =(n-1)/ngyro + 1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

        s1 = s1 + aaa(1,n)*p0
        s2 = s2 + aaa(2,n)*p0
        s3 = s3 + aaa(3,n)*p0
        s4 = s4 + aaa(4,n)*p0
        s5 = s5 + aaa(5,n)*p0
        s6 = s6 + aaa(6,n)*p0
        s7 = s7 + aaa(7,n)*p0
        s8 = s8 + aaa(8,n)*p0
        
        u1 = u1 + aaa(1,n)*p1
        u2 = u2 + aaa(2,n)*p1
        u3 = u3 + aaa(3,n)*p1
        u4 = u4 + aaa(4,n)*p1
        u5 = u5 + aaa(5,n)*p1
        u6 = u6 + aaa(6,n)*p1
        u7 = u7 + aaa(7,n)*p1
        u8 = u8 + aaa(8,n)*p1
        
        v1 = v1 + aaa(1,n)*p2
        v2 = v2 + aaa(2,n)*p2
        v3 = v3 + aaa(3,n)*p2
        v4 = v4 + aaa(4,n)*p2
        v5 = v5 + aaa(5,n)*p2
        v6 = v6 + aaa(6,n)*p2
        v7 = v7 + aaa(7,n)*p2
        v8 = v8 + aaa(8,n)*p2
        
        w1 = w1 + aaa(1,n)*mu1
        w2 = w2 + aaa(2,n)*mu1
        w3 = w3 + aaa(3,n)*mu1
        w4 = w4 + aaa(4,n)*mu1
        w5 = w5 + aaa(5,n)*mu1
        w6 = w6 + aaa(6,n)*mu1
        w7 = w7 + aaa(7,n)*mu1
        w8 = w8 + aaa(8,n)*mu1
      end do
        
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + s1
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + s2
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + s3
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + s4
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + s5
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + s6
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + s7
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + s8

        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + u1
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + u2
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + u3
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + u4
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + u5
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + u6
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + u7
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + u8

        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + v1
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + v2
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + v3
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + v4
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + v5
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + v6
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + v7
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + v8

        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + w1
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + w2
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + w3
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + w4
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + w5
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + w6
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + w7
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + w8
      end do
      end do
      end do

!      call wall_clock(t2)
!      if(my_rank.eq.0)then
!        write(7,'(a,1pe14.5)')'density_gyro grid sum',t2-t1
!      endif
!      call wall_clock(t1)
      
! !$omp  target teams distribute parallel do &
!$omp  parallel do &  !2026-12-18, overflow markers are few and summed on the host
!$omp& private(m,n,nc,ia,ja,ka) &
!$omp& private(p0,p1,p2,mu1)
       do m = 1, imrk_dead
        n =  marker_index_dead(m)
        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0

!$omp atomic update
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + aaa(1,n)*p0
!$omp atomic update
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + aaa(2,n)*p0
!$omp atomic update
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + aaa(3,n)*p0
!$omp atomic update
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + aaa(4,n)*p0
!$omp atomic update
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + aaa(5,n)*p0
!$omp atomic update
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + aaa(6,n)*p0
!$omp atomic update
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + aaa(7,n)*p0
!$omp atomic update
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + aaa(8,n)*p0

!$omp atomic update
        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + aaa(1,n)*p1
!$omp atomic update
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + aaa(2,n)*p1
!$omp atomic update
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + aaa(3,n)*p1
!$omp atomic update
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + aaa(4,n)*p1
!$omp atomic update
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + aaa(5,n)*p1
!$omp atomic update
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + aaa(6,n)*p1
!$omp atomic update
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + aaa(7,n)*p1
!$omp atomic update
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + aaa(8,n)*p1

!$omp atomic update
        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + aaa(1,n)*p2
!$omp atomic update
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + aaa(2,n)*p2
!$omp atomic update
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + aaa(3,n)*p2
!$omp atomic update
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + aaa(4,n)*p2
!$omp atomic update
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + aaa(5,n)*p2
!$omp atomic update
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + aaa(6,n)*p2
!$omp atomic update
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + aaa(7,n)*p2
!$omp atomic update
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + aaa(8,n)*p2

!$omp atomic update
        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + aaa(1,n)*mu1
!$omp atomic update
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + aaa(2,n)*mu1
!$omp atomic update
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + aaa(3,n)*mu1
!$omp atomic update
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + aaa(4,n)*mu1
!$omp atomic update
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + aaa(5,n)*mu1
!$omp atomic update
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + aaa(6,n)*mu1
!$omp atomic update
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + aaa(7,n)*mu1
!$omp atomic update
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + aaa(8,n)*mu1
       end do

!       call wall_clock(t2)
!       if(my_rank.eq.0)then
!         write(7,'(a,1pe14.5)')'density_gyro dead sum',t2-t1
!       endif
!       call wall_clock(t1)

!$omp target teams distribute parallel do private(ia,ja,ka) collapse(3)
       do ka = 1, lphi
       do ja = 1, lz
       do ia = 1, lr
         dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) &
                             + work(8,1,ia-1,ja-1,ka-1) + work(7,1,ia,  ja-1,ka-1) &
                             + work(6,1,ia-1,ja,  ka-1) + work(5,1,ia,  ja,  ka-1) &
                             + work(4,1,ia-1,ja-1,ka  ) + work(3,1,ia,  ja-1,ka  ) &
                             + work(2,1,ia-1,ja,  ka  ) + work(1,1,ia,  ja,  ka  )
         mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) &
                             + work(8,2,ia-1,ja-1,ka-1) + work(7,2,ia,  ja-1,ka-1) &
                             + work(6,2,ia-1,ja,  ka-1) + work(5,2,ia,  ja,  ka-1) &
                             + work(4,2,ia-1,ja-1,ka  ) + work(3,2,ia,  ja-1,ka  ) &
                             + work(2,2,ia-1,ja,  ka  ) + work(1,2,ia,  ja,  ka  )
         ppara(ia,  ja,  ka) = ppara(ia,  ja,  ka) &
                             + work(8,3,ia-1,ja-1,ka-1) + work(7,3,ia,  ja-1,ka-1) &
                             + work(6,3,ia-1,ja,  ka-1) + work(5,3,ia,  ja,  ka-1) &
                             + work(4,3,ia-1,ja-1,ka  ) + work(3,3,ia,  ja-1,ka  ) &
                             + work(2,3,ia-1,ja,  ka  ) + work(1,3,ia,  ja,  ka  )
         pperp(ia,  ja,  ka) = pperp(ia,  ja,  ka) &
                             + work(8,4,ia-1,ja-1,ka-1) + work(7,4,ia,  ja-1,ka-1) &
                             + work(6,4,ia-1,ja,  ka-1) + work(5,4,ia,  ja,  ka-1) &
                             + work(4,4,ia-1,ja-1,ka  ) + work(3,4,ia,  ja-1,ka  ) &
                             + work(2,4,ia-1,ja,  ka  ) + work(1,4,ia,  ja,  ka  )
       end do
       end do
       end do

!       call wall_clock(t2)
!       if(my_rank.eq.0)then
!         write(7,'(a,1pe14.5)')'density_gyro work sum',t2-t1
!       endif
!       call wall_clock(t1)

! 2026-06-06e

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt4b(dns,mom,ppara,pperp)

!       call wall_clock(t2)
!       if(my_rank.eq.0)then
!         write(7,'(a,1pe14.5)')'density_gyro particle_mlt4b',t2-t1
!       endif
!       call wall_clock(t1)


       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18
!       call partsm1wopf(dns,cwwa)
!       call partsm1wopf(mom,cwwa)

!       call partsm1wopf(ppara,cwwa)
!       call partsm1wopf(pperp,cwwa)
!2024-12-21e

!       call wall_clock(t2)
!       if(my_rank.eq.0)then
!         write(7,'(a,1pe14.5)')'density_gyro partsm1wopf',t2-t1
!       endif
!       call wall_clock(t1)

! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt4(dns,mom,ppara,pperp)

!       call wall_clock(t2)
!       if(my_rank.eq.0)then
!          write(7,'(a,1pe14.5)')'density_gyro field_mlt4',t2-t1
!       endif
!       call wall_clock(t1)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp target teams distribute parallel do private(i,vol) !corrected by R. Seki
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol/mass
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
      end do
!      end do
!      end do


! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

! take only n=1 modes
!      n = 1
!      call n1(n,ppara)
!      call n1(n,pperp)

! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2 
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!      end do
!      end do

!       call wall_clock(t2)
!       if(my_rank.eq.0)then
!          write(7,'(a,1pe14.5)')'density_gyro last part',t2-t1
!       endif

end subroutine density_gyro
!--------------------------------------------------------------------
subroutine moments_gyro(marker_num,marker_num_gyro,mass,gc,gyro_phys &
                  ,dns,mom,ppara,pperp,qpara,qperp &
                  ,dns0,mom0,ppara0,pperp0,qpara0,qperp0)
! 2016-02-04, for FLR case
! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use mpiset
      use grid
      use field, only:babs,babs0
      use gyro, only:ngyro,marker_each_gyro
!      use mod_timer ! NEC TIMER
      implicit none

      integer::marker_num,nvec,marker_num_gyro
      real(8)::gc(ngc2,marker_num)
      real(8)::gyro_phys(2,marker_num_gyro)
      real(8)::mass
      real(8)::dns(lr,lz,lphi),mom(lr,lz,lphi)
      real(8)::ppara(lr,lz,lphi),pperp(lr,lz,lphi)
      real(8)::qpara(lr,lz,lphi),qperp(lr,lz,lphi)
      real(8)::dns0(lr,lz,lphi),mom0(lr,lz,lphi)
      real(8)::ppara0(lr,lz,lphi),pperp0(lr,lz,lphi)
      real(8)::qpara0(lr,lz,lphi),qperp0(lr,lz,lphi)
!2026-12-27s
      integer, save::ijk_a(3,marker_each_gyro)
      real(8), save::aaa(8,marker_each_gyro)
!2026-12-27e
      real(8), save::work(8,6,0:lr,0:lz,0:lphi) !2026-12-27
      integer::i,j,k,l,n,ia,ia1,ja,ja1,ka,ka1,lr1,lz1
      real(8)::ar,ar1,az,az1,aphi,aphi1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::vol,cwwa,cwwc
!      real(8)::d0,d1,d2,d3,d4,d5,t1,t2,t3,t4,t5
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::kr,kz,kphi
      real(8)::p0,p1,p2,mu1,p3,p1mu,mass1 !2015-09-21
      integer::n_min,n_max !2013-05-22
      real(8)::rngr1
      integer::nc
!2026-06-06s
      integer, save::marker_index(marker_local_max,lr,lz,lphi),imrk_grid(lr,lz,lphi)
      integer::marker_index_dead(marker_each_gyro),imrk_dead
      integer::m,idx,idx_dead
      real(8)::s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8
      real(8)::v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8
      real(8)::x1,x2,x3,x4,x5,x6,x7,x8,y1,y2,y3,y4,y5,y6,y7,y8
!2026-06-06e

      mass1 = 1.0d0/mass

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      rngr1 = 1.0d0/dble(ngyro)

      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = 0.0d0
        mom(i,1,1) = 0.0d0
        ppara(i,1,1) = 0.0d0
        pperp(i,1,1) = 0.0d0
        qpara(i,1,1) = 0.0d0
        qperp(i,1,1) = 0.0d0
        imrk_grid(i,1,1) = 0 !2026-06-06
      end do
      imrk_dead = 0 !2026-06-06

!2026-06-06s
!$omp target teams distribute parallel do private(i,j,k) collapse(3)
      do k = 0, lphi
      do j = 0, lz
      do i = 0, lr
        work(1,1,i,j,k) = 0.0d0
        work(2,1,i,j,k) = 0.0d0
        work(3,1,i,j,k) = 0.0d0
        work(4,1,i,j,k) = 0.0d0
        work(5,1,i,j,k) = 0.0d0
        work(6,1,i,j,k) = 0.0d0
        work(7,1,i,j,k) = 0.0d0
        work(8,1,i,j,k) = 0.0d0

        work(1,2,i,j,k) = 0.0d0
        work(2,2,i,j,k) = 0.0d0
        work(3,2,i,j,k) = 0.0d0
        work(4,2,i,j,k) = 0.0d0
        work(5,2,i,j,k) = 0.0d0
        work(6,2,i,j,k) = 0.0d0
        work(7,2,i,j,k) = 0.0d0
        work(8,2,i,j,k) = 0.0d0

        work(1,3,i,j,k) = 0.0d0
        work(2,3,i,j,k) = 0.0d0
        work(3,3,i,j,k) = 0.0d0
        work(4,3,i,j,k) = 0.0d0
        work(5,3,i,j,k) = 0.0d0
        work(6,3,i,j,k) = 0.0d0
        work(7,3,i,j,k) = 0.0d0
        work(8,3,i,j,k) = 0.0d0

        work(1,4,i,j,k) = 0.0d0
        work(2,4,i,j,k) = 0.0d0
        work(3,4,i,j,k) = 0.0d0
        work(4,4,i,j,k) = 0.0d0
        work(5,4,i,j,k) = 0.0d0
        work(6,4,i,j,k) = 0.0d0
        work(7,4,i,j,k) = 0.0d0
        work(8,4,i,j,k) = 0.0d0

        work(1,5,i,j,k) = 0.0d0
        work(2,5,i,j,k) = 0.0d0
        work(3,5,i,j,k) = 0.0d0
        work(4,5,i,j,k) = 0.0d0
        work(5,5,i,j,k) = 0.0d0
        work(6,5,i,j,k) = 0.0d0
        work(7,5,i,j,k) = 0.0d0
        work(8,5,i,j,k) = 0.0d0

        work(1,6,i,j,k) = 0.0d0
        work(2,6,i,j,k) = 0.0d0
        work(3,6,i,j,k) = 0.0d0
        work(4,6,i,j,k) = 0.0d0
        work(5,6,i,j,k) = 0.0d0
        work(6,6,i,j,k) = 0.0d0
        work(7,6,i,j,k) = 0.0d0
        work(8,6,i,j,k) = 0.0d0
      end do
      end do
      end do
!2026-06-06e

!$omp target teams distribute parallel do &
!$omp& private(n,nc,ar1,ar,az1,az,aphi1,aphi)
      do n = 1, marker_num_gyro
        nc =(n-1)/ngyro + 1
        ijk_a(1,n)=max(1,min(lr  -1,int((gyro_phys(1,n)-ma_mi_r)*dr1  ) + kr  ))
        ijk_a(2,n)=max(1,min(lz  -1,int(gyro_phys(2,n)          *dz1  ) + kz  ))
        ijk_a(3,n)=max(1,min(lphi-1,int(gc(3,nc)          *dphi1) + kphi))

        ar1  = max(0.0d0, min(1.0d0, (gyro_phys(1,n) - ma_mi_r)*dr1 -  dble(ijk_a(1,n) - kr)  ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, gyro_phys(2,n)*dz1 - dble(ijk_a(2,n) - kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, gc(3,nc)*dphi1 - dble(ijk_a(3,n) - kphi) ) )
        aphi = 1.0d0 - aphi1

        aaa(1,n) = ar *az *aphi
        aaa(2,n) = ar1*az *aphi
        aaa(3,n) = ar *az1*aphi
        aaa(4,n) = ar1*az1*aphi
        aaa(5,n) = ar *az *aphi1
        aaa(6,n) = ar1*az *aphi1
        aaa(7,n) = ar *az1*aphi1
        aaa(8,n) = ar1*az1*aphi1
      end do

! 2026-06-06s      

! 2026-10-07, bug fixed by Hanzheng Li, "map(tofrom:imrk_dead)"
!$omp  target teams distribute parallel do map(tofrom:imrk_dead) &
!$omp& private(n,ia,ja,ka,idx,idx_dead)
      do n = 1, marker_num_gyro
        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)
!$omp atomic capture
        imrk_grid(ia,ja,ka) = imrk_grid(ia,ja,ka) + 1
        idx = imrk_grid(ia,ja,ka)
!$omp end atomic

        if(idx.le.marker_local_max)then
          marker_index(idx,ia,ja,ka) = n
        else
!$omp atomic write
        imrk_grid(ia,ja,ka) = marker_local_max

!$omp atomic capture
        imrk_dead = imrk_dead + 1
        idx_dead = imrk_dead
!$omp end atomic
        
        marker_index_dead(idx_dead) = n
        end if
      end do

!$omp  target teams distribute parallel do collapse(3) thread_limit(256) &
!$omp& private(n,nc,ia,ja,ka,m,p0,p1,p2,mu1,p3,p1mu) &
!$omp& private(s1,s2,s3,s4,s5,s6,s7,s8,u1,u2,u3,u4,u5,u6,u7,u8) &
!$omp& private(v1,v2,v3,v4,v5,v6,v7,v8,w1,w2,w3,w4,w5,w6,w7,w8) &
!$omp& private(x1,x2,x3,x4,x5,x6,x7,x8,y1,y2,y3,y4,y5,y6,y7,y8)
      do ka = 1, lphi-1
      do ja = 1, lz-1
      do ia = 1, lr-1

        s1 = 0.0d0; s2 = 0.0d0; s3 = 0.0d0; s4 = 0.0d0
        s5 = 0.0d0; s6 = 0.0d0; s7 = 0.0d0; s8 = 0.0d0
        u1 = 0.0d0; u2 = 0.0d0; u3 = 0.0d0; u4 = 0.0d0
        u5 = 0.0d0; u6 = 0.0d0; u7 = 0.0d0; u8 = 0.0d0
        v1 = 0.0d0; v2 = 0.0d0; v3 = 0.0d0; v4 = 0.0d0
        v5 = 0.0d0; v6 = 0.0d0; v7 = 0.0d0; v8 = 0.0d0
        w1 = 0.0d0; w2 = 0.0d0; w3 = 0.0d0; w4 = 0.0d0
        w5 = 0.0d0; w6 = 0.0d0; w7 = 0.0d0; w8 = 0.0d0
        x1 = 0.0d0; x2 = 0.0d0; x3 = 0.0d0; x4 = 0.0d0
        x5 = 0.0d0; x6 = 0.0d0; x7 = 0.0d0; x8 = 0.0d0
        y1 = 0.0d0; y2 = 0.0d0; y3 = 0.0d0; y4 = 0.0d0
        y5 = 0.0d0; y6 = 0.0d0; y7 = 0.0d0; y8 = 0.0d0

      do m = 1, imrk_grid(ia,ja,ka)
        
        n = marker_index(m,ia,ja,ka)
        nc =(n-1)/ngyro + 1

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

        s1 = s1 + aaa(1,n)*p0
        s2 = s2 + aaa(2,n)*p0
        s3 = s3 + aaa(3,n)*p0
        s4 = s4 + aaa(4,n)*p0
        s5 = s5 + aaa(5,n)*p0
        s6 = s6 + aaa(6,n)*p0
        s7 = s7 + aaa(7,n)*p0
        s8 = s8 + aaa(8,n)*p0
        
        u1 = u1 + aaa(1,n)*p1
        u2 = u2 + aaa(2,n)*p1
        u3 = u3 + aaa(3,n)*p1
        u4 = u4 + aaa(4,n)*p1
        u5 = u5 + aaa(5,n)*p1
        u6 = u6 + aaa(6,n)*p1
        u7 = u7 + aaa(7,n)*p1
        u8 = u8 + aaa(8,n)*p1
        
        v1 = v1 + aaa(1,n)*p2
        v2 = v2 + aaa(2,n)*p2
        v3 = v3 + aaa(3,n)*p2
        v4 = v4 + aaa(4,n)*p2
        v5 = v5 + aaa(5,n)*p2
        v6 = v6 + aaa(6,n)*p2
        v7 = v7 + aaa(7,n)*p2
        v8 = v8 + aaa(8,n)*p2
        
        w1 = w1 + aaa(1,n)*mu1
        w2 = w2 + aaa(2,n)*mu1
        w3 = w3 + aaa(3,n)*mu1
        w4 = w4 + aaa(4,n)*mu1
        w5 = w5 + aaa(5,n)*mu1
        w6 = w6 + aaa(6,n)*mu1
        w7 = w7 + aaa(7,n)*mu1
        w8 = w8 + aaa(8,n)*mu1
        
        x1 = x1 + aaa(1,n)*p3
        x2 = x2 + aaa(2,n)*p3
        x3 = x3 + aaa(3,n)*p3
        x4 = x4 + aaa(4,n)*p3
        x5 = x5 + aaa(5,n)*p3
        x6 = x6 + aaa(6,n)*p3
        x7 = x7 + aaa(7,n)*p3
        x8 = x8 + aaa(8,n)*p3
        
        y1 = y1 + aaa(1,n)*p1mu
        y2 = y2 + aaa(2,n)*p1mu
        y3 = y3 + aaa(3,n)*p1mu
        y4 = y4 + aaa(4,n)*p1mu
        y5 = y5 + aaa(5,n)*p1mu
        y6 = y6 + aaa(6,n)*p1mu
        y7 = y7 + aaa(7,n)*p1mu
        y8 = y8 + aaa(8,n)*p1mu
      end do
        
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + s1
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + s2
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + s3
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + s4
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + s5
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + s6
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + s7
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + s8

        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + u1
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + u2
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + u3
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + u4
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + u5
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + u6
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + u7
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + u8

        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + v1
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + v2
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + v3
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + v4
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + v5
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + v6
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + v7
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + v8

        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + w1
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + w2
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + w3
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + w4
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + w5
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + w6
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + w7
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + w8

        work(1, 5, ia, ja, ka ) = work(1, 5, ia, ja, ka ) + x1
        work(2, 5, ia, ja, ka ) = work(2, 5, ia, ja, ka ) + x2
        work(3, 5, ia, ja, ka ) = work(3, 5, ia, ja, ka ) + x3
        work(4, 5, ia, ja, ka ) = work(4, 5, ia, ja, ka ) + x4
        work(5, 5, ia, ja, ka ) = work(5, 5, ia, ja, ka ) + x5
        work(6, 5, ia, ja, ka ) = work(6, 5, ia, ja, ka ) + x6
        work(7, 5, ia, ja, ka ) = work(7, 5, ia, ja, ka ) + x7
        work(8, 5, ia, ja, ka ) = work(8, 5, ia, ja, ka ) + x8

        work(1, 6, ia, ja, ka ) = work(1, 6, ia, ja, ka ) + y1
        work(2, 6, ia, ja, ka ) = work(2, 6, ia, ja, ka ) + y2
        work(3, 6, ia, ja, ka ) = work(3, 6, ia, ja, ka ) + y3
        work(4, 6, ia, ja, ka ) = work(4, 6, ia, ja, ka ) + y4
        work(5, 6, ia, ja, ka ) = work(5, 6, ia, ja, ka ) + y5
        work(6, 6, ia, ja, ka ) = work(6, 6, ia, ja, ka ) + y6
        work(7, 6, ia, ja, ka ) = work(7, 6, ia, ja, ka ) + y7
        work(8, 6, ia, ja, ka ) = work(8, 6, ia, ja, ka ) + y8
      end do
      end do
      end do
        
! !$omp  target teams distribute parallel do &
!$omp  parallel do &  !2026-12-18, overflow markers are few and summed on the host
!$omp& private(m,n,nc,ia,ja,ka) &
!$omp& private(p0,p1,p2,mu1,p3,p1mu)
       do m = 1, imrk_dead
        n =  marker_index_dead(m)
        nc =(n-1)/ngyro + 1

        ia=ijk_a(1,n)
        ja=ijk_a(2,n)
        ka=ijk_a(3,n)

! gc_x(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc(6,nc)*gc(7,nc)*rngr1 !rngr1 is multiplied
        p1 =  gc(4,nc)*p0
        p2 =  gc(4,nc)*p1
        mu1 = gc(5,nc)*p0
        p3  = gc(4,nc)*p2
        p1mu= gc(4,nc)*mu1

!$omp atomic update
        work(1, 1, ia, ja, ka ) = work(1, 1, ia, ja, ka ) + aaa(1,n)*p0
!$omp atomic update
        work(2, 1, ia, ja, ka ) = work(2, 1, ia, ja, ka ) + aaa(2,n)*p0
!$omp atomic update
        work(3, 1, ia, ja, ka ) = work(3, 1, ia, ja, ka ) + aaa(3,n)*p0
!$omp atomic update
        work(4, 1, ia, ja, ka ) = work(4, 1, ia, ja, ka ) + aaa(4,n)*p0
!$omp atomic update
        work(5, 1, ia, ja, ka ) = work(5, 1, ia, ja, ka ) + aaa(5,n)*p0
!$omp atomic update
        work(6, 1, ia, ja, ka ) = work(6, 1, ia, ja, ka ) + aaa(6,n)*p0
!$omp atomic update
        work(7, 1, ia, ja, ka ) = work(7, 1, ia, ja, ka ) + aaa(7,n)*p0
!$omp atomic update
        work(8, 1, ia, ja, ka ) = work(8, 1, ia, ja, ka ) + aaa(8,n)*p0

!$omp atomic update
        work(1, 2, ia, ja, ka ) = work(1, 2, ia, ja, ka ) + aaa(1,n)*p1
!$omp atomic update
        work(2, 2, ia, ja, ka ) = work(2, 2, ia, ja, ka ) + aaa(2,n)*p1
!$omp atomic update
        work(3, 2, ia, ja, ka ) = work(3, 2, ia, ja, ka ) + aaa(3,n)*p1
!$omp atomic update
        work(4, 2, ia, ja, ka ) = work(4, 2, ia, ja, ka ) + aaa(4,n)*p1
!$omp atomic update
        work(5, 2, ia, ja, ka ) = work(5, 2, ia, ja, ka ) + aaa(5,n)*p1
!$omp atomic update
        work(6, 2, ia, ja, ka ) = work(6, 2, ia, ja, ka ) + aaa(6,n)*p1
!$omp atomic update
        work(7, 2, ia, ja, ka ) = work(7, 2, ia, ja, ka ) + aaa(7,n)*p1
!$omp atomic update
        work(8, 2, ia, ja, ka ) = work(8, 2, ia, ja, ka ) + aaa(8,n)*p1

!$omp atomic update
        work(1, 3, ia, ja, ka ) = work(1, 3, ia, ja, ka ) + aaa(1,n)*p2
!$omp atomic update
        work(2, 3, ia, ja, ka ) = work(2, 3, ia, ja, ka ) + aaa(2,n)*p2
!$omp atomic update
        work(3, 3, ia, ja, ka ) = work(3, 3, ia, ja, ka ) + aaa(3,n)*p2
!$omp atomic update
        work(4, 3, ia, ja, ka ) = work(4, 3, ia, ja, ka ) + aaa(4,n)*p2
!$omp atomic update
        work(5, 3, ia, ja, ka ) = work(5, 3, ia, ja, ka ) + aaa(5,n)*p2
!$omp atomic update
        work(6, 3, ia, ja, ka ) = work(6, 3, ia, ja, ka ) + aaa(6,n)*p2
!$omp atomic update
        work(7, 3, ia, ja, ka ) = work(7, 3, ia, ja, ka ) + aaa(7,n)*p2
!$omp atomic update
        work(8, 3, ia, ja, ka ) = work(8, 3, ia, ja, ka ) + aaa(8,n)*p2

!$omp atomic update
        work(1, 4, ia, ja, ka ) = work(1, 4, ia, ja, ka ) + aaa(1,n)*mu1
!$omp atomic update
        work(2, 4, ia, ja, ka ) = work(2, 4, ia, ja, ka ) + aaa(2,n)*mu1
!$omp atomic update
        work(3, 4, ia, ja, ka ) = work(3, 4, ia, ja, ka ) + aaa(3,n)*mu1
!$omp atomic update
        work(4, 4, ia, ja, ka ) = work(4, 4, ia, ja, ka ) + aaa(4,n)*mu1
!$omp atomic update
        work(5, 4, ia, ja, ka ) = work(5, 4, ia, ja, ka ) + aaa(5,n)*mu1
!$omp atomic update
        work(6, 4, ia, ja, ka ) = work(6, 4, ia, ja, ka ) + aaa(6,n)*mu1
!$omp atomic update
        work(7, 4, ia, ja, ka ) = work(7, 4, ia, ja, ka ) + aaa(7,n)*mu1
!$omp atomic update
        work(8, 4, ia, ja, ka ) = work(8, 4, ia, ja, ka ) + aaa(8,n)*mu1

!$omp atomic update
        work(1, 5, ia, ja, ka ) = work(1, 5, ia, ja, ka ) + aaa(1,n)*p3
!$omp atomic update
        work(2, 5, ia, ja, ka ) = work(2, 5, ia, ja, ka ) + aaa(2,n)*p3
!$omp atomic update
        work(3, 5, ia, ja, ka ) = work(3, 5, ia, ja, ka ) + aaa(3,n)*p3
!$omp atomic update
        work(4, 5, ia, ja, ka ) = work(4, 5, ia, ja, ka ) + aaa(4,n)*p3
!$omp atomic update
        work(5, 5, ia, ja, ka ) = work(5, 5, ia, ja, ka ) + aaa(5,n)*p3
!$omp atomic update
        work(6, 5, ia, ja, ka ) = work(6, 5, ia, ja, ka ) + aaa(6,n)*p3
!$omp atomic update
        work(7, 5, ia, ja, ka ) = work(7, 5, ia, ja, ka ) + aaa(7,n)*p3
!$omp atomic update
        work(8, 5, ia, ja, ka ) = work(8, 5, ia, ja, ka ) + aaa(8,n)*p3

!$omp atomic update
        work(1, 6, ia, ja, ka ) = work(1, 6, ia, ja, ka ) + aaa(1,n)*p1mu
!$omp atomic update
        work(2, 6, ia, ja, ka ) = work(2, 6, ia, ja, ka ) + aaa(2,n)*p1mu
!$omp atomic update
        work(3, 6, ia, ja, ka ) = work(3, 6, ia, ja, ka ) + aaa(3,n)*p1mu
!$omp atomic update
        work(4, 6, ia, ja, ka ) = work(4, 6, ia, ja, ka ) + aaa(4,n)*p1mu
!$omp atomic update
        work(5, 6, ia, ja, ka ) = work(5, 6, ia, ja, ka ) + aaa(5,n)*p1mu
!$omp atomic update
        work(6, 6, ia, ja, ka ) = work(6, 6, ia, ja, ka ) + aaa(6,n)*p1mu
!$omp atomic update
        work(7, 6, ia, ja, ka ) = work(7, 6, ia, ja, ka ) + aaa(7,n)*p1mu
!$omp atomic update
        work(8, 6, ia, ja, ka ) = work(8, 6, ia, ja, ka ) + aaa(8,n)*p1mu
       end do

!$omp target teams distribute parallel do private(ia,ja,ka) collapse(3)
       do ka = 1, lphi
       do ja = 1, lz
       do ia = 1, lr
         dns(ia,  ja,  ka  ) = dns(ia,  ja,  ka  ) &
                             + work(8,1,ia-1,ja-1,ka-1) + work(7,1,ia,  ja-1,ka-1) &
                             + work(6,1,ia-1,ja,  ka-1) + work(5,1,ia,  ja,  ka-1) &
                             + work(4,1,ia-1,ja-1,ka  ) + work(3,1,ia,  ja-1,ka  ) &
                             + work(2,1,ia-1,ja,  ka  ) + work(1,1,ia,  ja,  ka  )
         mom(ia,  ja,  ka  ) = mom(ia,  ja,  ka  ) &
                             + work(8,2,ia-1,ja-1,ka-1) + work(7,2,ia,  ja-1,ka-1) &
                             + work(6,2,ia-1,ja,  ka-1) + work(5,2,ia,  ja,  ka-1) &
                             + work(4,2,ia-1,ja-1,ka  ) + work(3,2,ia,  ja-1,ka  ) &
                             + work(2,2,ia-1,ja,  ka  ) + work(1,2,ia,  ja,  ka  )
         ppara(ia,  ja,  ka) = ppara(ia,  ja,  ka) &
                             + work(8,3,ia-1,ja-1,ka-1) + work(7,3,ia,  ja-1,ka-1) &
                             + work(6,3,ia-1,ja,  ka-1) + work(5,3,ia,  ja,  ka-1) &
                             + work(4,3,ia-1,ja-1,ka  ) + work(3,3,ia,  ja-1,ka  ) &
                             + work(2,3,ia-1,ja,  ka  ) + work(1,3,ia,  ja,  ka  )
         pperp(ia,  ja,  ka) = pperp(ia,  ja,  ka) &
                             + work(8,4,ia-1,ja-1,ka-1) + work(7,4,ia,  ja-1,ka-1) &
                             + work(6,4,ia-1,ja,  ka-1) + work(5,4,ia,  ja,  ka-1) &
                             + work(4,4,ia-1,ja-1,ka  ) + work(3,4,ia,  ja-1,ka  ) &
                             + work(2,4,ia-1,ja,  ka  ) + work(1,4,ia,  ja,  ka  )
         qpara(ia,  ja,  ka) = qpara(ia,  ja,  ka) &
                             + work(8,5,ia-1,ja-1,ka-1) + work(7,5,ia,  ja-1,ka-1) &
                             + work(6,5,ia-1,ja,  ka-1) + work(5,5,ia,  ja,  ka-1) &
                             + work(4,5,ia-1,ja-1,ka  ) + work(3,5,ia,  ja-1,ka  ) &
                             + work(2,5,ia-1,ja,  ka  ) + work(1,5,ia,  ja,  ka  )
         qperp(ia,  ja,  ka) = qperp(ia,  ja,  ka) &
                             + work(8,6,ia-1,ja-1,ka-1) + work(7,6,ia,  ja-1,ka-1) &
                             + work(6,6,ia-1,ja,  ka-1) + work(5,6,ia,  ja,  ka-1) &
                             + work(4,6,ia-1,ja-1,ka  ) + work(3,6,ia,  ja-1,ka  ) &
                             + work(2,6,ia-1,ja,  ka  ) + work(1,6,ia,  ja,  ka  )
       end do
       end do
       end do

! smoothing

       cwwa = 0.5d0
!       cwwc =-1.d0/6.d0 

!2024-12-21s, correction suggested by Panith Adulsiriswad
       call periodic_particle_mlt6b(dns,mom,ppara,pperp,qpara,qperp)
       call partsm1wopf_mlt4(dns,mom,ppara,pperp,cwwa) !2026-12-18

!       call partsm1wopf(dns,cwwa)
!       call partsm1wopf(mom,cwwa)

!       call partsm1wopf(ppara,cwwa)
!       call partsm1wopf(pperp,cwwa)

       call partsm1wopf(qpara,cwwa)
       call partsm1wopf(qperp,cwwa)
!2024-12-21e
! 2026-02-22, partsm1wopf does not impose periodic condition
       call periodic_field_mlt6(dns,mom,ppara,pperp,qpara,qperp)

! calculate density (per volume)

!      do k = 1, lphi
!      do j = 1, lz
!      do i = 1, lr
!$omp target teams distribute parallel do private(i,vol) !corrected by R. Seki
      do i = 1, lrzphi
        vol = 1.0d0/(grr(i,1,1)*dr*dz*dphi)
        dns(i,1,1) = dns(i,1,1)*vol
        mom(i,1,1) = mom(i,1,1)*vol
        ppara(i,1,1) = ppara(i,1,1)*vol*mass1
        pperp(i,1,1) = pperp(i,1,1)*vol*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1)*vol*mass1**2
        qperp(i,1,1) = qperp(i,1,1)*vol*babs(i,1,1)*mass1
      end do
!      end do
!      end do

! wall effect

      lr1 = lr - 1
      lz1 = lz - 1

      if(my_rank_r.eq.(mpi_proc_r-1))then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(lr1,j,1) = dns(lr1,j,1) + dns(lr,j,1)
          mom(lr1,j,1) = mom(lr1,j,1) + mom(lr,j,1)
          dns(lr,j,1) = 0.0d0
          mom(lr,j,1) = 0.0d0

          ppara(lr1,j,1) = ppara(lr1,j,1) + ppara(lr,j,1)
          pperp(lr1,j,1) = pperp(lr1,j,1) + pperp(lr,j,1)
          ppara(lr,j,1) = 0.0d0
          pperp(lr,j,1) = 0.0d0

          qpara(lr1,j,1) = qpara(lr1,j,1) + qpara(lr,j,1)
          qperp(lr1,j,1) = qperp(lr1,j,1) + qperp(lr,j,1)
          qpara(lr,j,1) = 0.0d0
          qperp(lr,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_r.eq.0)then
!      do k = 1, lphi
!      do j = 1, lz
!$omp target teams distribute parallel do private(j)
       do j = 1, lzphi
          dns(2,j,1) = dns(2,j,1) + dns(1,j,1)
          mom(2,j,1) = mom(2,j,1) + mom(1,j,1)
          dns(1,j,1) = 0.0d0
          mom(1,j,1) = 0.0d0

          ppara(2,j,1) = ppara(2,j,1) + ppara(1,j,1)
          pperp(2,j,1) = pperp(2,j,1) + pperp(1,j,1)
          ppara(1,j,1) = 0.0d0
          pperp(1,j,1) = 0.0d0

          qpara(2,j,1) = qpara(2,j,1) + qpara(1,j,1)
          qperp(2,j,1) = qperp(2,j,1) + qperp(1,j,1)
          qpara(1,j,1) = 0.0d0
          qperp(1,j,1) = 0.0d0
       end do
!      end do
      end if

      if(my_rank_z.eq.(mpi_proc_z-1))then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,lz1,k) = dns(i,lz1,k) + dns(i,lz,k)
          mom(i,lz1,k) = mom(i,lz1,k) + mom(i,lz,k)
          dns(i,lz,k) = 0.0d0
          mom(i,lz,k) = 0.0d0

          ppara(i,lz1,k) = ppara(i,lz1,k) + ppara(i,lz,k)
          pperp(i,lz1,k) = pperp(i,lz1,k) + pperp(i,lz,k)
          ppara(i,lz,k) = 0.0d0
          pperp(i,lz,k) = 0.0d0

          qpara(i,lz1,k) = qpara(i,lz1,k) + qpara(i,lz,k)
          qperp(i,lz1,k) = qperp(i,lz1,k) + qperp(i,lz,k)
          qpara(i,lz,k) = 0.0d0
          qperp(i,lz,k) = 0.0d0
       end do
       end do
      end if 

      if(my_rank_z.eq.0)then
!$omp target teams distribute parallel do private(k,i) collapse(2)
       do k = 1, lphi
       do i = 1, lr
          dns(i,2,k) = dns(i,2,k) + dns(i,1,k)
          mom(i,2,k) = mom(i,2,k) + mom(i,1,k)
          dns(i,1,k) = 0.0d0
          mom(i,1,k) = 0.0d0

          ppara(i,2,k) = ppara(i,2,k) + ppara(i,1,k)
          pperp(i,2,k) = pperp(i,2,k) + pperp(i,1,k)
          ppara(i,1,k) = 0.0d0
          pperp(i,1,k) = 0.0d0

          qpara(i,2,k) = qpara(i,2,k) + qpara(i,1,k)
          qperp(i,2,k) = qperp(i,2,k) + qperp(i,1,k)
          qpara(i,1,k) = 0.0d0
          qperp(i,1,k) = 0.0d0
       end do
       end do
      end if 

      if(.not.flag_stored)then !2012-05-02
! take modes n_min <= n <=n_max
!      n_min = 1
!      n_max = 2
!      call lowpass2_mlt2(n_min,n_max,dns,mom)
!      call lowpass2_mlt2(n_min,n_max,ppara,pperp)
!      call lowpass2_mlt2(n_min,n_max,qpara,qperp)
!2013-05-22 end

      end if !2012-05-02

!2014-08-28s
!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        dns(i,1,1) = dns(i,1,1) + dns0(i,1,1)
        mom(i,1,1) = mom(i,1,1) + mom0(i,1,1)
        ppara(i,1,1) = ppara(i,1,1) + ppara0(i,1,1)
        pperp(i,1,1) = pperp(i,1,1) + pperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
        qpara(i,1,1) = qpara(i,1,1) + qpara0(i,1,1)
        qperp(i,1,1) = qperp(i,1,1) + qperp0(i,1,1)/babs0(i,1,1)*babs(i,1,1)
      end do
!2014-08-28e

!            call wall_clock(d5)
!            t5 = d5 - d4
!            if(my_rank.eq.0)then
!            write(6,*)'density 5, t5=',t5
!            end if

end subroutine moments_gyro

end module amdgpu
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
module x86cpu
! created by Jialei Wang
  
! push_particle_x86 and density_particle_x86 are used for all the settings of the
! original subroutines push_particle and density_particle: w/ and w/o FLR,
! type=0, 1, 2, 3 for alpha particles, and thermal ions for KTI.
! mhd_x86 and e_field_x86 (w/o KTI), mhd_kti_x86 and e_field_kti_x86 (KTI), and
! gradmg_x86 are used for flag_HM=.false. and .true..
! The equations and the numerical schemes are the same as those of the original
! subroutines.
! MPI + OpenMP, 2026-12-23: the markers are divided into lpara parts (SMP2, SMP4, etc.),
! and the moments of each part are deposited in its own array. the loops over the grid
! points are divided in phi. MPI is called outside of the parallel regions.
! recursive subroutines: the local arrays are on the stack also for flat MPI.
  use mpiset
  implicit none
  private
  public::nact_a,nact_i,rank_x86,init_x86,order_particle_x86,com_particle_x86,push_particle_x86 &
         ,density_particle_x86,mhd_x86,e_field_x86,gradmg_x86,mhd_kti_x86,e_field_kti_x86

! active markers are in slots 1..nact_a (alpha) and 1..nact_i (ion), see
! order_particle_x86 and count_x86.
! the operators are calculated on the owned region plus the shadow width which is
! needed. the shadows of the MHD fields have the width mshd in r and z
! (mhd_boundary_x86): B, u and rho are used up to owned+4 (e_field_x86 and gradmg_x86
! on owned+2) and up to the satellites, prs up to owned+2. mshd (4 to lr_shd) is
! chosen in init_x86 from the largest gyroradius. guiding centers must be in owned+2,
! and satellites in owned+mshd if mshd < lr_shd, otherwise the run stops.
  integer::nact_a=marker_a,nact_i=marker_i
  logical::l_kti=.false.,l_hm=.false.,l_flr=.false.
  logical::l_dep=.false.             ! KTI w/o FLR: the markers are deposited in push_x86
  integer, parameter::nblk=128     ! block length of the marker loops
  integer::is0,ie0,js0,je0         ! owned region
  integer::is2,ie2,js2,je2         ! owned region + 2
  integer::is4,ie4,js4,je4         ! owned region + mshd
  integer::mdep                    ! layers of the shadows with the deposition of the markers
  integer::mshd=4                  ! shadow width of the MHD fields in r and z (mhd_boundary_x86)
  logical::wall_r0,wall_r1,wall_z0,wall_z1

! fe: er,ez,ephi,epara,br-br0,bz-bz0,bphi-bphi0,(not used)
!     at satellites (w/ FLR) or at guiding center (w/o FLR)
! fd: gradbr,gradbz,gradbphi,curvbr,curvbz,curvbphi,babs,(not used) at guiding center
! fsa (alpha), fsi (ion): br0,bz0,bphi0,psi_r,psi_z,vcrit,dns0,dns0_r,dns0_z
!    ,temp0,temp0_r,temp0_z,gradb0_r,gradb0_z,psi,(not used) at guiding center
  real(8)::fe(8,lr,lz,lphi),fd(8,lr,lz,lphi),fsa(16,lr,lz),fsi(16,lr,lz)
! the last dimension of wk and wk4: parts of the markers (1:lpara), see sum_x86
! kd: planes in phi where the markers of each part are deposited
  real(8)::wk(2,lr,lz,lphi,lpara),pw(lr,lz,lphi,2)
! KTI: (dns,mom,ppara,pperp) of ions and alpha particles in wk4, and in pwk(:,:,:,1:4) and
! pwk(:,:,:,5:8); rho and the parallel electric field for e_field_kti_x86 in pwk(:,:,:,1),
! pwk(:,:,:,5) and pwk(:,:,:,9), see density_particle_x86
  real(8)::wk4(4,lr,lz,lphi,2,lpara),pwk(lr,lz,lphi,9)
  integer::kd(2,2,lpara)
  real(8)::gb(lr,lz,lphi,6),er7(lr,lz,lphi,7)
! gs1, gs2: values of the markers in the Runge-Kutta steps (r,z,phi,p,weight,p_phi)
  real(8)::gs1_a(marker_a,6),gs2_a(marker_a,6),gs1_i(marker_i,6),gs2_i(marker_i,6)

contains
!--------------------------------------------------------------------
subroutine rank_x86
! called in subroutine start_mpi. my_rank is changed so that each node has a block of
! (r,z) domains with all the toroidal sections, and the communication in phi is made
! inside the node. mpi_comm_world is used only for the collective communications and to
! make r_world, z_world, phi_world, etc. from my_rank, and my_rank=0 is not changed.
! the results do not depend on the numbering of the processes.
! my_rank is not changed if the processes are not distributed equally to the nodes,
! or if the number of processes per node is not a multiple of the toroidal sections.
!--------------------------------------------------------------------
      integer::node_world,irank_node,nproc_node,inode,n(2)
      integer::nb,nbr,nbz,i,ir,iz,iphi

      if(nprocess.ne.mpi_proc_mhd)return

! processes in the node, and the number of the node (0,1,...)
      call mpi_comm_split_type(mpi_comm_world,mpi_comm_type_shared,my_rank,mpi_info_null,node_world,mpi_err)
      call mpi_comm_rank(node_world,irank_node,mpi_err)
      call mpi_comm_size(node_world,nproc_node,mpi_err)
      i = 0
      if(irank_node.eq.0)i = 1
      call mpi_scan(i,inode,1,mpi_integer,mpi_sum,mpi_comm_world,mpi_err)
      inode = inode - 1
      call mpi_bcast(inode,1,mpi_integer,0,node_world,mpi_err)
      call mpi_comm_free(node_world,mpi_err)
      n(1) = nproc_node
      n(2) =-nproc_node
      call mpi_allreduce(mpi_in_place,n,2,mpi_integer,mpi_max,mpi_comm_world,mpi_err)
      if(n(1).ne.-n(2).or.mod(nproc_node,mpi_proc_phi).ne.0)return

! block of nbr*nbz domains in (r,z), as square as possible
      nb = nproc_node/mpi_proc_phi
      nbr = 0
      nbz = 0
      do i = 1, nb
        if(mod(nb,i).ne.0.or.mod(mpi_proc_r,i).ne.0.or.mod(mpi_proc_z,nb/i).ne.0)cycle
        if(nbr.eq.0.or.i+nb/i.lt.nbr+nbz)then
          nbr = i
          nbz = nb/i
        end if
      end do
      if(nbr.eq.0)return

! order in the node: r, phi, z
      ir = mod(irank_node,nbr) + nbr*mod(inode,mpi_proc_r/nbr)
      iphi = mod(irank_node/nbr,mpi_proc_phi)
      iz = irank_node/(nbr*mpi_proc_phi) + nbz*(inode/(mpi_proc_r/nbr))
      my_rank = ir + iz*mpi_proc_r + iphi*mpi_proc_pol

end subroutine rank_x86
!--------------------------------------------------------------------
subroutine init_x86(flag_FLR,flag_HM,flag_KTI)
! called once after the equilibrium and the markers (or the restart data) are ready
! type_a (type_i) = 0, 1, 2, 3, ngyro=4 for FLR, axisymmetric equilibrium
! flag_KTI is given by the main program
!--------------------------------------------------------------------
      use field
      use particle, only:type_a,type_i,gc_a,node_a,gc_i,node_i
      use gyro, only:ngyro
      use grid
      logical::flag_FLR,flag_HM,flag_KTI
      integer::i,j,k
      real(8)::dev,amu_max,b_min,rhog_max
      logical::flag_ok

      l_kti = flag_KTI
      l_hm = flag_HM

      flag_ok = type_a.ge.0.and.type_a.le.3
      if(l_kti)flag_ok = flag_ok.and.type_i.ge.0.and.type_i.le.3
      if(flag_FLR)flag_ok = flag_ok.and.ngyro.eq.4
      flag_ok = flag_ok.and.min(lr_shd,lz_shd).ge.4
      if(.not.flag_ok)then
        if(my_rank.eq.0)write(6,*)'x86cpu: this setting is not supported, type_a=',type_a
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

      is0 = lrstart; ie0 = lrend; js0 = lzstart; je0 = lzend
      is2 = max(1,is0-2); ie2 = min(lr,ie0+2); js2 = max(1,js0-2); je2 = min(lz,je0+2)
      wall_r0 = my_rank_r.eq.0
      wall_r1 = my_rank_r.eq.mpi_proc_r-1
      wall_z0 = my_rank_z.eq.0
      wall_z1 = my_rank_z.eq.mpi_proc_z-1

! the equilibrium quantities must not depend on phi
      dev = 0.0d0
      do k = 1, lphi
        dev = max(dev,maxval(abs(dns_a0_phi(:,:,k))),maxval(abs(temp_a0_phi(:,:,k))) &
                 ,maxval(abs(psi_phi(:,:,k))),maxval(abs(fld(33,:,:,k))) &
                 ,maxval(abs(br0(:,:,k)-br0(:,:,3))),maxval(abs(dns_a0(:,:,k)-dns_a0(:,:,3))) &
                 ,maxval(abs(psi(:,:,k)-psi(:,:,3))),maxval(abs(temp_a0(:,:,k)-temp_a0(:,:,3))))
        if(l_kti)dev = max(dev,maxval(abs(dns_i0_phi(:,:,k))),maxval(abs(temp_i0_phi(:,:,k))) &
                 ,maxval(abs(dns_i0(:,:,k)-dns_i0(:,:,3))),maxval(abs(temp_i0(:,:,k)-temp_i0(:,:,3))))
      end do
      call mpi_allreduce(mpi_in_place,dev,1,mpi_real8,mpi_max,mpi_comm_world,mpi_err)
      if(dev.gt.1.0d-12)then
        if(my_rank.eq.0)write(6,*)'x86cpu: equilibrium is not axisymmetric',dev
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

! width of the shadows of the MHD fields: the satellites of the marker with the
! largest magnetic moment at the weakest magnetic field must be inside. guiding
! centers are in owned+1 (+1 for the interpolation)
      mshd = 4
      if(flag_FLR)then
        amu_max = 0.0d0
        do i = 1, marker_a
          if(node_a(i).eq.my_rank.and.gc_a(7,i).gt.0.0d0)amu_max = max(amu_max,gc_a(5,i)*m_a/e_a**2)
        end do
        if(l_kti)then
          do i = 1, marker_i
            if(node_i(i).eq.my_rank.and.gc_i(7,i).gt.0.0d0)amu_max = max(amu_max,gc_i(5,i)*m_i/e_i**2)
          end do
        end if
        b_min = minval(babs0)
        call mpi_allreduce(mpi_in_place,amu_max,1,mpi_real8,mpi_max,mpi_comm_world,mpi_err)
        call mpi_allreduce(mpi_in_place,b_min,1,mpi_real8,mpi_min,mpi_comm_world,mpi_err)
        rhog_max = sqrt(amu_max/(0.95d0*max(eps_b,b_min)))
        mshd = max(4, 3 + int(rhog_max/dr), 3 + int(rhog_max/dz))
        if(mshd.gt.min(lr_shd,lz_shd))then
          if(my_rank.eq.0)write(6,*)'x86cpu: the largest gyroradius may exceed the shadow width' &
                                   ,' rhog_max=',rhog_max
          mshd = min(lr_shd,lz_shd)
        end if
      end if
      is4 = max(1,is0-mshd); ie4 = min(lr,ie0+mshd); js4 = max(1,js0-mshd); je4 = min(lz,je0+mshd)
! guiding centers in owned+2 (w/o FLR) or satellites in owned+mshd (w/ FLR), +1 for the cell
      mdep = 3
      if(flag_FLR)mdep = min(mshd+1,lr_shd,lz_shd)
      l_flr = flag_FLR
      if(my_rank.eq.0)write(6,*)'x86cpu: l_kti=',l_kti,' l_hm=',l_hm,' mshd=',mshd

      fe = 0.0d0; fd = 0.0d0; fsa = 0.0d0; fsi = 0.0d0
      do j = 1, lz
      do i = 1, lr
        fsa(1,i,j) = br0(i,j,3); fsa(2,i,j) = bz0(i,j,3); fsa(3,i,j) = bphi0(i,j,3)
        fsa(4,i,j) = psi_r(i,j,3); fsa(5,i,j) = psi_z(i,j,3); fsa(6,i,j) = vcrit(i,j,3)
        fsa(7,i,j) = dns_a0(i,j,3); fsa(8,i,j) = dns_a0_r(i,j,3); fsa(9,i,j) = dns_a0_z(i,j,3)
        fsa(10,i,j)= temp_a0(i,j,3); fsa(11,i,j)= temp_a0_r(i,j,3); fsa(12,i,j)= temp_a0_z(i,j,3)
        fsa(13,i,j)= fld(31,i,j,3); fsa(14,i,j)= fld(32,i,j,3); fsa(15,i,j)= psi(i,j,3)
        fsi(:,i,j) = fsa(:,i,j)
        if(l_kti)then
          fsi(7,i,j) = dns_i0(i,j,3); fsi(8,i,j) = dns_i0_r(i,j,3); fsi(9,i,j) = dns_i0_z(i,j,3)
          fsi(10,i,j)= temp_i0(i,j,3); fsi(11,i,j)= temp_i0_r(i,j,3); fsi(12,i,j)= temp_i0_z(i,j,3)
        end if
      end do
      end do

      call count_x86(marker_a,node_a,nact_a)
      if(l_kti)call count_x86(marker_i,node_i,nact_i)

end subroutine init_x86
!--------------------------------------------------------------------
subroutine range_x86(l,nact,n1,n2)
! markers n1..n2 of the part l (1:lpara), see nvec in subroutine density
!--------------------------------------------------------------------
      integer::l,nact,n1,n2,nvec0,nmod

      nvec0 = nact/lpara
      nmod  = mod(nact,lpara)
      n1 = 1 + nvec0*(l-1) + min(l-1,nmod)
      n2 = n1 - 1 + nvec0 + min(1,nmod/l)

end subroutine range_x86
!--------------------------------------------------------------------
subroutine order_particle_x86(marker_num,gc,node,nact)
! stable counting sort of the active markers; empty slots are moved to the end
!--------------------------------------------------------------------
      use grid
      integer::marker_num,nact
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      real(8), allocatable, save::gc_buf(:,:)
      integer, allocatable, save::icell(:),node_buf(:)
      integer, save::ncnt(lrzphi,lpara)
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer::n,ia,ja,ka,ic,nb,kr,kz,kphi,nold,igc,l,n1,n2,nb0(lpara)

      if(allocated(gc_buf))then
        if(size(icell).lt.marker_num)deallocate(gc_buf,icell,node_buf)
      end if
      if(.not.allocated(gc_buf))allocate(gc_buf(ngc2,marker_num),icell(marker_num),node_buf(marker_num))

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r
      nold = nact

!$omp parallel do private(n,n1,n2,ia,ja,ka,nb)
      do l = 1, lpara
        call range_x86(l,nold,n1,n2)
        do n = n1, n2
          ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
          ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
          ka=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))
          icell(n) = ia + (ja-1)*lr + (ka-1)*lrz
        end do
        ncnt(:,l) = 0
        nb = 0
        do n = n1, n2
          if(node(n).eq.my_rank)then
            ncnt(icell(n),l) = ncnt(icell(n),l) + 1
          else
            nb = nb + 1
          end if
        end do
        nb0(l) = nb
      end do

! ncnt(ic,l)+1 is the first slot of the markers of the part l in cell ic
      nact = 0
      do ic = 1, lrzphi
      do l = 1, lpara
        n = ncnt(ic,l)
        ncnt(ic,l) = nact
        nact = nact + n
      end do
      end do
      nb = nact
      do l = 1, lpara
        n = nb0(l)
        nb0(l) = nb
        nb = nb + n
      end do

!$omp parallel do private(n,n1,n2,ic,ka,nb,igc)
      do l = 1, lpara
        call range_x86(l,nold,n1,n2)
        nb = nb0(l)
        do n = n1, n2
          if(node(n).eq.my_rank)then
            ic = icell(n)
            ncnt(ic,l) = ncnt(ic,l) + 1
            ka = ncnt(ic,l)
          else
            nb = nb + 1
            ka = nb
          end if
          do igc = 1, ngc2
            gc_buf(igc,ka) = gc(igc,n)
          end do
          node_buf(ka) = node(n)
        end do
      end do
!$omp parallel do private(igc)
      do n = 1, nold
        do igc = 1, ngc2
          gc(igc,n) = gc_buf(igc,n)
        end do
        node(n) = node_buf(n)
      end do

end subroutine order_particle_x86
!--------------------------------------------------------------------
subroutine count_x86(marker_num,node,nact)
! the last slot of the markers in this domain, after subroutine com_particle
!--------------------------------------------------------------------
      integer::marker_num,nact
      integer::node(marker_num)
      integer::n

      nact = 0
      do n = marker_num, 1, -1
        if(node(n).eq.my_rank)then
          nact = n
          exit
        end if
      end do

end subroutine count_x86
!--------------------------------------------------------------------
subroutine com_particle_x86
! communication of the markers, see subroutines com_particle and com_particle3.
! the thermal ions (KTI) and the alpha particles are sent in one message in each
! direction with their numbers at the top. the slots of the markers (1..nact and the
! slots of the received ones) are checked, and the received markers are put in the
! same slots as in com_particle3.
!--------------------------------------------------------------------
      use grid
      use particle, only:gc_a,gc_i
      integer::n,ns_i,ns_a

! ns_i, ns_a: the markers are in the slots 1..ns (nact, and the slots of the markers
! received in each direction)
      ns_i = nact_i
      ns_a = nact_a
!$omp parallel do
      do n = 1, nact_a
        gc_a(3,n) = mod(gc_a(3,n)+phileng,phileng)
      end do
      if(l_kti)then
!$omp parallel do
        do n = 1, nact_i
          gc_i(3,n) = mod(gc_i(3,n)+phileng,phileng)
        end do
      end if

      l_dep = .false.
      if(mpi_proc_r.ge.2)call com3_x86(0,ns_i,ns_a)
      if(mpi_proc_z.ge.2)call com3_x86(1,ns_i,ns_a)
      if(mpi_proc_phi.ge.2)call com3_x86(2,ns_i,ns_a)

end subroutine com_particle_x86
!--------------------------------------------------------------------
subroutine com3_x86(idir,ns_i,ns_a)
! one direction of com_particle_x86 (idir=0: r, 1: z, 2: phi), see subroutine
! com_particle3. message: numbers of ions and alpha particles, ions, alpha particles
!--------------------------------------------------------------------
      use particle, only:gc_a,node_a,gc_i,node_i
      integer::idir,ns_i,ns_a
      integer::each_world,node_up,node_down,node_up_each,node_down_each,nreq,ireq(4)
      integer::nbuf,ku,kd,nup_i,ndn_i,nup_a,ndn_a,nup_ir,ndn_ir,nup_ar,ndn_ar
      logical::lup,ldn
      integer, allocatable, save::lsu(:,:),lsd(:,:)
      real(8), allocatable, save::sup(:),sdn(:),rup(:),rdn(:)

      nbuf = 2 + ngc2*ncomm*2
      if(.not.allocated(sup))allocate(sup(nbuf),sdn(nbuf),rup(nbuf),rdn(nbuf),lsu(ncomm,2),lsd(ncomm,2))

! neighbors: the domains at the walls in r and z have one
      lup = .true.
      ldn = .true.
      if(idir.eq.0)then
        each_world = r_world
        node_up_each = mod(my_rank_r + 1, mpi_proc_r)
        node_down_each = mod(my_rank_r - 1 + mpi_proc_r, mpi_proc_r)
        node_up = mod(my_rank_mhd + 1, mpi_proc_mhd) + my_rank_ptcl*mpi_proc_mhd
        node_down = mod(my_rank_mhd - 1 + mpi_proc_mhd, mpi_proc_mhd) + my_rank_ptcl*mpi_proc_mhd
        lup = .not.wall_r1
        ldn = .not.wall_r0
      else if(idir.eq.1)then
        each_world = z_world
        node_up_each = mod(my_rank_z + 1, mpi_proc_z)
        node_down_each = mod(my_rank_z - 1 + mpi_proc_z, mpi_proc_z)
        node_up = mod(my_rank_mhd + mpi_proc_r, mpi_proc_mhd) + my_rank_ptcl*mpi_proc_mhd
        node_down = mod(my_rank_mhd - mpi_proc_r + mpi_proc_mhd, mpi_proc_mhd) + my_rank_ptcl*mpi_proc_mhd
        lup = .not.wall_z1
        ldn = .not.wall_z0
      else
        each_world = phi_world
        node_up_each = mod(my_rank_phi + 1, mpi_proc_phi)
        node_down_each = mod(my_rank_phi - 1 + mpi_proc_phi, mpi_proc_phi)
        node_up = mod(my_rank_mhd + mpi_proc_pol, mpi_proc_mhd) + my_rank_ptcl*mpi_proc_mhd
        node_down = mod(my_rank_mhd - mpi_proc_pol + mpi_proc_mhd, mpi_proc_mhd) + my_rank_ptcl*mpi_proc_mhd
      end if
      if(.not.lup)node_up = -1
      if(.not.ldn)node_down = -1

! markers to be sent
      ku = 2
      kd = 2
      nup_i = 0
      ndn_i = 0
      if(l_kti)call pack_x86(idir,marker_i,gc_i,node_i,ns_i,node_up,node_down &
                            ,sup,sdn,ku,kd,nup_i,ndn_i,lsu(1,1),lsd(1,1))
      call pack_x86(idir,marker_a,gc_a,node_a,ns_a,node_up,node_down &
                   ,sup,sdn,ku,kd,nup_a,ndn_a,lsu(1,2),lsd(1,2))
      sup(1) = dble(nup_i)
      sup(2) = dble(nup_a)
      sdn(1) = dble(ndn_i)
      sdn(2) = dble(ndn_a)

      nreq = 0
      if(ldn)then
        nreq = nreq + 1
        call mpi_irecv(rdn,nbuf,mpi_real8,node_down_each,21,each_world,ireq(nreq),mpi_err)
      end if
      if(lup)then
        nreq = nreq + 1
        call mpi_irecv(rup,nbuf,mpi_real8,node_up_each,22,each_world,ireq(nreq),mpi_err)
      end if
      if(lup)then
        nreq = nreq + 1
        call mpi_isend(sup,ku,mpi_real8,node_up_each,21,each_world,ireq(nreq),mpi_err)
      end if
      if(ldn)then
        nreq = nreq + 1
        call mpi_isend(sdn,kd,mpi_real8,node_down_each,22,each_world,ireq(nreq),mpi_err)
      end if
      call mpi_waitall(nreq,ireq,mpi_statuses_ignore,mpi_err)

! markers received
      nup_ir = 0
      nup_ar = 0
      ndn_ir = 0
      ndn_ar = 0
      if(lup)then
        nup_ir = nint(rup(1))
        nup_ar = nint(rup(2))
      end if
      if(ldn)then
        ndn_ir = nint(rdn(1))
        ndn_ar = nint(rdn(2))
      end if
      if(l_kti)call place_x86(marker_i,gc_i,node_i,ns_i,nup_i,ndn_i,lsu(1,1),lsd(1,1) &
                             ,nup_ir,ndn_ir,rup(3),rdn(3))
      call place_x86(marker_a,gc_a,node_a,ns_a,nup_a,ndn_a,lsu(1,2),lsd(1,2) &
                    ,nup_ar,ndn_ar,rup(3+ngc2*nup_ir),rdn(3+ngc2*ndn_ir))

end subroutine com3_x86
!--------------------------------------------------------------------
subroutine pack_x86(idir,marker_num,gc,node,nact,node_up,node_down,sup,sdn,ku,kd,nup,ndn,lsu,lsd)
! markers to be sent in the direction idir, see subroutine com_particle3
!--------------------------------------------------------------------
      use grid
      integer::idir,marker_num,nact,node_up,node_down,ku,kd,nup,ndn
      real(8)::gc(ngc2,marker_num),sup(*),sdn(*)
      integer::node(marker_num),lsu(ncomm),lsd(ncomm)
      integer::n,node_now,l,m,n1,n2,ns(lpara)
      integer, allocatable, save::ls(:)

      if(.not.allocated(ls))allocate(ls(marker_each))

! ls: markers to be sent, node(n) is changed to the destination
!$omp parallel do private(n,n1,n2,node_now)
      do l = 1, lpara
        call range_x86(l,nact,n1,n2)
        ns(l) = n1 - 1
      do n = n1, n2
        if(node(n).ne.my_rank)cycle
        if(idir.eq.0)then
          node_now = max(0, min(mpi_proc_r-1, &
                     int(dble(mpi_proc_r)*(gc(1,n)-(major_r-minor_r) )/rleng ) ) ) &
                   + my_rank_z*mpi_proc_r + my_rank_phi*mpi_proc_pol + my_rank_ptcl*mpi_proc_mhd
        else if(idir.eq.1)then
          node_now = max(0, min(mpi_proc_z-1, int(dble(mpi_proc_z)*gc(2,n)/zleng ) ) )*mpi_proc_r &
                   + my_rank_r + my_rank_phi*mpi_proc_pol + my_rank_ptcl*mpi_proc_mhd
        else
          node_now = max(0, min(mpi_proc_phi-1, int(dble(mpi_proc_phi)*gc(3,n)/phileng ) ) )*mpi_proc_pol &
                   + my_rank_z*mpi_proc_r + my_rank_r + my_rank_ptcl*mpi_proc_mhd
        end if
        if(node_now.eq.node_up.or.node_now.eq.node_down)then
          ns(l) = ns(l) + 1
          ls(ns(l)) = n
          node(n) = node_now
        end if
      end do
      end do

      nup = 0
      ndn = 0
      do l = 1, lpara
        call range_x86(l,nact,n1,n2)
      do m = n1, ns(l)
        n = ls(m)
        if(node(n).eq.node_up)then
          nup = nup + 1
          if(nup.gt.ncomm)then
            write(6,*)'x86cpu: nup > ncomm, rank=',my_rank
            call mpi_abort(mpi_comm_world,1,mpi_err)
          end if
          lsu(nup) = n
          sup(ku+1:ku+ngc2) = gc(1:ngc2,n)
          ku = ku + ngc2
          gc(7,n) = 0.0d0
        else
          ndn = ndn + 1
          if(ndn.gt.ncomm)then
            write(6,*)'x86cpu: ndown > ncomm, rank=',my_rank
            call mpi_abort(mpi_comm_world,1,mpi_err)
          end if
          lsd(ndn) = n
          sdn(kd+1:kd+ngc2) = gc(1:ngc2,n)
          kd = kd + ngc2
          gc(7,n) = 0.0d0
        end if
      end do
      end do

end subroutine pack_x86
!--------------------------------------------------------------------
subroutine place_x86(marker_num,gc,node,ns,nup,ndn,lsu,lsd,nup_r,ndn_r,rup,rdn)
! slots of the received markers, see subroutine com_particle3: the slots of the markers
! sent, and then the empty slots from the top. ns: the last slot of the markers
!--------------------------------------------------------------------
      integer::marker_num,ns,nup,ndn,nup_r,ndn_r
      real(8)::gc(ngc2,marker_num),rup(ngc2,*),rdn(ngc2,*)
      integer::node(marker_num),lsu(ncomm),lsd(ncomm)
      integer::i,n

      do i = 1, min(nup,nup_r)
        n = lsu(i)
        node(n) = my_rank
        gc(1:ngc2,n) = rup(1:ngc2,i)
      end do
      do i = 1, min(ndn,ndn_r)
        n = lsd(i)
        node(n) = my_rank
        gc(1:ngc2,n) = rdn(1:ngc2,i)
      end do

      n = 0
      do i = nup+1, nup_r
        call empty_slot(n)
        node(n) = my_rank
        gc(1:ngc2,n) = rup(1:ngc2,i)
      end do
      ns = max(ns,n)
      n = 0
      do i = ndn+1, ndn_r
        call empty_slot(n)
        node(n) = my_rank
        gc(1:ngc2,n) = rdn(1:ngc2,i)
      end do
      ns = max(ns,n)

contains
      subroutine empty_slot(m)
        integer::m
        m = m + 1
        do while(m.le.marker_num)
          if(node(m).ne.my_rank)exit
          m = m + 1
        end do
        if(m.gt.marker_num)then
          write(6,*)'x86cpu: overflow in the slots of the markers, rank=',my_rank
          call mpi_abort(mpi_comm_world,1,mpi_err)
        end if
      end subroutine empty_slot
end subroutine place_x86
!--------------------------------------------------------------------
subroutine push_particle_x86(flag_FLR,istep)
! see subroutine push_particle
!--------------------------------------------------------------------
      use field, only:er,ez,ephi,epara,br,bz,bphi,br0,bz0,bphi0 &
                     ,gradbr,gradbz,gradbphi,curvbr,curvbz,curvbphi,babs
      use particle, only:gc_a,node_a,type_a,valpha,gc_i,node_i,type_i,vbeam
      logical::flag_FLR
      integer::istep
      integer::i,j,k,l,n1,n2

! electric field and delta_b in the owned region + mshd
!$omp parallel do private(i) collapse(2)
      do k = 1, lphi
      do j = js4, je4
!$omp simd
      do i = is4, ie4
        fe(1,i,j,k) = er(i,j,k)
        fe(2,i,j,k) = ez(i,j,k)
        fe(3,i,j,k) = ephi(i,j,k)
        fe(4,i,j,k) = epara(i,j,k)
        fe(5,i,j,k) = br(i,j,k) - br0(i,j,k)
        fe(6,i,j,k) = bz(i,j,k) - bz0(i,j,k)
        fe(7,i,j,k) = bphi(i,j,k) - bphi0(i,j,k)
      end do
      end do
      end do


!ion
      if(l_kti)then
        call count_x86(marker_i,node_i,nact_i)
!$omp parallel do private(n1,n2)
        do l = 1, lpara
          call range_x86(l,nact_i,n1,n2)
          call push_x86(n1,n2,marker_i,m_i,e_i,type_i,vbeam,gc_i,node_i,gs1_i,gs2_i,fsi &
                       ,flag_FLR,istep,wk4(1,1,1,1,1,l),kd(1,1,l))
        end do
      end if

!alpha
      call count_x86(marker_a,node_a,nact_a)
!$omp parallel do private(n1,n2)
      do l = 1, lpara
        call range_x86(l,nact_a,n1,n2)
        call push_x86(n1,n2,marker_a,m_a,e_a,type_a,valpha,gc_a,node_a,gs1_a,gs2_a,fsa &
                     ,flag_FLR,istep,wk4(1,1,1,1,2,l),kd(1,2,l))
      end do
      l_dep = l_kti.and..not.flag_FLR

end subroutine push_particle_x86
!--------------------------------------------------------------------
recursive subroutine push_x86(n1,n2,marker_num,mass,charge,type,v0,gc,node,gs1,gs2,fsx &
                   ,flag_FLR,istep,dep,kd)
! satellite, emf_gyro, push, t_integration and bcptcl in one loop over blocks of
! nblk markers for the markers n1..n2, see subroutines push_particle and push
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width
! flag_FLR=.true.: w/ FLR, flag_FLR=.false.: w/o FLR
! KTI w/o FLR: the moments are deposited in dep (see density_x86) after each block
! v0 = v0 (alpha particles), vbeam (thermal ions)
!   gc(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use field, only:psimax,psi_edge
      use particle, only:deltav,clambda0,dclambda,nu_krook
      use grid
      integer::n1,n2,marker_num,type,kd(2)
      real(8)::mass,charge,v0
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      real(8)::gs1(marker_num,6),gs2(marker_num,6)
      real(8)::fsx(16,lr,lz),dep(4,lr,lz,lphi)
      logical::flag_FLR
      integer::istep
      integer::i,j,k,l,m,n,nn,nb,i1,i2,j1,j2,node_up,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r,ep1,amsp1,charge1,sqr_pi1,deltav1,c0,c1,x
      real(8)::w1,w2,w3,w4,w5,w6,w7,w8,hm,hp,vm,vp,s1,s2
      real(8)::rin,rout,zin,zout,phiin,phiout,rat
! block-local arrays
      integer,dimension(nblk)::ia,ja,ka,iam,iap,jam,jap,iout
      real(8),dimension(nblk)::r,z,phi,p,amu,wgt,act,fnr,rhog
      real(8),dimension(nblk)::ar1,az1,aphi1,arm,arp,azm,azp
      real(8),dimension(nblk)::dg1,dg2,dg3,dg4,dg6,dg8
      real(8)::qe(8,nblk),qd(8,nblk),qs(16,nblk)
      real(8)::bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10
      real(8)::dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi
      real(8)::wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2,pvpar
      real(8)::w1nmlr,w1nmlz,w1nmlphi,detotal,energy0,v,vnrm,sd_factor,vlcpart,dvlcpart
      real(8)::dwpsi,dwenrc,dn0,tp0
      real(8)::nu_krook_dt,clambda,pt_factor
      integer::ii,jj,npr,npz,ir(4),iz(4)
      real(8)::wr(4),wz(4),q1(8),q2(8)

      nu_krook_dt = nu_krook*dt
      kd = 0


      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/charge
      amsp1 = 1.0d0/mass
      charge1 = 1.0d0/charge
      sqr_pi1 = 1.0d0/sqrt(pi)
      deltav1 = 1.0d0/deltav
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      rin  = grr(1,1,1)
      rout = grr(lr,1,1)
      zin  = gzz(1,1,1)
      zout = gzz(1,lz,1)
      phiin = gphi(1,1,1)
      phiout= gphi(1,1,lphi)
      node_up = mod(my_rank + 1 + nprocess, nprocess)

      c0 = 1.0d0/6.0d0
      if(istep.eq.2.or.istep.eq.3)c0 = 1.0d0/3.0d0
      c1 = 0.50d0
      if(istep.eq.3)c1 = 1.0d0

      do nn = n1-1, n2-1, nblk
        nb = min(nblk,n2-nn)

!$omp simd private(n)
        do m = 1, nb
          n = nn + m
          r(m) = gc(1,n)
          z(m) = gc(2,n)
          phi(m) = gc(3,n)
          p(m) = gc(4,n)
          amu(m) = gc(5,n)
          wgt(m) = gc(6,n)
          act(m) = gc(7,n)
          fnr(m) = gc(10,n)
        end do

! grid indices and weights at the guiding center
!$omp simd
        do m = 1, nb
          ia(m) = max(1,min(lr  -1,int((r(m)-ma_mi_r)*dr1) + kr))
          ja(m) = max(1,min(lz  -1,int(z(m)*dz1) + kz))
          ka(m) = max(1,min(lphi-1,int(phi(m)*dphi1) + kphi))
          ar1(m) = max(0.0d0, min(1.0d0, (r(m)-ma_mi_r)*dr1 - dble(ia(m)-kr)))
          az1(m) = max(0.0d0, min(1.0d0, z(m)*dz1 - dble(ja(m)-kz)))
          aphi1(m) = max(0.0d0, min(1.0d0, phi(m)*dphi1 - dble(ka(m)-kphi)))
        end do

! fd is prepared in the owned region + 2, active markers must be inside
        i1 = is2
        i2 = ie2
        j1 = js2
        j2 = je2
        do m = 1, nb
          if(act(m).gt.0.0d0)then
            i1 = min(i1,ia(m))
            i2 = max(i2,ia(m)+1)
            j1 = min(j1,ja(m))
            j2 = max(j2,ja(m)+1)
          end if
        end do
        if(i1.lt.is2.or.i2.gt.ie2.or.j1.lt.js2.or.j2.gt.je2)then
          write(6,*)'x86cpu: marker is outside the prepared region, rank=',my_rank,i1,i2,j1,j2
          call mpi_abort(mpi_comm_world,1,mpi_err)
        end if

! interpolation at the guiding center
        do m = 1, nb
          i = ia(m)
          j = ja(m)
          k = ka(m)
          w1 = (1.0d0-ar1(m))*(1.0d0-az1(m))
          w2 = ar1(m)*(1.0d0-az1(m))
          w3 = (1.0d0-ar1(m))*az1(m)
          w4 = ar1(m)*az1(m)
!$omp simd
          do l = 1, 16
            qs(l,m) = fsx(l,i,j)*w1 + fsx(l,i+1,j)*w2 + fsx(l,i,j+1)*w3 + fsx(l,i+1,j+1)*w4
          end do
          w5 = w1*aphi1(m)
          w6 = w2*aphi1(m)
          w7 = w3*aphi1(m)
          w8 = w4*aphi1(m)
          w1 = w1*(1.0d0-aphi1(m))
          w2 = w2*(1.0d0-aphi1(m))
          w3 = w3*(1.0d0-aphi1(m))
          w4 = w4*(1.0d0-aphi1(m))
!$omp simd
          do l = 1, 8
            qd(l,m) = fd(l,i,j  ,k  )*w1 + fd(l,i+1,j  ,k  )*w2 &
                    + fd(l,i,j+1,k  )*w3 + fd(l,i+1,j+1,k  )*w4 &
                    + fd(l,i,j  ,k+1)*w5 + fd(l,i+1,j  ,k+1)*w6 &
                    + fd(l,i,j+1,k+1)*w7 + fd(l,i+1,j+1,k+1)*w8
          end do
! w/o FLR: electric field and delta_b at the guiding center
          if(.not.flag_FLR)then
!$omp simd
            do l = 1, 8
              qe(l,m) =(fe(l,i,j  ,k  )*w1 + fe(l,i+1,j  ,k  )*w2 &
                      + fe(l,i,j+1,k  )*w3 + fe(l,i+1,j+1,k  )*w4 &
                      + fe(l,i,j  ,k+1)*w5 + fe(l,i+1,j  ,k+1)*w6 &
                      + fe(l,i,j+1,k+1)*w7 + fe(l,i+1,j+1,k+1)*w8)*act(m)
            end do
          end if
        end do

! w/ FLR: gyro-averaged electric field and delta_b
        if(flag_FLR)then

! satellites at 45 degree: r -/+ rhog, z -/+ rhog
!$omp simd private(x)
        do m = 1, nb
          rhog(m) = sqrt(amu(m)*mass/qd(7,m))*charge1
          x = (r(m) - rhog(m) - ma_mi_r)*dr1
          iam(m) = max(1,min(lr-1,int(x) + kr))
          arm(m) = max(0.0d0, min(1.0d0, x - dble(iam(m)-kr)))
          x = (r(m) + rhog(m) - ma_mi_r)*dr1
          iap(m) = max(1,min(lr-1,int(x) + kr))
          arp(m) = max(0.0d0, min(1.0d0, x - dble(iap(m)-kr)))
          x = (z(m) - rhog(m))*dz1
          jam(m) = max(1,min(lz-1,int(x) + kz))
          azm(m) = max(0.0d0, min(1.0d0, x - dble(jam(m)-kz)))
          x = (z(m) + rhog(m))*dz1
          jap(m) = max(1,min(lz-1,int(x) + kz))
          azp(m) = max(0.0d0, min(1.0d0, x - dble(jap(m)-kz)))
        end do

! fe is valid in the owned region + mshd, the satellites of active markers must be inside
        i1 = is4
        i2 = ie4
        j1 = js4
        j2 = je4
        do m = 1, nb
          if(act(m).gt.0.0d0)then
            i1 = min(i1,iam(m))
            i2 = max(i2,iap(m)+1)
            j1 = min(j1,jam(m))
            j2 = max(j2,jap(m)+1)
          end if
        end do
        if(mshd.lt.min(lr_shd,lz_shd) &
           .and.(i1.lt.is4.or.i2.gt.ie4.or.j1.lt.js4.or.j2.gt.je4))then
          write(6,*)'x86cpu: satellite is outside the prepared region, rank=',my_rank,i1,i2,j1,j2
          call mpi_abort(mpi_comm_world,1,mpi_err)
        end if

! gyro-averaged fields. the satellites in the same or the neighboring cells: the
! weights in r and z are summed (sat_x86)
        do m = 1, nb
          i1 = iam(m)
          i2 = iap(m)
          j1 = jam(m)
          j2 = jap(m)
          k  = ka(m)
          hm = arm(m)
          hp = arp(m)
          vm = azm(m)
          vp = azp(m)
          if(i2.ge.i1+2.and.j2.ge.j1+2)then
!$omp simd private(s1,s2)
            do l = 1, 8
              s1 =((fe(l,i1,j1  ,k)*(1.0d0-hm) + fe(l,i1+1,j1  ,k)*hm)*(1.0d0-vm) &
                 + (fe(l,i1,j1+1,k)*(1.0d0-hm) + fe(l,i1+1,j1+1,k)*hm)*vm) &
                +((fe(l,i2,j1  ,k)*(1.0d0-hp) + fe(l,i2+1,j1  ,k)*hp)*(1.0d0-vm) &
                 + (fe(l,i2,j1+1,k)*(1.0d0-hp) + fe(l,i2+1,j1+1,k)*hp)*vm) &
                +((fe(l,i1,j2  ,k)*(1.0d0-hm) + fe(l,i1+1,j2  ,k)*hm)*(1.0d0-vp) &
                 + (fe(l,i1,j2+1,k)*(1.0d0-hm) + fe(l,i1+1,j2+1,k)*hm)*vp) &
                +((fe(l,i2,j2  ,k)*(1.0d0-hp) + fe(l,i2+1,j2  ,k)*hp)*(1.0d0-vp) &
                 + (fe(l,i2,j2+1,k)*(1.0d0-hp) + fe(l,i2+1,j2+1,k)*hp)*vp)
              s2 =((fe(l,i1,j1  ,k+1)*(1.0d0-hm) + fe(l,i1+1,j1  ,k+1)*hm)*(1.0d0-vm) &
                 + (fe(l,i1,j1+1,k+1)*(1.0d0-hm) + fe(l,i1+1,j1+1,k+1)*hm)*vm) &
                +((fe(l,i2,j1  ,k+1)*(1.0d0-hp) + fe(l,i2+1,j1  ,k+1)*hp)*(1.0d0-vm) &
                 + (fe(l,i2,j1+1,k+1)*(1.0d0-hp) + fe(l,i2+1,j1+1,k+1)*hp)*vm) &
                +((fe(l,i1,j2  ,k+1)*(1.0d0-hm) + fe(l,i1+1,j2  ,k+1)*hm)*(1.0d0-vp) &
                 + (fe(l,i1,j2+1,k+1)*(1.0d0-hm) + fe(l,i1+1,j2+1,k+1)*hm)*vp) &
                +((fe(l,i2,j2  ,k+1)*(1.0d0-hp) + fe(l,i2+1,j2  ,k+1)*hp)*(1.0d0-vp) &
                 + (fe(l,i2,j2+1,k+1)*(1.0d0-hp) + fe(l,i2+1,j2+1,k+1)*hp)*vp)
              qe(l,m) = (s1*(1.0d0-aphi1(m)) + s2*aphi1(m))*0.25d0*act(m)
            end do
          else
            call sat_x86(i1,i2,hm,hp,npr,ir,wr)
            call sat_x86(j1,j2,vm,vp,npz,iz,wz)
            q1 = 0.0d0
            q2 = 0.0d0
            do jj = 1, npz
            do ii = 1, npr
              w1 = wr(ii)*wz(jj)
!$omp simd
              do l = 1, 8
                q1(l) = q1(l) + fe(l,ir(ii),iz(jj),k  )*w1
                q2(l) = q2(l) + fe(l,ir(ii),iz(jj),k+1)*w1
              end do
            end do
            end do
            do l = 1, 8
              qe(l,m) = (q1(l)*(1.0d0-aphi1(m)) + q2(l)*aphi1(m))*0.25d0*act(m)
            end do
          end if
        end do

        end if

! time derivatives, see subroutine push
!$omp simd private(bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10 &
!$omp& ,dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi,wvnmlr,wvnmlz,wvnmlphi,dgrdbr &
!$omp& ,dgrdbz,dgrdbphi,dppar,dppar2,dppar1,pvpar,w1nmlr,w1nmlz,w1nmlphi,detotal,energy0,v,dn0 &
!$omp& ,tp0,dwpsi,dwenrc,vlcpart,dvlcpart,vnrm,sd_factor,clambda,pt_factor)
        do m = 1, nb
          bre = qe(5,m) + qs(1,m)
          bze = qe(6,m) + qs(2,m)
          bphie = qe(7,m) + qs(3,m)

          b2  = bre**2 + bze**2 + bphie**2
          babse= max(eps_b, sqrt(b2) )
          babs0e= max(eps_b, sqrt(qs(1,m)**2 + qs(2,m)**2 + qs(3,m)**2) )
          b1 = 1.0d0/babse
          b21= 1.0d0/b2
          br1a = bre*b1
          bz1a = bze*b1
          bphi1a = bphie*b1

          b10 = 1.0d0/babs0e
          br10 = qs(1,m)*b10
          bz10 = qs(2,m)*b10
          bphi10 = qs(3,m)*b10

          dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
          dbpr  = br1a  - br10*dbpar
          dbpz  = bz1a  - bz10*dbpar
          dbpphi= bphi1a- bphi10*dbpar

! guiding center motion
          rhopar = p(m)*ep1*b1
          denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*qd(4,m) + bz1a*qd(5,m) + bphi1a*qd(6,m)))
          orbpr = (br1a + rhopar*qd(4,m))*denom1
          orbpz = (bz1a + rhopar*qd(5,m))*denom1
          orbpphi = (bphi1a + rhopar*qd(6,m))*denom1

! e x b drift
          wvnmlr = (qe(3,m)*bze-qe(2,m)*bphie)*b21*denom1
          wvnmlz = (qe(1,m)*bphie-qe(3,m)*bre)*b21*denom1
          wvnmlphi = (qe(2,m)*bre-qe(1,m)*bze)*b21*denom1

! grad-b drift
          dgrdbr = amu(m)*(bphie*qd(2,m) - bze*qd(3,m))*ep1*b21*denom1
          dgrdbz = amu(m)*(bre*qd(3,m) - bphie*qd(1,m))*ep1*b21*denom1
          dgrdbphi = amu(m)*(bze*qd(1,m) - bre*qd(2,m))*ep1*b21*denom1

! mirror force
          dppar =-amu(m)*(qd(1,m)*orbpr + qd(2,m)*orbpz + qd(3,m)*orbpphi)*dt
          dppar2=-amu(m)*(qd(1,m)*dbpr*denom1 + qd(2,m)*dbpz*denom1 + qd(3,m)*orbpphi)*dt

! aceeleration due to electric field and curvature drift
          dppar1 = charge*((qe(1,m)*qd(4,m) + qe(2,m)*qd(5,m) + qe(3,m)*qd(6,m))*rhopar &
                       + qe(4,m))*dt*denom1

! total drift velocity
          pvpar = p(m)*amsp1
          dg1(m) = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*act(m)
          dg2(m) = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*act(m)
          dg3(m) = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/r(m)*act(m)
          dg4(m) =(dppar + dppar1)*act(m)

! temporal evolution of weight of high-energy ion particle
          w1nmlr = wvnmlr + pvpar*dbpr*denom1
          w1nmlz = wvnmlz + pvpar*dbpz*denom1
          w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

          dg8(m) =(charge*(w1nmlr*qs(4,m) + w1nmlz*qs(5,m))*dt &
                  + bphi1a*(w1nmlr*p(m)*dt + r(m)*(dppar1 + dppar2)) )*act(m)

! the last term considers 'mu* v * grad(B0 - B)'
          detotal =(charge*(qe(1,m)*dgrdbr + qe(2,m)*dgrdbz + qe(3,m)*dgrdbphi)*dt &
                  + dppar1*pvpar )*act(m) &
                  + amu(m)*(dg1(m)*(qs(13,m)-qd(1,m)) &
                           +dg2(m)*(qs(14,m)-qd(2,m)) &
                           -dg3(m)*qd(3,m)*r(m) )
          energy0 = max(1.0d-30, 0.50d0*mass*pvpar**2 + amu(m)*babs0e)
          v = sqrt(2.0d0*energy0*amsp1)

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
          dn0 = qs(7,m)
          tp0 = qs(10,m)
          dwpsi = ( w1nmlr*qs(8,m) + w1nmlz*qs(9,m) &
                  +(w1nmlr*qs(11,m) + w1nmlz*qs(12,m)) &
                  *0.50d0*(mass*v**2/tp0 - 3.0d0)*dn0/tp0 )*dt*act(m)*fnr(m)
          dwenrc= detotal/(mass*v)*dn0*fnr(m)

          if(type.eq.0)then
! maxwellian
            vlcpart = exp(-0.50d0*mass*v**2/tp0 )*tp0**(-1.5d0)
            dvlcpart = -mass*v/tp0*vlcpart
          else if(type.eq.1.or.type.eq.2)then
! slowing down
            vnrm =(v-v0)/deltav
            sd_factor = 1.0d0/(v**3 + qs(6,m)**3)
            vlcpart = 0.50d0*erfc(vnrm)*sd_factor
            dvlcpart= -( 3.0d0*v**2*vlcpart + exp(-vnrm**2)*sqr_pi1/deltav )*sd_factor
          else
! type=3: beam with finite pitch angle width
            clambda = amu(m)*b0/energy0
            vnrm =(v-v0)/deltav
            sd_factor = 1.0d0/(v**3 + qs(6,m)**3)
            pt_factor = exp(-(clambda-clambda0)**2/dclambda**2)
            vlcpart = 0.50d0*erfc(vnrm)*sd_factor*pt_factor
            dvlcpart= -( 3.0d0*v**2*vlcpart &
                       + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                       )*sd_factor &
                    + 4.0d0*vlcpart*clambda*(clambda-clambda0)/(v*dclambda**2)
          end if

! Krook operator at normalized psi > psi_edge, qs(15)=psi
          dg6(m) = - dwpsi*vlcpart - dwenrc*dvlcpart &
                   - wgt(m)*nu_krook_dt &
                   *(0.50d0 + sign(0.50d0, 1.0d0 - qs(15,m)/psimax - psi_edge) )
        end do

! time integration, see subroutine t_integration
        if(istep.eq.1)then
!$omp simd private(n)
          do m = 1, nb
            n = nn + m
            gs2(n,1) = r(m)
            gs2(n,2) = z(m)
            gs2(n,3) = phi(m)
            gs2(n,4) = p(m)
            gs2(n,5) = gc(6,n)
            gs2(n,6) = gc(8,n)
            gs1(n,1) = r(m)   + c0*dg1(m)
            gs1(n,2) = z(m)   + c0*dg2(m)
            gs1(n,3) = phi(m) + c0*dg3(m)
            gs1(n,4) = p(m)   + c0*dg4(m)
            gs1(n,5) = gc(6,n) + c0*dg6(m)
            gs1(n,6) = gc(8,n) + c0*dg8(m)
            r(m)   = r(m)   + c1*dg1(m)
            z(m)   = z(m)   + c1*dg2(m)
            phi(m) = phi(m) + c1*dg3(m)
            gc(1,n) = r(m)
            gc(2,n) = z(m)
            gc(3,n) = phi(m)
            gc(4,n) = p(m) + c1*dg4(m)
            gc(6,n) = gc(6,n) + c1*dg6(m)
            gc(8,n) = gc(8,n) + c1*dg8(m)
          end do
        else if(istep.ne.4)then
!$omp simd private(n)
          do m = 1, nb
            n = nn + m
            gs1(n,1) = gs1(n,1) + c0*dg1(m)
            gs1(n,2) = gs1(n,2) + c0*dg2(m)
            gs1(n,3) = gs1(n,3) + c0*dg3(m)
            gs1(n,4) = gs1(n,4) + c0*dg4(m)
            gs1(n,5) = gs1(n,5) + c0*dg6(m)
            gs1(n,6) = gs1(n,6) + c0*dg8(m)
            r(m)   = gs2(n,1) + c1*dg1(m)
            z(m)   = gs2(n,2) + c1*dg2(m)
            phi(m) = gs2(n,3) + c1*dg3(m)
            gc(1,n) = r(m)
            gc(2,n) = z(m)
            gc(3,n) = phi(m)
            gc(4,n) = gs2(n,4) + c1*dg4(m)
            gc(6,n) = gs2(n,5) + c1*dg6(m)
            gc(8,n) = gs2(n,6) + c1*dg8(m)
          end do
        else
!$omp simd private(n)
          do m = 1, nb
            n = nn + m
            r(m)   = gs1(n,1) + c0*dg1(m)
            z(m)   = gs1(n,2) + c0*dg2(m)
            phi(m) = gs1(n,3) + c0*dg3(m)
            gc(1,n) = r(m)
            gc(2,n) = z(m)
            gc(3,n) = phi(m)
            gc(4,n) = gs1(n,4) + c0*dg4(m)
            gc(6,n) = gs1(n,5) + c0*dg6(m)
            gc(8,n) = gs1(n,6) + c0*dg8(m)
          end do
        end if

! boundary condition, see subroutine bcptcl
        k = 0
        do m = 1, nb
          iout(m) = 0
          if(r(m).gt.rout.or.r(m).lt.rin.or.z(m).gt.zout.or.z(m).lt.zin &
            .or.phi(m).gt.phiout.or.phi(m).lt.phiin)iout(m) = 1
          k = k + iout(m)
        end do
        if(k.gt.0)then
          do m = 1, nb
            n = nn + m
            if(iout(m).eq.1.and.node(n).eq.my_rank)then
              rat = (dble(n)-0.50d0)/dble(marker_num)
              gc(1,n) = rin + mod((rout-rin)*rat*dble(lzphi), rout-rin)
              gc(2,n) = zin + mod((zout-zin)*rat*dble(lphi), zout-zin)
              gc(3,n) = phiin + (phiout-phiin)*rat
              gc(7,n) = 0.0d0
              node(n) = node_up
            end if
          end do
        end if

! deposition of the markers of this block
        if(l_kti.and..not.flag_FLR)call deposit_x86(nn+1,nn+nb,marker_num,gc,dep,kd)

      end do

end subroutine push_x86
!--------------------------------------------------------------------
subroutine density_particle_x86(flag_FLR)
! see subroutine density_particle (flag_stored=.false.)
! w/o KTI: ppara_a and pperp_a in the owned region + 2 (+ 4 for flag_HM=.true.)
! KTI w/o FLR: the markers have been deposited in push_particle_x86 (l_dep)
! KTI: mom, ppara, pperp of thermal ions and alpha particles with the shadows used in
!      mhd_kti_x86, and rho and the electric field by the electron pressure for
!      e_field_kti_x86 in the owned region + mshd
!--------------------------------------------------------------------
      use field
      use particle, only:gc_a,node_a,gc_i,node_i
      use grid, only:grr,dr,dz,dphi
      logical::flag_FLR
      integer::i,j,k,l,n1,n2,iw,mw(9)
      real(8)::vol,ppara,echarge1,echarge2

      if(.not.l_kti)then
        call density_mhd_x86(flag_FLR)
        return
      end if

!ion
      call count_x86(marker_i,node_i,nact_i)
      if(.not.l_dep)then
!$omp parallel do private(n1,n2)
        do l = 1, lpara
          call range_x86(l,nact_i,n1,n2)
          call density_x86(n1,n2,marker_i,m_i,e_i,gc_i,flag_FLR,wk4(1,1,1,1,1,l),kd(1,1,l))
        end do
      end if

!alpha
      call count_x86(marker_a,node_a,nact_a)
      if(.not.l_dep)then
!$omp parallel do private(n1,n2)
        do l = 1, lpara
          call range_x86(l,nact_a,n1,n2)
          call density_x86(n1,n2,marker_a,m_a,e_a,gc_a,flag_FLR,wk4(1,1,1,1,2,l),kd(1,2,l))
        end do
      end if
      l_dep = .false.
      call sum_x86(4,2,wk4)

! summation of the contributions from the neighboring domains, see subroutine
! periodic_particle_mlt4b
      call exch_add(4,2,wk4,mdep)

! smoothing in the owned region (see subroutine partsm1wopf, cwwa=0.5)
      call smooth_x86(4,2,wk4,pwk)

! per volume and wall effect in the owned region
!$omp parallel do private(i,j,vol)
      do k = lphistart, lphiend
      do j = js0, je0
      do i = is0, ie0
        vol = 1.0d0/(grr(i,j,k)*dr*dz*dphi)
        pwk(i,j,k,1) = pwk(i,j,k,1)*vol
        pwk(i,j,k,2) = pwk(i,j,k,2)*vol
        pwk(i,j,k,3) = pwk(i,j,k,3)*vol/m_i
        pwk(i,j,k,4) = pwk(i,j,k,4)*vol*babs(i,j,k)
        pwk(i,j,k,5) = pwk(i,j,k,5)*vol
        pwk(i,j,k,6) = pwk(i,j,k,6)*vol
        pwk(i,j,k,7) = pwk(i,j,k,7)*vol/m_a
        pwk(i,j,k,8) = pwk(i,j,k,8)*vol*babs(i,j,k)
      end do
      end do
      end do
      call wall_x86(8,pwk,is0,ie0,js0,je0)

! pressure gradient (see subroutine gradient), the equilibrium is added.
! pwk(:,:,:,1) : rho, pwk(:,:,:,5) : parallel electric field by the electron pressure
! pwk(:,:,:,9) : the same as pwk(:,:,:,5) with vac_pe for er_res,ez_res,ephi_res
      echarge1 = 1.0/e_e !the same as e_field_kti
!$omp parallel do private(i,j,echarge2,ppara)
      do k = lphistart, lphiend
        call grad2d(prs,k,prs_r(1,1,k),prs_z(1,1,k),prs_phi(1,1,k),is0,ie0,js0,je0)
        do j = js0, je0
        do i = is0, ie0
          dns_i(i,j,k) = pwk(i,j,k,1) + dns_i0(i,j,k)
          dns_a(i,j,k) = pwk(i,j,k,5) + dns_a0(i,j,k)
          dns_e(i,j,k) = -(e_i*dns_i(i,j,k) + e_a*dns_a(i,j,k) )*echarge1
          echarge2 = 1.0d0/(e_e*dns_e(i,j,k) )
          ppara = prs_r(i,j,k)*(br(i,j,k)/babs(i,j,k)) + prs_z(i,j,k)*(bz(i,j,k)/babs(i,j,k)) &
                + prs_phi(i,j,k)*(bphi(i,j,k)/babs(i,j,k))
          pwk(i,j,k,1) = m_i*dns_i(i,j,k) + m_a*dns_a(i,j,k)
          pwk(i,j,k,2) = pwk(i,j,k,2) + mom_i0(i,j,k)
          pwk(i,j,k,3) = pwk(i,j,k,3) + ppara_i0(i,j,k)
          pwk(i,j,k,4) = pwk(i,j,k,4) + pperp_i0(i,j,k)/babs0(i,j,k)*babs(i,j,k)
          pwk(i,j,k,5) = ppara*vac(i,j,k)*echarge2
          pwk(i,j,k,6) = pwk(i,j,k,6) + mom_a0(i,j,k)
          pwk(i,j,k,7) = pwk(i,j,k,7) + ppara_a0(i,j,k)
          pwk(i,j,k,8) = pwk(i,j,k,8) + pperp_a0(i,j,k)/babs0(i,j,k)*babs(i,j,k)
          pwk(i,j,k,9) = ppara*vac_pe(i,j,k)*echarge2
        end do
        end do
      end do

! the shadows: rho and the parallel electric field up to owned+mshd, the others up to
! owned+2 (pperp up to owned+4 for flag_HM=.true.). ppara is used only in the owned
! region for flag_HM=.false.
      iw = 2
      mw = 2
      mw(1) = mshd
      mw(5) = mshd
      if(l_hm)then
        iw = 4
        mw(4) = 4
        mw(8) = 4
      else
        mw(3) = 0
        mw(7) = 0
      end if
      call exchw(9,pwk,mw)
!$omp parallel do private(i) collapse(2)
      do k = 1, lphi
      do j = max(1,js0-iw), min(lz,je0+iw)
      do i = max(1,is0-iw), min(lr,ie0+iw)
        mom_i(i,j,k) = pwk(i,j,k,2)
        ppara_i(i,j,k) = pwk(i,j,k,3)
        pperp_i(i,j,k) = pwk(i,j,k,4)
        mom_a(i,j,k) = pwk(i,j,k,6)
        ppara_a(i,j,k) = pwk(i,j,k,7)
        pperp_a(i,j,k) = pwk(i,j,k,8)
      end do
      end do
      end do

end subroutine density_particle_x86
!--------------------------------------------------------------------
recursive subroutine density_x86(n1,n2,marker_num,mass,charge,gc,flag_FLR,w4,kd)
! deposition of dns, mom, ppara, pperp of the markers n1..n2 in w4(1:4,i,j,k), see
! subroutines density_gyro (w/ FLR) and density (w/o FLR, deposit_x86). the rest is made
! in density_particle_x86.
! gc(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use grid
      use field, only:babs
      integer::n1,n2,marker_num,kd(2)
      real(8)::mass,charge
      real(8)::gc(ngc2,marker_num)
      logical::flag_FLR
      real(8)::w4(4,lr,lz,lphi)
      integer::i1,i2,j1,j2,k,l,m,n,nn,nb,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r,charge1,x,b,f0,f1
      integer,dimension(nblk)::ia,ja,ka,iam,iap,jam,jap
      real(8),dimension(nblk)::r,z,phi,amu,ar1,az1,aphi1,arm,arp,azm,azp,rhog
      real(8)::p(4),wm(8),wp(8)

      kd = 0
! w/o FLR: at the guiding center
      if(.not.flag_FLR)then
        call deposit_x86(n1,n2,marker_num,gc,w4,kd)
        return
      end if

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      charge1 = 1.0d0/charge
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! w/ FLR: four satellites at 45 degree, see subroutine create_satellite
      do nn = n1-1, n2-1, nblk
        nb = min(nblk,n2-nn)
!$omp simd private(n)
        do m = 1, nb
          n = nn + m
          r(m) = gc(1,n)
          z(m) = gc(2,n)
          phi(m) = gc(3,n)
          amu(m) = gc(5,n)
        end do
!$omp simd
        do m = 1, nb
          ia(m) = max(1,min(lr  -1,int((r(m)-ma_mi_r)*dr1) + kr))
          ja(m) = max(1,min(lz  -1,int(z(m)*dz1) + kz))
          ka(m) = max(1,min(lphi-1,int(phi(m)*dphi1) + kphi))
          ar1(m) = max(0.0d0, min(1.0d0, (r(m)-ma_mi_r)*dr1 - dble(ia(m)-kr)))
          az1(m) = max(0.0d0, min(1.0d0, z(m)*dz1 - dble(ja(m)-kz)))
          aphi1(m) = max(0.0d0, min(1.0d0, phi(m)*dphi1 - dble(ka(m)-kphi)))
        end do
!$omp simd private(b,x)
        do m = 1, nb
          b = ((babs(ia(m),ja(m)  ,ka(m)  )*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)  ,ka(m)  )*ar1(m))*(1.0d0-az1(m)) &
             + (babs(ia(m),ja(m)+1,ka(m)  )*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)+1,ka(m)  )*ar1(m))*az1(m))*(1.0d0-aphi1(m)) &
            + ((babs(ia(m),ja(m)  ,ka(m)+1)*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)  ,ka(m)+1)*ar1(m))*(1.0d0-az1(m)) &
             + (babs(ia(m),ja(m)+1,ka(m)+1)*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)+1,ka(m)+1)*ar1(m))*az1(m))*aphi1(m)
          rhog(m) = sqrt(amu(m)*mass/b)*charge1
          x = (r(m) - rhog(m) - ma_mi_r)*dr1
          iam(m) = max(1,min(lr-1,int(x) + kr))
          arm(m) = max(0.0d0, min(1.0d0, x - dble(iam(m)-kr)))
          x = (r(m) + rhog(m) - ma_mi_r)*dr1
          iap(m) = max(1,min(lr-1,int(x) + kr))
          arp(m) = max(0.0d0, min(1.0d0, x - dble(iap(m)-kr)))
          x = (z(m) - rhog(m))*dz1
          jam(m) = max(1,min(lz-1,int(x) + kz))
          azm(m) = max(0.0d0, min(1.0d0, x - dble(jam(m)-kz)))
          x = (z(m) + rhog(m))*dz1
          jap(m) = max(1,min(lz-1,int(x) + kz))
          azp(m) = max(0.0d0, min(1.0d0, x - dble(jap(m)-kz)))
        end do

        call clear_x86(4,nb,ka,gc(1,nn+1),w4,kd)
        do m = 1, nb
          n  = nn + m
          i1 = iam(m)
          i2 = iap(m)
          j1 = jam(m)
          j2 = jap(m)
          k  = ka(m)
          f0 = 1.0d0-aphi1(m)
          f1 = aphi1(m)
          p(1) = gc(6,n)*gc(7,n)*0.25d0
          p(2) = gc(4,n)*p(1)
          p(3) = gc(4,n)*p(2)
          p(4) = gc(5,n)*p(1)
! (dns,mom,ppara,pperp) at i and i+1
          do l = 1, 4
            wm(l)   = p(l)*(1.0d0-arm(m))
            wm(l+4) = p(l)*arm(m)
            wp(l)   = p(l)*(1.0d0-arp(m))
            wp(l+4) = p(l)*arp(m)
          end do
          call add8(w4(1,i1,j1  ,k  ),wm,(1.0d0-azm(m))*f0)
          call add8(w4(1,i1,j1+1,k  ),wm,azm(m)*f0)
          call add8(w4(1,i1,j1  ,k+1),wm,(1.0d0-azm(m))*f1)
          call add8(w4(1,i1,j1+1,k+1),wm,azm(m)*f1)
          call add8(w4(1,i1,j2  ,k  ),wm,(1.0d0-azp(m))*f0)
          call add8(w4(1,i1,j2+1,k  ),wm,azp(m)*f0)
          call add8(w4(1,i1,j2  ,k+1),wm,(1.0d0-azp(m))*f1)
          call add8(w4(1,i1,j2+1,k+1),wm,azp(m)*f1)
          call add8(w4(1,i2,j1  ,k  ),wp,(1.0d0-azm(m))*f0)
          call add8(w4(1,i2,j1+1,k  ),wp,azm(m)*f0)
          call add8(w4(1,i2,j1  ,k+1),wp,(1.0d0-azm(m))*f1)
          call add8(w4(1,i2,j1+1,k+1),wp,azm(m)*f1)
          call add8(w4(1,i2,j2  ,k  ),wp,(1.0d0-azp(m))*f0)
          call add8(w4(1,i2,j2+1,k  ),wp,azp(m)*f0)
          call add8(w4(1,i2,j2  ,k+1),wp,(1.0d0-azp(m))*f1)
          call add8(w4(1,i2,j2+1,k+1),wp,azp(m)*f1)
        end do
      end do

end subroutine density_x86
!--------------------------------------------------------------------
recursive subroutine deposit_x86(n1,n2,marker_num,gc,w4,kd)
! deposition of dns, mom, ppara, pperp of the markers n1..n2 w/o FLR in w4(1:4,i,j,k),
! see subroutines density and density_x86
!--------------------------------------------------------------------
      use grid
      integer::n1,n2,marker_num,kd(2)
      real(8)::gc(ngc2,marker_num),w4(4,lr,lz,lphi)
      integer::i,j,k,l,m,n,nn,nb,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r
      integer,dimension(nblk)::ia,ja,ka
      real(8),dimension(nblk)::ar1,az1,aphi1
      real(8)::p(4),wm(8)

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      do nn = n1-1, n2-1, nblk
        nb = min(nblk,n2-nn)
!$omp simd private(n)
        do m = 1, nb
          n = nn + m
          ia(m) = max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
          ja(m) = max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
          ka(m) = max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))
          ar1(m) = (gc(1,n)-ma_mi_r)*dr1 - dble(ia(m)-kr)
          az1(m) = gc(2,n)*dz1 - dble(ja(m)-kz)
          aphi1(m) = gc(3,n)*dphi1 - dble(ka(m)-kphi)
        end do

        call clear_x86(4,nb,ka,gc(1,nn+1),w4,kd)
        do m = 1, nb
          n = nn + m
          i = ia(m)
          j = ja(m)
          k = ka(m)
          p(1) = gc(6,n)*gc(7,n)
          p(2) = gc(4,n)*p(1)
          p(3) = gc(4,n)*p(2)
          p(4) = gc(5,n)*p(1)
! (dns,mom,ppara,pperp) at i and i+1
          do l = 1, 4
            wm(l)   = p(l)*(1.0d0-ar1(m))
            wm(l+4) = p(l)*ar1(m)
          end do
          call add8(w4(1,i,j  ,k  ),wm,(1.0d0-az1(m))*(1.0d0-aphi1(m)))
          call add8(w4(1,i,j+1,k  ),wm,az1(m)*(1.0d0-aphi1(m)))
          call add8(w4(1,i,j  ,k+1),wm,(1.0d0-az1(m))*aphi1(m))
          call add8(w4(1,i,j+1,k+1),wm,az1(m)*aphi1(m))
        end do
      end do

end subroutine deposit_x86
!--------------------------------------------------------------------
subroutine clear_x86(nc,nb,ka,gc,w,kd)
! the planes ka and ka+1 of the active markers are set to zero before the first deposition
! kd(1):kd(2) : planes which have been set to zero, kd=0 at the beginning
!--------------------------------------------------------------------
      integer::nc,nb,ka(nb),kd(2),k1,k2,m
      real(8)::gc(ngc2,nb),w(nc,lr,lz,lphi)

      k1 = lphi
      k2 = 0
      do m = 1, nb
        if(gc(7,m).gt.0.0d0)then
          k1 = min(k1,ka(m))
          k2 = max(k2,ka(m)+1)
        end if
      end do
      if(k2.eq.0)return
      if(kd(2).eq.0)then
        kd(1) = k1
        kd(2) = k1 - 1
      end if
      do while(kd(1).gt.k1)
        kd(1) = kd(1) - 1
        w(:,:,:,kd(1)) = 0.0d0
      end do
      do while(kd(2).lt.k2)
        kd(2) = kd(2) + 1
        w(:,:,:,kd(2)) = 0.0d0
      end do

end subroutine clear_x86
!--------------------------------------------------------------------
subroutine sum_x86(nc,nf,w)
! the moments deposited by the parts 2:lpara of the markers are added to the first one
!--------------------------------------------------------------------
      integer::nc,nf
      real(8)::w(nc*lr,lz,lphi,nf,lpara)
      integer::i,j,k,l,n

!$omp parallel do private(i,l) collapse(3)
      do n = 1, nf
      do k = 1, lphi
      do j = max(1,js0-mdep), min(lz,je0+mdep)
        if(k.lt.kd(1,n,1).or.k.gt.kd(2,n,1))w(:,j,k,n,1) = 0.0d0
        do l = 2, lpara
          if(k.ge.kd(1,n,l).and.k.le.kd(2,n,l))then
!$omp simd
            do i = 1, nc*lr
              w(i,j,k,n,1) = w(i,j,k,n,1) + w(i,j,k,n,l)
            end do
          end if
        end do
      end do
      end do
      end do

end subroutine sum_x86
!--------------------------------------------------------------------
subroutine add8(a,w,c)
! (dns,mom,ppara,pperp) at i and i+1 are added, see density_x86 and deposit_x86
!--------------------------------------------------------------------
!DEC$ attributes forceinline :: add8
      real(8)::a(8),w(8),c
      integer::i

!$omp simd
      do i = 1, 8
        a(i) = a(i) + w(i)*c
      end do

end subroutine add8
!--------------------------------------------------------------------
subroutine sat_x86(i1,i2,h1,h2,n,ix,wx)
! weights of two satellites in one direction: two-point weights (1-h1,h1) at i1,i1+1 and
! (1-h2,h2) at i2,i2+1 (i1 <= i2). they are summed in the same or the neighboring cells.
!--------------------------------------------------------------------
!DEC$ attributes forceinline :: sat_x86
      integer::i1,i2,n,ix(4)
      real(8)::h1,h2,wx(4)

      if(i2.eq.i1)then
        n = 2
        ix(1) = i1
        ix(2) = i1 + 1
        wx(1) = (1.0d0-h1) + (1.0d0-h2)
        wx(2) = h1 + h2
      else if(i2.eq.i1+1)then
        n = 3
        ix(1) = i1
        ix(2) = i1 + 1
        ix(3) = i1 + 2
        wx(1) = 1.0d0-h1
        wx(2) = h1 + (1.0d0-h2)
        wx(3) = h2
      else
        n = 4
        ix(1) = i1
        ix(2) = i1 + 1
        ix(3) = i2
        ix(4) = i2 + 1
        wx(1) = 1.0d0-h1
        wx(2) = h1
        wx(3) = 1.0d0-h2
        wx(4) = h2
      end if

end subroutine sat_x86
!--------------------------------------------------------------------
subroutine density_mhd_x86(flag_FLR)
! parallel and perpendicular pressures of alpha particles for mhd_x86,
! see subroutine density_particle: satellite + density_gyro (w/ FLR) or
! density (w/o FLR) except that dns and mom are not calculated.
! ppara_a and pperp_a are valid in the owned region + 2 (+ 4 for flag_HM=.true.)
! and for all k.
!--------------------------------------------------------------------
      use field, only:babs,babs0,ppara_a,pperp_a,ppara_a0,pperp_a0
      use particle, only:node_a
      use grid
      logical::flag_FLR
      integer::i,j,k,l,n1,n2,iw,i3,i4,j3,j4
      real(8)::vol

      call count_x86(marker_a,node_a,nact_a)
!$omp parallel do private(n1,n2)
      do l = 1, lpara
        call range_x86(l,nact_a,n1,n2)
        call deposit_mhd_x86(n1,n2,flag_FLR,wk(1,1,1,1,l),kd(1,1,l))
      end do
      call sum_x86(2,1,wk)

! summation of the contributions from the neighboring domains
      call exch_add(2,1,wk,mdep)

! smoothing in the owned region, see subroutine partsm1wopf (cwwa=0.5)
      call smooth_x86(2,1,wk,pw)

! the shadows: width 2 (+ 2 for the gradient in mhd_x86 for flag_HM=.true.)
      iw = 2
      if(l_hm)iw = 4
      i3 = max(1,is0-iw); i4 = min(lr,ie0+iw); j3 = max(1,js0-iw); j4 = min(lz,je0+iw)
      call exch(2,pw,iw,iw,.true.)

! pressures (per volume) and wall effect
!$omp parallel do private(i,vol) collapse(2)
      do k = 1, lphi
        do j = j3, j4
        do i = i3, i4
          vol = 1.0d0/(grr(i,j,k)*dr*dz*dphi)
          pw(i,j,k,1) = pw(i,j,k,1)*vol/m_a
          pw(i,j,k,2) = pw(i,j,k,2)*vol*babs(i,j,k)
        end do
        end do
      end do
      call wall_x86(2,pw,i3,i4,j3,j4)

!$omp parallel do private(i) collapse(2)
      do k = 1, lphi
      do j = j3, j4
      do i = i3, i4
        ppara_a(i,j,k) = pw(i,j,k,1) + ppara_a0(i,j,k)
        pperp_a(i,j,k) = pw(i,j,k,2) + pperp_a0(i,j,k)/babs0(i,j,k)*babs(i,j,k)
      end do
      end do
      end do

end subroutine density_mhd_x86
!--------------------------------------------------------------------
recursive subroutine deposit_mhd_x86(n1,n2,flag_FLR,w,kd)
! deposition of ppara and pperp of the alpha particles n1..n2 in w(1:2,i,j,k), see
! subroutines density_gyro (w/ FLR) and density (w/o FLR). the rest is made in
! density_mhd_x86.
!--------------------------------------------------------------------
      use field, only:babs
      use particle, only:gc_a
      use grid
      integer::n1,n2,kd(2)
      logical::flag_FLR
      real(8)::w(2,lr,lz,lphi)
      integer::i,j,k,m,n,nn,nb,i1,i2,j1,j2,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r,charge1,x,b,f0,f1
      real(8)::ar,ar1g,az,az1g,aphi,aphi1g,p0,p1,pp2,mu1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      integer,dimension(nblk)::ia,ja,ka,iam,iap,jam,jap
      real(8),dimension(nblk)::r,z,phi,amu,p2,pmu,ar1,az1,aphi1,arm,arp,azm,azp,rhog
      real(8)::wm(4),wp(4)

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      charge1 = 1.0d0/e_a
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      kd = 0
! w/ FLR: at the satellites, see subroutine density_gyro
      if(flag_FLR)then

      do nn = n1-1, n2-1, nblk
        nb = min(nblk,n2-nn)
!$omp simd private(n,x)
        do m = 1, nb
          n = nn + m
          r(m) = gc_a(1,n)
          z(m) = gc_a(2,n)
          phi(m) = gc_a(3,n)
          amu(m) = gc_a(5,n)
          x = gc_a(6,n)*gc_a(7,n)*0.25d0
          p2(m) = gc_a(4,n)**2*x
          pmu(m)= gc_a(5,n)*x
        end do
!$omp simd
        do m = 1, nb
          ia(m) = max(1,min(lr  -1,int((r(m)-ma_mi_r)*dr1) + kr))
          ja(m) = max(1,min(lz  -1,int(z(m)*dz1) + kz))
          ka(m) = max(1,min(lphi-1,int(phi(m)*dphi1) + kphi))
          ar1(m) = max(0.0d0, min(1.0d0, (r(m)-ma_mi_r)*dr1 - dble(ia(m)-kr)))
          az1(m) = max(0.0d0, min(1.0d0, z(m)*dz1 - dble(ja(m)-kz)))
          aphi1(m) = max(0.0d0, min(1.0d0, phi(m)*dphi1 - dble(ka(m)-kphi)))
        end do
!$omp simd private(b,x)
        do m = 1, nb
          b = ((babs(ia(m),ja(m)  ,ka(m)  )*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)  ,ka(m)  )*ar1(m))*(1.0d0-az1(m)) &
             + (babs(ia(m),ja(m)+1,ka(m)  )*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)+1,ka(m)  )*ar1(m))*az1(m))*(1.0d0-aphi1(m)) &
            + ((babs(ia(m),ja(m)  ,ka(m)+1)*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)  ,ka(m)+1)*ar1(m))*(1.0d0-az1(m)) &
             + (babs(ia(m),ja(m)+1,ka(m)+1)*(1.0d0-ar1(m)) + babs(ia(m)+1,ja(m)+1,ka(m)+1)*ar1(m))*az1(m))*aphi1(m)
          rhog(m) = sqrt(amu(m)*m_a/b)*charge1
          x = (r(m) - rhog(m) - ma_mi_r)*dr1
          iam(m) = max(1,min(lr-1,int(x) + kr))
          arm(m) = max(0.0d0, min(1.0d0, x - dble(iam(m)-kr)))
          x = (r(m) + rhog(m) - ma_mi_r)*dr1
          iap(m) = max(1,min(lr-1,int(x) + kr))
          arp(m) = max(0.0d0, min(1.0d0, x - dble(iap(m)-kr)))
          x = (z(m) - rhog(m))*dz1
          jam(m) = max(1,min(lz-1,int(x) + kz))
          azm(m) = max(0.0d0, min(1.0d0, x - dble(jam(m)-kz)))
          x = (z(m) + rhog(m))*dz1
          jap(m) = max(1,min(lz-1,int(x) + kz))
          azp(m) = max(0.0d0, min(1.0d0, x - dble(jap(m)-kz)))
        end do

        call clear_x86(2,nb,ka,gc_a(1,nn+1),w,kd)
        do m = 1, nb
          i1 = iam(m)
          i2 = iap(m)
          j1 = jam(m)
          j2 = jap(m)
          k  = ka(m)
! (p2,pmu) at i and i+1
          wm(1) = p2(m) *(1.0d0-arm(m))
          wm(2) = pmu(m)*(1.0d0-arm(m))
          wm(3) = p2(m) *arm(m)
          wm(4) = pmu(m)*arm(m)
          wp(1) = p2(m) *(1.0d0-arp(m))
          wp(2) = pmu(m)*(1.0d0-arp(m))
          wp(3) = p2(m) *arp(m)
          wp(4) = pmu(m)*arp(m)
          f0 = 1.0d0-aphi1(m)
          f1 = aphi1(m)
          call add4(w(1,i1,j1  ,k  ),wm,(1.0d0-azm(m))*f0)
          call add4(w(1,i1,j1+1,k  ),wm,azm(m)*f0)
          call add4(w(1,i1,j1  ,k+1),wm,(1.0d0-azm(m))*f1)
          call add4(w(1,i1,j1+1,k+1),wm,azm(m)*f1)
          call add4(w(1,i2,j1  ,k  ),wp,(1.0d0-azm(m))*f0)
          call add4(w(1,i2,j1+1,k  ),wp,azm(m)*f0)
          call add4(w(1,i2,j1  ,k+1),wp,(1.0d0-azm(m))*f1)
          call add4(w(1,i2,j1+1,k+1),wp,azm(m)*f1)
          call add4(w(1,i1,j2  ,k  ),wm,(1.0d0-azp(m))*f0)
          call add4(w(1,i1,j2+1,k  ),wm,azp(m)*f0)
          call add4(w(1,i1,j2  ,k+1),wm,(1.0d0-azp(m))*f1)
          call add4(w(1,i1,j2+1,k+1),wm,azp(m)*f1)
          call add4(w(1,i2,j2  ,k  ),wp,(1.0d0-azp(m))*f0)
          call add4(w(1,i2,j2+1,k  ),wp,azp(m)*f0)
          call add4(w(1,i2,j2  ,k+1),wp,(1.0d0-azp(m))*f1)
          call add4(w(1,i2,j2+1,k+1),wp,azp(m)*f1)
        end do
      end do

! w/o FLR: at the guiding center, see subroutine density
      else

      do nn = n1-1, n2-1, nblk
        nb = min(nblk,n2-nn)
        do m = 1, nb
          ka(m) = max(1,min(lphi-1,int(gc_a(3,nn+m)      *dphi1) + kphi))
        end do
        call clear_x86(2,nb,ka,gc_a(1,nn+1),w,kd)
      do m = 1, nb
        n = nn + m
        i = max(1,min(lr  -1,int((gc_a(1,n)-ma_mi_r)*dr1  ) + kr  ))
        j = max(1,min(lz  -1,int(gc_a(2,n)          *dz1  ) + kz  ))
        k = ka(m)

        ar1g = (gc_a(1,n)-grr(i,j,k) ) *dr1
        ar   = 1.0d0 - ar1g
        az1g = (gc_a(2,n)-gzz(i,j,k) ) *dz1
        az   = 1.0d0 - az1g
        aphi1g = (gc_a(3,n)-gphi(i,j,k) ) *dphi1
        aphi   = 1.0d0 - aphi1g

        aaa1 = ar  *az  *aphi
        aaa2 = ar1g*az  *aphi
        aaa3 = ar  *az1g*aphi
        aaa4 = ar1g*az1g*aphi
        aaa5 = ar  *az  *aphi1g
        aaa6 = ar1g*az  *aphi1g
        aaa7 = ar  *az1g*aphi1g
        aaa8 = ar1g*az1g*aphi1g

! gc_a(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
        p0 =  gc_a(6,n)*gc_a(7,n)
        p1 =  gc_a(4,n)*p0
        pp2 = gc_a(4,n)*p1
        mu1 = gc_a(5,n)*p0

        w(1,i,  j,  k  ) = w(1,i,  j,  k  ) + aaa1*pp2
        w(2,i,  j,  k  ) = w(2,i,  j,  k  ) + aaa1*mu1
        w(1,i+1,j,  k  ) = w(1,i+1,j,  k  ) + aaa2*pp2
        w(2,i+1,j,  k  ) = w(2,i+1,j,  k  ) + aaa2*mu1
        w(1,i,  j+1,k  ) = w(1,i,  j+1,k  ) + aaa3*pp2
        w(2,i,  j+1,k  ) = w(2,i,  j+1,k  ) + aaa3*mu1
        w(1,i+1,j+1,k  ) = w(1,i+1,j+1,k  ) + aaa4*pp2
        w(2,i+1,j+1,k  ) = w(2,i+1,j+1,k  ) + aaa4*mu1
        w(1,i,  j,  k+1) = w(1,i,  j,  k+1) + aaa5*pp2
        w(2,i,  j,  k+1) = w(2,i,  j,  k+1) + aaa5*mu1
        w(1,i+1,j,  k+1) = w(1,i+1,j,  k+1) + aaa6*pp2
        w(2,i+1,j,  k+1) = w(2,i+1,j,  k+1) + aaa6*mu1
        w(1,i,  j+1,k+1) = w(1,i,  j+1,k+1) + aaa7*pp2
        w(2,i,  j+1,k+1) = w(2,i,  j+1,k+1) + aaa7*mu1
        w(1,i+1,j+1,k+1) = w(1,i+1,j+1,k+1) + aaa8*pp2
        w(2,i+1,j+1,k+1) = w(2,i+1,j+1,k+1) + aaa8*mu1
      end do
      end do

      end if

contains
      subroutine add4(a,w,c)
!DEC$ attributes forceinline :: add4
        real(8)::a(4),w(4),c
        integer::ii
!$omp simd
        do ii = 1, 4
          a(ii) = a(ii) + w(ii)*c
        end do
      end subroutine add4
end subroutine deposit_mhd_x86
!--------------------------------------------------------------------
subroutine smooth_x86(nc,nf,w,a)
! smoothing (1/4,1/2,1/4) in r, z and phi, see subroutine partsm1wopf (cwwa=0.5).
! the smoothed values of w(l,i,j,k,n) are given in the owned region of a(i,j,k,l+nc*(n-1)).
!--------------------------------------------------------------------
      integer::nc,nf
      real(8)::w(nc*lr,lz,lphi,nf),a(lr,lz,lphi,nc*nf)
      integer::i,j,k,l,n
      real(8)::c0,c1
      real(8)::aaa(nc*lr,lz),bbb(nc*lr,lz,lphi,nf)

      c1 = 0.5d0/(1.0d0 + 2.0d0*0.5d0)
      c0 = 1.0d0/(1.0d0 + 2.0d0*0.5d0)
!$omp parallel private(aaa)
!$omp do private(i,j) collapse(2)
      do n = 1, nf
      do k = lphistart-1, lphiend+1
! aaa: smoothed in r, the original data at i=1,lr
        do j = max(1,js0-1), min(lz,je0+1)
          do i = nc*(max(2,is0) - 1) + 1, nc*min(lr-1,ie0)
            aaa(i,j) = c1*w(i-nc,j,k,n) + c0*w(i,j,k,n) + c1*w(i+nc,j,k,n)
          end do
          if(wall_r0)aaa(1:nc,j) = w(1:nc,j,k,n)
          if(wall_r1)aaa(nc*(lr-1)+1:nc*lr,j)= w(nc*(lr-1)+1:nc*lr,j,k,n)
        end do
! bbb: smoothed in z, the original data at j=1,lz
        do j = max(2,js0), min(lz-1,je0)
          do i = nc*(is0 - 1) + 1, nc*ie0
            bbb(i,j,k,n) = c1*aaa(i,j-1) + c0*aaa(i,j) + c1*aaa(i,j+1)
          end do
        end do
        if(wall_z0)bbb(nc*(is0-1)+1:nc*ie0,1,k,n) = w(nc*(is0-1)+1:nc*ie0,1,k,n)
        if(wall_z1)bbb(nc*(is0-1)+1:nc*ie0,lz,k,n)= w(nc*(is0-1)+1:nc*ie0,lz,k,n)
      end do
      end do
!$omp do private(i,j) collapse(3)
      do n = 1, nf
      do l = 1, nc
      do k = lphistart, lphiend
      do j = js0, je0
      do i = is0, ie0
        a(i,j,k,l+nc*(n-1)) = c1*bbb(l+nc*(i-1),j,k-1,n) + c0*bbb(l+nc*(i-1),j,k,n) &
                            + c1*bbb(l+nc*(i-1),j,k+1,n)
      end do
      end do
      end do
      end do
      end do
!$omp end parallel

end subroutine smooth_x86
!--------------------------------------------------------------------
subroutine wall_x86(nf,a,i1,i2,j1,j2)
! wall effect, see subroutine density: the value at the wall is added to the next
! grid and set to zero, for i1:i2 or j1:j2 and all k
!--------------------------------------------------------------------
      integer::nf,i1,i2,j1,j2
      real(8)::a(lr,lz,lphi,nf)
      integer::k,l

      if(.not.(wall_r0.or.wall_r1.or.wall_z0.or.wall_z1))return
!$omp parallel do collapse(2)
      do l = 1, nf
      do k = 1, lphi
        if(wall_r1)then
          a(lr-1,j1:j2,k,l) = a(lr-1,j1:j2,k,l) + a(lr,j1:j2,k,l)
          a(lr,j1:j2,k,l) = 0.0d0
        end if
        if(wall_r0)then
          a(2,j1:j2,k,l) = a(2,j1:j2,k,l) + a(1,j1:j2,k,l)
          a(1,j1:j2,k,l) = 0.0d0
        end if
        if(wall_z1)then
          a(i1:i2,lz-1,k,l) = a(i1:i2,lz-1,k,l) + a(i1:i2,lz,k,l)
          a(i1:i2,lz,k,l) = 0.0d0
        end if
        if(wall_z0)then
          a(i1:i2,2,k,l) = a(i1:i2,2,k,l) + a(i1:i2,1,k,l)
          a(i1:i2,1,k,l) = 0.0d0
        end if
      end do
      end do

end subroutine wall_x86
!--------------------------------------------------------------------
subroutine sendrecv2(sup,sdn,rup,rdn,n,iup,idn,lup,ldn,iworld)
! exchange with the upper and the lower neighbors (lup, ldn: neighbor exists)
!--------------------------------------------------------------------
      integer::n,iup,idn,iworld,nreq,ireq(4)
      real(8)::sup(n),sdn(n),rup(n),rdn(n)
      logical::lup,ldn

      nreq = 0
      if(ldn)then
        nreq = nreq + 1
        call mpi_irecv(rdn,n,mpi_real8,idn,11,iworld,ireq(nreq),mpi_err)
      end if
      if(lup)then
        nreq = nreq + 1
        call mpi_irecv(rup,n,mpi_real8,iup,12,iworld,ireq(nreq),mpi_err)
      end if
      if(lup)then
        nreq = nreq + 1
        call mpi_isend(sup,n,mpi_real8,iup,11,iworld,ireq(nreq),mpi_err)
      end if
      if(ldn)then
        nreq = nreq + 1
        call mpi_isend(sdn,n,mpi_real8,idn,12,iworld,ireq(nreq),mpi_err)
      end if
      call mpi_waitall(nreq,ireq,mpi_statuses_ignore,mpi_err)

end subroutine sendrecv2
!--------------------------------------------------------------------
subroutine exch(nf,a,mr,mz,flag_phi)
! shadows of nf fields: width 2 in phi (flag_phi), mz in z, and mr in r.
! the region filled is the owned region + (mr,mz) and all k
!--------------------------------------------------------------------
      integer::nf,mr,mz
      real(8)::a(lr,lz,lphi,nf)
      logical::flag_phi
      integer::i,j,k,l,n,i1,i2,j1,j2,ni,nj
      real(8)::sup(max(lrz*2,lrphi*mz,lzphi*mr)*nf),sdn(max(lrz*2,lrphi*mz,lzphi*mr)*nf)
      real(8)::rup(max(lrz*2,lrphi*mz,lzphi*mr)*nf),rdn(max(lrz*2,lrphi*mz,lzphi*mr)*nf)

      i1 = is0
      i2 = ie0
      j1 = js0
      j2 = je0
      if(flag_phi)then
        if(mr.eq.0.and.mz.eq.0)then !phi only: the fields have been calculated in the owned region + 2
          i1 = is2
          i2 = ie2
          j1 = js2
          j2 = je2
        end if
        ni = i2 - i1 + 1
        nj = j2 - j1 + 1
!$omp parallel private(i,j,k,l,n)
        do l = 1, nf
        do k = 1, 2
!$omp do
        do j = j1, j2
          n = ni*(j-j1 + nj*(k-1 + 2*(l-1)))
        do i = i1, i2
          n = n + 1
          sup(n) = a(i,j,lphiend-2+k,l)
          sdn(n) = a(i,j,lphistart-1+k,l)
        end do
        end do
!$omp end do nowait
        end do
        end do
!$omp end parallel
        n = ni*nj*2*nf
        call sendrecv2(sup,sdn,rup,rdn,n,mod(my_rank_phi+1,mpi_proc_phi) &
                      ,mod(my_rank_phi-1+mpi_proc_phi,mpi_proc_phi),.true.,.true.,phi_world)
!$omp parallel private(i,j,k,l,n)
        do l = 1, nf
        do k = 1, 2
!$omp do
        do j = j1, j2
          n = ni*(j-j1 + nj*(k-1 + 2*(l-1)))
        do i = i1, i2
          n = n + 1
          a(i,j,lphistart-3+k,l) = rdn(n)
          a(i,j,lphiend+k,l) = rup(n)
        end do
        end do
!$omp end do nowait
        end do
        end do
!$omp end parallel
      end if

      if(mz.gt.0.and.mpi_proc_z.ge.2)then
        ni = i2 - i1 + 1
!$omp parallel private(i,j,k,l,n)
        do l = 1, nf
!$omp do
        do k = 1, lphi
          n = ni*mz*(k-1 + lphi*(l-1))
        do j = 1, mz
        do i = i1, i2
          n = n + 1
          sup(n) = a(i,je0-mz+j,k,l)
          sdn(n) = a(i,js0-1+j,k,l)
        end do
        end do
        end do
!$omp end do nowait
        end do
!$omp end parallel
        n = ni*mz*lphi*nf
        call sendrecv2(sup,sdn,rup,rdn,n,my_rank_z+1,my_rank_z-1,.not.wall_z1,.not.wall_z0,z_world)
!$omp parallel private(j,k,l,n)
        do l = 1, nf
!$omp do
        do k = 1, lphi
          n = ni*mz*(k-1 + lphi*(l-1))
        do j = 1, mz
          if(.not.wall_z0)a(i1:i2,js0-mz-1+j,k,l) = rdn(n+1:n+i2-i1+1)
          if(.not.wall_z1)a(i1:i2,je0+j,k,l) = rup(n+1:n+i2-i1+1)
          n = n + i2 - i1 + 1
        end do
        end do
!$omp end do nowait
        end do
!$omp end parallel
        j1 = max(1,js0-mz)
        j2 = min(lz,je0+mz)
      end if

      if(mr.gt.0.and.mpi_proc_r.ge.2)then
! the same number of rows in all the domains of r_world
        nj = j2 - j1 + 1
!$omp parallel private(i,j,k,l,n)
        do l = 1, nf
!$omp do
        do k = 1, lphi
          n = mr*nj*(k-1 + lphi*(l-1))
        do j = j1, j2
        do i = 1, mr
          n = n + 1
          sup(n) = a(ie0-mr+i,j,k,l)
          sdn(n) = a(is0-1+i,j,k,l)
        end do
        end do
        end do
!$omp end do nowait
        end do
!$omp end parallel
        n = mr*nj*lphi*nf
        call sendrecv2(sup,sdn,rup,rdn,n,my_rank_r+1,my_rank_r-1,.not.wall_r1,.not.wall_r0,r_world)
!$omp parallel private(i,j,k,l,n)
        do l = 1, nf
!$omp do
        do k = 1, lphi
          n = mr*nj*(k-1 + lphi*(l-1))
        do j = j1, j2
        do i = 1, mr
          n = n + 1
          if(.not.wall_r0)a(is0-mr-1+i,j,k,l) = rdn(n)
          if(.not.wall_r1)a(ie0+i,j,k,l) = rup(n)
        end do
        end do
        end do
!$omp end do nowait
        end do
!$omp end parallel
      end if

end subroutine exch
!--------------------------------------------------------------------
subroutine exchw(nf,a,mw)
! shadows of nf fields: width mw(l) in z and r for the field l, and then 2 in phi, see
! subroutine exch. the region filled is the owned region + mw(l) and all k
!--------------------------------------------------------------------
      integer::nf,mw(nf)
      real(8)::a(lr,lz,lphi,nf)
      integer::i,j,k,l,n,j1,j2,nw(nf+1),ni(nf),nj(nf)
      real(8)::sup(max(lrz*2,lrphi*lz_shd,lzphi*lr_shd)*nf),sdn(max(lrz*2,lrphi*lz_shd,lzphi*lr_shd)*nf)
      real(8)::rup(max(lrz*2,lrphi*lz_shd,lzphi*lr_shd)*nf),rdn(max(lrz*2,lrphi*lz_shd,lzphi*lr_shd)*nf)

! nw(l): top of the field l in the message
      nw(1) = 0

! z
      if(mpi_proc_z.ge.2)then
        do l = 1, nf
          nw(l+1) = nw(l) + (ie0-is0+1)*mw(l)*lphi_loc
        end do
!$omp parallel private(i,j,k,l,n)
        do l = 1, nf
!$omp do
        do k = lphistart, lphiend
          n = nw(l) + (ie0-is0+1)*mw(l)*(k-lphistart)
        do j = 1, mw(l)
        do i = is0, ie0
          n = n + 1
          sup(n) = a(i,je0-mw(l)+j,k,l)
          sdn(n) = a(i,js0-1+j,k,l)
        end do
        end do
        end do
!$omp end do nowait
        end do
!$omp end parallel
        call sendrecv2(sup,sdn,rup,rdn,nw(nf+1),my_rank_z+1,my_rank_z-1,.not.wall_z1,.not.wall_z0,z_world)
!$omp parallel private(j,k,l,n)
        do l = 1, nf
!$omp do
        do k = lphistart, lphiend
          n = nw(l) + (ie0-is0+1)*mw(l)*(k-lphistart)
        do j = 1, mw(l)
          if(.not.wall_z0)a(is0:ie0,js0-mw(l)-1+j,k,l) = rdn(n+1:n+ie0-is0+1)
          if(.not.wall_z1)a(is0:ie0,je0+j,k,l) = rup(n+1:n+ie0-is0+1)
          n = n + ie0 - is0 + 1
        end do
        end do
!$omp end do nowait
        end do
!$omp end parallel
      end if

! r
      if(mpi_proc_r.ge.2)then
        do l = 1, nf
          j1 = js0
          j2 = je0
          if(mpi_proc_z.ge.2)then
            j1 = max(1,js0-mw(l))
            j2 = min(lz,je0+mw(l))
          end if
          nw(l+1) = nw(l) + mw(l)*(j2-j1+1)*lphi_loc
        end do
!$omp parallel private(i,j,k,l,n,j1,j2)
        do l = 1, nf
          j1 = js0
          j2 = je0
          if(mpi_proc_z.ge.2)then
            j1 = max(1,js0-mw(l))
            j2 = min(lz,je0+mw(l))
          end if
!$omp do
          do k = lphistart, lphiend
            n = nw(l) + mw(l)*(j2-j1+1)*(k-lphistart)
          do j = j1, j2
          do i = 1, mw(l)
            n = n + 1
            sup(n) = a(ie0-mw(l)+i,j,k,l)
            sdn(n) = a(is0-1+i,j,k,l)
          end do
          end do
          end do
!$omp end do nowait
        end do
!$omp end parallel
        call sendrecv2(sup,sdn,rup,rdn,nw(nf+1),my_rank_r+1,my_rank_r-1,.not.wall_r1,.not.wall_r0,r_world)
!$omp parallel private(i,j,k,l,n,j1,j2)
        do l = 1, nf
          j1 = js0
          j2 = je0
          if(mpi_proc_z.ge.2)then
            j1 = max(1,js0-mw(l))
            j2 = min(lz,je0+mw(l))
          end if
!$omp do
          do k = lphistart, lphiend
            n = nw(l) + mw(l)*(j2-j1+1)*(k-lphistart)
          do j = j1, j2
          do i = 1, mw(l)
            n = n + 1
            if(.not.wall_r0)a(is0-mw(l)-1+i,j,k,l) = rdn(n)
            if(.not.wall_r1)a(ie0+i,j,k,l) = rup(n)
          end do
          end do
          end do
!$omp end do nowait
        end do
!$omp end parallel
      end if

! phi
      do l = 1, nf
        ni(l) = min(lr,ie0+mw(l)) - max(1,is0-mw(l)) + 1
        nj(l) = min(lz,je0+mw(l)) - max(1,js0-mw(l)) + 1
        nw(l+1) = nw(l) + ni(l)*nj(l)*2
      end do
!$omp parallel private(i,j,k,l,n)
      do l = 1, nf
      do k = 1, 2
!$omp do
      do j = max(1,js0-mw(l)), min(lz,je0+mw(l))
        n = nw(l) + ni(l)*(j-max(1,js0-mw(l)) + nj(l)*(k-1))
      do i = max(1,is0-mw(l)), min(lr,ie0+mw(l))
        n = n + 1
        sup(n) = a(i,j,lphiend-2+k,l)
        sdn(n) = a(i,j,lphistart-1+k,l)
      end do
      end do
!$omp end do nowait
      end do
      end do
!$omp end parallel
      call sendrecv2(sup,sdn,rup,rdn,nw(nf+1),mod(my_rank_phi+1,mpi_proc_phi) &
                    ,mod(my_rank_phi-1+mpi_proc_phi,mpi_proc_phi),.true.,.true.,phi_world)
!$omp parallel private(i,j,k,l,n)
      do l = 1, nf
      do k = 1, 2
!$omp do
      do j = max(1,js0-mw(l)), min(lz,je0+mw(l))
        n = nw(l) + ni(l)*(j-max(1,js0-mw(l)) + nj(l)*(k-1))
      do i = max(1,is0-mw(l)), min(lr,ie0+mw(l))
        n = n + 1
        a(i,j,lphistart-3+k,l) = rdn(n)
        a(i,j,lphiend+k,l) = rup(n)
      end do
      end do
!$omp end do nowait
      end do
      end do
!$omp end parallel

end subroutine exchw
!--------------------------------------------------------------------
subroutine exch2(na,a,nb,b)
! shadows in phi (width 2) of the fields a and b calculated in the owned region + 2,
! in one message, see subroutine exch (mr=mz=0)
!--------------------------------------------------------------------
      integer::na,nb
      real(8)::a(lr,lz,lphi,na),b(lr,lz,lphi,nb)
      integer::i,j,k,l,n,ni,nj
      real(8)::sup(lrz*2*(na+nb)),sdn(lrz*2*(na+nb)),rup(lrz*2*(na+nb)),rdn(lrz*2*(na+nb))

      ni = ie2 - is2 + 1
      nj = je2 - js2 + 1
!$omp parallel private(i,j,k,l,n)
      do l = 1, na
      do k = 1, 2
!$omp do
      do j = js2, je2
        n = ni*(j-js2 + nj*(k-1 + 2*(l-1)))
      do i = is2, ie2
        n = n + 1
        sup(n) = a(i,j,lphiend-2+k,l)
        sdn(n) = a(i,j,lphistart-1+k,l)
      end do
      end do
!$omp end do nowait
      end do
      end do
      do l = 1, nb
      do k = 1, 2
!$omp do
      do j = js2, je2
        n = ni*(j-js2 + nj*(k-1 + 2*(na+l-1)))
      do i = is2, ie2
        n = n + 1
        sup(n) = b(i,j,lphiend-2+k,l)
        sdn(n) = b(i,j,lphistart-1+k,l)
      end do
      end do
!$omp end do nowait
      end do
      end do
!$omp end parallel
      n = ni*nj*2*(na+nb)
      call sendrecv2(sup,sdn,rup,rdn,n,mod(my_rank_phi+1,mpi_proc_phi) &
                    ,mod(my_rank_phi-1+mpi_proc_phi,mpi_proc_phi),.true.,.true.,phi_world)
!$omp parallel private(i,j,k,l,n)
      do l = 1, na
      do k = 1, 2
!$omp do
      do j = js2, je2
        n = ni*(j-js2 + nj*(k-1 + 2*(l-1)))
      do i = is2, ie2
        n = n + 1
        a(i,j,lphistart-3+k,l) = rdn(n)
        a(i,j,lphiend+k,l) = rup(n)
      end do
      end do
!$omp end do nowait
      end do
      end do
      do l = 1, nb
      do k = 1, 2
!$omp do
      do j = js2, je2
        n = ni*(j-js2 + nj*(k-1 + 2*(na+l-1)))
      do i = is2, ie2
        n = n + 1
        b(i,j,lphistart-3+k,l) = rdn(n)
        b(i,j,lphiend+k,l) = rup(n)
      end do
      end do
!$omp end do nowait
      end do
      end do
!$omp end parallel

end subroutine exch2
!--------------------------------------------------------------------
subroutine fd_x86
! fd for push_particle_x86 from gb and babs (gradmg_x86) in the owned region + 2
!--------------------------------------------------------------------
      use field, only:babs
      integer::i,j,k

!$omp parallel do private(i) collapse(2)
      do k = 1, lphi
      do j = js2, je2
!$omp simd
      do i = is2, ie2
        fd(1,i,j,k) = gb(i,j,k,1)
        fd(2,i,j,k) = gb(i,j,k,2)
        fd(3,i,j,k) = gb(i,j,k,3)
        fd(4,i,j,k) = gb(i,j,k,4)
        fd(5,i,j,k) = gb(i,j,k,5)
        fd(6,i,j,k) = gb(i,j,k,6)
        fd(7,i,j,k) = babs(i,j,k)
      end do
      end do
      end do

end subroutine fd_x86
!--------------------------------------------------------------------
subroutine mhd_boundary_x86
! see subroutine mhd_boundary (flag_HM=.false.): the shadows are exchanged with width
! mshd in r and z and 2 in phi. enrg is not used for flag_HM=.false.
!--------------------------------------------------------------------
      use field, only:br,bz,bphi,br0,bz0,bphi0,vr,vz,vphi,rho,prs,rho0,prs0,enrg,enrg0
      integer::i,j,k

!$omp parallel
!$omp do private(j)
      do k = 1, lphi
      do j = 1, lz
        br(1,j,k) = br0(1,j,k)
        vr(1,j,k) = 0.0d0
        vz(1,j,k) = 0.0d0
        vphi(1,j,k) = 0.0d0

        br(lr,j,k) = br0(lr,j,k)
        vr(lr,j,k) = 0.0d0
        vz(lr,j,k) = 0.0d0
        vphi(lr,j,k) = 0.0d0
      end do
      end do

!$omp do private(i)
      do k = 1, lphi
      do i = 1, lr
        bz(i,1,k) = bz0(i,1,k)
        vr(i,1,k) = 0.0d0
        vz(i,1,k) = 0.0d0
        vphi(i,1,k) = 0.0d0

        bz(i,lz,k) = bz0(i,lz,k)
        vr(i,lz,k) = 0.0d0
        vz(i,lz,k) = 0.0d0
        vphi(i,lz,k) = 0.0d0
      end do
      end do
!$omp end parallel

      if(l_kti)then
! KTI: rho is given by the particles (e_field_kti_x86), prs is used up to owned+2
        call exch8(rho,vr,vz,vphi,prs,br,bz,bphi,mshd,mshd,(/0,mshd,mshd,mshd,2,mshd,mshd,mshd/))
      else
        call exch8(rho,vr,vz,vphi,prs,br,bz,bphi,mshd,mshd)
      end if

! outside the shadows of the domains at the walls, the same as mhd_boundary
!$omp parallel do private(i,j) if(wall_r0.or.wall_r1)
      do k = 1, lphi
      do j = 1, lz
      do i = 1, lrstart-lr_shd-1
        rho(i,j,k) = rho0(i,j,k)
        prs(i,j,k) = prs0(i,j,k)
        vr(i,j,k) = 0.0d0
        vz(i,j,k) = 0.0d0
        vphi(i,j,k) = 0.0d0
        br(i,j,k) = br0(i,j,k)
        bz(i,j,k) = bz0(i,j,k)
        bphi(i,j,k) = bphi0(i,j,k)
      end do
      do i = lrend+lr_shd+1, lr
        rho(i,j,k) = rho0(i,j,k)
        prs(i,j,k) = prs0(i,j,k)
        vr(i,j,k) = 0.0d0
        vz(i,j,k) = 0.0d0
        vphi(i,j,k) = 0.0d0
        br(i,j,k) = br0(i,j,k)
        bz(i,j,k) = bz0(i,j,k)
        bphi(i,j,k) = bphi0(i,j,k)
      end do
      end do
      end do

!$omp parallel do private(i,j) if(wall_z0.or.wall_z1)
      do k = 1, lphi
      do j = 1, lzstart-lz_shd-1
      do i = 1, lr
        rho(i,j,k) = rho0(i,j,k)
        prs(i,j,k) = prs0(i,j,k)
        enrg(i,j,k) = enrg0(i,j,k)
        vr(i,j,k) = 0.0d0
        vz(i,j,k) = 0.0d0
        vphi(i,j,k) = 0.0d0
        br(i,j,k) = br0(i,j,k)
        bz(i,j,k) = bz0(i,j,k)
        bphi(i,j,k) = bphi0(i,j,k)
      end do
      end do
      do j = lzend+lz_shd+1, lz
      do i = 1, lr
        rho(i,j,k) = rho0(i,j,k)
        prs(i,j,k) = prs0(i,j,k)
        vr(i,j,k) = 0.0d0
        vz(i,j,k) = 0.0d0
        vphi(i,j,k) = 0.0d0
        br(i,j,k) = br0(i,j,k)
        bz(i,j,k) = bz0(i,j,k)
        bphi(i,j,k) = bphi0(i,j,k)
      end do
      end do
      end do

end subroutine mhd_boundary_x86
!--------------------------------------------------------------------
subroutine exch8(a1,a2,a3,a4,a5,a6,a7,a8,mr,mz,mw)
! shadows of 8 fields: width mz in z, mr in r, and then 2 in phi, see subroutine exch.
! the region filled is the owned region + (mr,mz) and all k. mw (optional): the width
! in r and z of each field (mr=mz), 0: the field is not exchanged
!--------------------------------------------------------------------
      integer::mr,mz
      integer, optional::mw(8)
      integer::w(8)
      real(8),dimension(lr,lz,lphi)::a1,a2,a3,a4,a5,a6,a7,a8
      integer, parameter::nf=8
      integer::l,nw(9)
      real(8)::sup(max(lrz*2,lrphi*mz,lzphi*mr)*nf),sdn(max(lrz*2,lrphi*mz,lzphi*mr)*nf)
      real(8)::rup(max(lrz*2,lrphi*mz,lzphi*mr)*nf),rdn(max(lrz*2,lrphi*mz,lzphi*mr)*nf)

      w = mz
      if(present(mw))w = mw

! nw(l): top of the field l in the message
      nw(1) = 0

      if(mz.gt.0.and.mpi_proc_z.ge.2)then
        do l = 1, nf
          nw(l+1) = nw(l) + (ie0-is0+1)*w(l)*lphi_loc
        end do
!$omp parallel
        call pk_z(a1,w(1),nw(1)); call pk_z(a2,w(2),nw(2)); call pk_z(a3,w(3),nw(3))
        call pk_z(a4,w(4),nw(4)); call pk_z(a5,w(5),nw(5)); call pk_z(a6,w(6),nw(6))
        call pk_z(a7,w(7),nw(7)); call pk_z(a8,w(8),nw(8))
!$omp end parallel
        call sendrecv2(sup,sdn,rup,rdn,nw(9),my_rank_z+1,my_rank_z-1,.not.wall_z1,.not.wall_z0,z_world)
!$omp parallel
        call un_z(a1,w(1),nw(1)); call un_z(a2,w(2),nw(2)); call un_z(a3,w(3),nw(3))
        call un_z(a4,w(4),nw(4)); call un_z(a5,w(5),nw(5)); call un_z(a6,w(6),nw(6))
        call un_z(a7,w(7),nw(7)); call un_z(a8,w(8),nw(8))
!$omp end parallel
      end if

      if(mr.gt.0.and.mpi_proc_r.ge.2)then
        do l = 1, nf
          nw(l+1) = nw(l) + w(l)*(min(lz,je0+w(l))-max(1,js0-w(l))+1)*lphi_loc
        end do
!$omp parallel
        call pk_r(a1,w(1),nw(1)); call pk_r(a2,w(2),nw(2)); call pk_r(a3,w(3),nw(3))
        call pk_r(a4,w(4),nw(4)); call pk_r(a5,w(5),nw(5)); call pk_r(a6,w(6),nw(6))
        call pk_r(a7,w(7),nw(7)); call pk_r(a8,w(8),nw(8))
!$omp end parallel
        call sendrecv2(sup,sdn,rup,rdn,nw(9),my_rank_r+1,my_rank_r-1,.not.wall_r1,.not.wall_r0,r_world)
!$omp parallel
        call un_r(a1,w(1),nw(1)); call un_r(a2,w(2),nw(2)); call un_r(a3,w(3),nw(3))
        call un_r(a4,w(4),nw(4)); call un_r(a5,w(5),nw(5)); call un_r(a6,w(6),nw(6))
        call un_r(a7,w(7),nw(7)); call un_r(a8,w(8),nw(8))
!$omp end parallel
      end if

      do l = 1, nf
        nw(l+1) = nw(l)
        if(w(l).gt.0)nw(l+1) = nw(l) + 2*(min(lr,ie0+w(l))-max(1,is0-w(l))+1)*(min(lz,je0+w(l))-max(1,js0-w(l))+1)
      end do
!$omp parallel
      call pk_phi(a1,w(1),nw(1)); call pk_phi(a2,w(2),nw(2)); call pk_phi(a3,w(3),nw(3))
      call pk_phi(a4,w(4),nw(4)); call pk_phi(a5,w(5),nw(5)); call pk_phi(a6,w(6),nw(6))
      call pk_phi(a7,w(7),nw(7)); call pk_phi(a8,w(8),nw(8))
!$omp end parallel
      call sendrecv2(sup,sdn,rup,rdn,nw(9),mod(my_rank_phi+1,mpi_proc_phi) &
                    ,mod(my_rank_phi-1+mpi_proc_phi,mpi_proc_phi),.true.,.true.,phi_world)
!$omp parallel
      call un_phi(a1,w(1),nw(1)); call un_phi(a2,w(2),nw(2)); call un_phi(a3,w(3),nw(3))
      call un_phi(a4,w(4),nw(4)); call un_phi(a5,w(5),nw(5)); call un_phi(a6,w(6),nw(6))
      call un_phi(a7,w(7),nw(7)); call un_phi(a8,w(8),nw(8))
!$omp end parallel

contains
      subroutine pk_phi(a,m,n0)
      real(8)::a(lr,lz,lphi)
      integer::m,n0,i,j,k,n
      if(m.eq.0)return
      do k = 1, 2
!$omp do
      do j = max(1,js0-m), min(lz,je0+m)
        n = n0 + (min(lr,ie0+m)-max(1,is0-m)+1)*(j-max(1,js0-m) + (min(lz,je0+m)-max(1,js0-m)+1)*(k-1))
      do i = max(1,is0-m), min(lr,ie0+m)
        n = n + 1
        sup(n) = a(i,j,lphiend-2+k)
        sdn(n) = a(i,j,lphistart-1+k)
      end do
      end do
!$omp end do nowait
      end do
      end subroutine pk_phi
      subroutine un_phi(a,m,n0)
      real(8)::a(lr,lz,lphi)
      integer::m,n0,i,j,k,n
      if(m.eq.0)return
      do k = 1, 2
!$omp do
      do j = max(1,js0-m), min(lz,je0+m)
        n = n0 + (min(lr,ie0+m)-max(1,is0-m)+1)*(j-max(1,js0-m) + (min(lz,je0+m)-max(1,js0-m)+1)*(k-1))
      do i = max(1,is0-m), min(lr,ie0+m)
        n = n + 1
        a(i,j,lphistart-3+k) = rdn(n)
        a(i,j,lphiend+k) = rup(n)
      end do
      end do
!$omp end do nowait
      end do
      end subroutine un_phi
      subroutine pk_z(a,m,n0)
      real(8)::a(lr,lz,lphi)
      integer::m,n0,i,j,k,n
!$omp do
      do k = lphistart, lphiend
        n = n0 + m*(ie0-is0+1)*(k-lphistart)
      do j = 1, m
      do i = is0, ie0
        n = n + 1
        sup(n) = a(i,je0-m+j,k)
        sdn(n) = a(i,js0-1+j,k)
      end do
      end do
      end do
!$omp end do nowait
      end subroutine pk_z
      subroutine un_z(a,m,n0)
      real(8)::a(lr,lz,lphi)
      integer::m,n0,i,j,k,n
!$omp do
      do k = lphistart, lphiend
        n = n0 + m*(ie0-is0+1)*(k-lphistart)
      do j = 1, m
      do i = is0, ie0
        n = n + 1
        if(.not.wall_z0)a(i,js0-m-1+j,k) = rdn(n)
        if(.not.wall_z1)a(i,je0+j,k) = rup(n)
      end do
      end do
      end do
!$omp end do nowait
      end subroutine un_z
      subroutine pk_r(a,m,n0)
      real(8)::a(lr,lz,lphi)
      integer::m,n0,i,j,k,n
!$omp do
      do k = lphistart, lphiend
        n = n0 + m*(min(lz,je0+m)-max(1,js0-m)+1)*(k-lphistart)
      do j = max(1,js0-m), min(lz,je0+m)
      do i = 1, m
        n = n + 1
        sup(n) = a(ie0-m+i,j,k)
        sdn(n) = a(is0-1+i,j,k)
      end do
      end do
      end do
!$omp end do nowait
      end subroutine pk_r
      subroutine un_r(a,m,n0)
      real(8)::a(lr,lz,lphi)
      integer::m,n0,i,j,k,n
!$omp do
      do k = lphistart, lphiend
        n = n0 + m*(min(lz,je0+m)-max(1,js0-m)+1)*(k-lphistart)
      do j = max(1,js0-m), min(lz,je0+m)
      do i = 1, m
        n = n + 1
        if(.not.wall_r0)a(is0-m-1+i,j,k) = rdn(n)
        if(.not.wall_r1)a(ie0+i,j,k) = rup(n)
      end do
      end do
      end do
!$omp end do nowait
      end subroutine un_r
end subroutine exch8
!--------------------------------------------------------------------
subroutine exch_add(nc,nf,a,md)
! summation over the overlapping regions, see subroutine periodic_particle_mlt4b,
! for nc values at each grid point (wk, wk4).
! md layers of the shadows in r and z (lphi_shd in phi) and one layer of the owned
! region are sent, and the sums are given in the owned region and the first layer of
! the shadows. only the region of the sums is sent in the next direction.
!--------------------------------------------------------------------
      integer::nc,nf,md
      real(8)::a(nc*lr,lz,lphi,nf)
      integer, parameter::lr2=lr_shd*2,lz2=lz_shd*2,lphi2=lphi_shd*2
      integer::j,k,l,n,nr,ld,lu,ld2,lu2,i1,i2,j1,j2,k1,k2
      real(8)::sup(max(lrz*lphi2,lrphi*lz2,lzphi*lr2)*nc*nf),sdn(max(lrz*lphi2,lrphi*lz2,lzphi*lr2)*nc*nf)
      real(8)::rup(max(lrz*lphi2,lrphi*lz2,lzphi*lr2)*nc*nf),rdn(max(lrz*lphi2,lrphi*lz2,lzphi*lr2)*nc*nf)

! the region of the deposition
      j1 = max(1,js0-md)
      j2 = min(lz,je0+md)
      k1 = 1
      k2 = lphi

! r
      if(mpi_proc_r.ge.2)then
      nr = nc*(md + 1)
      ld = nc*(lrstart - md - 1)
      lu = nc*(lrend - 1)
      ld2 = nc*(lrstart - 2)
      lu2 = nc*(lrend - md)
!$omp parallel private(j,k,l,n)
      do l = 1, nf
!$omp do
      do k = k1, k2
        n = nr*(j2-j1+1)*(k-k1 + (k2-k1+1)*(l-1))
      do j = j1, j2
        if(.not.wall_r0)sdn(n+1:n+nr) = a(ld+1:ld+nr,j,k,l)
        if(.not.wall_r1)sup(n+1:n+nr) = a(lu+1:lu+nr,j,k,l)
        n = n + nr
      end do
      end do
!$omp end do nowait
      end do
!$omp end parallel
      n = nr*(j2-j1+1)*(k2-k1+1)*nf
      call sendrecv2(sup,sdn,rup,rdn,n,my_rank_r+1,my_rank_r-1,.not.wall_r1,.not.wall_r0,r_world)
!$omp parallel private(j,k,l,n)
      do l = 1, nf
!$omp do
      do k = k1, k2
        n = nr*(j2-j1+1)*(k-k1 + (k2-k1+1)*(l-1))
      do j = j1, j2
        if(.not.wall_r0)a(ld2+1:ld2+nr,j,k,l) = a(ld2+1:ld2+nr,j,k,l) + rdn(n+1:n+nr)
        if(.not.wall_r1)a(lu2+1:lu2+nr,j,k,l) = a(lu2+1:lu2+nr,j,k,l) + rup(n+1:n+nr)
        n = n + nr
      end do
      end do
!$omp end do nowait
      end do
!$omp end parallel
      end if
      i1 = nc*(max(1,is0-1) - 1) + 1
      i2 = nc*min(lr,ie0+1)

! z
      if(mpi_proc_z.ge.2)then
      ld = lzstart - md - 1
      lu = lzend - 1
      ld2 = lzstart - 2
      lu2 = lzend - md
!$omp parallel private(j,k,l,n)
      do l = 1, nf
!$omp do
      do k = k1, k2
        n = (i2-i1+1)*(md+1)*(k-k1 + (k2-k1+1)*(l-1))
      do j = 1, md+1
        if(.not.wall_z0)sdn(n+1:n+i2-i1+1) = a(i1:i2,ld+j,k,l)
        if(.not.wall_z1)sup(n+1:n+i2-i1+1) = a(i1:i2,lu+j,k,l)
        n = n + i2 - i1 + 1
      end do
      end do
!$omp end do nowait
      end do
!$omp end parallel
      n = (i2-i1+1)*(md+1)*(k2-k1+1)*nf
      call sendrecv2(sup,sdn,rup,rdn,n,my_rank_z+1,my_rank_z-1,.not.wall_z1,.not.wall_z0,z_world)
!$omp parallel private(j,k,l,n)
      do l = 1, nf
!$omp do
      do k = k1, k2
        n = (i2-i1+1)*(md+1)*(k-k1 + (k2-k1+1)*(l-1))
      do j = 1, md+1
        if(.not.wall_z0)a(i1:i2,ld2+j,k,l) = a(i1:i2,ld2+j,k,l) + rdn(n+1:n+i2-i1+1)
        if(.not.wall_z1)a(i1:i2,lu2+j,k,l) = a(i1:i2,lu2+j,k,l) + rup(n+1:n+i2-i1+1)
        n = n + i2 - i1 + 1
      end do
      end do
!$omp end do nowait
      end do
!$omp end parallel
      end if
      j1 = max(1,js0-1)
      j2 = min(lz,je0+1)

! phi
      ld = lphistart - lphi_shd - 1
      lu = lphiend - 1
      ld2 = lphistart - 2
      lu2 = lphiend - lphi_shd
!$omp parallel private(j,k,l,n)
      do l = 1, nf
      do k = 1, lphi_shd+1
!$omp do
      do j = j1, j2
        n = (i2-i1+1)*(j-j1 + (j2-j1+1)*(k-1 + (lphi_shd+1)*(l-1)))
        sdn(n+1:n+i2-i1+1) = a(i1:i2,j,ld+k,l)
        sup(n+1:n+i2-i1+1) = a(i1:i2,j,lu+k,l)
      end do
!$omp end do nowait
      end do
      end do
!$omp end parallel
      n = (i2-i1+1)*(j2-j1+1)*(lphi_shd+1)*nf
      call sendrecv2(sup,sdn,rup,rdn,n,mod(my_rank_phi+1,mpi_proc_phi) &
                    ,mod(my_rank_phi-1+mpi_proc_phi,mpi_proc_phi),.true.,.true.,phi_world)
!$omp parallel private(j,k,l,n)
      do l = 1, nf
      do k = 1, lphi_shd+1
!$omp do
      do j = j1, j2
        n = (i2-i1+1)*(j-j1 + (j2-j1+1)*(k-1 + (lphi_shd+1)*(l-1)))
        a(i1:i2,j,ld2+k,l) = a(i1:i2,j,ld2+k,l) + rdn(n+1:n+i2-i1+1)
        a(i1:i2,j,lu2+k,l) = a(i1:i2,j,lu2+k,l) + rup(n+1:n+i2-i1+1)
      end do
!$omp end do nowait
      end do
      end do
!$omp end parallel

end subroutine exch_add
!--------------------------------------------------------------------
subroutine dsbp_r(f,d,i1,i2,j1,j2)
! 4th-order difference in r, multiply by 0.5/dr (same closure as divergence, rotation)
!--------------------------------------------------------------------
      integer::i1,i2,j1,j2,i,j
      real(8)::f(lr,lz),d(lr,lz)
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0,cc2=7.0d0/6.0d0

      do j = j1, j2
        do i = max(3,i1), min(lr-2,i2)
          d(i,j) = cc0*f(i+1,j) + cc1*f(i+2,j) - cc0*f(i-1,j) - cc1*f(i-2,j)
        end do
      end do
      if(wall_r0)then
        do j = j1, j2
          d(1,j) = f(3,j)*cc1 + f(2,j)*cc0 - f(1,j)*cc2
          d(2,j) = f(4,j)*cc1 + f(3,j)*cc0 + f(2,j)*cc1 - f(1,j)
        end do
      end if
      if(wall_r1)then
        do j = j1, j2
          d(lr-1,j) = f(lr,j) - f(lr-1,j)*cc1 - f(lr-2,j)*cc0 - f(lr-3,j)*cc1
          d(lr,j)   = f(lr,j)*cc2 - f(lr-1,j)*cc0 - f(lr-2,j)*cc1
        end do
      end if

end subroutine dsbp_r
!--------------------------------------------------------------------
subroutine dsbp_z(f,d,i1,i2,j1,j2)
! 4th-order difference in z, multiply by 0.5/dz
!--------------------------------------------------------------------
      integer::i1,i2,j1,j2,i,j
      real(8)::f(lr,lz),d(lr,lz)
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0,cc2=7.0d0/6.0d0

      do j = max(3,j1), min(lz-2,j2)
        do i = i1, i2
          d(i,j) = cc0*f(i,j+1) + cc1*f(i,j+2) - cc0*f(i,j-1) - cc1*f(i,j-2)
        end do
      end do
      if(wall_z0)then
        do i = i1, i2
          d(i,1) = f(i,3)*cc1 + f(i,2)*cc0 - f(i,1)*cc2
          d(i,2) = f(i,4)*cc1 + f(i,3)*cc0 + f(i,2)*cc1 - f(i,1)
        end do
      end if
      if(wall_z1)then
        do i = i1, i2
          d(i,lz-1) = f(i,lz) - f(i,lz-1)*cc1 - f(i,lz-2)*cc0 - f(i,lz-3)*cc1
          d(i,lz)   = f(i,lz)*cc2 - f(i,lz-1)*cc0 - f(i,lz-2)*cc1
        end do
      end if

end subroutine dsbp_z
!--------------------------------------------------------------------
subroutine grad2d(f,k,g_r,g_z,g_phi,i1,i2,j1,j2)
! gradient at plane k, the same closure as subroutine gradient
!--------------------------------------------------------------------
      use grid, only:dr,dz,dphi,grr
      integer::k,i1,i2,j1,j2,i,j
      real(8)::f(lr,lz,lphi),g_r(lr,lz),g_z(lr,lz),g_phi(lr,lz)
      real(8)::dr1,dz1,dphi1
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0

      dr1 = 0.50d0/dr
      dz1 = 0.50d0/dz
      dphi1 = 0.50d0/dphi
      do j = j1, j2
        do i = max(3,i1), min(lr-2,i2)
          g_r(i,j) = (cc0*f(i+1,j,k) + cc1*f(i+2,j,k) - cc0*f(i-1,j,k) - cc1*f(i-2,j,k))*dr1
        end do
        if(wall_r0)then
          g_r(1,j) = (f(2,j,k) - f(1,j,k))*dr1*2.0d0
          g_r(2,j) = (f(3,j,k) - f(1,j,k))*dr1
        end if
        if(wall_r1)then
          g_r(lr-1,j) = (f(lr,j,k) - f(lr-2,j,k))*dr1
          g_r(lr,j)   = (f(lr,j,k) - f(lr-1,j,k))*dr1*2.0d0
        end if
      end do
      do j = max(3,j1), min(lz-2,j2)
        do i = i1, i2
          g_z(i,j) = (f(i,j+1,k)*cc0 + f(i,j+2,k)*cc1 - f(i,j-1,k)*cc0 - f(i,j-2,k)*cc1)*dz1
        end do
      end do
      if(wall_z0)then
        do i = i1, i2
          g_z(i,1) = (f(i,2,k) - f(i,1,k))*dz1*2.0d0
          g_z(i,2) = (f(i,3,k) - f(i,1,k))*dz1
        end do
      end if
      if(wall_z1)then
        do i = i1, i2
          g_z(i,lz-1) = (f(i,lz,k) - f(i,lz-2,k))*dz1
          g_z(i,lz)   = (f(i,lz,k) - f(i,lz-1,k))*dz1*2.0d0
        end do
      end if
      do j = j1, j2
        do i = i1, i2
          g_phi(i,j) = (f(i,j,k+1)*cc0 + f(i,j,k+2)*cc1 - f(i,j,k-1)*cc0 - f(i,j,k-2)*cc1) &
                      *dphi1/grr(i,j,k)
        end do
      end do

end subroutine grad2d
!--------------------------------------------------------------------
subroutine rot2d(a_r,a_z,a_phi,k,b_r,b_z,b_phi,i1,i2,j1,j2)
! rotation at plane k, see subroutine rotation
!--------------------------------------------------------------------
      use grid, only:dr,dz,dphi,grr
      integer::k,i1,i2,j1,j2,i,j
      real(8)::a_r(lr,lz,lphi),a_z(lr,lz,lphi),a_phi(lr,lz,lphi)
      real(8)::b_r(lr,lz),b_z(lr,lz),b_phi(lr,lz)
      real(8)::w(lr,lz),d1(lr,lz),d2(lr,lz),d3(lr,lz),d4(lr,lz)
      real(8)::dr1,dz1,dphi1
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0

      dr1 = 0.50d0/dr
      dz1 = 0.50d0/dz
      dphi1 = 0.50d0/dphi
      do j = j1, j2
        do i = max(1,i1-2), min(lr,i2+2)
          w(i,j) = grr(i,j,k)*a_phi(i,j,k)
        end do
      end do
      call dsbp_r(a_z(1,1,k),d1,i1,i2,j1,j2)
      call dsbp_r(w,d2,i1,i2,j1,j2)
      call dsbp_z(a_phi(1,1,k),d3,i1,i2,j1,j2)
      call dsbp_z(a_r(1,1,k),d4,i1,i2,j1,j2)
      do j = j1, j2
        do i = i1, i2
          b_phi(i,j) = d4(i,j)*dz1 - d1(i,j)*dr1
          b_r(i,j) = (a_z(i,j,k+1)*cc0 + a_z(i,j,k+2)*cc1 &
                     -a_z(i,j,k-1)*cc0 - a_z(i,j,k-2)*cc1)*dphi1/grr(i,j,k) - d3(i,j)*dz1
          b_z(i,j) =-(a_r(i,j,k+1)*cc0 + a_r(i,j,k+2)*cc1 &
                     -a_r(i,j,k-1)*cc0 - a_r(i,j,k-2)*cc1)*dphi1/grr(i,j,k) + d2(i,j)*dr1/grr(i,j,k)
        end do
      end do

end subroutine rot2d
!--------------------------------------------------------------------
subroutine gradmg_x86
! magnetic field gradient and curvature: owned region + 2
!--------------------------------------------------------------------
      use field, only:br,bz,bphi,babs,gradbr,gradbz,gradbphi,curvbr,curvbz,curvbphi
      integer::i,k
      real(8)::hmr(lr,lz,lphi),hmz(lr,lz,lphi),hmphi(lr,lz,lphi)

!$omp parallel
!$omp do
      do i = 1, lrzphi
        babs(i,1,1) = max(eps_b,sqrt(br(i,1,1)**2 + bz(i,1,1)**2 + bphi(i,1,1)**2))
        hmr(i,1,1) = br(i,1,1)/babs(i,1,1)
        hmz(i,1,1) = bz(i,1,1)/babs(i,1,1)
        hmphi(i,1,1) = bphi(i,1,1)/babs(i,1,1)
      end do
!$omp do
      do k = lphistart, lphiend
        call grad2d(babs,k,gb(1,1,k,1),gb(1,1,k,2),gb(1,1,k,3),is2,ie2,js2,je2)
        call rot2d(hmr,hmz,hmphi,k,gb(1,1,k,4),gb(1,1,k,5),gb(1,1,k,6),is2,ie2,js2,je2)
      end do
!$omp end parallel
! the shadows in phi of gb are exchanged with er7 in e_field_x86 and e_field_kti_x86
! (exch2), and then fd is given (fd_x86)

end subroutine gradmg_x86
!--------------------------------------------------------------------
subroutine e_field_x86(isw)
! see subroutine e_field (isw=1), uniform zero parallel electric field
! the pressure gradient (flag_HM=.true.) is given in the owned region + 2
! er7(:,:,:,1:3) : er_res,ez_res,ephi_res
! er7(:,:,:,4:6) : nu*rho*vorticity, er7(:,:,:,7) : nu*rho*div(u)
!--------------------------------------------------------------------
      use field
      use grid, only:dr,dz,dphi,grr
      integer::isw
      integer::i,j,k
      real(8)::w(lr,lz),d1(lr,lz),d2(lr,lz),c_r(lr,lz),c_z(lr,lz),c_p(lr,lz)
      real(8)::dr1,dz1,dphi1
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0
      real(8)::gp3(lr,lz,lphi,3)

      if(l_kti.or.isw.ne.1)then
        if(my_rank.eq.0)write(6,*)'x86cpu: e_field_x86 is for isw=1 w/o KTI'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

      dr1 = 0.50d0/dr
      dz1 = 0.50d0/dz
      dphi1 = 0.50d0/dphi

!$omp parallel
!$omp do
      do i = 1, lrzphi
        ur(i,1,1) = vr(i,1,1)/rho(i,1,1)
        uz(i,1,1) = vz(i,1,1)/rho(i,1,1)
        uphi(i,1,1) = vphi(i,1,1)/rho(i,1,1)
        utotphi(i,1,1) = uphi(i,1,1) + utor(i,1,1)
        vtotphi(i,1,1) = utotphi(i,1,1)*rho(i,1,1)
        epara(i,1,1) = 0.0d0
        er(i,1,1) =-(uphi(i,1,1)*bz(i,1,1) - uz(i,1,1)*bphi(i,1,1)) - er0(i,1,1)
        ez(i,1,1) =-(ur(i,1,1)*bphi(i,1,1) - uphi(i,1,1)*br(i,1,1)) - ez0(i,1,1)
        ephi(i,1,1) =-(uz(i,1,1)*br(i,1,1) - ur(i,1,1)*bz(i,1,1)) - ephi0(i,1,1)
      end do

!$omp do private(i,j,w,d1,d2,c_r,c_z,c_p)
      do k = lphistart, lphiend
        call rot2d(br,bz,bphi,k,c_r,c_z,c_p,is2,ie2,js2,je2)
        do j = js2, je2
        do i = is2, ie2
          cr(i,j,k) = c_r(i,j)
          cz(i,j,k) = c_z(i,j)
          cphi(i,j,k) = c_p(i,j)
          er7(i,j,k,1) = eta_spt(i,j,k)*c_r(i,j) - er0_res(i,j,k) + er(i,j,k)
          er7(i,j,k,2) = eta_spt(i,j,k)*c_z(i,j) - ez0_res(i,j,k) + ez(i,j,k)
          er7(i,j,k,3) = eta_spt(i,j,k)*c_p(i,j) - ephi0_res(i,j,k) + ephi(i,j,k)
        end do
        end do
        call rot2d(ur,uz,utotphi,k,c_r,c_z,c_p,is2,ie2,js2,je2)
! divergence of velocity
        do j = js2, je2
        do i = max(1,is2-2), min(lr,ie2+2)
          w(i,j) = ur(i,j,k)*grr(i,j,k)
        end do
        end do
        call dsbp_r(w,d1,is2,ie2,js2,je2)
        call dsbp_z(uz(1,1,k),d2,is2,ie2,js2,je2)
        do j = js2, je2
        do i = is2, ie2
          omegar(i,j,k) = c_r(i,j)
          omegaz(i,j,k) = c_z(i,j)
          omegaphi(i,j,k) = c_p(i,j)
          div_u(i,j,k) = d1(i,j)*dr1/grr(i,j,k) + d2(i,j)*dz1 &
                       + (utotphi(i,j,k+1)*cc0 + utotphi(i,j,k+2)*cc1 &
                         -utotphi(i,j,k-1)*cc0 - utotphi(i,j,k-2)*cc1)*dphi1/grr(i,j,k)
          er7(i,j,k,4) = nu_spt(i,j,k)*rho(i,j,k)*omegar(i,j,k)
          er7(i,j,k,5) = nu_spt(i,j,k)*rho(i,j,k)*omegaz(i,j,k)
          er7(i,j,k,6) = nu_spt(i,j,k)*rho(i,j,k)*omegaphi(i,j,k)
          er7(i,j,k,7) = nu_spt(i,j,k)*rho(i,j,k)*div_u(i,j,k)
        end do
        end do
      end do
!$omp end parallel
! shadows in phi of er7 and gb (gradmg_x86), fd for push_particle_x86
      call exch2(7,er7,6,gb)
      call fd_x86

! pressure gradient for flag_HM=.true., see subroutine gradient
      if(l_hm)then
!$omp parallel do
        do k = lphistart, lphiend
          call grad2d(prs,k,gp3(1,1,k,1),gp3(1,1,k,2),gp3(1,1,k,3),is0,ie0,js0,je0)
        end do
        call exch(3,gp3,2,2,.true.)
!$omp parallel do private(i) collapse(2)
        do k = 1, lphi
        do j = js2, je2
        do i = is2, ie2
          prs_r(i,j,k) = gp3(i,j,k,1)
          prs_z(i,j,k) = gp3(i,j,k,2)
          prs_phi(i,j,k) = gp3(i,j,k,3)
        end do
        end do
        end do
      end if

end subroutine e_field_x86
!--------------------------------------------------------------------
subroutine mhd_x86(istep,flag_HM)
! single-fluid MHD, see subroutine mhd (istep=1-4)
! flag_HM=.true.: see subroutines mhd and divergence4hm
!--------------------------------------------------------------------
      use field
      use grid, only:dt,grr,dr,dz,dphi
      use check
      logical::flag_HM
      integer::istep,i,j,k
      real(8)::c0,c1,dr1,dz1,dphi1,b21,pa1,p_r,p_z,p_p,j_r,j_z,j_p
      real(8)::e1,e2,e3,de,dri2,dzi2,dphii2,rr,rr1
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0,c43=4.0d0/3.0d0
      real(8),dimension(lr,lz)::gr,gz,gp,cnr,cnz,cnp,r1,r2,r3,v1,v2,v3
      real(8),dimension(lr,lz)::f1,f2,f3,f4,f5,h1,h2,h3,h4,h5
      real(8),dimension(lr,lz)::a1,a2,a3,a4,a5,q1,q2,q3,q4,q5,pr,xl1,xl2
      real(8), parameter::cmratio_ti=e_ti/m_ti,mcratio_ti=m_ti/e_ti
      real(8)::rhoinv,ubr,ubz,ubphi,vdotb
      real(8)::xhm(lr,lz,lphi,9),vpa(lr,lz,lphi,3)
      real(8),dimension(lr,lz)::g11,g12,g13,g21,g22,g23,g31,g32,g33

      if(l_kti.or.istep.lt.1)then
        if(my_rank.eq.0)write(6,*)'x86cpu: mhd_x86 is for istep=1-4 w/o KTI'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if
      c0 = 1.0d0/6.0d0
      if(istep.eq.2.or.istep.eq.3)c0 = 1.0d0/3.0d0
      c1 = 0.50d0
      if(istep.eq.3)c1 = 1.0d0

      dr1 = 0.50d0/dr
      dz1 = 0.50d0/dz
      dphi1 = 0.50d0/dphi
      dri2 = 1.0d0/dr**2
      dzi2 = 1.0d0/dz**2
      dphii2 = 1.0d0/dphi**2
      de = 0.0d0

! flag_HM=.true.: ion diamagnetic drift and parallel flow in the owned region + 2
! xhm(:,:,:,1:3) : rho_vr,rho_vz,rho_vphi, xhm(:,:,:,4:6) : vdrftr,vdrftz,vdrftphi
! xhm(:,:,:,7:9) : vpir,vpiz,vpiphi, vpa(:,:,:,1:3) : vparar,vparaz,vparaphi
      if(flag_HM)then
!$omp parallel do private(i,j,b21,pa1,j_r,j_z,j_p,p_r,p_z,p_p,rhoinv,gr,gz,gp)
        do k = lphistart, lphiend
          call grad2d(pperp_a,k,gr,gz,gp,is2,ie2,js2,je2)
          do j = js2, je2
          do i = is2, ie2
            b21 = 1.0d0/babs(i,j,k)**2
            pa1 =(ppara_a(i,j,k) - pperp_a(i,j,k) )/babs(i,j,k)
            j_r = pa1*gb(i,j,k,4) - (gp(i,j)*bz(i,j,k) - gz(i,j)*bphi(i,j,k) )*b21
            j_z = pa1*gb(i,j,k,5) - (gr(i,j)*bphi(i,j,k) - gp(i,j)*br(i,j,k) )*b21
            j_p = pa1*gb(i,j,k,6) - (gz(i,j)*br(i,j,k) - gr(i,j)*bz(i,j,k) )*b21
            p_r =-(prs_phi(i,j,k)*bz(i,j,k) - prs_z(i,j,k)*bphi(i,j,k) )*b21
            p_z =-(prs_r(i,j,k)*bphi(i,j,k) - prs_phi(i,j,k)*br(i,j,k) )*b21
            p_p =-(prs_z(i,j,k)*br(i,j,k) - prs_r(i,j,k)*bz(i,j,k) )*b21
            xhm(i,j,k,1) =(0.50d0*p_r*mcratio_ti + rho(i,j,k)*ur(i,j,k) )*vac(i,j,k)
            xhm(i,j,k,2) =(0.50d0*p_z*mcratio_ti + rho(i,j,k)*uz(i,j,k) )*vac(i,j,k)
            xhm(i,j,k,3) =(0.50d0*p_p*mcratio_ti + rho(i,j,k)*utotphi(i,j,k) )*vac(i,j,k)
            rhoinv = 1.0d0/(cmratio_ti*rho(i,j,k) )
            xhm(i,j,k,7) =(0.50d0*p_r + j_r )*rhoinv
            xhm(i,j,k,8) =(0.50d0*p_z + j_z )*rhoinv
            xhm(i,j,k,9) =(0.50d0*p_p + j_p )*rhoinv
            xhm(i,j,k,4) =(ur(i,j,k) + xhm(i,j,k,7) )*vac(i,j,k)
            xhm(i,j,k,5) =(uz(i,j,k) + xhm(i,j,k,8) )*vac(i,j,k)
            xhm(i,j,k,6) =(utotphi(i,j,k) + xhm(i,j,k,9) )*vac(i,j,k)
          end do
          end do
        end do
        call exch(6,xhm,0,0,.true.)
!$omp parallel do private(i,ubr,ubz,ubphi,vdotb) collapse(2)
        do k = 1, lphi
        do j = js2, je2
        do i = is2, ie2
          ubr = br(i,j,k)/babs(i,j,k)
          ubz = bz(i,j,k)/babs(i,j,k)
          ubphi = bphi(i,j,k)/babs(i,j,k)
          vdotb = ur(i,j,k)*ubr + uz(i,j,k)*ubz + uphi(i,j,k)*ubphi
          vpa(i,j,k,1) = vdotb*ubr
          vpa(i,j,k,2) = vdotb*ubz
          vpa(i,j,k,3) = vdotb*ubphi
        end do
        end do
        end do
      end if

!$omp parallel do reduction(+:de) private(i,j,b21,pa1,p_r,p_z,p_p,j_r,j_z,j_p,e1,e2,e3,rr,rr1 &
!$omp& ,gr,gz,gp,cnr,cnz,cnp,r1,r2,r3,v1,v2,v3,f1,f2,f3,f4,f5,h1,h2,h3,h4,h5,a1,a2,a3,a4,a5 &
!$omp& ,q1,q2,q3,q4,q5,pr,xl1,xl2,g11,g12,g13,g21,g22,g23,g31,g32,g33)
      do k = lphistart, lphiend

! EP current without the E x B current, net current, and energy transfer
        call grad2d(pperp_a,k,gr,gz,gp,is0,ie0,js0,je0)
        do j = js0, je0
        do i = is0, ie0
          b21 = 1.0d0/babs(i,j,k)**2
          p_r =-(gp(i,j)*bz(i,j,k) - gz(i,j)*bphi(i,j,k) )*b21
          p_z =-(gr(i,j)*bphi(i,j,k) - gp(i,j)*br(i,j,k) )*b21
          p_p =-(gz(i,j)*br(i,j,k) - gr(i,j)*bz(i,j,k) )*b21
          pa1 =(ppara_a(i,j,k) - pperp_a(i,j,k) )/babs(i,j,k)
          j_r = pa1*gb(i,j,k,4) + p_r
          j_z = pa1*gb(i,j,k,5) + p_z
          j_p = pa1*gb(i,j,k,6) + p_p
          cnr(i,j) = cr(i,j,k) - j_r
          cnz(i,j) = cz(i,j,k) - j_z
          cnp(i,j) = cphi(i,j,k) - j_p
          e1 =-(uphi(i,j,k)*bz(i,j,k) - uz(i,j,k)*bphi(i,j,k))
          e2 =-(ur(i,j,k)*bphi(i,j,k) - uphi(i,j,k)*br(i,j,k))
          e3 =-(uz(i,j,k)*br(i,j,k) - ur(i,j,k)*bz(i,j,k))
          de = de + grr(i,j,k)*(j_r*e1 + j_z*e2 + j_p*e3)
        end do
        end do

! fluxes in r and z
        if(flag_HM)then
          do j = js0, je0
          do i = max(1,is0-2), min(lr,ie0+2)
            rr = xhm(i,j,k,4)*grr(i,j,k)
            f1(i,j) = vr(i,j,k)*rr
            f2(i,j) = vz(i,j,k)*rr
            f3(i,j) = vphi(i,j,k)*rr
            f4(i,j) = prs(i,j,k)*ur(i,j,k)*grr(i,j,k)
            f5(i,j) = xhm(i,j,k,1)*grr(i,j,k)
          end do
          end do
          do j = max(1,js0-2), min(lz,je0+2)
          do i = is0, ie0
            h1(i,j) = vr(i,j,k)*xhm(i,j,k,5)
            h2(i,j) = vz(i,j,k)*xhm(i,j,k,5) + prs(i,j,k)
            h3(i,j) = vphi(i,j,k)*xhm(i,j,k,5)
            h4(i,j) = prs(i,j,k)*uz(i,j,k)
            h5(i,j) = xhm(i,j,k,2)
          end do
          end do
        else
          do j = js0, je0
          do i = max(1,is0-2), min(lr,ie0+2)
            rr = ur(i,j,k)*grr(i,j,k)
            f1(i,j) = vr(i,j,k)*rr
            f2(i,j) = vz(i,j,k)*rr
            f3(i,j) = vphi(i,j,k)*rr
            f4(i,j) = prs(i,j,k)*rr
            f5(i,j) = vr(i,j,k)*grr(i,j,k)
          end do
          end do
          do j = max(1,js0-2), min(lz,je0+2)
          do i = is0, ie0
            h1(i,j) = vr(i,j,k)*uz(i,j,k)
            h2(i,j) = vz(i,j,k)*uz(i,j,k) + prs(i,j,k)
            h3(i,j) = vphi(i,j,k)*uz(i,j,k)
            h4(i,j) = prs(i,j,k)*uz(i,j,k)
            h5(i,j) = vz(i,j,k)
          end do
          end do
        end if
        call dsbp_r(f1,a1,is0,ie0,js0,je0)
        call dsbp_r(f2,a2,is0,ie0,js0,je0)
        call dsbp_r(f3,a3,is0,ie0,js0,je0)
        call dsbp_r(f4,a4,is0,ie0,js0,je0)
        call dsbp_r(f5,a5,is0,ie0,js0,je0)
        call dsbp_r(prs(1,1,k),pr,is0,ie0,js0,je0)
        call dsbp_z(h1,q1,is0,ie0,js0,je0)
        call dsbp_z(h2,q2,is0,ie0,js0,je0)
        call dsbp_z(h3,q3,is0,ie0,js0,je0)
        call dsbp_z(h4,q4,is0,ie0,js0,je0)
        call dsbp_z(h5,q5,is0,ie0,js0,je0)

! viscosity and induction equation
        call rot2d(er7(1,1,1,4),er7(1,1,1,5),er7(1,1,1,6),k,r1,r2,r3,is0,ie0,js0,je0)
        call grad2d(er7(1,1,1,7),k,v1,v2,v3,is0,ie0,js0,je0)
        call rot2d(er7(1,1,1,1),er7(1,1,1,2),er7(1,1,1,3),k,gr,gz,gp,is0,ie0,js0,je0)

! laplacian of rho and prs, see subroutine laplacian5
        call lapl2d(rho,rho0,nun_spt,k,xl1,dri2,dzi2,dphii2)
        call lapl2d(prs,prs0,chi_spt,k,xl2,dri2,dzi2,dphii2)

! gradient of the parallel flow for flag_HM=.true.
        if(flag_HM)then
          call grad2d(vpa(1,1,1,1),k,g11,g12,g13,is0,ie0,js0,je0)
          call grad2d(vpa(1,1,1,2),k,g21,g22,g23,is0,ie0,js0,je0)
          call grad2d(vpa(1,1,1,3),k,g31,g32,g33,is0,ie0,js0,je0)
        end if

        if(flag_HM)then
          do j = js0, je0
!$omp simd private(rr1)
          do i = is0, ie0
            rr1 = dphi1/grr(i,j,k)
            dvr(i,j,k) = (-( a1(i,j)*dr1/grr(i,j,k) + pr(i,j)*dr1 + q1(i,j)*dz1 &
                           +(vr(i,j,k+1)*xhm(i,j,k+1,6)*cc0 + vr(i,j,k+2)*xhm(i,j,k+2,6)*cc1 &
                            -vr(i,j,k-1)*xhm(i,j,k-1,6)*cc0 - vr(i,j,k-2)*xhm(i,j,k-2,6)*cc1)*rr1 ) &
                         + vphi(i,j,k)*xhm(i,j,k,6)/grr(i,j,k) &
                         + (xhm(i,j,k,7)*g11(i,j) + xhm(i,j,k,8)*g12(i,j) &
                           +xhm(i,j,k,9)*g13(i,j) - xhm(i,j,k,9)*vpa(i,j,k,3)/grr(i,j,k) )*rho(i,j,k) &
                         + (cnp(i,j)*bz(i,j,k) - cnz(i,j)*bphi(i,j,k)) &
                         + (v1(i,j)*c43 - r1(i,j)) )*dt - dvr0(i,j,k)
            dvz(i,j,k) = (-( a2(i,j)*dr1/grr(i,j,k) + q2(i,j)*dz1 &
                           +(vz(i,j,k+1)*xhm(i,j,k+1,6)*cc0 + vz(i,j,k+2)*xhm(i,j,k+2,6)*cc1 &
                            -vz(i,j,k-1)*xhm(i,j,k-1,6)*cc0 - vz(i,j,k-2)*xhm(i,j,k-2,6)*cc1)*rr1 ) &
                         + (xhm(i,j,k,7)*g21(i,j) + xhm(i,j,k,8)*g22(i,j) &
                           +xhm(i,j,k,9)*g23(i,j) )*rho(i,j,k) &
                         + (cnr(i,j)*bphi(i,j,k) - cnp(i,j)*br(i,j,k)) &
                         + (v2(i,j)*c43 - r2(i,j)) )*dt - dvz0(i,j,k)
            dvphi(i,j,k)=(-( a3(i,j)*dr1/grr(i,j,k) + q3(i,j)*dz1 &
                           +((vphi(i,j,k+1)*xhm(i,j,k+1,6) + prs(i,j,k+1))*cc0 &
                            +(vphi(i,j,k+2)*xhm(i,j,k+2,6) + prs(i,j,k+2))*cc1 &
                            -(vphi(i,j,k-1)*xhm(i,j,k-1,6) + prs(i,j,k-1))*cc0 &
                            -(vphi(i,j,k-2)*xhm(i,j,k-2,6) + prs(i,j,k-2))*cc1)*rr1 ) &
                         - vr(i,j,k)*xhm(i,j,k,6)/grr(i,j,k) &
                         + (xhm(i,j,k,7)*g31(i,j) + xhm(i,j,k,8)*g32(i,j) &
                           +xhm(i,j,k,9)*g33(i,j) + xhm(i,j,k,9)*vpa(i,j,k,1)/grr(i,j,k) )*rho(i,j,k) &
                         + (cnz(i,j)*br(i,j,k) - cnr(i,j)*bz(i,j,k)) &
                         + (v3(i,j)*c43 - r3(i,j)) )*dt - dvphi0(i,j,k)
            drho(i,j,k) = (-( a5(i,j)*dr1/grr(i,j,k) + q5(i,j)*dz1 &
                           +(xhm(i,j,k+1,3)*cc0 + xhm(i,j,k+2,3)*cc1 &
                            -xhm(i,j,k-1,3)*cc0 - xhm(i,j,k-2,3)*cc1)*rr1 ) &
                         + xl1(i,j) )*dt - drho0(i,j,k)
            dprs(i,j,k) = (-( a4(i,j)*dr1/grr(i,j,k) + q4(i,j)*dz1 &
                           +(prs(i,j,k+1)*utotphi(i,j,k+1)*cc0 + prs(i,j,k+2)*utotphi(i,j,k+2)*cc1 &
                            -prs(i,j,k-1)*utotphi(i,j,k-1)*cc0 - prs(i,j,k-2)*utotphi(i,j,k-2)*cc1)*rr1 &
                           +(gamma-1.0d0)*prs(i,j,k)*div_u(i,j,k) ) &
                         + (gamma-1.0d0)*nu_spt(i,j,k)*rho(i,j,k) &
                          *(omegar(i,j,k)**2 + omegaz(i,j,k)**2 + omegaphi(i,j,k)**2 &
                           +div_u(i,j,k)**2*c43 ) &
                         + (gamma-1.0d0)*eta_spt(i,j,k) &
                          *(cr(i,j,k)*(cr(i,j,k) - cr0(i,j,k) ) &
                           +cz(i,j,k)*(cz(i,j,k) - cz0(i,j,k) ) &
                           +cphi(i,j,k)*(cphi(i,j,k) - cphi0(i,j,k) ) ) &
                         + xl2(i,j) )*dt - dprs0(i,j,k)
            dbr(i,j,k) =-gr(i,j)*dt
            dbz(i,j,k) =-gz(i,j)*dt
            dbphi(i,j,k) =-gp(i,j)*dt
          end do
          end do
        else
          do j = js0, je0
!$omp simd private(rr1)
          do i = is0, ie0
            rr1 = dphi1/grr(i,j,k)
            dvr(i,j,k) = (-( a1(i,j)*dr1/grr(i,j,k) + pr(i,j)*dr1 + q1(i,j)*dz1 &
                           +(vr(i,j,k+1)*uphi(i,j,k+1)*cc0 + vr(i,j,k+2)*uphi(i,j,k+2)*cc1 &
                            -vr(i,j,k-1)*uphi(i,j,k-1)*cc0 - vr(i,j,k-2)*uphi(i,j,k-2)*cc1)*rr1 ) &
                         + vphi(i,j,k)*utotphi(i,j,k)/grr(i,j,k) &
                         + (cnp(i,j)*bz(i,j,k) - cnz(i,j)*bphi(i,j,k)) &
                         + (v1(i,j)*c43 - r1(i,j)) )*dt - dvr0(i,j,k)
            dvz(i,j,k) = (-( a2(i,j)*dr1/grr(i,j,k) + q2(i,j)*dz1 &
                           +(vz(i,j,k+1)*uphi(i,j,k+1)*cc0 + vz(i,j,k+2)*uphi(i,j,k+2)*cc1 &
                            -vz(i,j,k-1)*uphi(i,j,k-1)*cc0 - vz(i,j,k-2)*uphi(i,j,k-2)*cc1)*rr1 ) &
                         + (cnr(i,j)*bphi(i,j,k) - cnp(i,j)*br(i,j,k)) &
                         + (v2(i,j)*c43 - r2(i,j)) )*dt - dvz0(i,j,k)
            dvphi(i,j,k)=(-( a3(i,j)*dr1/grr(i,j,k) + q3(i,j)*dz1 &
                           +((vphi(i,j,k+1)*uphi(i,j,k+1) + prs(i,j,k+1))*cc0 &
                            +(vphi(i,j,k+2)*uphi(i,j,k+2) + prs(i,j,k+2))*cc1 &
                            -(vphi(i,j,k-1)*uphi(i,j,k-1) + prs(i,j,k-1))*cc0 &
                            -(vphi(i,j,k-2)*uphi(i,j,k-2) + prs(i,j,k-2))*cc1)*rr1 ) &
                         - vr(i,j,k)*utotphi(i,j,k)/grr(i,j,k) &
                         + (cnz(i,j)*br(i,j,k) - cnr(i,j)*bz(i,j,k)) &
                         + (v3(i,j)*c43 - r3(i,j)) )*dt - dvphi0(i,j,k)
            drho(i,j,k) = (-( a5(i,j)*dr1/grr(i,j,k) + q5(i,j)*dz1 &
                           +(vtotphi(i,j,k+1)*cc0 + vtotphi(i,j,k+2)*cc1 &
                            -vtotphi(i,j,k-1)*cc0 - vtotphi(i,j,k-2)*cc1)*rr1 ) &
                         + xl1(i,j) )*dt - drho0(i,j,k)
            dprs(i,j,k) = (-( a4(i,j)*dr1/grr(i,j,k) + q4(i,j)*dz1 &
                           +(prs(i,j,k+1)*uphi(i,j,k+1)*cc0 + prs(i,j,k+2)*uphi(i,j,k+2)*cc1 &
                            -prs(i,j,k-1)*uphi(i,j,k-1)*cc0 - prs(i,j,k-2)*uphi(i,j,k-2)*cc1)*rr1 &
                           +(gamma-1.0d0)*prs(i,j,k)*div_u(i,j,k) ) &
                         + (gamma-1.0d0)*nu_spt(i,j,k)*rho(i,j,k) &
                          *(omegar(i,j,k)**2 + omegaz(i,j,k)**2 + omegaphi(i,j,k)**2 &
                           +div_u(i,j,k)**2*c43 ) &
                         + (gamma-1.0d0)*eta_spt(i,j,k) &
                          *(cr(i,j,k)*(cr(i,j,k) - cr0(i,j,k) ) &
                           +cz(i,j,k)*(cz(i,j,k) - cz0(i,j,k) ) &
                           +cphi(i,j,k)*(cphi(i,j,k) - cphi0(i,j,k) ) ) &
                         + xl2(i,j) )*dt - dprs0(i,j,k)
            dbr(i,j,k) =-gr(i,j)*dt
            dbz(i,j,k) =-gz(i,j)*dt
            dbphi(i,j,k) =-gp(i,j)*dt
          end do
          end do
        end if
      end do

!$omp parallel
      call rk1(istep,c0,c1,vr,vr1,vr2,dvr,.true.)
      call rk1(istep,c0,c1,vz,vz1,vz2,dvz,.true.)
      call rk1(istep,c0,c1,vphi,vphi1,vphi2,dvphi,.true.)
      call rk1(istep,c0,c1,rho,rho1,rho2,drho,.false.)
      call rk1(istep,c0,c1,prs,prs1,prs2,dprs,.false.)
      call rk1(istep,c0,c1,br,br1,br2,dbr,.false.)
      call rk1(istep,c0,c1,bz,bz1,bz2,dbz,.false.)
      call rk1(istep,c0,c1,bphi,bphi1,bphi2,dbphi,.false.)
!$omp end parallel

! energy transfer from field to alpha particles
      de_trans = 0.0d0
      de_dissp = 0.0d0
      de_trans(2) = de*dr*dz*dphi*dt
      e_trans  = e_trans + c0*de_trans

      call mhd_boundary_x86
      call gradmg_x86

end subroutine mhd_x86
!--------------------------------------------------------------------
subroutine rk1(is,b0,b1,x,x1,x2,dx,lvac)
! time integration (Runge-Kutta) in the owned region
!--------------------------------------------------------------------
        use field, only:vac
        integer::is,ii,jj,kk
        real(8)::b0,b1
        real(8),dimension(lr,lz,lphi)::x,x1,x2,dx
        logical::lvac
!$omp do
        do kk = lphistart, lphiend
        do jj = js0, je0
          if(is.eq.1)then
!$omp simd
            do ii = is0, ie0
              x2(ii,jj,kk) = x(ii,jj,kk)
              x1(ii,jj,kk) = x(ii,jj,kk) + b0*dx(ii,jj,kk)
              x(ii,jj,kk)  = x(ii,jj,kk) + b1*dx(ii,jj,kk)
            end do
          else if(is.ne.4)then
!$omp simd
            do ii = is0, ie0
              x1(ii,jj,kk) = x1(ii,jj,kk) + b0*dx(ii,jj,kk)
              x(ii,jj,kk)  = x2(ii,jj,kk) + b1*dx(ii,jj,kk)
            end do
          else
!$omp simd
            do ii = is0, ie0
              x(ii,jj,kk) = x1(ii,jj,kk) + b0*dx(ii,jj,kk)
            end do
          end if
          if(lvac)then
            do ii = is0, ie0
              x(ii,jj,kk) = x(ii,jj,kk)*vac(ii,jj,kk)
            end do
          end if
        end do
        end do
!$omp end do nowait
end subroutine rk1
!--------------------------------------------------------------------
subroutine lapl2d(a,a0,coef,kk,xl,ri,zi,pi2)
! laplacian at plane kk in the owned region, see subroutine laplacian5
!--------------------------------------------------------------------
        use grid, only:grr,dr
        real(8),dimension(lr,lz,lphi)::a,a0,coef
        real(8)::xl(lr,lz),ri,zi,pi2,xx
        integer::kk,ii,jj
        real(8)::w0(lr,lz)
        do jj = max(1,js0-1), min(lz,je0+1)
        do ii = max(1,is0-1), min(lr,ie0+1)
          w0(ii,jj) = a(ii,jj,kk) - a0(ii,jj,kk)
        end do
        end do
        do jj = js0, je0
!$omp simd private(xx)
        do ii = is0, ie0
          xx = w0(ii,jj)
          xl(ii,jj) = pi2*( (coef(ii,jj,kk-1)+coef(ii,jj,kk))*0.50d0*(a(ii,jj,kk-1)-a0(ii,jj,kk-1)-xx) &
                          + (coef(ii,jj,kk+1)+coef(ii,jj,kk))*0.50d0*(a(ii,jj,kk+1)-a0(ii,jj,kk+1)-xx) &
                          )/grr(ii,jj,kk)**2
        end do
        do ii = max(2,is0), ie0
          xl(ii,jj) = xl(ii,jj) + ri*(grr(ii,jj,kk) - 0.50d0*dr) &
            *(coef(ii-1,jj,kk)+coef(ii,jj,kk))*0.50d0*(w0(ii-1,jj)-w0(ii,jj))/grr(ii,jj,kk)
        end do
        do ii = is0, min(lr-1,ie0)
          xl(ii,jj) = xl(ii,jj) + ri*(grr(ii,jj,kk) + 0.50d0*dr) &
            *(coef(ii+1,jj,kk)+coef(ii,jj,kk))*0.50d0*(w0(ii+1,jj)-w0(ii,jj))/grr(ii,jj,kk)
        end do
        if(jj.gt.1)then
          do ii = is0, ie0
            xl(ii,jj) = xl(ii,jj) + zi*(coef(ii,jj-1,kk)+coef(ii,jj,kk))*0.50d0*(w0(ii,jj-1)-w0(ii,jj))
          end do
        end if
        if(jj.lt.lz)then
          do ii = is0, ie0
            xl(ii,jj) = xl(ii,jj) + zi*(coef(ii,jj+1,kk)+coef(ii,jj,kk))*0.50d0*(w0(ii,jj+1)-w0(ii,jj))
          end do
        end if
        end do
end subroutine lapl2d
!--------------------------------------------------------------------
subroutine mhd_kti_x86(istep,flag_HM)
! MHD with kinetic thermal ions, see subroutine mhd_kti (istep=1-4)
! the operators are calculated on the owned region, the ideal electric field and the
! drift velocity in the owned region + 2
!--------------------------------------------------------------------
      use field
      use grid, only:dt,grr,dr,dz,dphi
      use check
      logical::flag_HM
      integer::istep,i,j,k,n,ld
      real(8)::c0,c1,dr1,dz1,dphi1,dri2,dzi2,dphii2,rr1
      real(8)::b21,ppara_i1,ppara_a1,ubr,ubz,ubphi,mom_sum
      real(8)::cir,ciz,ciphi,car,caz,caphi
      real(8)::t(5),de_dissp_local
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0,c43=4.0d0/3.0d0
      real(8),dimension(lr,lz)::gr,gz,gp,ga_r,ga_z,ga_p,cnr,cnz,cnp,r1,r2,r3,v1,v2,v3
      real(8),dimension(lr,lz)::f1,f2,f3,f4,h1,h2,h3,h4,a1,a2,a3,a4,q1,q2,q3,q4,pr,xl2
      real(8),dimension(lr,lz)::sbr,sbz,sbphi,dvx,d1,d2,w
      real(8)::eid(lr,lz,lphi,3),cn(lr,lz,lphi,3)
      real(8)::dir(lr,lz),diz(lr,lz),diphi(lr,lz)
      real(8), parameter::mcratio_i=m_i/e_i,mcratio_a=m_a/e_a
      real(8)::vpi(lr,lz,lphi,3)

      if(.not.l_kti.or.istep.lt.1)then
        if(my_rank.eq.0)write(6,*)'x86cpu: mhd_kti_x86 is for KTI and istep=1-4'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if
      c0 = 1.0d0/6.0d0
      if(istep.eq.2.or.istep.eq.3)c0 = 1.0d0/3.0d0
      c1 = 0.50d0
      if(istep.eq.3)c1 = 1.0d0

      dr1 = 0.50d0/dr
      dz1 = 0.50d0/dz
      dphi1 = 0.50d0/dphi
      dri2 = 1.0d0/dr**2
      dzi2 = 1.0d0/dz**2
      dphii2 = 1.0d0/dphi**2
      t = 0.0d0

! ideal electric field
!$omp parallel do private(i) collapse(2)
      do k = 1, lphi
      do j = js2, je2
      do i = is2, ie2
        eid(i,j,k,1) =-(uphi(i,j,k)*bz(i,j,k) - uz(i,j,k)*bphi(i,j,k))
        eid(i,j,k,2) =-(ur(i,j,k)*bphi(i,j,k) - uphi(i,j,k)*br(i,j,k))
        eid(i,j,k,3) =-(uz(i,j,k)*br(i,j,k)   - ur(i,j,k)*bz(i,j,k))
      end do
      end do
      end do

! flag_HM=.true.: drift by the ion and alpha currents in the owned region + 2
      if(flag_HM)then
!$omp parallel do private(i,j,b21,ppara_i1,ppara_a1,gr,gz,gp,ga_r,ga_z,ga_p)
        do k = lphistart, lphiend
          call grad2d(pperp_i,k,gr,gz,gp,is2,ie2,js2,je2)
          call grad2d(pperp_a,k,ga_r,ga_z,ga_p,is2,ie2,js2,je2)
          do j = js2, je2
          do i = is2, ie2
            b21 = 1.0d0/babs(i,j,k)**2
            ppara_i1 =(ppara_i(i,j,k) - pperp_i(i,j,k) )/babs(i,j,k)
            ppara_a1 =(ppara_a(i,j,k) - pperp_a(i,j,k) )/babs(i,j,k)
            vpi(i,j,k,1) =(ppara_i1*gb(i,j,k,4) - (gp(i,j)*bz(i,j,k) - gz(i,j)*bphi(i,j,k) )*b21)*mcratio_i &
                         +(ppara_a1*gb(i,j,k,4) - (ga_p(i,j)*bz(i,j,k) - ga_z(i,j)*bphi(i,j,k) )*b21)*mcratio_a
            vpi(i,j,k,2) =(ppara_i1*gb(i,j,k,5) - (gr(i,j)*bphi(i,j,k) - gp(i,j)*br(i,j,k) )*b21)*mcratio_i &
                         +(ppara_a1*gb(i,j,k,5) - (ga_r(i,j)*bphi(i,j,k) - ga_p(i,j)*br(i,j,k) )*b21)*mcratio_a
            vpi(i,j,k,3) =(ppara_i1*gb(i,j,k,6) - (gz(i,j)*br(i,j,k) - gr(i,j)*bz(i,j,k) )*b21)*mcratio_i &
                         +(ppara_a1*gb(i,j,k,6) - (ga_z(i,j)*br(i,j,k) - ga_r(i,j)*bz(i,j,k) )*b21)*mcratio_a
          end do
          end do
        end do
        call exch(3,vpi,0,0,.true.)
      end if

!$omp parallel do reduction(+:t) private(i,j,b21,ppara_i1,ppara_a1,cir,ciz,ciphi,car,caz,caphi &
!$omp& ,gr,gz,gp,ga_r,ga_z,ga_p,cnr,cnz,cnp,sbr,sbz,sbphi,dir,diz,diphi)
      do k = lphistart, lphiend

! magnetization current and curvature drift of ions and alpha particles, net current
        call grad2d(pperp_i,k,gr,gz,gp,is0,ie0,js0,je0)
        call grad2d(pperp_a,k,ga_r,ga_z,ga_p,is0,ie0,js0,je0)
! induction, rot(e_ideal) for the energy balance
        call rot2d(er7(1,1,1,1),er7(1,1,1,2),er7(1,1,1,3),k,sbr,sbz,sbphi,is0,ie0,js0,je0)
        call rot2d(eid(1,1,1,1),eid(1,1,1,2),eid(1,1,1,3),k,dir,diz,diphi,is0,ie0,js0,je0)
        do j = js0, je0
        do i = is0, ie0
          b21 = 1.0d0/babs(i,j,k)**2
          ppara_i1 =(ppara_i(i,j,k) - pperp_i(i,j,k) )/babs(i,j,k)
          cir = ppara_i1*gb(i,j,k,4) - (gp(i,j)*bz(i,j,k) - gz(i,j)*bphi(i,j,k) )*b21
          ciz = ppara_i1*gb(i,j,k,5) - (gr(i,j)*bphi(i,j,k) - gp(i,j)*br(i,j,k) )*b21
          ciphi = ppara_i1*gb(i,j,k,6) - (gz(i,j)*br(i,j,k) - gr(i,j)*bz(i,j,k) )*b21
          ppara_a1 =(ppara_a(i,j,k) - pperp_a(i,j,k) )/babs(i,j,k)
          car = ppara_a1*gb(i,j,k,4) - (ga_p(i,j)*bz(i,j,k) - ga_z(i,j)*bphi(i,j,k) )*b21
          caz = ppara_a1*gb(i,j,k,5) - (ga_r(i,j)*bphi(i,j,k) - ga_p(i,j)*br(i,j,k) )*b21
          caphi = ppara_a1*gb(i,j,k,6) - (ga_z(i,j)*br(i,j,k) - ga_r(i,j)*bz(i,j,k) )*b21
          cnr(i,j) = cr(i,j,k) - cir - car
          cnz(i,j) = cz(i,j,k) - ciz - caz
          cnp(i,j) = cphi(i,j,k) - ciphi - caphi
! energy transfer: 1 alpha, 2 ion, 3 u.grad(p), 4 field (induction), 5 field (ideal)
          t(1) = t(1) + grr(i,j,k)*(car*eid(i,j,k,1) + caz*eid(i,j,k,2) + caphi*eid(i,j,k,3))
          t(2) = t(2) + grr(i,j,k)*(cir*eid(i,j,k,1) + ciz*eid(i,j,k,2) + ciphi*eid(i,j,k,3))
          t(3) = t(3) + grr(i,j,k)*(ur(i,j,k)*prs_r(i,j,k) + uz(i,j,k)*prs_z(i,j,k) &
                                   +uphi(i,j,k)*prs_phi(i,j,k))
          t(4) = t(4) - grr(i,j,k)*(br(i,j,k)*sbr(i,j) + bz(i,j,k)*sbz(i,j) + bphi(i,j,k)*sbphi(i,j))
          t(5) = t(5) - grr(i,j,k)*(br(i,j,k)*dir(i,j) + bz(i,j,k)*diz(i,j) + bphi(i,j,k)*diphi(i,j))
          dbr(i,j,k) = sbr(i,j)
          dbz(i,j,k) = sbz(i,j)
          dbphi(i,j,k) = sbphi(i,j)
          cn(i,j,k,1) = cnr(i,j)
          cn(i,j,k,2) = cnz(i,j)
          cn(i,j,k,3) = cnp(i,j)
        end do
        end do
      end do

! de_trans(1:5) for KTI. lbound and size are used because this module is compiled
! also without KTI, where de_trans(0:l_kin_species) is declared.
      ld = lbound(de_trans,1)
      n = min(5,size(de_trans))
      de_trans(ld:ld+n-1) = t(1:n)*dr*dz*dphi*dt

! parallel flow of the particles, drift velocity
!$omp parallel do private(i,ubr,ubz,ubphi,mom_sum) collapse(2)
      do k = 1, lphi
      do j = js2, je2
      do i = is2, ie2
        ubr = br(i,j,k)/babs(i,j,k)
        ubz = bz(i,j,k)/babs(i,j,k)
        ubphi = bphi(i,j,k)/babs(i,j,k)
        mom_sum =  mom_i(i,j,k) + mom_a(i,j,k)
        ur(i,j,k) =(ur(i,j,k) + mom_sum*ubr/rho(i,j,k) )*vac(i,j,k)
        uz(i,j,k) =(uz(i,j,k) + mom_sum*ubz/rho(i,j,k) )*vac(i,j,k)
        uphi(i,j,k) =(uphi(i,j,k) + mom_sum*ubphi/rho(i,j,k) )*vac(i,j,k)
        utotphi(i,j,k) =(utotphi(i,j,k) + mom_sum*ubphi/rho(i,j,k) )*vac(i,j,k)
        vtotphi(i,j,k) = utotphi(i,j,k)*rho(i,j,k)
        vdrftr(i,j,k) = ur(i,j,k)
        vdrftz(i,j,k) = uz(i,j,k)
        vdrftphi(i,j,k)= utotphi(i,j,k)
      end do
      end do
      end do
      if(flag_HM)then
!$omp parallel do private(i) collapse(2)
        do k = 1, lphi
        do j = js2, je2
        do i = is2, ie2
          vdrftr(i,j,k) = ur(i,j,k) + vpi(i,j,k,1)*vac(i,j,k)/rho(i,j,k)
          vdrftz(i,j,k) = uz(i,j,k) + vpi(i,j,k,2)*vac(i,j,k)/rho(i,j,k)
          vdrftphi(i,j,k)= utotphi(i,j,k) + vpi(i,j,k,3)*vac(i,j,k)/rho(i,j,k)
        end do
        end do
        end do
      end if

      de_dissp_local = 0.0d0
!$omp parallel do reduction(+:de_dissp_local) private(i,j,rr1,w,d1,d2,f1,f2,f3,f4,h1,h2,h3,h4 &
!$omp& ,a1,a2,a3,a4,q1,q2,q3,q4,pr,dvx,r1,r2,r3,v1,v2,v3,xl2)
      do k = lphistart, lphiend

! divergence of u, see subroutine divergence
        do j = js0, je0
        do i = max(1,is0-2), min(lr,ie0+2)
          w(i,j) = ur(i,j,k)*grr(i,j,k)
        end do
        end do
        call dsbp_r(w,d1,is0,ie0,js0,je0)
        call dsbp_z(uz(1,1,k),d2,is0,ie0,js0,je0)
        do j = js0, je0
        do i = is0, ie0
          div_u(i,j,k) = d1(i,j)*dr1/grr(i,j,k) + d2(i,j)*dz1 &
                       + (utotphi(i,j,k+1)*cc0 + utotphi(i,j,k+2)*cc1 &
                         -utotphi(i,j,k-1)*cc0 - utotphi(i,j,k-2)*cc1)*dphi1/grr(i,j,k)
          de_dissp_local = de_dissp_local + grr(i,j,k)*nu_spt(i,j,k)*rho(i,j,k) &
                          *(omegar(i,j,k)**2 + omegaz(i,j,k)**2 + omegaphi(i,j,k)**2 &
                           +div_u(i,j,k)**2*4.0d0/3.0d0)
        end do
        end do

! fluxes in r and z, see subroutine divergence4hm
        do j = js0, je0
        do i = max(1,is0-2), min(lr,ie0+2)
          f1(i,j) = vr(i,j,k)*vdrftr(i,j,k)*grr(i,j,k)
          f2(i,j) = vz(i,j,k)*vdrftr(i,j,k)*grr(i,j,k)
          f3(i,j) = vphi(i,j,k)*vdrftr(i,j,k)*grr(i,j,k)
          f4(i,j) = prs(i,j,k)*ur(i,j,k)*grr(i,j,k)
        end do
        end do
        do j = max(1,js0-2), min(lz,je0+2)
        do i = is0, ie0
          h1(i,j) = vr(i,j,k)*vdrftz(i,j,k)
          h2(i,j) = vz(i,j,k)*vdrftz(i,j,k)
          h3(i,j) = vphi(i,j,k)*vdrftz(i,j,k)
          h4(i,j) = prs(i,j,k)*uz(i,j,k)
        end do
        end do
        call dsbp_r(f1,a1,is0,ie0,js0,je0)
        call dsbp_r(f2,a2,is0,ie0,js0,je0)
        call dsbp_r(f3,a3,is0,ie0,js0,je0)
        call dsbp_r(f4,a4,is0,ie0,js0,je0)
        call dsbp_r(prs(1,1,k),pr,is0,ie0,js0,je0)
        call dsbp_z(h1,q1,is0,ie0,js0,je0)
        call dsbp_z(h2,q2,is0,ie0,js0,je0)
        call dsbp_z(h3,q3,is0,ie0,js0,je0)
        call dsbp_z(h4,q4,is0,ie0,js0,je0)
        call dsbp_z(prs(1,1,k),dvx,is0,ie0,js0,je0)

! viscosity
        call rot2d(er7(1,1,1,4),er7(1,1,1,5),er7(1,1,1,6),k,r1,r2,r3,is0,ie0,js0,je0)
        call grad2d(er7(1,1,1,7),k,v1,v2,v3,is0,ie0,js0,je0)

! laplacian of prs, see subroutine laplacian5
        call lapl2d(prs,prs0,chi_spt,k,xl2,dri2,dzi2,dphii2)

        do j = js0, je0
        do i = is0, ie0
          rr1 = dphi1/grr(i,j,k)
          dvr(i,j,k) = (-( a1(i,j)*dr1/grr(i,j,k) + pr(i,j)*dr1 + q1(i,j)*dz1 &
                         +(vr(i,j,k+1)*vdrftphi(i,j,k+1)*cc0 + vr(i,j,k+2)*vdrftphi(i,j,k+2)*cc1 &
                          -vr(i,j,k-1)*vdrftphi(i,j,k-1)*cc0 - vr(i,j,k-2)*vdrftphi(i,j,k-2)*cc1)*rr1 ) &
                       + vphi(i,j,k)*vdrftphi(i,j,k)/grr(i,j,k) &
                       + (cn(i,j,k,3)*bz(i,j,k) - cn(i,j,k,2)*bphi(i,j,k)) &
                       + (v1(i,j)*c43 - r1(i,j)) )*dt - dvr0(i,j,k)
          dvz(i,j,k) = (-( a2(i,j)*dr1/grr(i,j,k) + q2(i,j)*dz1 + dvx(i,j)*dz1 &
                         +(vz(i,j,k+1)*vdrftphi(i,j,k+1)*cc0 + vz(i,j,k+2)*vdrftphi(i,j,k+2)*cc1 &
                          -vz(i,j,k-1)*vdrftphi(i,j,k-1)*cc0 - vz(i,j,k-2)*vdrftphi(i,j,k-2)*cc1)*rr1 ) &
                       + (cn(i,j,k,1)*bphi(i,j,k) - cn(i,j,k,3)*br(i,j,k)) &
                       + (v2(i,j)*c43 - r2(i,j)) )*dt - dvz0(i,j,k)
          dvphi(i,j,k)=(-( a3(i,j)*dr1/grr(i,j,k) + q3(i,j)*dz1 &
                         +((vphi(i,j,k+1)*vdrftphi(i,j,k+1) + prs(i,j,k+1))*cc0 &
                          +(vphi(i,j,k+2)*vdrftphi(i,j,k+2) + prs(i,j,k+2))*cc1 &
                          -(vphi(i,j,k-1)*vdrftphi(i,j,k-1) + prs(i,j,k-1))*cc0 &
                          -(vphi(i,j,k-2)*vdrftphi(i,j,k-2) + prs(i,j,k-2))*cc1)*rr1 ) &
                       - vr(i,j,k)*vdrftphi(i,j,k)/grr(i,j,k) &
                       + (cn(i,j,k,2)*br(i,j,k) - cn(i,j,k,1)*bz(i,j,k)) &
                       + (v3(i,j)*c43 - r3(i,j)) )*dt - dvphi0(i,j,k)
          dprs(i,j,k) = (-( a4(i,j)*dr1/grr(i,j,k) + q4(i,j)*dz1 &
                         +(prs(i,j,k+1)*utotphi(i,j,k+1)*cc0 + prs(i,j,k+2)*utotphi(i,j,k+2)*cc1 &
                          -prs(i,j,k-1)*utotphi(i,j,k-1)*cc0 - prs(i,j,k-2)*utotphi(i,j,k-2)*cc1)*rr1 &
                         +(gamma-1.0d0)*prs(i,j,k)*div_u(i,j,k) ) &
                       + xl2(i,j) )*dt - dprs0(i,j,k)
          dbr(i,j,k) =-dbr(i,j,k)*dt
          dbz(i,j,k) =-dbz(i,j,k)*dt
          dbphi(i,j,k) =-dbphi(i,j,k)*dt
        end do
        end do
      end do

!$omp parallel
      call rk1(istep,c0,c1,vr,vr1,vr2,dvr,.true.)
      call rk1(istep,c0,c1,vz,vz1,vz2,dvz,.true.)
      call rk1(istep,c0,c1,vphi,vphi1,vphi2,dvphi,.true.)
      call rk1(istep,c0,c1,prs,prs1,prs2,dprs,.false.)
      call rk1(istep,c0,c1,br,br1,br2,dbr,.false.)
      call rk1(istep,c0,c1,bz,bz1,bz2,dbz,.false.)
      call rk1(istep,c0,c1,bphi,bphi1,bphi2,dbphi,.false.)
!$omp end parallel

      de_dissp = de_dissp_local*dr*dz*dphi*dt
      de_dissp = de_dissp + de_trans(ld+4) - de_trans(ld+3)
      e_trans  = e_trans + c0*de_trans
      e_dissp  = e_dissp + c0*de_dissp

      call mhd_boundary_x86
      call gradmg_x86

end subroutine mhd_kti_x86
!--------------------------------------------------------------------
subroutine e_field_kti_x86(isw)
! simple ohm's law with kinetic thermal ions, see subroutine e_field_kti (isw=1)
! er7(:,:,:,1:3) : er_res,ez_res,ephi_res
! er7(:,:,:,4:6) : nu*rho*vorticity, er7(:,:,:,7) : nu*rho*div(u)
!--------------------------------------------------------------------
      use field
      use grid, only:dr,dz,dphi,grr
      integer::isw
      integer::i,j,k
      real(8)::vpara,ubr,ubz,ubphi
      real(8)::w(lr,lz),d1(lr,lz),d2(lr,lz),c_r(lr,lz),c_z(lr,lz),c_p(lr,lz)
      real(8)::dr1,dz1,dphi1
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0

      if(.not.l_kti.or.isw.ne.1)then
        if(my_rank.eq.0)write(6,*)'x86cpu: e_field_kti_x86 is for KTI and isw=1'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

      dr1 = 0.50d0/dr
      dz1 = 0.50d0/dz
      dphi1 = 0.50d0/dphi

! current density (see subroutine cc_density) on the owned region + 2
!$omp parallel
!$omp do private(i,j,c_r,c_z,c_p)
      do k = lphistart, lphiend
        call rot2d(br,bz,bphi,k,c_r,c_z,c_p,is2,ie2,js2,je2)
        do j = js2, je2
        do i = is2, ie2
          cr(i,j,k) = c_r(i,j)
          cz(i,j,k) = c_z(i,j)
          cphi(i,j,k) = c_p(i,j)
        end do
        end do
      end do

! rho and parallel momentum are given by the particles (pwk: see density_particle_x86),
! electric field in the owned region + mshd
!$omp do private(i,ubr,ubz,ubphi,vpara) collapse(2)
      do k = 1, lphi
      do j = js4, je4
      do i = is4, ie4
        ubr = br(i,j,k)/babs(i,j,k)
        ubz = bz(i,j,k)/babs(i,j,k)
        ubphi = bphi(i,j,k)/babs(i,j,k)
        rho(i,j,k) = pwk(i,j,k,1)
        vpara = vr(i,j,k)*ubr + vz(i,j,k)*ubz + vphi(i,j,k)*ubphi
        vr(i,j,k) = vr(i,j,k) - vpara*ubr
        vz(i,j,k) = vz(i,j,k) - vpara*ubz
        vphi(i,j,k) = vphi(i,j,k) - vpara*ubphi
        ur(i,j,k) = vr(i,j,k)/rho(i,j,k)
        uz(i,j,k) = vz(i,j,k)/rho(i,j,k)
        uphi(i,j,k) = vphi(i,j,k)/rho(i,j,k)
        utotphi(i,j,k) = uphi(i,j,k) + utor(i,j,k)
        vtotphi(i,j,k) = utotphi(i,j,k)*rho(i,j,k)
        epara(i,j,k) = pwk(i,j,k,5) - epara0(i,j,k)
        er(i,j,k) =-(uphi(i,j,k)*bz(i,j,k) - uz(i,j,k)*bphi(i,j,k)) &
                  + pwk(i,j,k,5)*ubr - er0(i,j,k)
        ez(i,j,k) =-(ur(i,j,k)*bphi(i,j,k) - uphi(i,j,k)*br(i,j,k)) &
                  + pwk(i,j,k,5)*ubz - ez0(i,j,k)
        ephi(i,j,k) =-(uz(i,j,k)*br(i,j,k) - ur(i,j,k)*bz(i,j,k)) &
                    + pwk(i,j,k,5)*ubphi - ephi0(i,j,k)
      end do
      end do
      end do

! vorticity and divergence of u, see subroutines rotation and divergence
!$omp do private(i,j,w,d1,d2,c_r,c_z,c_p)
      do k = lphistart, lphiend
        do j = js2, je2
        do i = is2, ie2
          er7(i,j,k,1) = eta_spt(i,j,k)*cr(i,j,k) - er0_res(i,j,k) &
                       -(uphi(i,j,k)*bz(i,j,k) - uz(i,j,k)*bphi(i,j,k)) &
                       + pwk(i,j,k,9)*br(i,j,k)/babs(i,j,k)
          er7(i,j,k,2) = eta_spt(i,j,k)*cz(i,j,k) - ez0_res(i,j,k) &
                       -(ur(i,j,k)*bphi(i,j,k) - uphi(i,j,k)*br(i,j,k)) &
                       + pwk(i,j,k,9)*bz(i,j,k)/babs(i,j,k)
          er7(i,j,k,3) = eta_spt(i,j,k)*cphi(i,j,k) - ephi0_res(i,j,k) &
                       -(uz(i,j,k)*br(i,j,k) - ur(i,j,k)*bz(i,j,k)) &
                       + pwk(i,j,k,9)*bphi(i,j,k)/babs(i,j,k)
        end do
        end do
        call rot2d(ur,uz,utotphi,k,c_r,c_z,c_p,is2,ie2,js2,je2)
        do j = js2, je2
        do i = max(1,is2-2), min(lr,ie2+2)
          w(i,j) = ur(i,j,k)*grr(i,j,k)
        end do
        end do
        call dsbp_r(w,d1,is2,ie2,js2,je2)
        call dsbp_z(uz(1,1,k),d2,is2,ie2,js2,je2)
        do j = js2, je2
        do i = is2, ie2
          omegar(i,j,k) = c_r(i,j)
          omegaz(i,j,k) = c_z(i,j)
          omegaphi(i,j,k) = c_p(i,j)
          div_u(i,j,k) = d1(i,j)*dr1/grr(i,j,k) + d2(i,j)*dz1 &
                       + (utotphi(i,j,k+1)*cc0 + utotphi(i,j,k+2)*cc1 &
                         -utotphi(i,j,k-1)*cc0 - utotphi(i,j,k-2)*cc1)*dphi1/grr(i,j,k)
          er7(i,j,k,4) = nu_spt(i,j,k)*rho(i,j,k)*omegar(i,j,k)
          er7(i,j,k,5) = nu_spt(i,j,k)*rho(i,j,k)*omegaz(i,j,k)
          er7(i,j,k,6) = nu_spt(i,j,k)*rho(i,j,k)*omegaphi(i,j,k)
          er7(i,j,k,7) = nu_spt(i,j,k)*rho(i,j,k)*div_u(i,j,k)
        end do
        end do
      end do
!$omp end parallel
! shadows in phi of er7 and gb (gradmg_x86), fd for push_particle_x86
      call exch2(7,er7,6,gb)
      call fd_x86

end subroutine e_field_kti_x86
end module x86cpu
