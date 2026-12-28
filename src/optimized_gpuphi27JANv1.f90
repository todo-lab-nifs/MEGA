!---------------------------------------------------------------------------------
! module gpuphi is created for MI300A with the domain decomposition only in phi, 2026-12-23
! contains optimized subroutines: push_particle, density_particle, order_particle, com_particle,
! mhd, e_field, mhd_kti, e_field_kti and gradmg
!---------------------------------------------------------------------------------

!----------------------------------------------------------------------------
module gpuphi
! created by Jialei Wang
  
! for MI300A with the domain decomposition only in phi (mpi_proc_r=1, mpi_proc_z=1)
! used with preprocessor AMDGPU, not available for injection (type_a=-5)
  use mpiset
  use gyro, only:d7i2
  implicit none
  private
  public::nact_a,nact_i,nstart_a,nstart_i,init_gpu,order_particle_gpu,com_particle_gpu,push_particle_gpu &
         ,density_particle_gpu,mhd_gpu,e_field_gpu,gradmg_gpu,mhd_kti_gpu,e_field_kti_gpu

! active markers: 1..nact_a (alpha), 1..nact_i (ion)
  integer::nact_a=marker_a,nact_i=marker_i
  logical::l_kti=.false.,l_hm=.false.

! coefficients of 4th-order difference at (i-2,i-1,i,i+1,i+2)
! cdr,cdz: divergence and rotation, crr: for r*f(r), cgr,cgz: gradient
  real(8)::cdr(5,lr),crr(5,lr),cgr(5,lr),cdz(5,lz),cgz(5,lz),cdphi(5)
! coefficients of laplacian at (i-1,i+1)
  real(8)::clr(2,lr),clz(2,lz),clphi

! fe: er,ez,ephi,epara,br-br0,bz-bz0,bphi-bphi0
! fd: gradbr,gradbz,gradbphi,curvbr,curvbz,curvbphi,babs
! fsa (alpha), fsi (ion): br0,bz0,bphi0,vcrit,temp0,psi_r,psi_z,dns0,dns0_r,dns0_z
!                        ,temp0_r,temp0_z,gradb0_r,gradb0_z,psi
  real(8)::fe(8,lr,lz,lphi),fd(8,lr,lz,lphi),fsa(16,lr,lz),fsi(16,lr,lz)
! gs1, gs2: r,z,phi,p,weight,p_phi for Runge-Kutta
  real(8)::gs1_a(6,marker_a),gs2_a(6,marker_a),gs1_i(6,marker_i),gs2_i(6,marker_i)
! unit vector of magnetic field
  real(8)::hmr(lr,lz,lphi),hmz(lr,lz,lphi),hmphi(lr,lz,lphi)
! for mhd_gpu and mhd_kti_gpu
  real(8)::rho_vr(lr,lz,lphi),rho_vz(lr,lz,lphi),rho_vphi(lr,lz,lphi)
  real(8)::vparar(lr,lz,lphi),vparaz(lr,lz,lphi),vparaphi(lr,lz,lphi)
  real(8)::eid_r(lr,lz,lphi),eid_z(lr,lz,lphi),eid_phi(lr,lz,lphi)
  real(8)::utr(lr,lz,lphi),utz(lr,lz,lphi),utphi(lr,lz,lphi)
! work: deposition at the 8 corners of each cell
  real(8)::work(0:lr,0:lz,0:lphi,8,4)
! nstart: number of the markers before the cell in order_particle_gpu
! imrk: list of the markers which moved to another cell, the last one in each cell
  integer::imrk_a(lrzphi),imrk_i(lrzphi),inext_a(marker_a),inext_i(marker_i)
  integer::nstart_a(lrzphi+1)=0,nstart_i(lrzphi+1)=0,nstart_0(lrzphi+1)=0
! l_list: the list is given in push_gpu
  logical::l_list=.false.
! gd: markers in the list (w/o FLR), satellites (w/ FLR), in gdb
  type(d7i2), pointer, contiguous::gd(:)
  real(8), target::gdb(marker_each*16+16)
! ppara,pperp,dns,mom of alpha (1:4) and ion (5:8), wd: before smoothing
  integer, parameter::nden=8
  real(8)::wd(lr,lz,lphi,nden)
! parallel electric field by electron pressure (KTI)
  real(8)::epr(lr,lz,lphi),epr_res(lr,lz,lphi)
! buffers for the communication in phi (shared memory in the node)
! wbuf_up,wbuf_down: buffers of the upper and lower neighbors
! ka: mhd, kb: e_field, kc: density_particle, kd: e_field_kti, ke: flag_HM=.true.
  integer, parameter::n2=lrz*2,n3=lrz*3
  integer, parameter::ka_up=1,            ka_down=ka_up+n2*8
  integer, parameter::kb_up=ka_down+n2*8, kb_down=kb_up+n2*12
  integer, parameter::kc_up=kb_down+n2*12,kc_down=kc_up+n3*nden
  integer, parameter::kd_up=kc_down+n3*nden,kd_down=kd_up+n2*6
  integer, parameter::ke_up=kd_down+n2*6, ke_down=ke_up+n2*6
  integer, parameter::nbuf=ke_down+n2*6-1
  real(8), pointer, contiguous::wbuf(:),wbuf_up(:),wbuf_down(:)
  integer::iwin,node_up,node_down
  logical::l_up,l_down
! buffers for the markers, first column: number of markers
  real(8)::psend_up(ngc2,0:2*ncomm),psend_down(ngc2,0:2*ncomm)
  real(8)::precv_up(ngc2,0:2*ncomm),precv_down(ngc2,0:2*ncomm)
  integer::islot_up(ncomm,2),islot_down(ncomm,2)

contains
!--------------------------------------------------------------------
subroutine init_gpu(flag_FLR,flag_HM,flag_KTI)
! type_a (type_i) = 0, 1, 2, 3, ngyro=4 for FLR, axisymmetric equilibrium
!--------------------------------------------------------------------
      use, intrinsic::iso_c_binding, only:c_loc,c_f_pointer
      use field
      use particle, only:type_a,type_i,node_a,node_i
      use gyro, only:ngyro
      use grid
      logical::flag_FLR,flag_HM,flag_KTI
      integer::i,j,k
      real(8)::dev
      logical::flag_ok

      l_kti = flag_KTI
      l_hm = flag_HM

      flag_ok = type_a.ge.0.and.type_a.le.3
      if(l_kti)flag_ok = flag_ok.and.type_i.ge.0.and.type_i.le.3
      if(flag_FLR)flag_ok = flag_ok.and.ngyro.eq.4
      flag_ok = flag_ok.and.mpi_proc_pol.eq.1.and.mpi_proc_ptcl.eq.1
      if(.not.flag_ok)then
        if(my_rank.eq.0)write(6,*)'gpuphi: this setting is not supported, type_a=',type_a
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

! check of axisymmetric equilibrium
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
        if(my_rank.eq.0)write(6,*)'gpuphi: equilibrium is not axisymmetric',dev
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

! coefficients of the difference
      call coef_gpu(lr,0.50d0/dr,cdr,cgr)
      call coef_gpu(lz,0.50d0/dz,cdz,cgz)
      do i = 1, lr
        do k = 1, 5
          j = max(1,min(lr,i+k-3))
          crr(k,i) = cdr(k,i)*grr(j,1,1)/grr(i,1,1)
        end do
      end do

      cdphi(:) = cdz(:,lz/2)*dz/dphi
      do i = 1, lr
        clr(1,i) = 0.50d0/dr**2*(grr(i,1,1) - 0.50d0*dr)/grr(i,1,1)
        clr(2,i) = 0.50d0/dr**2*(grr(i,1,1) + 0.50d0*dr)/grr(i,1,1)
      end do
      clr(1,1) = 0.0d0
      clr(2,lr) = 0.0d0
      clz = 0.50d0/dz**2
      clz(1,1) = 0.0d0
      clz(2,lz) = 0.0d0
      clphi = 0.50d0/dphi**2

      fe = 0.0d0; fd = 0.0d0; fsa = 0.0d0; fsi = 0.0d0; work = 0.0d0; imrk_a = 0; imrk_i = 0
      do j = 1, lz
      do i = 1, lr
        fsa(1,i,j) = br0(i,j,3); fsa(2,i,j) = bz0(i,j,3); fsa(3,i,j) = bphi0(i,j,3)
        fsa(4,i,j) = vcrit(i,j,3); fsa(5,i,j) = temp_a0(i,j,3)
        fsa(6,i,j) = psi_r(i,j,3); fsa(7,i,j) = psi_z(i,j,3)
        fsa(8,i,j) = dns_a0(i,j,3); fsa(9,i,j) = dns_a0_r(i,j,3); fsa(10,i,j)= dns_a0_z(i,j,3)
        fsa(11,i,j)= temp_a0_r(i,j,3); fsa(12,i,j)= temp_a0_z(i,j,3)
        fsa(13,i,j)= fld(31,i,j,3); fsa(14,i,j)= fld(32,i,j,3); fsa(15,i,j)= psi(i,j,3)
        fsi(:,i,j) = fsa(:,i,j)
        if(l_kti)then
          fsi(5,i,j) = temp_i0(i,j,3)
          fsi(8,i,j) = dns_i0(i,j,3); fsi(9,i,j) = dns_i0_r(i,j,3); fsi(10,i,j)= dns_i0_z(i,j,3)
          fsi(11,i,j)= temp_i0_r(i,j,3); fsi(12,i,j)= temp_i0_z(i,j,3)
        end if
      end do
      end do

      call init_buffer

! gd starts at a multiple of 128 bytes (cache line of MI300A)
      i = mod(loc(gdb),128_8)/8
      call c_f_pointer(c_loc(gdb(1+mod(16-i,16))),gd,(/marker_each*2/))

! the last slot of the markers in this domain
      nact_a = 0
      do i = 1, marker_a
        if(node_a(i).eq.my_rank)nact_a = i
      end do
      if(l_kti)then
        nact_i = 0
        do i = 1, marker_i
          if(node_i(i).eq.my_rank)nact_i = i
        end do
      end if

end subroutine init_gpu
!--------------------------------------------------------------------
subroutine coef_gpu(l,d1,cd,cg)
! cd: divergence and rotation, cg: gradient
!--------------------------------------------------------------------
      integer::l,i
      real(8)::d1,cd(5,l),cg(5,l)
      real(8), parameter::cc0=4.0d0/3.0d0,cc1=-1.0d0/6.0d0,cc2=7.0d0/6.0d0

      do i = 1, l
        cd(1,i) =-cc1
        cd(2,i) =-cc0
        cd(3,i) = 0.0d0
        cd(4,i) = cc0
        cd(5,i) = cc1
        cg(:,i) = cd(:,i)
      end do

      cd(:,1)   = (/ 0.0d0, 0.0d0,-cc2, cc0, cc1/)
      cd(:,2)   = (/ 0.0d0,-1.0d0, cc1, cc0, cc1/)
      cd(:,l-1) = (/-cc1,-cc0,-cc1, 1.0d0, 0.0d0/)
      cd(:,l)   = (/-cc1,-cc0, cc2, 0.0d0, 0.0d0/)

      cg(:,1)   = (/ 0.0d0, 0.0d0,-2.0d0, 2.0d0, 0.0d0/)
      cg(:,2)   = (/ 0.0d0,-1.0d0, 0.0d0, 1.0d0, 0.0d0/)
      cg(:,l-1) = (/ 0.0d0,-1.0d0, 0.0d0, 1.0d0, 0.0d0/)
      cg(:,l)   = (/ 0.0d0,-2.0d0, 2.0d0, 0.0d0, 0.0d0/)

      cd = cd*d1
      cg = cg*d1

end subroutine coef_gpu
!--------------------------------------------------------------------
subroutine init_buffer
! l_up,l_down: the neighbor is in the same node
!--------------------------------------------------------------------
      use, intrinsic::iso_c_binding, only:c_ptr,c_f_pointer
      integer::node_world,phi_group,node_group,idisp,n(2),irank(2)
      integer(kind=mpi_address_kind)::nsize
      type(c_ptr)::ptr

      node_up = mod(my_rank_phi + 1, mpi_proc_phi)
      node_down = mod(my_rank_phi - 1 + mpi_proc_phi, mpi_proc_phi)

      call mpi_comm_split_type(phi_world,mpi_comm_type_shared,my_rank_phi,mpi_info_null,node_world,mpi_err)
      nsize = 8*nbuf
      call mpi_win_allocate_shared(nsize,8,mpi_info_null,node_world,ptr,iwin,mpi_err)
      call mpi_win_lock_all(mpi_mode_nocheck,iwin,mpi_err)
      call c_f_pointer(ptr,wbuf,(/nbuf/))
      wbuf = 0.0d0

      n(1) = node_up
      n(2) = node_down
      call mpi_comm_group(phi_world,phi_group,mpi_err)
      call mpi_comm_group(node_world,node_group,mpi_err)
      call mpi_group_translate_ranks(phi_group,2,n,node_group,irank,mpi_err)
      l_up = irank(1).ne.mpi_undefined
      l_down = irank(2).ne.mpi_undefined

      if(l_up)then
        call mpi_win_shared_query(iwin,irank(1),nsize,idisp,ptr,mpi_err)
        call c_f_pointer(ptr,wbuf_up,(/nbuf/))
      else
        allocate(wbuf_up(nbuf))
        wbuf_up = 0.0d0
      end if
      if(l_down)then
        call mpi_win_shared_query(iwin,irank(2),nsize,idisp,ptr,mpi_err)
        call c_f_pointer(ptr,wbuf_down,(/nbuf/))
      else
        allocate(wbuf_down(nbuf))
        wbuf_down = 0.0d0
      end if

end subroutine init_buffer
!--------------------------------------------------------------------
subroutine exch_gpu(k_up,k_down,n)
! communication in phi, wbuf(k_up): to the upper neighbor, wbuf(k_down): to the lower
! wbuf is read directly in the same node (message of zero length for synchronization)
! do not use the same part of wbuf in the next communication
!--------------------------------------------------------------------
      integer::k_up,k_down,n,n_up,n_down

      n_up = n
      n_down = n
      if(l_up)n_up = 0
      if(l_down)n_down = 0

      call mpi_win_sync(iwin,mpi_err)
      call mpi_irecv(wbuf(k_down),n_down,mpi_real8,node_down,1,phi_world,my_request(1),mpi_err)
      call mpi_irecv(wbuf(k_up),n_up,mpi_real8,node_up,2,phi_world,my_request(2),mpi_err)
      call mpi_isend(wbuf_up(k_down),n_up,mpi_real8,node_up,1,phi_world,my_request(3),mpi_err)
      call mpi_isend(wbuf_down(k_up),n_down,mpi_real8,node_down,2,phi_world,my_request(4),mpi_err)
      call mpi_waitall(4,my_request,mpi_statuses_ignore,mpi_err)
      call mpi_win_sync(iwin,mpi_err)

end subroutine exch_gpu
!--------------------------------------------------------------------
subroutine gradmg_gpu
! magnetic field strength and unit vector, gradient and curvature: see deriv_gpu
!--------------------------------------------------------------------
      use field, only:br,bz,bphi,babs
      integer::i
      real(8)::b1

!$omp target teams distribute parallel do private(i,b1)
      do i = 1, lrzphi
        b1 = max(eps_b,sqrt(br(i,1,1)**2 + bz(i,1,1)**2 + bphi(i,1,1)**2))
        babs(i,1,1) = b1
        hmr(i,1,1) = br(i,1,1)/b1
        hmz(i,1,1) = bz(i,1,1)/b1
        hmphi(i,1,1) = bphi(i,1,1)/b1
      end do

end subroutine gradmg_gpu
!--------------------------------------------------------------------
subroutine mhd_boundary_gpu(nf,r_up,r_down)
! shadows in phi, magnetic field strength and unit vector
!--------------------------------------------------------------------
      use field, only:br,bz,bphi,babs,vr,vz,vphi,prs,rho
      integer::nf,i,k
      real(8)::r_up(lr,lz,2,nf),r_down(lr,lz,2,nf)
      real(8)::b1

!$omp target teams distribute parallel do collapse(2) private(k,i,b1)
      do k = 1, lphi
      do i = 1, lrz
        if(k.le.2)then
          vr(i,1,k) = r_down(i,1,k,1)
          vz(i,1,k) = r_down(i,1,k,2)
          vphi(i,1,k) = r_down(i,1,k,3)
          prs(i,1,k) = r_down(i,1,k,4)
          br(i,1,k) = r_down(i,1,k,5)
          bz(i,1,k) = r_down(i,1,k,6)
          bphi(i,1,k) = r_down(i,1,k,7)
          if(nf.eq.8)rho(i,1,k) = r_down(i,1,k,8)
        else if(k.ge.lphi-1)then
          vr(i,1,k) = r_up(i,1,k-lphi+2,1)
          vz(i,1,k) = r_up(i,1,k-lphi+2,2)
          vphi(i,1,k) = r_up(i,1,k-lphi+2,3)
          prs(i,1,k) = r_up(i,1,k-lphi+2,4)
          br(i,1,k) = r_up(i,1,k-lphi+2,5)
          bz(i,1,k) = r_up(i,1,k-lphi+2,6)
          bphi(i,1,k) = r_up(i,1,k-lphi+2,7)
          if(nf.eq.8)rho(i,1,k) = r_up(i,1,k-lphi+2,8)
        end if
        b1 = max(eps_b,sqrt(br(i,1,k)**2 + bz(i,1,k)**2 + bphi(i,1,k)**2))
        babs(i,1,k) = b1
        hmr(i,1,k) = br(i,1,k)/b1
        hmz(i,1,k) = bz(i,1,k)/b1
        hmphi(i,1,k) = bphi(i,1,k)/b1
      end do
      end do

end subroutine mhd_boundary_gpu
!--------------------------------------------------------------------
subroutine mhd_gpu(istep,flag_HM)
! subroutine mhd for istep=1-4
!--------------------------------------------------------------------
      use field
      use grid, only:dt,dr,dz,dphi
      use check
      logical::flag_HM
      integer::istep
      real(8)::c0,c1,de

      if(l_kti.or.istep.lt.1)then
        if(my_rank.eq.0)write(6,*)'gpuphi: mhd_gpu is for istep=1-4 w/o KTI'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

! time integration
      if(istep.eq.1)then
        c0 = 1.0d0/6.0d0
        c1 = 0.50d0
      else if(istep.eq.2)then
        c0 = 1.0d0/3.0d0
        c1 = 0.50d0
      else if(istep.eq.3)then
        c0 = 1.0d0/3.0d0
        c1 = 1.0d0
      else if(istep.eq.4)then
        c0 = 1.0d0/6.0d0
      end if

      if(flag_HM)then
! rho_vr, rho_vz, rho_vphi gives density evolution
        call hm_gpu(wbuf_up(ke_down:),wbuf_down(ke_up:),wbuf(ke_up:),wbuf(ke_down:))
        call mhd_eq_gpu(vdrftr,vdrftz,vdrftphi,vdrftphi,utotphi,rho_vr,rho_vz,rho_vphi,de)
        call hm_para_gpu
      else
! vr, vz, vphi are momentum
        call mhd_eq_gpu(ur,uz,uphi,utotphi,uphi,vr,vz,vtotphi,de)
      end if

      de_trans = 0.0d0
      de_trans(2) = de*dr*dz*dphi*dt
      de_dissp = 0.0d0
      e_trans  = e_trans + c0*de_trans

      call rk_gpu(istep,c0,c1,8,wbuf_up(ka_down:),wbuf_down(ka_up:))
      call exch_gpu(ka_up,ka_down,n2*8)
      call mhd_boundary_gpu(8,wbuf(ka_up:),wbuf(ka_down:))

end subroutine mhd_gpu
!--------------------------------------------------------------------
subroutine mhd_eq_gpu(ud_r,ud_z,ud_phi,uc_phi,up_phi,rv_r,rv_z,rv_phi,de)
! ud_r,ud_z,ud_phi: velocity for momentum, uc_phi: for curvature, up_phi: for pressure
! rv_r,rv_z,rv_phi: mass flux, de: energy transfer from field to alpha particles
!--------------------------------------------------------------------
      use field
      use grid, only:dt,grr
      real(8),dimension(lr,lz,lphi)::ud_r,ud_z,ud_phi,uc_phi,up_phi,rv_r,rv_z,rv_phi
      real(8)::de
      integer::ip,i,j,k,l,i1,j1,k1
      real(8)::g1,c1,b21,p_r,p_z,p_p,pa1,j_r,j_z,j_p,cn_r,cn_z,cn_p,u1,w1,s1,x1,y1,z1
      real(8)::dvr1,dvz1,dvphi1,drho1,dprs1,dbr1,dbz1,dbphi1
      real(8), parameter::c43=4.0d0/3.0d0

      de = 0.0d0

!$omp target teams distribute parallel do collapse(3) thread_limit(1024) reduction(+:de) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,g1,c1,b21,p_r,p_z,p_p,pa1,j_r,j_z,j_p,cn_r,cn_z,cn_p) &
!$omp& private(u1,w1,s1,x1,y1,z1,dvr1,dvz1,dvphi1,drho1,dprs1,dbr1,dbz1,dbphi1)
      do k = lphistart, lphiend
      do j = 1, lz
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        p_r = 0.0d0
        p_z = 0.0d0
        p_p = 0.0d0
        dvr1 = 0.0d0
        dvz1 = 0.0d0
        dvphi1=0.0d0
        drho1 = 0.0d0
        dprs1 = 0.0d0
        dbr1 = 0.0d0
        dbz1 = 0.0d0
        dbphi1=0.0d0

! u1,w1,s1: flux in r,z,phi, x1,y1,z1: nu*rho
        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          c1 = cdphi(l)*g1

          p_r = p_r + cgr(l,i)*pperp_a(i1,1,1)
          p_z = p_z + cgz(l,j)*pperp_a(j1,1,1)
          p_p = p_p + c1*pperp_a(k1,1,1)

          u1 = crr(l,i)*ud_r(i1,1,1)
          w1 = cdz(l,j)*ud_z(j1,1,1)
          s1 = c1*ud_phi(k1,1,1)
          x1 = nu_spt(i1,1,1)*rho(i1,1,1)
          y1 = nu_spt(j1,1,1)*rho(j1,1,1)
          z1 = nu_spt(k1,1,1)*rho(k1,1,1)*c1

          dvr1 = dvr1 - u1*vr(i1,1,1) - w1*vr(j1,1,1) - s1*vr(k1,1,1) - cdr(l,i)*prs(i1,1,1) &
               + cgr(l,i)*x1*div_u(i1,1,1)*c43 - z1*omegaz(k1,1,1) + cdz(l,j)*y1*omegaphi(j1,1,1)
          dvz1 = dvz1 - u1*vz(i1,1,1) - w1*vz(j1,1,1) - s1*vz(k1,1,1) - cdz(l,j)*prs(j1,1,1) &
               + cgz(l,j)*y1*div_u(j1,1,1)*c43 + z1*omegar(k1,1,1) - crr(l,i)*x1*omegaphi(i1,1,1)
          dvphi1=dvphi1-u1*vphi(i1,1,1)-w1*vphi(j1,1,1)-s1*vphi(k1,1,1) - c1*prs(k1,1,1) &
               + z1*div_u(k1,1,1)*c43 - cdz(l,j)*y1*omegar(j1,1,1) + cdr(l,i)*x1*omegaz(i1,1,1)

          drho1 = drho1 - crr(l,i)*rv_r(i1,1,1) - cdz(l,j)*rv_z(j1,1,1) - c1*rv_phi(k1,1,1)
          dprs1 = dprs1 - crr(l,i)*prs(i1,1,1)*ur(i1,1,1) - cdz(l,j)*prs(j1,1,1)*uz(j1,1,1) &
                        - c1*prs(k1,1,1)*up_phi(k1,1,1)

! induction equation, see subroutine rotation
          dbr1 = dbr1 - c1*ez_res(k1,1,1) + cdz(l,j)*ephi_res(j1,1,1)
          dbz1 = dbz1 + c1*er_res(k1,1,1) - crr(l,i)*ephi_res(i1,1,1)
          dbphi1=dbphi1-cdz(l,j)*er_res(j1,1,1) + cdr(l,i)*ez_res(i1,1,1)
        end do

! current of alpha particles
        b21 = 1.0d0/babs(ip,1,1)**2
        pa1 =(ppara_a(ip,1,1) - pperp_a(ip,1,1) )/babs(ip,1,1)
        j_r = pa1*fd(4,ip,1,1) - (p_p*bz(ip,1,1) - p_z*bphi(ip,1,1) )*b21
        j_z = pa1*fd(5,ip,1,1) - (p_r*bphi(ip,1,1) - p_p*br(ip,1,1) )*b21
        j_p = pa1*fd(6,ip,1,1) - (p_z*br(ip,1,1) - p_r*bz(ip,1,1) )*b21
        cn_r = cr(ip,1,1) - j_r
        cn_z = cz(ip,1,1) - j_z
        cn_p = cphi(ip,1,1) - j_p

! energy transfer from field to alpha particles
        de = de - grr(ip,1,1)*(j_r*(uphi(ip,1,1)*bz(ip,1,1) - uz(ip,1,1)*bphi(ip,1,1)) &
                             +j_z*(ur(ip,1,1)*bphi(ip,1,1) - uphi(ip,1,1)*br(ip,1,1)) &
                             +j_p*(uz(ip,1,1)*br(ip,1,1) - ur(ip,1,1)*bz(ip,1,1)) )

        dvr1 = dvr1 + vphi(ip,1,1)*uc_phi(ip,1,1)*g1 + (cn_p*bz(ip,1,1) - cn_z*bphi(ip,1,1))
        dvz1 = dvz1 + (cn_r*bphi(ip,1,1) - cn_p*br(ip,1,1))
        dvphi1=dvphi1 - vr(ip,1,1)*uc_phi(ip,1,1)*g1 + (cn_z*br(ip,1,1) - cn_r*bz(ip,1,1))
        dprs1 = dprs1 - (gamma-1.0d0)*prs(ip,1,1)*div_u(ip,1,1) &
              + (gamma-1.0d0)*nu_spt(ip,1,1)*rho(ip,1,1) &
               *(omegar(ip,1,1)**2 + omegaz(ip,1,1)**2 + omegaphi(ip,1,1)**2 &
                +div_u(ip,1,1)**2*c43 ) &
              + (gamma-1.0d0)*eta_spt(ip,1,1) &
               *(cr(ip,1,1)*(cr(ip,1,1) - cr0(ip,1,1) ) &
                +cz(ip,1,1)*(cz(ip,1,1) - cz0(ip,1,1) ) &
                +cphi(ip,1,1)*(cphi(ip,1,1) - cphi0(ip,1,1) ) )

! laplacian of rho and prs
        x1 = rho(ip,1,1) - rho0(ip,1,1)
        y1 = prs(ip,1,1) - prs0(ip,1,1)
        do l = 1, 2
          i1 = ip + 2*l - 3
          j1 = ip + (2*l-3)*lr
          k1 = ip + (2*l-3)*lrz
          drho1 = drho1 &
                + clr(l,i)*(nun_spt(i1,1,1)+nun_spt(ip,1,1))*(rho(i1,1,1)-rho0(i1,1,1)-x1) &
                + clz(l,j)*(nun_spt(j1,1,1)+nun_spt(ip,1,1))*(rho(j1,1,1)-rho0(j1,1,1)-x1) &
                + clphi*(nun_spt(k1,1,1)+nun_spt(ip,1,1))*(rho(k1,1,1)-rho0(k1,1,1)-x1)*g1**2
          dprs1 = dprs1 &
                + clr(l,i)*(chi_spt(i1,1,1)+chi_spt(ip,1,1))*(prs(i1,1,1)-prs0(i1,1,1)-y1) &
                + clz(l,j)*(chi_spt(j1,1,1)+chi_spt(ip,1,1))*(prs(j1,1,1)-prs0(j1,1,1)-y1) &
                + clphi*(chi_spt(k1,1,1)+chi_spt(ip,1,1))*(prs(k1,1,1)-prs0(k1,1,1)-y1)*g1**2
        end do

        dvr1 = dvr1*dt - dvr0(ip,1,1)
        dvz1 = dvz1*dt - dvz0(ip,1,1)
        dvphi1 = dvphi1*dt - dvphi0(ip,1,1)
        drho1 = drho1*dt - drho0(ip,1,1)
        dprs1 = dprs1*dt - dprs0(ip,1,1)
        dvr(ip,1,1) = dvr1
        dvz(ip,1,1) = dvz1
        dvphi(ip,1,1) = dvphi1
        drho(ip,1,1) = drho1
        dprs(ip,1,1) = dprs1
        dbr(ip,1,1) = dbr1*dt
        dbz(ip,1,1) = dbz1*dt
        dbphi(ip,1,1) = dbphi1*dt
      end do
      end do
      end do

end subroutine mhd_eq_gpu
!--------------------------------------------------------------------
subroutine rk_gpu(istep,c0,c1,nf,s_up,s_down)
! Runge-Kutta and walls in r and z, nf=8: w/o KTI, nf=7: KTI
!--------------------------------------------------------------------
      use field
      integer::istep,nf,i,j,k
      real(8)::c0,c1
      real(8)::s_up(lr,lz,2,nf),s_down(lr,lz,2,nf)

!$omp target teams distribute parallel do collapse(3) private(k,j,i)
      do j = 1, lz
      do k = lphistart, lphiend
      do i = 1, lr
        if(istep.eq.1)then
          br2(i,j,k) = br(i,j,k)
          bz2(i,j,k) = bz(i,j,k)
          bphi2(i,j,k) = bphi(i,j,k)
          vr2(i,j,k) = vr(i,j,k)
          vz2(i,j,k) = vz(i,j,k)
          vphi2(i,j,k) = vphi(i,j,k)
          prs2(i,j,k) = prs(i,j,k)

          vr1(i,j,k) = vr(i,j,k) + c0*dvr(i,j,k)
          vr(i,j,k) =(vr(i,j,k) + c1*dvr(i,j,k))*vac(i,j,k)
          vz1(i,j,k) = vz(i,j,k) + c0*dvz(i,j,k)
          vz(i,j,k) =(vz(i,j,k) + c1*dvz(i,j,k))*vac(i,j,k)
          vphi1(i,j,k) = vphi(i,j,k) + c0*dvphi(i,j,k)
          vphi(i,j,k) =(vphi(i,j,k) + c1*dvphi(i,j,k))*vac(i,j,k)
          prs1(i,j,k) = prs(i,j,k) + c0*dprs(i,j,k)
          prs(i,j,k) = prs(i,j,k) + c1*dprs(i,j,k)
          br1(i,j,k) = br(i,j,k) + c0*dbr(i,j,k)
          br(i,j,k) = br(i,j,k) + c1*dbr(i,j,k)
          bz1(i,j,k) = bz(i,j,k) + c0*dbz(i,j,k)
          bz(i,j,k) = bz(i,j,k) + c1*dbz(i,j,k)
          bphi1(i,j,k) = bphi(i,j,k) + c0*dbphi(i,j,k)
          bphi(i,j,k) = bphi(i,j,k) + c1*dbphi(i,j,k)
          if(nf.eq.8)then
            rho2(i,j,k) = rho(i,j,k)
            rho1(i,j,k) = rho(i,j,k) + c0*drho(i,j,k)
            rho(i,j,k) = rho(i,j,k) + c1*drho(i,j,k)
          end if

        else if(istep.eq.2.or.istep.eq.3)then
          vr1(i,j,k) = vr1(i,j,k) + c0*dvr(i,j,k)
          vr(i,j,k) =(vr2(i,j,k) + c1*dvr(i,j,k))*vac(i,j,k)
          vz1(i,j,k) = vz1(i,j,k) + c0*dvz(i,j,k)
          vz(i,j,k) =(vz2(i,j,k) + c1*dvz(i,j,k))*vac(i,j,k)
          vphi1(i,j,k) = vphi1(i,j,k) + c0*dvphi(i,j,k)
          vphi(i,j,k) =(vphi2(i,j,k) + c1*dvphi(i,j,k))*vac(i,j,k)
          prs1(i,j,k) = prs1(i,j,k) + c0*dprs(i,j,k)
          prs(i,j,k) = prs2(i,j,k) + c1*dprs(i,j,k)
          br1(i,j,k) = br1(i,j,k) + c0*dbr(i,j,k)
          br(i,j,k) = br2(i,j,k) + c1*dbr(i,j,k)
          bz1(i,j,k) = bz1(i,j,k) + c0*dbz(i,j,k)
          bz(i,j,k) = bz2(i,j,k) + c1*dbz(i,j,k)
          bphi1(i,j,k) = bphi1(i,j,k) + c0*dbphi(i,j,k)
          bphi(i,j,k) = bphi2(i,j,k) + c1*dbphi(i,j,k)
          if(nf.eq.8)then
            rho1(i,j,k) = rho1(i,j,k) + c0*drho(i,j,k)
            rho(i,j,k) = rho2(i,j,k) + c1*drho(i,j,k)
          end if

        else
          vr(i,j,k) =(vr1(i,j,k) + c0*dvr(i,j,k))*vac(i,j,k)
          vz(i,j,k) =(vz1(i,j,k) + c0*dvz(i,j,k))*vac(i,j,k)
          vphi(i,j,k) =(vphi1(i,j,k) + c0*dvphi(i,j,k))*vac(i,j,k)
          prs(i,j,k) = prs1(i,j,k) + c0*dprs(i,j,k)
          br(i,j,k) = br1(i,j,k) + c0*dbr(i,j,k)
          bz(i,j,k) = bz1(i,j,k) + c0*dbz(i,j,k)
          bphi(i,j,k) = bphi1(i,j,k) + c0*dbphi(i,j,k)
          if(nf.eq.8)rho(i,j,k) = rho1(i,j,k) + c0*drho(i,j,k)
        end if

! walls in r and z
        if(i.eq.1.or.i.eq.lr)br(i,j,k) = br0(i,j,k)
        if(j.eq.1.or.j.eq.lz)bz(i,j,k) = bz0(i,j,k)
        if(i.eq.1.or.i.eq.lr.or.j.eq.1.or.j.eq.lz)then
          vr(i,j,k) = 0.0d0
          vz(i,j,k) = 0.0d0
          vphi(i,j,k) = 0.0d0
        end if

! for the communication in phi
        if(k.le.lphistart+1)then
          s_down(i,j,k-lphistart+1,1) = vr(i,j,k)
          s_down(i,j,k-lphistart+1,2) = vz(i,j,k)
          s_down(i,j,k-lphistart+1,3) = vphi(i,j,k)
          s_down(i,j,k-lphistart+1,4) = prs(i,j,k)
          s_down(i,j,k-lphistart+1,5) = br(i,j,k)
          s_down(i,j,k-lphistart+1,6) = bz(i,j,k)
          s_down(i,j,k-lphistart+1,7) = bphi(i,j,k)
          if(nf.eq.8)s_down(i,j,k-lphistart+1,8) = rho(i,j,k)
        end if
        if(k.ge.lphiend-1)then
          s_up(i,j,k-lphiend+2,1) = vr(i,j,k)
          s_up(i,j,k-lphiend+2,2) = vz(i,j,k)
          s_up(i,j,k-lphiend+2,3) = vphi(i,j,k)
          s_up(i,j,k-lphiend+2,4) = prs(i,j,k)
          s_up(i,j,k-lphiend+2,5) = br(i,j,k)
          s_up(i,j,k-lphiend+2,6) = bz(i,j,k)
          s_up(i,j,k-lphiend+2,7) = bphi(i,j,k)
          if(nf.eq.8)s_up(i,j,k-lphiend+2,8) = rho(i,j,k)
        end if
      end do
      end do
      end do

end subroutine rk_gpu
!--------------------------------------------------------------------
subroutine hm_gpu(s_up,s_down,r_up,r_down)
! flag_HM=.true. w/o KTI: drift velocity and parallel flow
!--------------------------------------------------------------------
      use field
      use grid, only:grr
      real(8),dimension(lr,lz,2,6)::s_up,s_down,r_up,r_down
      integer::ip,i,j,k,l,i1,j1,k1,kk
      real(8)::g1,c1,b21,pa1,rhoinv,vdotb
      real(8)::p_r,p_z,p_p,q_r,q_z,q_p,j_r,j_z,j_p,d_r,d_z,d_p,f1,f2,f3,f4,f5,f6
      real(8), parameter::cmratio_ti=e_ti/m_ti,mcratio_ti=m_ti/e_ti

!$omp target teams distribute parallel do collapse(3) thread_limit(1024) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,kk,g1,c1,b21,pa1,rhoinv) &
!$omp& private(p_r,p_z,p_p,q_r,q_z,q_p,j_r,j_z,j_p,d_r,d_z,d_p,f1,f2,f3,f4,f5,f6)
      do j = 1, lz
      do k = lphistart, lphiend
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        p_r = 0.0d0
        p_z = 0.0d0
        p_p = 0.0d0
        q_r = 0.0d0
        q_z = 0.0d0
        q_p = 0.0d0

        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          c1 = cdphi(l)*g1
          p_r = p_r + cgr(l,i)*pperp_a(i1,1,1)
          p_z = p_z + cgz(l,j)*pperp_a(j1,1,1)
          p_p = p_p + c1*pperp_a(k1,1,1)
          q_r = q_r + cgr(l,i)*prs(i1,1,1)
          q_z = q_z + cgz(l,j)*prs(j1,1,1)
          q_p = q_p + c1*prs(k1,1,1)
        end do

! j_r,j_z,j_p: current of alpha particles, d_r,d_z,d_p: diamagnetic current
        b21 = 1.0d0/babs(ip,1,1)**2
        pa1 =(ppara_a(ip,1,1) - pperp_a(ip,1,1) )/babs(ip,1,1)
        j_r = pa1*fd(4,ip,1,1) - (p_p*bz(ip,1,1) - p_z*bphi(ip,1,1) )*b21
        j_z = pa1*fd(5,ip,1,1) - (p_r*bphi(ip,1,1) - p_p*br(ip,1,1) )*b21
        j_p = pa1*fd(6,ip,1,1) - (p_z*br(ip,1,1) - p_r*bz(ip,1,1) )*b21
        d_r =-(q_p*bz(ip,1,1) - q_z*bphi(ip,1,1) )*b21
        d_z =-(q_r*bphi(ip,1,1) - q_p*br(ip,1,1) )*b21
        d_p =-(q_z*br(ip,1,1) - q_r*bz(ip,1,1) )*b21

        f1 =(0.50d0*d_r*mcratio_ti + rho(ip,1,1)*ur(ip,1,1) )*vac(ip,1,1)
        f2 =(0.50d0*d_z*mcratio_ti + rho(ip,1,1)*uz(ip,1,1) )*vac(ip,1,1)
        f3 =(0.50d0*d_p*mcratio_ti + rho(ip,1,1)*utotphi(ip,1,1) )*vac(ip,1,1)

        rhoinv = 1.0d0/(cmratio_ti*rho(ip,1,1) )
        j_r =(0.50d0*d_r + j_r )*rhoinv
        j_z =(0.50d0*d_z + j_z )*rhoinv
        j_p =(0.50d0*d_p + j_p )*rhoinv
        f4 =(ur(ip,1,1) + j_r )*vac(ip,1,1)
        f5 =(uz(ip,1,1) + j_z )*vac(ip,1,1)
        f6 =(utotphi(ip,1,1) + j_p )*vac(ip,1,1)

        vpir(ip,1,1) = j_r
        vpiz(ip,1,1) = j_z
        vpiphi(ip,1,1) = j_p
        rho_vr(ip,1,1) = f1
        rho_vz(ip,1,1) = f2
        rho_vphi(ip,1,1) = f3
        vdrftr(ip,1,1) = f4
        vdrftz(ip,1,1) = f5
        vdrftphi(ip,1,1) = f6

! for the communication in phi
        if(k.le.lphistart+1)then
          kk = k - lphistart + 1
          s_down(i,j,kk,1) = f1
          s_down(i,j,kk,2) = f2
          s_down(i,j,kk,3) = f3
          s_down(i,j,kk,4) = f4
          s_down(i,j,kk,5) = f5
          s_down(i,j,kk,6) = f6
        end if
        if(k.ge.lphiend-1)then
          kk = k - lphiend + 2
          s_up(i,j,kk,1) = f1
          s_up(i,j,kk,2) = f2
          s_up(i,j,kk,3) = f3
          s_up(i,j,kk,4) = f4
          s_up(i,j,kk,5) = f5
          s_up(i,j,kk,6) = f6
        end if
      end do
      end do
      end do

      call exch_gpu(ke_up,ke_down,n2*6)

! parallel velocity
!$omp target teams distribute parallel do collapse(2) private(k,i,kk,vdotb)
      do k = 1, lphi
      do i = 1, lrz
        if(k.le.2)then
          rho_vr(i,1,k) = r_down(i,1,k,1)
          rho_vz(i,1,k) = r_down(i,1,k,2)
          rho_vphi(i,1,k) = r_down(i,1,k,3)
          vdrftr(i,1,k) = r_down(i,1,k,4)
          vdrftz(i,1,k) = r_down(i,1,k,5)
          vdrftphi(i,1,k) = r_down(i,1,k,6)
        else if(k.ge.lphi-1)then
          kk = k - lphi + 2
          rho_vr(i,1,k) = r_up(i,1,kk,1)
          rho_vz(i,1,k) = r_up(i,1,kk,2)
          rho_vphi(i,1,k) = r_up(i,1,kk,3)
          vdrftr(i,1,k) = r_up(i,1,kk,4)
          vdrftz(i,1,k) = r_up(i,1,kk,5)
          vdrftphi(i,1,k) = r_up(i,1,kk,6)
        end if
        vdotb = ur(i,1,k)*hmr(i,1,k) + uz(i,1,k)*hmz(i,1,k) + uphi(i,1,k)*hmphi(i,1,k)
        vparar(i,1,k) = vdotb*hmr(i,1,k)
        vparaz(i,1,k) = vdotb*hmz(i,1,k)
        vparaphi(i,1,k) = vdotb*hmphi(i,1,k)
      end do
      end do

end subroutine hm_gpu
!--------------------------------------------------------------------
subroutine hm_para_gpu
! flag_HM=.true. w/o KTI: advection of parallel flow by diamagnetic drift
!--------------------------------------------------------------------
      use field, only:dvr,dvz,dvphi,rho,vpir,vpiz,vpiphi
      use grid, only:dt,grr
      integer::ip,i,j,k,l,i1,j1,k1
      real(8)::g1,u1,w1,s1,x1,y1,z1

!$omp target teams distribute parallel do collapse(3) thread_limit(1024) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,g1,u1,w1,s1,x1,y1,z1)
      do k = lphistart, lphiend
      do j = 1, lz
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        x1 =-vpiphi(ip,1,1)*vparaphi(ip,1,1)*g1
        y1 = 0.0d0
        z1 = vpiphi(ip,1,1)*vparar(ip,1,1)*g1

! u1,w1,s1: vpi*grad in r,z,phi
        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          u1 = vpir(ip,1,1)*cgr(l,i)
          w1 = vpiz(ip,1,1)*cgz(l,j)
          s1 = vpiphi(ip,1,1)*cdphi(l)*g1
          x1 = x1 + u1*vparar(i1,1,1) + w1*vparar(j1,1,1) + s1*vparar(k1,1,1)
          y1 = y1 + u1*vparaz(i1,1,1) + w1*vparaz(j1,1,1) + s1*vparaz(k1,1,1)
          z1 = z1 + u1*vparaphi(i1,1,1) + w1*vparaphi(j1,1,1) + s1*vparaphi(k1,1,1)
        end do

        dvr(ip,1,1) = dvr(ip,1,1) + rho(ip,1,1)*dt*x1
        dvz(ip,1,1) = dvz(ip,1,1) + rho(ip,1,1)*dt*y1
        dvphi(ip,1,1)=dvphi(ip,1,1)+rho(ip,1,1)*dt*z1
      end do
      end do
      end do

end subroutine hm_para_gpu
!--------------------------------------------------------------------
subroutine e_field_gpu(isw)
! subroutine e_field for isw=1
!--------------------------------------------------------------------
      use field
      integer::isw,i

      if(l_kti.or.isw.ne.1)then
        if(my_rank.eq.0)write(6,*)'gpuphi: e_field_gpu is for isw=1 w/o KTI'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

! ur, uz, uphi are velocity, e = - v x b
!$omp target teams distribute parallel do private(i)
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

        er_res(i,1,1) = er(i,1,1) - er0_res(i,1,1)
        ez_res(i,1,1) = ez(i,1,1) - ez0_res(i,1,1)
        ephi_res(i,1,1) = ephi(i,1,1) - ephi0_res(i,1,1)

        fe(1,i,1,1) = er(i,1,1)
        fe(2,i,1,1) = ez(i,1,1)
        fe(3,i,1,1) = ephi(i,1,1)
        fe(4,i,1,1) = 0.0d0
        fe(5,i,1,1) = br(i,1,1) - br0(i,1,1)
        fe(6,i,1,1) = bz(i,1,1) - bz0(i,1,1)
        fe(7,i,1,1) = bphi(i,1,1) - bphi0(i,1,1)
        fe(8,i,1,1) = 0.0d0
      end do

      call deriv_gpu(wbuf_up(kb_down:),wbuf_down(kb_up:),wbuf(kb_up:),wbuf(kb_down:))

end subroutine e_field_gpu
!--------------------------------------------------------------------
subroutine deriv_gpu(s_up,s_down,r_up,r_down)
! current density, vorticity, div_u, gradient and curvature of magnetic field
!--------------------------------------------------------------------
      use field
      use grid, only:grr
      real(8),dimension(lr,lz,2,12)::s_up,s_down,r_up,r_down
      integer::ip,i,j,k,l,i1,j1,k1,kk,nf
      real(8)::g1,c1,c_r,c_z,c_p,o_r,o_z,o_p,divu,e_r,e_z,e_p,f1,f2,f3,f4,f5,f6

! w/o KTI: pperp_a is also communicated
      nf = 12
      if(l_kti)nf = 11

!$omp target teams distribute parallel do collapse(3) thread_limit(1024) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,kk,g1,c1,c_r,c_z,c_p,o_r,o_z,o_p,divu,e_r,e_z,e_p) &
!$omp& private(f1,f2,f3,f4,f5,f6)
      do j = 1, lz
      do k = lphistart, lphiend
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        c_r = 0.0d0
        c_z = 0.0d0
        c_p = 0.0d0
        o_r = 0.0d0
        o_z = 0.0d0
        o_p = 0.0d0
        divu = 0.0d0
        f1 = 0.0d0
        f2 = 0.0d0
        f3 = 0.0d0
        f4 = 0.0d0
        f5 = 0.0d0
        f6 = 0.0d0

        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          c1 = cdphi(l)*g1

! current density
          c_r = c_r + c1*bz(k1,1,1) - cdz(l,j)*bphi(j1,1,1)
          c_z = c_z - c1*br(k1,1,1) + crr(l,i)*bphi(i1,1,1)
          c_p = c_p + cdz(l,j)*br(j1,1,1) - cdr(l,i)*bz(i1,1,1)

! vorticity and divergence of velocity
          o_r = o_r + c1*uz(k1,1,1) - cdz(l,j)*utotphi(j1,1,1)
          o_z = o_z - c1*ur(k1,1,1) + crr(l,i)*utotphi(i1,1,1)
          o_p = o_p + cdz(l,j)*ur(j1,1,1) - cdr(l,i)*uz(i1,1,1)
          divu = divu + crr(l,i)*ur(i1,1,1) + cdz(l,j)*uz(j1,1,1) + c1*utotphi(k1,1,1)

! gradient and curvature of magnetic field
          f1 = f1 + cgr(l,i)*babs(i1,1,1)
          f2 = f2 + cgz(l,j)*babs(j1,1,1)
          f3 = f3 + c1*babs(k1,1,1)
          f4 = f4 + c1*hmz(k1,1,1) - cdz(l,j)*hmphi(j1,1,1)
          f5 = f5 - c1*hmr(k1,1,1) + crr(l,i)*hmphi(i1,1,1)
          f6 = f6 + cdz(l,j)*hmr(j1,1,1) - cdr(l,i)*hmz(i1,1,1)
        end do

        e_r = er_res(ip,1,1) + eta_spt(ip,1,1)*c_r
        e_z = ez_res(ip,1,1) + eta_spt(ip,1,1)*c_z
        e_p = ephi_res(ip,1,1) + eta_spt(ip,1,1)*c_p

        cr(ip,1,1) = c_r
        cz(ip,1,1) = c_z
        cphi(ip,1,1) = c_p
        er_res(ip,1,1) = e_r
        ez_res(ip,1,1) = e_z
        ephi_res(ip,1,1) = e_p
        omegar(ip,1,1) = o_r
        omegaz(ip,1,1) = o_z
        omegaphi(ip,1,1) = o_p
        div_u(ip,1,1) = divu
        fd(1,ip,1,1) = f1
        fd(2,ip,1,1) = f2
        fd(3,ip,1,1) = f3
        fd(4,ip,1,1) = f4
        fd(5,ip,1,1) = f5
        fd(6,ip,1,1) = f6
        fd(7,ip,1,1) = babs(ip,1,1)
        fd(8,ip,1,1) = 0.0d0

! for the communication in phi
        if(k.le.lphistart+1)then
          kk = k - lphistart + 1
          s_down(i,j,kk,1) = e_r
          s_down(i,j,kk,2) = e_z
          s_down(i,j,kk,3) = o_r
          s_down(i,j,kk,4) = o_z
          s_down(i,j,kk,5) = divu
          s_down(i,j,kk,6) = f1
          s_down(i,j,kk,7) = f2
          s_down(i,j,kk,8) = f3
          s_down(i,j,kk,9) = f4
          s_down(i,j,kk,10) = f5
          s_down(i,j,kk,11) = f6
          if(nf.eq.12)s_down(i,j,kk,12) = pperp_a(ip,1,1)
        end if
        if(k.ge.lphiend-1)then
          kk = k - lphiend + 2
          s_up(i,j,kk,1) = e_r
          s_up(i,j,kk,2) = e_z
          s_up(i,j,kk,3) = o_r
          s_up(i,j,kk,4) = o_z
          s_up(i,j,kk,5) = divu
          s_up(i,j,kk,6) = f1
          s_up(i,j,kk,7) = f2
          s_up(i,j,kk,8) = f3
          s_up(i,j,kk,9) = f4
          s_up(i,j,kk,10) = f5
          s_up(i,j,kk,11) = f6
          if(nf.eq.12)s_up(i,j,kk,12) = pperp_a(ip,1,1)
        end if
      end do
      end do
      end do

      call exch_gpu(kb_up,kb_down,n2*nf)

!$omp target teams distribute parallel do collapse(2) private(kk,i,k)
      do kk = 1, 2
      do i = 1, lrz
        er_res(i,1,kk) = r_down(i,1,kk,1)
        ez_res(i,1,kk) = r_down(i,1,kk,2)
        omegar(i,1,kk) = r_down(i,1,kk,3)
        omegaz(i,1,kk) = r_down(i,1,kk,4)
        div_u(i,1,kk) = r_down(i,1,kk,5)
        fd(1,i,1,kk) = r_down(i,1,kk,6)
        fd(2,i,1,kk) = r_down(i,1,kk,7)
        fd(3,i,1,kk) = r_down(i,1,kk,8)
        fd(4,i,1,kk) = r_down(i,1,kk,9)
        fd(5,i,1,kk) = r_down(i,1,kk,10)
        fd(6,i,1,kk) = r_down(i,1,kk,11)
        fd(7,i,1,kk) = babs(i,1,kk)
        fd(8,i,1,kk) = 0.0d0
        if(nf.eq.12)pperp_a(i,1,kk) = r_down(i,1,kk,12)
        k = lphi - 2 + kk
        er_res(i,1,k) = r_up(i,1,kk,1)
        ez_res(i,1,k) = r_up(i,1,kk,2)
        omegar(i,1,k) = r_up(i,1,kk,3)
        omegaz(i,1,k) = r_up(i,1,kk,4)
        div_u(i,1,k) = r_up(i,1,kk,5)
        fd(1,i,1,k) = r_up(i,1,kk,6)
        fd(2,i,1,k) = r_up(i,1,kk,7)
        fd(3,i,1,k) = r_up(i,1,kk,8)
        fd(4,i,1,k) = r_up(i,1,kk,9)
        fd(5,i,1,k) = r_up(i,1,kk,10)
        fd(6,i,1,k) = r_up(i,1,kk,11)
        fd(7,i,1,k) = babs(i,1,k)
        fd(8,i,1,k) = 0.0d0
        if(nf.eq.12)pperp_a(i,1,k) = r_up(i,1,kk,12)
      end do
      end do

end subroutine deriv_gpu
!--------------------------------------------------------------------
subroutine mhd_kti_gpu(istep,flag_HM)
! subroutine mhd_kti for istep=1-4
!--------------------------------------------------------------------
      use field
      use grid, only:dt,grr,dr,dz,dphi
      use check
      logical::flag_HM
      integer::istep,ip,i,j,k,l,i1,j1,k1
      real(8)::c0,c1,t1,t2,t3,t4,t5,de_dissp_local
      real(8)::b21,p_r,p_z,p_p,q_r,q_z,q_p,pi1,pa1,ci_r,ci_z,ci_p,ca_r,ca_z,ca_p
      real(8)::cn_r,cn_z,cn_p,g1,cp1,mom_sum,divu,dbid1,dbid2,dbid3,u1,w1,s1,x1,y1,z1
      real(8)::dvr1,dvz1,dvphi1,dprs1,dbr1,dbz1,dbphi1
      real(8), parameter::c43=4.0d0/3.0d0

      if(.not.l_kti.or.istep.lt.1)then
        if(my_rank.eq.0)write(6,*)'gpuphi: mhd_kti_gpu is for KTI and istep=1-4'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

! time integration
      if(istep.eq.1)then
        c0 = 1.0d0/6.0d0
        c1 = 0.50d0
      else if(istep.eq.2)then
        c0 = 1.0d0/3.0d0
        c1 = 0.50d0
      else if(istep.eq.3)then
        c0 = 1.0d0/3.0d0
        c1 = 1.0d0
      else if(istep.eq.4)then
        c0 = 1.0d0/6.0d0
      end if

      t1 = 0.0d0
      t2 = 0.0d0
      t3 = 0.0d0
      t4 = 0.0d0
      t5 = 0.0d0
      de_dissp_local = 0.0d0

      if(flag_HM)call hm_kti_gpu(wbuf_up(ke_down:),wbuf_down(ke_up:),wbuf(ke_up:),wbuf(ke_down:))

! ideal electric field, velocity with parallel flow, drift velocity
!$omp target teams distribute parallel do collapse(2) private(k,i,mom_sum)
      do k = 1, lphi
      do i = 1, lrz
        eid_r(i,1,k)   =-(uphi(i,1,k)*bz(i,1,k) - uz(i,1,k)*bphi(i,1,k))
        eid_z(i,1,k)   =-(ur(i,1,k)*bphi(i,1,k) - uphi(i,1,k)*br(i,1,k))
        eid_phi(i,1,k) =-(uz(i,1,k)*br(i,1,k)   - ur(i,1,k)*bz(i,1,k))

        mom_sum =(mom_i(i,1,k) + mom_a(i,1,k))/rho(i,1,k)
        utr(i,1,k) =(ur(i,1,k) + mom_sum*hmr(i,1,k) )*vac(i,1,k)
        utz(i,1,k) =(uz(i,1,k) + mom_sum*hmz(i,1,k) )*vac(i,1,k)
        utphi(i,1,k) =(utotphi(i,1,k) + mom_sum*hmphi(i,1,k) )*vac(i,1,k)

        vdrftr(i,1,k) = utr(i,1,k)
        vdrftz(i,1,k) = utz(i,1,k)
        vdrftphi(i,1,k)=utphi(i,1,k)
        if(flag_HM)then
          vdrftr(i,1,k) = vdrftr(i,1,k) + vpir(i,1,k)*vac(i,1,k)/rho(i,1,k)
          vdrftz(i,1,k) = vdrftz(i,1,k) + vpiz(i,1,k)*vac(i,1,k)/rho(i,1,k)
          vdrftphi(i,1,k)=vdrftphi(i,1,k) + vpiphi(i,1,k)*vac(i,1,k)/rho(i,1,k)
        end if
      end do
      end do

! u1,w1,s1: flux in r,z,phi, x1,y1,z1: nu*rho, see subroutine mhd_eq_gpu
!$omp target teams distribute parallel do collapse(3) thread_limit(1024) &
!$omp& reduction(+:t1,t2,t3,t4,t5,de_dissp_local) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,b21,p_r,p_z,p_p,q_r,q_z,q_p,pi1,pa1) &
!$omp& private(ci_r,ci_z,ci_p,ca_r,ca_z,ca_p,cn_r,cn_z,cn_p,g1,cp1,divu,dbid1,dbid2,dbid3) &
!$omp& private(u1,w1,s1,x1,y1,z1,dvr1,dvz1,dvphi1,dprs1,dbr1,dbz1,dbphi1)
      do k = lphistart, lphiend
      do j = 1, lz
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        p_r = 0.0d0
        p_z = 0.0d0
        p_p = 0.0d0
        q_r = 0.0d0
        q_z = 0.0d0
        q_p = 0.0d0
        dvr1 = 0.0d0
        dvz1 = 0.0d0
        dvphi1=0.0d0
        dprs1 = 0.0d0
        dbr1 = 0.0d0
        dbz1 = 0.0d0
        dbphi1=0.0d0
        dbid1 = 0.0d0
        dbid2 = 0.0d0
        dbid3 = 0.0d0
        divu = 0.0d0

        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          cp1 = cdphi(l)*g1

          p_r = p_r + cgr(l,i)*pperp_i(i1,1,1)
          p_z = p_z + cgz(l,j)*pperp_i(j1,1,1)
          p_p = p_p + cp1*pperp_i(k1,1,1)
          q_r = q_r + cgr(l,i)*pperp_a(i1,1,1)
          q_z = q_z + cgz(l,j)*pperp_a(j1,1,1)
          q_p = q_p + cp1*pperp_a(k1,1,1)

          u1 = crr(l,i)*vdrftr(i1,1,1)
          w1 = cdz(l,j)*vdrftz(j1,1,1)
          s1 = cp1*vdrftphi(k1,1,1)
          x1 = nu_spt(i1,1,1)*rho(i1,1,1)
          y1 = nu_spt(j1,1,1)*rho(j1,1,1)
          z1 = nu_spt(k1,1,1)*rho(k1,1,1)*cp1

          dvr1 = dvr1 - u1*vr(i1,1,1) - w1*vr(j1,1,1) - s1*vr(k1,1,1) - cdr(l,i)*prs(i1,1,1) &
               + cgr(l,i)*x1*div_u(i1,1,1)*c43 - z1*omegaz(k1,1,1) + cdz(l,j)*y1*omegaphi(j1,1,1)
          dvz1 = dvz1 - u1*vz(i1,1,1) - w1*vz(j1,1,1) - s1*vz(k1,1,1) - cdz(l,j)*prs(j1,1,1) &
               + cgz(l,j)*y1*div_u(j1,1,1)*c43 + z1*omegar(k1,1,1) - crr(l,i)*x1*omegaphi(i1,1,1)
          dvphi1=dvphi1-u1*vphi(i1,1,1)-w1*vphi(j1,1,1)-s1*vphi(k1,1,1) - cp1*prs(k1,1,1) &
               + z1*div_u(k1,1,1)*c43 - cdz(l,j)*y1*omegar(j1,1,1) + cdr(l,i)*x1*omegaz(i1,1,1)

          dprs1 = dprs1 - crr(l,i)*prs(i1,1,1)*utr(i1,1,1) - cdz(l,j)*prs(j1,1,1)*utz(j1,1,1) &
                        - cp1*prs(k1,1,1)*utphi(k1,1,1)
! velocity with the parallel flow
          divu = divu + crr(l,i)*utr(i1,1,1) + cdz(l,j)*utz(j1,1,1) + cp1*utphi(k1,1,1)

! induction equation, see subroutine rotation
          dbr1 = dbr1 + cp1*ez_res(k1,1,1) - cdz(l,j)*ephi_res(j1,1,1)
          dbz1 = dbz1 - cp1*er_res(k1,1,1) + crr(l,i)*ephi_res(i1,1,1)
          dbphi1=dbphi1+cdz(l,j)*er_res(j1,1,1) - cdr(l,i)*ez_res(i1,1,1)
          dbid1 = dbid1 + cp1*eid_z(k1,1,1) - cdz(l,j)*eid_phi(j1,1,1)
          dbid2 = dbid2 - cp1*eid_r(k1,1,1) + crr(l,i)*eid_phi(i1,1,1)
          dbid3 = dbid3 + cdz(l,j)*eid_r(j1,1,1) - cdr(l,i)*eid_z(i1,1,1)
        end do

! current of ions and alpha particles
        b21 = 1.0d0/babs(ip,1,1)**2
        pi1 =(ppara_i(ip,1,1) - pperp_i(ip,1,1) )/babs(ip,1,1)
        pa1 =(ppara_a(ip,1,1) - pperp_a(ip,1,1) )/babs(ip,1,1)
        ci_r = pi1*fd(4,ip,1,1) - (p_p*bz(ip,1,1) - p_z*bphi(ip,1,1) )*b21
        ci_z = pi1*fd(5,ip,1,1) - (p_r*bphi(ip,1,1) - p_p*br(ip,1,1) )*b21
        ci_p = pi1*fd(6,ip,1,1) - (p_z*br(ip,1,1) - p_r*bz(ip,1,1) )*b21
        ca_r = pa1*fd(4,ip,1,1) - (q_p*bz(ip,1,1) - q_z*bphi(ip,1,1) )*b21
        ca_z = pa1*fd(5,ip,1,1) - (q_r*bphi(ip,1,1) - q_p*br(ip,1,1) )*b21
        ca_p = pa1*fd(6,ip,1,1) - (q_z*br(ip,1,1) - q_r*bz(ip,1,1) )*b21
        cn_r = cr(ip,1,1) - ci_r - ca_r
        cn_z = cz(ip,1,1) - ci_z - ca_z
        cn_p = cphi(ip,1,1) - ci_p - ca_p

! energy transfer and dissipation
        x1 = nu_spt(ip,1,1)*rho(ip,1,1)
        t1 = t1 + grr(ip,1,1)*(ca_r*eid_r(ip,1,1) + ca_z*eid_z(ip,1,1) + ca_p*eid_phi(ip,1,1))
        t2 = t2 + grr(ip,1,1)*(ci_r*eid_r(ip,1,1) + ci_z*eid_z(ip,1,1) + ci_p*eid_phi(ip,1,1))
        t3 = t3 + grr(ip,1,1)*(ur(ip,1,1)*prs_r(ip,1,1) + uz(ip,1,1)*prs_z(ip,1,1) &
                             +uphi(ip,1,1)*prs_phi(ip,1,1))
        t4 = t4 - grr(ip,1,1)*(br(ip,1,1)*dbr1 + bz(ip,1,1)*dbz1 + bphi(ip,1,1)*dbphi1)
        t5 = t5 - grr(ip,1,1)*(br(ip,1,1)*dbid1 + bz(ip,1,1)*dbid2 + bphi(ip,1,1)*dbid3)
        de_dissp_local = de_dissp_local + grr(ip,1,1)*x1 &
                        *(omegar(ip,1,1)**2 + omegaz(ip,1,1)**2 + omegaphi(ip,1,1)**2 + divu**2*c43)

        dvr1 = dvr1 + vphi(ip,1,1)*vdrftphi(ip,1,1)*g1 + (cn_p*bz(ip,1,1) - cn_z*bphi(ip,1,1))
        dvz1 = dvz1 + (cn_r*bphi(ip,1,1) - cn_p*br(ip,1,1))
        dvphi1=dvphi1 - vr(ip,1,1)*vdrftphi(ip,1,1)*g1 + (cn_z*br(ip,1,1) - cn_r*bz(ip,1,1))
        dprs1 = dprs1 - (gamma-1.0d0)*prs(ip,1,1)*divu

! laplacian of prs
        y1 = prs(ip,1,1) - prs0(ip,1,1)
        do l = 1, 2
          i1 = ip + 2*l - 3
          j1 = ip + (2*l-3)*lr
          k1 = ip + (2*l-3)*lrz
          dprs1 = dprs1 &
                + clr(l,i)*(chi_spt(i1,1,1)+chi_spt(ip,1,1))*(prs(i1,1,1)-prs0(i1,1,1)-y1) &
                + clz(l,j)*(chi_spt(j1,1,1)+chi_spt(ip,1,1))*(prs(j1,1,1)-prs0(j1,1,1)-y1) &
                + clphi*(chi_spt(k1,1,1)+chi_spt(ip,1,1))*(prs(k1,1,1)-prs0(k1,1,1)-y1)*g1**2
        end do

        dvr1 = dvr1*dt - dvr0(ip,1,1)
        dvz1 = dvz1*dt - dvz0(ip,1,1)
        dvphi1 = dvphi1*dt - dvphi0(ip,1,1)
        dprs1 = dprs1*dt - dprs0(ip,1,1)
        dvr(ip,1,1) = dvr1
        dvz(ip,1,1) = dvz1
        dvphi(ip,1,1) = dvphi1
        dprs(ip,1,1) = dprs1
        dbr(ip,1,1) =-dbr1*dt
        dbz(ip,1,1) =-dbz1*dt
        dbphi(ip,1,1) =-dbphi1*dt
      end do
      end do
      end do

! de_trans(1:5) for KTI, de_trans(0:l_kin_species) w/o KTI
      l = lbound(de_trans,1)
      de_trans(l)   = t1*dr*dz*dphi*dt
      de_trans(l+1) = t2*dr*dz*dphi*dt
      de_trans(l+2) = t3*dr*dz*dphi*dt
      de_trans(l+3) = t4*dr*dz*dphi*dt
      de_trans(l+4) = t5*dr*dz*dphi*dt
      de_dissp = de_dissp_local*dr*dz*dphi*dt + de_trans(l+4) - de_trans(l+3)
      e_trans  = e_trans + c0*de_trans
      e_dissp  = e_dissp + c0*de_dissp

      call rk_gpu(istep,c0,c1,7,wbuf_up(ka_down:),wbuf_down(ka_up:))
      call exch_gpu(ka_up,ka_down,n2*7)
      call mhd_boundary_gpu(7,wbuf(ka_up:),wbuf(ka_down:))

end subroutine mhd_kti_gpu
!--------------------------------------------------------------------
subroutine hm_kti_gpu(s_up,s_down,r_up,r_down)
! flag_HM=.true. with KTI: drift by the currents of ions and alpha particles
!--------------------------------------------------------------------
      use field
      use grid, only:grr
      real(8),dimension(lr,lz,2,3)::s_up,s_down,r_up,r_down
      integer::ip,i,j,k,l,i1,j1,k1,kk
      real(8)::g1,c1,b21,pi1,pa1,p_r,p_z,p_p,q_r,q_z,q_p,f1,f2,f3
      real(8), parameter::mcratio_i=m_i/e_i,mcratio_a=m_a/e_a

!$omp target teams distribute parallel do collapse(3) thread_limit(1024) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,kk,g1,c1,b21,pi1,pa1,p_r,p_z,p_p,q_r,q_z,q_p,f1,f2,f3)
      do j = 1, lz
      do k = lphistart, lphiend
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        p_r = 0.0d0
        p_z = 0.0d0
        p_p = 0.0d0
        q_r = 0.0d0
        q_z = 0.0d0
        q_p = 0.0d0

        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          c1 = cdphi(l)*g1
          p_r = p_r + cgr(l,i)*pperp_i(i1,1,1)
          p_z = p_z + cgz(l,j)*pperp_i(j1,1,1)
          p_p = p_p + c1*pperp_i(k1,1,1)
          q_r = q_r + cgr(l,i)*pperp_a(i1,1,1)
          q_z = q_z + cgz(l,j)*pperp_a(j1,1,1)
          q_p = q_p + c1*pperp_a(k1,1,1)
        end do

        b21 = 1.0d0/babs(ip,1,1)**2
        pi1 =(ppara_i(ip,1,1) - pperp_i(ip,1,1) )/babs(ip,1,1)
        pa1 =(ppara_a(ip,1,1) - pperp_a(ip,1,1) )/babs(ip,1,1)
        f1 =(pi1*fd(4,ip,1,1) - (p_p*bz(ip,1,1) - p_z*bphi(ip,1,1) )*b21)*mcratio_i &
           +(pa1*fd(4,ip,1,1) - (q_p*bz(ip,1,1) - q_z*bphi(ip,1,1) )*b21)*mcratio_a
        f2 =(pi1*fd(5,ip,1,1) - (p_r*bphi(ip,1,1) - p_p*br(ip,1,1) )*b21)*mcratio_i &
           +(pa1*fd(5,ip,1,1) - (q_r*bphi(ip,1,1) - q_p*br(ip,1,1) )*b21)*mcratio_a
        f3 =(pi1*fd(6,ip,1,1) - (p_z*br(ip,1,1) - p_r*bz(ip,1,1) )*b21)*mcratio_i &
           +(pa1*fd(6,ip,1,1) - (q_z*br(ip,1,1) - q_r*bz(ip,1,1) )*b21)*mcratio_a
        vpir(ip,1,1) = f1
        vpiz(ip,1,1) = f2
        vpiphi(ip,1,1) = f3

! for the communication in phi
        if(k.le.lphistart+1)then
          kk = k - lphistart + 1
          s_down(i,j,kk,1) = f1
          s_down(i,j,kk,2) = f2
          s_down(i,j,kk,3) = f3
        end if
        if(k.ge.lphiend-1)then
          kk = k - lphiend + 2
          s_up(i,j,kk,1) = f1
          s_up(i,j,kk,2) = f2
          s_up(i,j,kk,3) = f3
        end if
      end do
      end do
      end do

      call exch_gpu(ke_up,ke_down,n2*3)

!$omp target teams distribute parallel do collapse(2) private(k,i)
      do k = 1, 2
      do i = 1, lrz
        vpir(i,1,k) = r_down(i,1,k,1)
        vpiz(i,1,k) = r_down(i,1,k,2)
        vpiphi(i,1,k) = r_down(i,1,k,3)
        vpir(i,1,lphi-2+k) = r_up(i,1,k,1)
        vpiz(i,1,lphi-2+k) = r_up(i,1,k,2)
        vpiphi(i,1,lphi-2+k) = r_up(i,1,k,3)
      end do
      end do

end subroutine hm_kti_gpu
!--------------------------------------------------------------------
subroutine e_field_kti_gpu(isw)
! subroutine e_field_kti for isw=1
!--------------------------------------------------------------------
      integer::isw

      if(.not.l_kti.or.isw.ne.1)then
        if(my_rank.eq.0)write(6,*)'gpuphi: e_field_kti_gpu is for KTI and isw=1'
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

      call wall_kti_gpu(wbuf_up(kd_down:),wbuf_down(kd_up:))
      call exch_gpu(kd_up,kd_down,n2*6)
      call ohm_kti_gpu(wbuf(kd_up:),wbuf(kd_down:))
      call deriv_gpu(wbuf_up(kb_down:),wbuf_down(kb_up:),wbuf(kb_up:),wbuf(kb_down:))

end subroutine e_field_kti_gpu
!--------------------------------------------------------------------
subroutine ohm_kti_gpu(r_up,r_down)
! simple ohm's law
!--------------------------------------------------------------------
      use field
      real(8),dimension(lr,lz,2,6)::r_up,r_down
      integer::i,k,kk
      real(8)::r1,ep1,ep2,v1,v2,v3,b1,b2,b3,h1,h2,h3,vpara,u1,u2,u3,e_r,e_z,e_p

!$omp target teams distribute parallel do collapse(2) thread_limit(1024) &
!$omp& private(k,i,kk,r1,ep1,ep2,v1,v2,v3,b1,b2,b3,h1,h2,h3,vpara,u1,u2,u3,e_r,e_z,e_p)
      do k = 1, lphi
      do i = 1, lrz
        kk = max(1, k-lphi+2)
        r1 = rho(i,1,k)
        ep1 = epr(i,1,k)
        ep2 = epr_res(i,1,k)
        if(k.le.2)then
          r1 = r_down(i,1,k,1)
          ep1 = r_down(i,1,k,2)
        else if(k.ge.lphi-1)then
          r1 = r_up(i,1,kk,1)
          ep1 = r_up(i,1,kk,2)
        end if
        v1 = vr(i,1,k)
        v2 = vz(i,1,k)
        v3 = vphi(i,1,k)
        b1 = br(i,1,k)
        b2 = bz(i,1,k)
        b3 = bphi(i,1,k)
        h1 = hmr(i,1,k)
        h2 = hmz(i,1,k)
        h3 = hmphi(i,1,k)

! ur, uz, uphi are velocity, do not include parallel component
        vpara = v1*h1 + v2*h2 + v3*h3
        v1 = v1 - vpara*h1
        v2 = v2 - vpara*h2
        v3 = v3 - vpara*h3
        u1 = v1/r1
        u2 = v2/r1
        u3 = v3/r1
        e_r =-(u3*b2 - u2*b3)
        e_z =-(u1*b3 - u3*b1)
        e_p =-(u2*b1 - u1*b2)

        fe(1,i,1,k) = e_r + ep1*h1 - er0(i,1,k)
        fe(2,i,1,k) = e_z + ep1*h2 - ez0(i,1,k)
        fe(3,i,1,k) = e_p + ep1*h3 - ephi0(i,1,k)
        fe(4,i,1,k) = ep1 - epara0(i,1,k)
        fe(5,i,1,k) = b1 - br0(i,1,k)
        fe(6,i,1,k) = b2 - bz0(i,1,k)
        fe(7,i,1,k) = b3 - bphi0(i,1,k)
        fe(8,i,1,k) = 0.0d0
        er(i,1,k) = e_r + ep1*h1 - er0(i,1,k)
        ez(i,1,k) = e_z + ep1*h2 - ez0(i,1,k)
        ephi(i,1,k) = e_p + ep1*h3 - ephi0(i,1,k)
        epara(i,1,k) = ep1 - epara0(i,1,k)

! eta*j is added in subroutine deriv_gpu
        er_res(i,1,k) = e_r + ep2*h1 - er0_res(i,1,k)
        ez_res(i,1,k) = e_z + ep2*h2 - ez0_res(i,1,k)
        ephi_res(i,1,k) = e_p + ep2*h3 - ephi0_res(i,1,k)

        vr(i,1,k) = v1
        vz(i,1,k) = v2
        vphi(i,1,k) = v3
        ur(i,1,k) = u1
        uz(i,1,k) = u2
        uphi(i,1,k) = u3
        utotphi(i,1,k) = u3 + utor(i,1,k)
        vtotphi(i,1,k) =(u3 + utor(i,1,k))*r1

        if(k.le.2)then
          rho(i,1,k) = r1
          epr(i,1,k) = ep1
          mom_i(i,1,k) = r_down(i,1,k,3)
          mom_a(i,1,k) = r_down(i,1,k,4)
          pperp_i(i,1,k) = r_down(i,1,k,5)
          pperp_a(i,1,k) = r_down(i,1,k,6)
        else if(k.ge.lphi-1)then
          rho(i,1,k) = r1
          epr(i,1,k) = ep1
          mom_i(i,1,k) = r_up(i,1,kk,3)
          mom_a(i,1,k) = r_up(i,1,kk,4)
          pperp_i(i,1,k) = r_up(i,1,kk,5)
          pperp_a(i,1,k) = r_up(i,1,kk,6)
        end if
      end do
      end do

end subroutine ohm_kti_gpu
!--------------------------------------------------------------------
subroutine push_particle_gpu(flag_FLR,istep)
! see subroutine push_particle
!--------------------------------------------------------------------
      use particle, only:gc_a,node_a,type_a,valpha,gc_i,node_i,type_i,vbeam
      logical::flag_FLR
      integer::istep

!ion
      if(l_kti)call push_gpu(marker_i,m_i,e_i,type_i,vbeam,gc_i,node_i,nact_i,gs1_i,gs2_i,fsi &
                            ,nstart_i,imrk_i,gd(marker_each+1:),flag_FLR,istep)

!alpha
      call push_gpu(marker_a,m_a,e_a,type_a,valpha,gc_a,node_a,nact_a,gs1_a,gs2_a,fsa &
                   ,nstart_a,imrk_a,gd,flag_FLR,istep)
      l_list = .not.flag_FLR

end subroutine push_particle_gpu
!--------------------------------------------------------------------
subroutine push_gpu(marker_num,mass,charge,type,v0,gc,node,nact,gs1,gs2,fsx &
                   ,nstart,imrk_grid,gd,flag_FLR,istep)
! subroutines satellite, emf_gyro, push, t_integration, bcptcl in one loop
! gc(:,n) is read only once at the beginning of the loop
! type=0: maxwellian, type=1: slowing down, type=2: beam
! type=3: beam with finite pitch angle width
! flag_FLR=.true.: w/ FLR, flag_FLR=.false.: w/o FLR
! v0 = valpha (alpha particles), vbeam (thermal ions)
!   gc(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use field, only:psimax,psi_edge
      use particle, only:deltav,clambda0,dclambda,nu_krook
      use grid
      integer::marker_num,type,nact
      real(8)::mass,charge,v0
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      real(8)::gs1(6,marker_num),gs2(6,marker_num)
      real(8)::fsx(16,lr,lz)
      integer::nstart(lrzphi+1),imrk_grid(lrzphi)
      type(d7i2)::gd(marker_num)
      logical::flag_FLR
      integer::istep
      integer::n,ia,ja,ka,ip,l,nsat,node_up,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r,ep1,amsp1,sqr_pi1,c0,c1,rsat1,nu_krook_dt
      real(8)::rin,rout,zin,zout,phiin,phiout,rat,t0
      real(8)::r,z,phi1,p,amu,wgt,act,pphi,fnrml1,ar,ar1,az,az1,aphi,aphi1,x,rhog
      integer::ia1,ja1
      real(8)::br,br1,bz,bz1
      real(8)::aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8
      real(8)::qe(7),qd(7),qs(15)
      real(8)::bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10
      real(8)::dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi
      real(8)::wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2,pvpar
      real(8)::w1nmlr,w1nmlz,w1nmlphi,detotal,energy0,v,vnrm,sd_factor,vlcpart,dvlcpart
      real(8)::dwpsi,dwenrc,dn0,tp0,clambda,pt_factor
      real(8)::dg1,dg2,dg3,dg4,dg6,dg8

      nu_krook_dt = nu_krook*dt
      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      ep1 = 1.0d0/charge
      amsp1 = 1.0d0/mass
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

      node_up = mod(my_rank + 1 + nprocess, nprocess)

! number of satellites
      nsat = 1
      if(flag_FLR)nsat = 4
      rsat1 = 1.0d0/dble(nsat)

!$omp target teams distribute parallel do thread_limit(256) &
!$omp& private(n,ia,ja,ka,ip,l,r,z,phi1,p,amu,wgt,act,pphi,fnrml1,ar,ar1,az,az1,aphi,aphi1,x,rhog) &
!$omp& private(rin,rout,zin,zout,phiin,phiout,rat,t0,c0,c1,sqr_pi1) &
!$omp& private(ia1,ja1,br,br1,bz,bz1) &
!$omp& private(aaa1,aaa2,aaa3,aaa4,aaa5,aaa6,aaa7,aaa8,qe,qd,qs) &
!$omp& private(bre,bze,bphie,b2,babse,babs0e,b1,b21,br1a,bz1a,bphi1a,b10,br10,bz10,bphi10) &
!$omp& private(dbpar,dbpr,dbpz,dbpphi,rhopar,denom1,orbpr,orbpz,orbpphi) &
!$omp& private(wvnmlr,wvnmlz,wvnmlphi,dgrdbr,dgrdbz,dgrdbphi,dppar,dppar1,dppar2,pvpar) &
!$omp& private(w1nmlr,w1nmlz,w1nmlphi,detotal,energy0,v,vnrm,sd_factor,vlcpart,dvlcpart) &
!$omp& private(dwpsi,dwenrc,dn0,tp0,clambda,pt_factor,dg1,dg2,dg3,dg4,dg6,dg8)
      do n = 1, nact
        if(node(n).eq.my_rank)then
        r    = gc(1,n)
        z    = gc(2,n)
        phi1 = gc(3,n)
        p    = gc(4,n)
        amu  = gc(5,n)
        wgt  = gc(6,n)
        act  = gc(7,n)
        pphi = gc(8,n)
        fnrml1 = gc(10,n)

! cell of the guiding center
        ia = max(1,min(lr  -1,int((r-ma_mi_r)*dr1  ) + kr  ))
        ja = max(1,min(lz  -1,int(z          *dz1  ) + kz  ))
        ka = max(1,min(lphi-1,int(phi1       *dphi1) + kphi))
        ar1  = max(0.0d0, min(1.0d0, (r-ma_mi_r)*dr1 - dble(ia-kr) ) )
        ar   = 1.0d0 - ar1
        az1  = max(0.0d0, min(1.0d0, z*dz1 - dble(ja-kz) ) )
        az   = 1.0d0 - az1
        aphi1 = max(0.0d0, min(1.0d0, phi1*dphi1 - dble(ka-kphi) ) )
        aphi = 1.0d0 - aphi1

! gyroradius
        rhog = 0.0d0
        if(flag_FLR)then
          babse =((fd(7,ia,ja,  ka  )*ar + fd(7,ia+1,ja,  ka  )*ar1)*az &
                 +(fd(7,ia,ja+1,ka  )*ar + fd(7,ia+1,ja+1,ka  )*ar1)*az1)*aphi &
                +((fd(7,ia,ja,  ka+1)*ar + fd(7,ia+1,ja,  ka+1)*ar1)*az &
                 +(fd(7,ia,ja+1,ka+1)*ar + fd(7,ia+1,ja+1,ka+1)*ar1)*az1)*aphi1
          rhog = sqrt(amu*mass/babse)*abs(ep1)
        end if

! electric field and delta_b, satellites at 45 degree (w/ FLR)
        do l = 1, 7
          qe(l) = 0.0d0
        end do
        do ip = 1, nsat
          x = (r + rhog*dble(1 - 2*mod(ip,2)) - ma_mi_r)*dr1 ! -1, 1, -1, 1
          ia1 = max(1,min(lr-1,int(x) + kr))
          br1 = max(0.0d0, min(1.0d0, x - dble(ia1-kr) ) )
          br  = 1.0d0 - br1
          x = (z + rhog*dble(-1 + 2*((ip-1)/2)))*dz1  ! -1, -1, 1, 1
          ja1 = max(1,min(lz-1,int(x) + kz))
          bz1 = max(0.0d0, min(1.0d0, x - dble(ja1-kz) ) )
          bz  = 1.0d0 - bz1

          aaa1 = br *bz *aphi
          aaa2 = br1*bz *aphi
          aaa3 = br *bz1*aphi
          aaa4 = br1*bz1*aphi
          aaa5 = br *bz *aphi1
          aaa6 = br1*bz *aphi1
          aaa7 = br *bz1*aphi1
          aaa8 = br1*bz1*aphi1
          do l = 1, 7
            qe(l) = qe(l) &
                  + fe(l,ia1,ja1,  ka  )*aaa1 + fe(l,ia1+1,ja1,  ka  )*aaa2 &
                  + fe(l,ia1,ja1+1,ka  )*aaa3 + fe(l,ia1+1,ja1+1,ka  )*aaa4 &
                  + fe(l,ia1,ja1,  ka+1)*aaa5 + fe(l,ia1+1,ja1,  ka+1)*aaa6 &
                  + fe(l,ia1,ja1+1,ka+1)*aaa7 + fe(l,ia1+1,ja1+1,ka+1)*aaa8
          end do
        end do
        do l = 1, 7
          qe(l) = qe(l)*rsat1*act
        end do

! equilibrium at the guiding center
        aaa1 = ar *az
        aaa2 = ar1*az
        aaa3 = ar *az1
        aaa4 = ar1*az1
        do l = 1, 5
          qs(l) = fsx(l,ia,ja  )*aaa1 + fsx(l,ia+1,ja  )*aaa2 &
                + fsx(l,ia,ja+1)*aaa3 + fsx(l,ia+1,ja+1)*aaa4
        end do

! velocity distribution of f0
        babs0e= max(eps_b, sqrt(qs(1)**2 + qs(2)**2 + qs(3)**2) )
        pvpar = p*amsp1
        energy0 = max(1.0d-30, 0.50d0*mass*pvpar**2 + amu*babs0e)
        v = sqrt(2.0d0*energy0*amsp1)
        tp0 = qs(5)
        sqr_pi1 = 1.0d0/sqrt(pi)
        if(type.eq.0)then
! maxwellian
          vlcpart = exp(-0.50d0*mass*v**2/tp0 )*tp0**(-1.5d0)
          dvlcpart = -mass*v/tp0*vlcpart
        else if(type.eq.1.or.type.eq.2)then
! slowing down
          vnrm =(v-v0)/deltav
          sd_factor = 1.0d0/(v**3 + qs(4)**3)
          vlcpart = 0.50d0*derfc(vnrm)*sd_factor
          dvlcpart= -( 3.0d0*v**2*vlcpart + exp(-vnrm**2)*sqr_pi1/deltav )*sd_factor
        else
! type=3: beam with finite pitch angle width
          clambda = amu*b0/energy0
          vnrm =(v-v0)/deltav
          sd_factor = 1.0d0/(v**3 + qs(4)**3)
          pt_factor = exp(-(clambda-clambda0)**2/dclambda**2)
          vlcpart = 0.50d0*derfc(vnrm)*sd_factor*pt_factor
          dvlcpart= -( 3.0d0*v**2*vlcpart &
                     + exp(-vnrm**2)*sqr_pi1/deltav*pt_factor &
                     )*sd_factor &
                  + 4.0d0*vlcpart*clambda*(clambda-clambda0)/(v*dclambda**2)
        end if

! density, temperature, gradient and curvature at the guiding center
        do l = 6, 15
          qs(l) = fsx(l,ia,ja  )*aaa1 + fsx(l,ia+1,ja  )*aaa2 &
                + fsx(l,ia,ja+1)*aaa3 + fsx(l,ia+1,ja+1)*aaa4
        end do

        aaa5 = aaa1*aphi1
        aaa6 = aaa2*aphi1
        aaa7 = aaa3*aphi1
        aaa8 = aaa4*aphi1
        aaa1 = aaa1*aphi
        aaa2 = aaa2*aphi
        aaa3 = aaa3*aphi
        aaa4 = aaa4*aphi
        do l = 1, 6
          qd(l) = fd(l,ia,ja,  ka  )*aaa1 + fd(l,ia+1,ja,  ka  )*aaa2 &
                + fd(l,ia,ja+1,ka  )*aaa3 + fd(l,ia+1,ja+1,ka  )*aaa4 &
                + fd(l,ia,ja,  ka+1)*aaa5 + fd(l,ia+1,ja,  ka+1)*aaa6 &
                + fd(l,ia,ja+1,ka+1)*aaa7 + fd(l,ia+1,ja+1,ka+1)*aaa8
        end do

! time derivatives
        bre = qe(5) + qs(1)
        bze = qe(6) + qs(2)
        bphie = qe(7) + qs(3)

        b2  = bre**2 + bze**2 + bphie**2
        babse= max(eps_b, sqrt(b2) )
        b1 = 1.0d0/babse
        b21= 1.0d0/b2
        br1a = bre*b1
        bz1a = bze*b1
        bphi1a = bphie*b1

        b10 = 1.0d0/babs0e
        br10 = qs(1)*b10
        bz10 = qs(2)*b10
        bphi10 = qs(3)*b10

        dbpar = br1a*br10 + bz1a*bz10 + bphi1a*bphi10
        dbpr  = br1a  - br10*dbpar
        dbpz  = bz1a  - bz10*dbpar
        dbpphi= bphi1a- bphi10*dbpar

! guiding center motion
        rhopar = p*ep1*b1
        denom1 = 1.0d0/(1.0d0 + rhopar*(br1a*qd(4) + bz1a*qd(5) + bphi1a*qd(6)))
        orbpr = (br1a + rhopar*qd(4))*denom1
        orbpz = (bz1a + rhopar*qd(5))*denom1
        orbpphi = (bphi1a + rhopar*qd(6))*denom1

! e x b drift
        wvnmlr = (qe(3)*bze-qe(2)*bphie)*b21*denom1
        wvnmlz = (qe(1)*bphie-qe(3)*bre)*b21*denom1
        wvnmlphi = (qe(2)*bre-qe(1)*bze)*b21*denom1

! grad-b drift
        dgrdbr = amu*(bphie*qd(2) - bze*qd(3))*ep1*b21*denom1
        dgrdbz = amu*(bre*qd(3) - bphie*qd(1))*ep1*b21*denom1
        dgrdbphi = amu*(bze*qd(1) - bre*qd(2))*ep1*b21*denom1

! mirror force
        dppar =-amu*(qd(1)*orbpr + qd(2)*orbpz + qd(3)*orbpphi)*dt
        dppar2=-amu*(qd(1)*dbpr*denom1 + qd(2)*dbpz*denom1 + qd(3)*orbpphi)*dt

! aceeleration due to electric field and curvature drift
        dppar1 = charge*((qe(1)*qd(4) + qe(2)*qd(5) + qe(3)*qd(6))*rhopar + qe(4))*dt*denom1

! total drift velocity
        dg1 = dt*(pvpar*orbpr + wvnmlr + dgrdbr)*act
        dg2 = dt*(pvpar*orbpz + wvnmlz + dgrdbz)*act
        dg3 = dt*(pvpar*orbpphi + wvnmlphi + dgrdbphi)/r*act
        dg4 =(dppar + dppar1)*act

! temporal evolution of weight of high-energy ion particle
        w1nmlr = wvnmlr + pvpar*dbpr*denom1
        w1nmlz = wvnmlz + pvpar*dbpz*denom1
        w1nmlphi = wvnmlphi + pvpar*dbpphi*denom1

        dg8 =(charge*(w1nmlr*qs(6) + w1nmlz*qs(7))*dt &
             + bphi1a*(w1nmlr*p*dt + r*(dppar1 + dppar2)) )*act

! the last term considers 'mu* v * grad(B0 - B)'
        detotal =(charge*(qe(1)*dgrdbr + qe(2)*dgrdbz + qe(3)*dgrdbphi)*dt &
                + dppar1*pvpar )*act &
                + amu*(dg1*(qs(13)-qd(1)) + dg2*(qs(14)-qd(2)) - dg3*qd(3)*r )

! weight evolution : weight = f - f0
! d weight /dt = - d f0 /dt
        dn0 = qs(8)
        dwpsi = ( w1nmlr*qs(9) + w1nmlz*qs(10) &
                +(w1nmlr*qs(11) + w1nmlz*qs(12)) &
                *0.50d0*(mass*v**2/tp0 - 3.0d0)*dn0/tp0 )*dt*act*fnrml1
        dwenrc= detotal/(mass*v)*dn0*fnrml1

! Krook operator at normalized psi > psi_edge, qs(15)=psi
        dg6 = - dwpsi*vlcpart - dwenrc*dvlcpart &
              - wgt*nu_krook_dt &
              *(0.50d0 + sign(0.50d0, 1.0d0 - qs(15)/psimax - psi_edge) )

! time integration
        c0 = 1.0d0/6.0d0
        if(istep.eq.2.or.istep.eq.3)c0 = 1.0d0/3.0d0
        c1 = 0.50d0
        if(istep.eq.3)c1 = 1.0d0
        if(istep.eq.1)then
          gs2(1,n) = r
          gs2(2,n) = z
          gs2(3,n) = phi1
          gs2(4,n) = p
          gs2(5,n) = wgt
          gs2(6,n) = pphi
          gs1(1,n) = r + c0*dg1
          gs1(2,n) = z + c0*dg2
          gs1(3,n) = phi1 + c0*dg3
          gs1(4,n) = p + c0*dg4
          gs1(5,n) = wgt + c0*dg6
          gs1(6,n) = pphi + c0*dg8
          r    = r + c1*dg1
          z    = z + c1*dg2
          phi1 = phi1 + c1*dg3
          p    = p + c1*dg4
          wgt  = wgt + c1*dg6
          pphi = pphi + c1*dg8
        else if(istep.ne.4)then
          gs1(1,n) = gs1(1,n) + c0*dg1
          gs1(2,n) = gs1(2,n) + c0*dg2
          gs1(3,n) = gs1(3,n) + c0*dg3
          gs1(4,n) = gs1(4,n) + c0*dg4
          gs1(5,n) = gs1(5,n) + c0*dg6
          gs1(6,n) = gs1(6,n) + c0*dg8
          r    = gs2(1,n) + c1*dg1
          z    = gs2(2,n) + c1*dg2
          phi1 = gs2(3,n) + c1*dg3
          p    = gs2(4,n) + c1*dg4
          wgt  = gs2(5,n) + c1*dg6
          pphi = gs2(6,n) + c1*dg8
        else
          r    = gs1(1,n) + c0*dg1
          z    = gs1(2,n) + c0*dg2
          phi1 = gs1(3,n) + c0*dg3
          p    = gs1(4,n) + c0*dg4
          wgt  = gs1(5,n) + c0*dg6
          pphi = gs1(6,n) + c0*dg8
        end if
        gc(1,n) = r
        gc(2,n) = z
        gc(3,n) = phi1
        gc(4,n) = p
        gc(6,n) = wgt
        gc(8,n) = pphi

! boundary condition
        if(r.gt.grr(lr,1,1).or.r.lt.grr(1,1,1).or.z.gt.gzz(1,lz,1).or.z.lt.gzz(1,1,1) &
          .or.phi1.gt.gphi(1,1,lphi).or.phi1.lt.gphi(1,1,1))then
          rin  = grr(1,1,1)
          rout = grr(lr,1,1)
          zin  = gzz(1,1,1)
          zout = gzz(1,lz,1)
          phiin = gphi(1,1,1)
          phiout= gphi(1,1,lphi)
          rat = (dble(n)-0.50d0)/dble(marker_num)
          t0 = (rout-rin)*rat*dble(lzphi)
          gc(1,n) = rin + (t0 - int(t0/(rout-rin))*(rout-rin)) !mod for fp is not supported
          t0 = (zout-zin)*rat*dble(lphi)
          gc(2,n) = zin + (t0 - int(t0/(zout-zin))*(zout-zin))
          gc(3,n) = phiin + (phiout-phiin)*rat
          gc(7,n) = 0.0d0
          node(n) = node_up
        else if(.not.flag_FLR)then
! list of the markers which moved to another cell, see density_gpu
          ia=max(1,min(lr  -1,int((r-ma_mi_r)*dr1  ) + kr  ))
          ja=max(1,min(lz  -1,int(z          *dz1  ) + kz  ))
          ka=max(1,min(lphi-1,int(phi1       *dphi1) + kphi))
          ip = ia + (ja-1)*lr + (ka-1)*lrz
          if(n.le.nstart(ip).or.n.gt.nstart(ip+1))then
!$omp atomic capture
            l = imrk_grid(ip)
            imrk_grid(ip) = n
!$omp end atomic
            gd(n)%d(1) = r
            gd(n)%d(2) = z
            gd(n)%d(3) = phi1
            gd(n)%d(4) = p
            gd(n)%d(5) = amu
            gd(n)%d(6) = wgt
            gd(n)%d(7) = act
            gd(n)%i(1) = l
          end if
        end if

        end if
      end do

end subroutine push_gpu
!--------------------------------------------------------------------
subroutine density_particle_gpu(flag_FLR)
! subroutine density_particle for flag_stored=.false., only ppara_a and pperp_a w/o KTI
! shadows in phi are received in e_field_gpu and e_field_kti_gpu
!--------------------------------------------------------------------
      use particle, only:gc_a,node_a,gc_i,node_i
      logical::flag_FLR
      integer::nw

!alpha: wd(:,:,:,1:4), ion: wd(:,:,:,5:8)
      if(flag_FLR)then
        call density_gyro_gpu(marker_a,m_a,e_a,gc_a,node_a,nact_a,gd,nstart_0,imrk_a,inext_a)
      else
        call density_gpu(marker_a,gc_a,node_a,nact_a,nstart_a,imrk_a,gd)
      end if
      call sum_gpu(0,wbuf_up(kc_down:),wbuf_down(kc_up:))

      if(l_kti)then
        if(flag_FLR)then
          call density_gyro_gpu(marker_i,m_i,e_i,gc_i,node_i,nact_i,gd,nstart_i,imrk_i,inext_i)
        else
          call density_gpu(marker_i,gc_i,node_i,nact_i,nstart_i,imrk_i,gd(marker_each+1:))
        end if
        call sum_gpu(4,wbuf_up(kc_down:),wbuf_down(kc_up:))
      end if

      nw = 2
      if(l_kti)nw = 8
      call exch_gpu(kc_up,kc_down,n3*nw)
      call smooth_gpu(nw,wbuf(kc_up:),wbuf(kc_down:))
      l_list = .false.

end subroutine density_particle_gpu
!--------------------------------------------------------------------
subroutine smooth_gpu(nw,r_up,r_down)
! summation in phi, smoothing, wall effect, equilibrium
! smoothing: see subroutine partsm1wopf (cwwa=0.5)
!--------------------------------------------------------------------
      use field
      use grid, only:grr,dr,dz,dphi
      integer::nw
      real(8)::r_up(lr,lz,3,nw),r_down(lr,lz,3,nw)
      integer::i,j,k,l,ii,jj,kk,k1,i3,i4,j3,j4
      real(8)::ar,az,w1,w2,w3,w4,x1,x2,vol,fac(nden)

      fac(1) = 1.0d0/m_a
      fac(2:4) = 1.0d0
      fac(5) = 1.0d0/m_i
      fac(6:8) = 1.0d0

!$omp target teams distribute parallel do collapse(4) thread_limit(1024) &
!$omp& private(l,k,j,i,ii,jj,kk,k1,i3,i4,j3,j4,ar,az,w1,w2,w3,w4,x1,x2,vol)
      do l = 1, nw
      do k = lphistart, lphiend
      do j = 1, lz
      do i = 1, lr
        x2 = 0.0d0

! wall effect: the values at the walls are added to the next points
        if(i.gt.1.and.i.lt.lr.and.j.gt.1.and.j.lt.lz)then
          i3 = i
          i4 = i
          j3 = j
          j4 = j
          if(i.eq.2)i3 = 1
          if(i.eq.lr-1)i4 = lr
          if(j.eq.2)j3 = 1
          if(j.eq.lz-1)j4 = lz
          do jj = j3, j4
          do ii = i3, i4
            ar = 0.25d0
            az = 0.25d0
            if(jj.eq.1.or.jj.eq.lz)az = 0.0d0
            if(ii.eq.1.or.ii.eq.lr.or.jj.eq.1.or.jj.eq.lz)ar = 0.0d0
            w1 =(1.0d0-2.0d0*ar)*(1.0d0-2.0d0*az)
            w2 = ar*(1.0d0-2.0d0*az)
            w3 =(1.0d0-2.0d0*ar)*az
            w4 = ar*az
            vol = fac(l)/(grr(ii,jj,k)*dr*dz*dphi)
            if(mod(l,4).eq.2)vol = vol*babs(ii,jj,k) !pperp

            do kk = 1, 3
              k1 = k + kk - 2
              x1 = w1*wd(ii,jj,k1,l) + w2*(wd(ii-1,jj,k1,l) + wd(ii+1,jj,k1,l)) &
                 + w3*(wd(ii,jj-1,k1,l) + wd(ii,jj+1,k1,l)) &
                 + w4*(wd(ii-1,jj-1,k1,l) + wd(ii+1,jj-1,k1,l) + wd(ii-1,jj+1,k1,l) + wd(ii+1,jj+1,k1,l))
! contributions from the neighbors in phi
              if(k1.le.4)then
                x1 = x1 + w1*r_down(ii,jj,k1-1,l) + w2*(r_down(ii-1,jj,k1-1,l) + r_down(ii+1,jj,k1-1,l)) &
                   + w3*(r_down(ii,jj-1,k1-1,l) + r_down(ii,jj+1,k1-1,l)) &
                   + w4*(r_down(ii-1,jj-1,k1-1,l) + r_down(ii+1,jj-1,k1-1,l) &
                        +r_down(ii-1,jj+1,k1-1,l) + r_down(ii+1,jj+1,k1-1,l))
              end if
              if(k1.ge.lphi-3)then
                k1 = k1 - lphi + 4
                x1 = x1 + w1*r_up(ii,jj,k1,l) + w2*(r_up(ii-1,jj,k1,l) + r_up(ii+1,jj,k1,l)) &
                   + w3*(r_up(ii,jj-1,k1,l) + r_up(ii,jj+1,k1,l)) &
                   + w4*(r_up(ii-1,jj-1,k1,l) + r_up(ii+1,jj-1,k1,l) + r_up(ii-1,jj+1,k1,l) + r_up(ii+1,jj+1,k1,l))
              end if
              if(kk.ne.2)x1 = x1*0.50d0
              x2 = x2 + 0.50d0*x1*vol
            end do
          end do
          end do
        end if

        if(l.eq.1)ppara_a(i,j,k) = x2 + ppara_a0(i,j,k)
        if(l.eq.2)pperp_a(i,j,k) = x2 + pperp_a0(i,j,k)/babs0(i,j,k)*babs(i,j,k)
        if(l.eq.3)dns_a(i,j,k) = x2 + dns_a0(i,j,k)
        if(l.eq.4)mom_a(i,j,k) = x2 + mom_a0(i,j,k)
        if(l.eq.5)ppara_i(i,j,k) = x2 + ppara_i0(i,j,k)
        if(l.eq.6)pperp_i(i,j,k) = x2 + pperp_i0(i,j,k)/babs0(i,j,k)*babs(i,j,k)
        if(l.eq.7)dns_i(i,j,k) = x2 + dns_i0(i,j,k)
        if(l.eq.8)mom_i(i,j,k) = x2 + mom_i0(i,j,k)
      end do
      end do
      end do
      end do

end subroutine smooth_gpu
!--------------------------------------------------------------------
subroutine wall_kti_gpu(s_up,s_down)
! electron density and pressure for KTI
!--------------------------------------------------------------------
      use field
      use grid, only:grr
      real(8),dimension(lr,lz,2,6)::s_up,s_down
      integer::ip,i,j,k,l,i1,j1,k1,kk
      real(8)::g1,p_r,p_z,p_p,dns1,r1,ep1,ppara,echarge1,echarge2

! epr,epr_res: parallel electric field by electron pressure
      echarge1 = 1.0d0/e_e
!$omp target teams distribute parallel do collapse(3) thread_limit(1024) &
!$omp& private(ip,k,j,i,l,i1,j1,k1,kk,g1,p_r,p_z,p_p,dns1,r1,ep1,ppara,echarge2)
      do j = 1, lz
      do k = lphistart, lphiend
      do i = 1, lr
        ip = i + (j-1)*lr + (k-1)*lrz
        g1 = 1.0d0/grr(ip,1,1)
        p_r = 0.0d0
        p_z = 0.0d0
        p_p = 0.0d0
        do l = 1, 5
          i1 = ip + l - 3
          j1 = ip + (l-3)*lr
          k1 = ip + (l-3)*lrz
          p_r = p_r + cgr(l,i)*prs(i1,1,1)
          p_z = p_z + cgz(l,j)*prs(j1,1,1)
          p_p = p_p + cdphi(l)*g1*prs(k1,1,1)
        end do
        prs_r(ip,1,1) = p_r
        prs_z(ip,1,1) = p_z
        prs_phi(ip,1,1) = p_p

        dns1 = -(e_i*dns_i(ip,1,1) + e_a*dns_a(ip,1,1) )*echarge1
        r1 = m_i*dns_i(ip,1,1) + m_a*dns_a(ip,1,1)
        ppara = p_r*hmr(ip,1,1) + p_z*hmz(ip,1,1) + p_p*hmphi(ip,1,1)
        echarge2 = 1.0d0/(e_e*dns1 )
        ep1 = ppara*vac(ip,1,1)*echarge2
        dns_e(ip,1,1) = dns1
        rho(ip,1,1) = r1
        epr(ip,1,1) = ep1
        epr_res(ip,1,1) = ppara*vac_pe(ip,1,1)*echarge2

! for the communication in phi
        if(k.le.lphistart+1)then
          kk = k - lphistart + 1
          s_down(i,j,kk,1) = r1
          s_down(i,j,kk,2) = ep1
          s_down(i,j,kk,3) = mom_i(ip,1,1)
          s_down(i,j,kk,4) = mom_a(ip,1,1)
          s_down(i,j,kk,5) = pperp_i(ip,1,1)
          s_down(i,j,kk,6) = pperp_a(ip,1,1)
        end if
        if(k.ge.lphiend-1)then
          kk = k - lphiend + 2
          s_up(i,j,kk,1) = r1
          s_up(i,j,kk,2) = ep1
          s_up(i,j,kk,3) = mom_i(ip,1,1)
          s_up(i,j,kk,4) = mom_a(ip,1,1)
          s_up(i,j,kk,5) = pperp_i(ip,1,1)
          s_up(i,j,kk,6) = pperp_a(ip,1,1)
        end if
      end do
      end do
      end do

end subroutine wall_kti_gpu
!--------------------------------------------------------------------
subroutine density_gpu(marker_num,gc,node,nact,nstart,imrk_grid,gd)
! subroutine density
! work(:,:,:,1:8,1:4): ppara, pperp, dns, mom at the 8 corners of each cell
! markers still in the cell of order_particle_gpu are read from gc, 4 at once
! markers which moved to another cell are read from gd along the list, see push_gpu
!   gd(n)%d(1:7) = gc(1:7,n), gd(n)%i(1): the next one in the list
! gc(:,n) = 1:r, 2:z, 3:phi, 4:p, 5:mu, 6:weight, 7:active, 8:p_phi, 9:fff, 10:fnrml
!--------------------------------------------------------------------
      use grid
      integer::marker_num,nact
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      integer::nstart(lrzphi+1),imrk_grid(lrzphi)
      type(d7i2)::gd(marker_num)
      integer::i,k,l,m,m1,n,nn,ia,ja,ka,i1,j1,k1,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r
      real(8)::ar,ar1,az,az1,aphi,aphi1,s(8,4)
      real(8)::g(7,4),aaa(8,4),p0(4),p1(4),p2(4),mu1(4)

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r

! list of the markers which moved to another cell, when it is not given in push_gpu
      if(.not.l_list)then
!$omp target teams distribute parallel do private(n,i,l,ia,ja,ka)
        do n = 1, nact
          if(node(n).eq.my_rank)then
            ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
            ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
            ka=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))
            i = ia + (ja-1)*lr + (ka-1)*lrz
            if(n.le.nstart(i).or.n.gt.nstart(i+1))then
!$omp atomic capture
              l = imrk_grid(i)
              imrk_grid(i) = n
!$omp end atomic
              gd(n)%i(1) = l
              gd(n)%d(1:7) = gc(1:7,n)
            end if
          end if
        end do
      end if

!$omp target teams distribute parallel do collapse(3) thread_limit(256) &
!$omp& private(i,k,l,m,m1,n,nn,ka,ja,ia,i1,j1,k1,p0,p1,p2,mu1,ar,ar1,az,az1,aphi,aphi1,aaa,s,g)
      do ka = 1, lphi-1
      do ja = 1, lz-1
      do ia = 1, lr-1

        do l = 1, 8
          s(l,1) = 0.0d0
          s(l,2) = 0.0d0
          s(l,3) = 0.0d0
          s(l,4) = 0.0d0
        end do

        i = ia + (ja-1)*lr + (ka-1)*lrz
        m  = nstart(i)
        m1 = nstart(i+1)
        nn = imrk_grid(i)
        do while(m.lt.m1.or.nn.gt.0)
          if(m.lt.m1)then
! next 4 markers, those which moved to another cell are not used
            do k = 1, 4
              n = min(m+k,m1)
              do l = 1, 7
                g(l,k) = gc(l,n)
              end do
            end do
            do k = 1, 4
              i1=max(1,min(lr  -1,int((g(1,k)-ma_mi_r)*dr1  ) + kr  ))
              j1=max(1,min(lz  -1,int(g(2,k)          *dz1  ) + kz  ))
              k1=max(1,min(lphi-1,int(g(3,k)          *dphi1) + kphi))
              if(m+k.gt.m1.or.i1.ne.ia.or.j1.ne.ja.or.k1.ne.ka)g(7,k) = 0.0d0
            end do
            m = m + 4
          else
! next marker in the list
            do k = 1, 4
              do l = 1, 7
                g(l,k) = 0.0d0
              end do
            end do
            do l = 1, 7
              g(l,1) = gd(nn)%d(l)
            end do
            nn = gd(nn)%i(1)
          end if

          do k = 1, 4
            ar1  = max(0.0d0, min(1.0d0, (g(1,k)-ma_mi_r)*dr1 - dble(ia-kr) ) )
            ar   = 1.0d0 - ar1
            az1  = max(0.0d0, min(1.0d0, g(2,k)*dz1 - dble(ja-kz) ) )
            az   = 1.0d0 - az1
            aphi1 = g(3,k)*dphi1 - dble(ka-kphi) !may be negative, see subroutine density
            aphi = 1.0d0 - aphi1
            aaa(1,k) = ar *az *aphi
            aaa(2,k) = ar1*az *aphi
            aaa(3,k) = ar *az1*aphi
            aaa(4,k) = ar1*az1*aphi
            aaa(5,k) = ar *az *aphi1
            aaa(6,k) = ar1*az *aphi1
            aaa(7,k) = ar *az1*aphi1
            aaa(8,k) = ar1*az1*aphi1
            p0(k) = g(6,k)*g(7,k)
            p1(k) = g(4,k)*p0(k)
            p2(k) = g(4,k)*p1(k)
            mu1(k)= g(5,k)*p0(k)
          end do

          do k = 1, 4
            do l = 1, 8
              s(l,1) = s(l,1) + aaa(l,k)*p2(k)
              s(l,2) = s(l,2) + aaa(l,k)*mu1(k)
            end do
          end do
          if(l_kti)then
            do k = 1, 4
              do l = 1, 8
                s(l,3) = s(l,3) + aaa(l,k)*p0(k)
                s(l,4) = s(l,4) + aaa(l,k)*p1(k)
              end do
            end do
          end if
        end do

        do l = 1, 8
          work(ia,ja,ka,l,1) = s(l,1)
          work(ia,ja,ka,l,2) = s(l,2)
          if(l_kti)then
            work(ia,ja,ka,l,3) = s(l,3)
            work(ia,ja,ka,l,4) = s(l,4)
          end if
        end do
        imrk_grid(i) = 0 !for the next call
      end do
      end do
      end do

end subroutine density_gpu
!--------------------------------------------------------------------
subroutine density_gyro_gpu(marker_num,mass,charge,gc,node,nact,gd &
                           ,nstart,imrk_grid,inext)
! subroutines create_satellite and density_gyro
!--------------------------------------------------------------------
      use field, only:babs
      use grid
      integer::marker_num,nact
      real(8)::mass,charge
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      integer::nstart(lrzphi+1),imrk_grid(lrzphi),inext(marker_num)
      type(d7i2)::gd(marker_each*2)
      integer::i,k,l,l1,m,n,nn,ia,ja,ka,ia1,ja1,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r,charge1,rho1,babse,x
      real(8)::ar,ar1,ar2,az,az1,az2,aphi,aphi1,p0,p1,p2,mu1,aaa(8),s(8,4)

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r
      charge1 = 1.0d0/abs(charge)

! list of the satellites in each cell, imrk_grid: the last one
! gd(n), gd(n+marker_each): satellites at z-rho and z+rho
!   d(1), d(2): weights for r-rho and r+rho, d(3): for z, d(4): for phi
!   d(5): p, d(6): mu, d(7): weight*active, i(1), i(2): next ones in the cells
! satellites in the same cell are put together at the middle
! inext=1-4: the satellite in the cell given by order_particle_gpu, not in the list
!$omp target teams distribute parallel do private(n,nn,i,k,l,l1,ia,ja,ka,ia1,ja1 &
!$omp& ,rho1,x,p0,ar,ar1,ar2,az,az1,az2,aphi,aphi1,babse)
      do n = 1, nact
        inext(n) = 0
        if(node(n).eq.my_rank)then
          ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
          ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
          ka=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))
          ar1  = max(0.0d0, min(1.0d0, (gc(1,n)-ma_mi_r)*dr1 - dble(ia-kr) ) )
          ar   = 1.0d0 - ar1
          az1  = max(0.0d0, min(1.0d0, gc(2,n)*dz1 - dble(ja-kz) ) )
          az   = 1.0d0 - az1
          aphi1 = max(0.0d0, min(1.0d0, gc(3,n)*dphi1 - dble(ka-kphi) ) )
          aphi = 1.0d0 - aphi1
          babse =((babs(ia,ja,  ka  )*ar + babs(ia+1,ja,  ka  )*ar1)*az &
                 +(babs(ia,ja+1,ka  )*ar + babs(ia+1,ja+1,ka  )*ar1)*az1)*aphi &
                +((babs(ia,ja,  ka+1)*ar + babs(ia+1,ja,  ka+1)*ar1)*az &
                 +(babs(ia,ja+1,ka+1)*ar + babs(ia+1,ja+1,ka+1)*ar1)*az1)*aphi1
          rho1 = sqrt(gc(5,n)*mass/babse)*charge1

          x = (gc(1,n) - rho1 - ma_mi_r)*dr1
          ia  = max(1,min(lr-1,int(x) + kr))
          ar1 = max(0.0d0, min(1.0d0, x - dble(ia-kr) ) )
          x = (gc(1,n) + rho1 - ma_mi_r)*dr1
          ia1 = max(1,min(lr-1,int(x) + kr))
          ar2 = max(0.0d0, min(1.0d0, x - dble(ia1-kr) ) )
          x = (gc(2,n) - rho1)*dz1
          ja  = max(1,min(lz-1,int(x) + kz))
          az1 = max(0.0d0, min(1.0d0, x - dble(ja-kz) ) )
          x = (gc(2,n) + rho1)*dz1
          ja1 = max(1,min(lz-1,int(x) + kz))
          az2 = max(0.0d0, min(1.0d0, x - dble(ja1-kz) ) )

          p0 = gc(6,n)*gc(7,n)*0.250d0
          if(ia.eq.ia1)then
            ar1 = (ar1 + ar2)*0.50d0
            p0 = p0*2.0d0
          end if
          if(ja.eq.ja1)then
            az1 = (az1 + az2)*0.50d0
            p0 = p0*2.0d0
          end if

          do k = 1, 2
            if(k.eq.1.or.ja.ne.ja1)then
              nn = n
              if(k.eq.2)then
                nn = n + marker_each
                ja = ja1
                az1 = az2
              end if
              i = ia + (ja-1)*lr + (ka-1)*lrz
              l = 0
              if(n.gt.nstart(i).and.n.le.nstart(i+1))then
                inext(n) = 2*k - 1
              else
!$omp atomic capture
                l = imrk_grid(i)
                imrk_grid(i) = nn
!$omp end atomic
              end if
              i = ia1 + (ja-1)*lr + (ka-1)*lrz
              l1 = 0
              if(ia.ne.ia1)then
                if(n.gt.nstart(i).and.n.le.nstart(i+1))then
                  inext(n) = 2*k
                else
!$omp atomic capture
                  l1 = imrk_grid(i)
                  imrk_grid(i) = nn + marker_each*2
!$omp end atomic
                end if
              end if
              gd(nn)%d(1) = ar1
              gd(nn)%d(2) = ar2
              gd(nn)%d(3) = az1
              gd(nn)%d(4) = aphi1
              gd(nn)%d(5) = gc(4,n)
              gd(nn)%d(6) = gc(5,n)
              gd(nn)%d(7) = p0
              gd(nn)%i(1) = l
              gd(nn)%i(2) = l1
            end if
          end do
        end if
      end do

!$omp target teams distribute parallel do collapse(3) thread_limit(256) &
!$omp& private(i,nn,n,m,k,l,ka,ja,ia,p0,p1,p2,mu1,ar,ar1,az,az1,aphi,aphi1,aaa,s)
      do ka = 1, lphi-1
      do ja = 1, lz-1
      do ia = 1, lr-1

        do l = 1, 8
          s(l,1) = 0.0d0
          s(l,2) = 0.0d0
          s(l,3) = 0.0d0
          s(l,4) = 0.0d0
        end do

        i = ia + (ja-1)*lr + (ka-1)*lrz
        nn = nstart(i)
        m = imrk_grid(i)
        do
          if(nn.lt.nstart(i+1))then
            nn = nn + 1
            k = inext(nn)
            if(k.eq.0)cycle
            n = nn + marker_each*((k-1)/2)
            k = 2 - mod(k,2)
          else if(m.gt.0)then
            k = (m-1)/(marker_each*2) + 1
            n = m - marker_each*2*(k-1)
            m = gd(n)%i(k)
          else
            exit
          end if

          ar1  = gd(n)%d(k)
          ar   = 1.0d0 - ar1
          az1  = gd(n)%d(3)
          az   = 1.0d0 - az1
          aphi1 = gd(n)%d(4)
          aphi = 1.0d0 - aphi1
          p0 = gd(n)%d(7)
          p1 = gd(n)%d(5)*p0
          p2 = gd(n)%d(5)*p1
          mu1= gd(n)%d(6)*p0

          aaa(1) = ar *az *aphi
          aaa(2) = ar1*az *aphi
          aaa(3) = ar *az1*aphi
          aaa(4) = ar1*az1*aphi
          aaa(5) = ar *az *aphi1
          aaa(6) = ar1*az *aphi1
          aaa(7) = ar *az1*aphi1
          aaa(8) = ar1*az1*aphi1

          do l = 1, 8
            s(l,1) = s(l,1) + aaa(l)*p2
            s(l,2) = s(l,2) + aaa(l)*mu1
          end do
          if(l_kti)then
            do l = 1, 8
              s(l,3) = s(l,3) + aaa(l)*p0
              s(l,4) = s(l,4) + aaa(l)*p1
            end do
          end if
        end do

        do l = 1, 8
          work(ia,ja,ka,l,1) = s(l,1)
          work(ia,ja,ka,l,2) = s(l,2)
          if(l_kti)then
            work(ia,ja,ka,l,3) = s(l,3)
            work(ia,ja,ka,l,4) = s(l,4)
          end if
        end do
        imrk_grid(i) = 0 !for the next call
      end do
      end do
      end do

end subroutine density_gyro_gpu
!--------------------------------------------------------------------
subroutine sum_gpu(lw,s_up,s_down)
! summation of the 8 cells around each grid point
! wd(:,:,:,lw+1:lw+4) = ppara, pperp, dns, mom
!--------------------------------------------------------------------
      integer::lw,i,j,k,l
      real(8)::s_up(lr,lz,3,nden),s_down(lr,lz,3,nden)

!$omp target teams distribute parallel do collapse(4) thread_limit(1024) private(l,k,j,i)
      do l = 1, 4
      do j = 1, lz
      do k = 1, lphi
      do i = 1, lr
        if(l.le.2.or.l_kti)then
          wd(i,j,k,lw+l) = work(i-1,j-1,k-1,8,l) + work(i,  j-1,k-1,7,l) &
                         + work(i-1,j,  k-1,6,l) + work(i,  j,  k-1,5,l) &
                         + work(i-1,j-1,k,4,l) + work(i,  j-1,k,3,l) &
                         + work(i-1,j,  k,2,l) + work(i,  j,  k,1,l)
          if(k.le.3)s_down(i,j,k,lw+l) = wd(i,j,k,lw+l)
          if(k.ge.lphi-2)s_up(i,j,k-lphi+3,lw+l) = wd(i,j,k,lw+l)
        end if
      end do
      end do
      end do
      end do

end subroutine sum_gpu
!--------------------------------------------------------------------
subroutine com_particle_gpu
! communication of the markers in phi, ions and alpha particles in one message
! received markers are put in the slots of the sent markers
!--------------------------------------------------------------------
      use particle, only:gc_a,node_a,gc_i,node_i
      integer::nup_i,ndn_i,nup_a,ndn_a,nup_ir,ndn_ir,nup_ar,ndn_ar

      nup_i = 0
      ndn_i = 0
      if(l_kti)call pack_gpu(marker_i,gc_i,node_i,nact_i,0,0,nup_i,ndn_i,1)
      call pack_gpu(marker_a,gc_a,node_a,nact_a,nup_i,ndn_i,nup_a,ndn_a,2)
      if(mpi_proc_phi.eq.1)return

      psend_up(1,0) = dble(nup_i)
      psend_up(2,0) = dble(nup_a)
      psend_down(1,0) = dble(ndn_i)
      psend_down(2,0) = dble(ndn_a)
      call mpi_irecv(precv_down,ngc2*(2*ncomm+1),mpi_real8,node_down,1,phi_world,my_request(1),mpi_err)
      call mpi_irecv(precv_up,ngc2*(2*ncomm+1),mpi_real8,node_up,2,phi_world,my_request(2),mpi_err)
      call mpi_isend(psend_up,ngc2*(nup_i+nup_a+1),mpi_real8,node_up,1,phi_world,my_request(3),mpi_err)
      call mpi_isend(psend_down,ngc2*(ndn_i+ndn_a+1),mpi_real8,node_down,2,phi_world,my_request(4),mpi_err)
      call mpi_waitall(4,my_request,mpi_statuses_ignore,mpi_err)
      nup_ir = nint(precv_up(1,0))
      nup_ar = nint(precv_up(2,0))
      ndn_ir = nint(precv_down(1,0))
      ndn_ar = nint(precv_down(2,0))

      if(l_kti)call place_gpu(marker_i,gc_i,node_i,nact_i,nup_i,ndn_i,0,0,nup_ir,ndn_ir,1)
      call place_gpu(marker_a,gc_a,node_a,nact_a,nup_a,ndn_a,nup_ir,ndn_ir,nup_ar,ndn_ar,2)

end subroutine com_particle_gpu
!--------------------------------------------------------------------
subroutine pack_gpu(marker_num,gc,node,nact,ku,kd,nup,ndn,is)
! markers to be sent, ku,kd: number of markers already in the buffers
!--------------------------------------------------------------------
      use grid, only:phileng
      integer::marker_num,nact,ku,kd,nup,ndn,is
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      integer::n,l,m,node_now
      real(8)::t0

      nup = 0
      ndn = 0
!$omp target teams distribute parallel do map(tofrom:nup,ndn) private(n,l,m,node_now,t0)
      do n = 1, nact
        if(gc(3,n).lt.0.0d0.or.gc(3,n).ge.phileng)then
          t0 = gc(3,n) + phileng
          gc(3,n) = t0 - int(t0/phileng)*phileng !mod for fp is not supported
        end if
        node_now = max(0, min(mpi_proc_phi-1, int(dble(mpi_proc_phi)*gc(3,n)/phileng ) ) )
        if(node(n).eq.my_rank.and.node_now.ne.my_rank_phi)then
          if(node_now.eq.node_up)then
!$omp atomic capture
            nup = nup + 1
            m = nup
!$omp end atomic
            if(m.le.ncomm)then
              islot_up(m,is) = n
              do l = 1, ngc2
                psend_up(l,ku+m) = gc(l,n)
              end do
              gc(7,n) = 0.0d0
              node(n) = node_up
            end if
          else if(node_now.eq.node_down)then
!$omp atomic capture
            ndn = ndn + 1
            m = ndn
!$omp end atomic
            if(m.le.ncomm)then
              islot_down(m,is) = n
              do l = 1, ngc2
                psend_down(l,kd+m) = gc(l,n)
              end do
              gc(7,n) = 0.0d0
              node(n) = node_down
            end if
          end if
        end if
      end do

      if(max(nup,ndn).gt.ncomm)then
        write(6,*)'gpuphi: too many markers to be sent, rank=',my_rank,nup,ndn
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

end subroutine pack_gpu
!--------------------------------------------------------------------
subroutine place_gpu(marker_num,gc,node,nact,nup,ndn,ku,kd,nup_r,ndn_r,is)
! nup,ndn: number of sent markers, nup_r,ndn_r: number of received markers
!--------------------------------------------------------------------
      integer::marker_num,nact,nup,ndn,ku,kd,nup_r,ndn_r,is
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num)
      integer::i,l,n

      if(nact+max(0,nup_r+ndn_r-nup-ndn).gt.marker_num)then
        write(6,*)'gpuphi: overflow in the slots of the markers, rank=',my_rank
        call mpi_abort(mpi_comm_world,1,mpi_err)
      end if

!$omp target teams distribute parallel do private(i,l,n)
      do i = 1, nup_r + ndn_r
        if(i.le.nup)then
          n = islot_up(i,is)
        else if(i.le.nup+ndn)then
          n = islot_down(i-nup,is)
        else
          n = nact + i - nup - ndn
        end if
        node(n) = my_rank
        do l = 1, ngc2
          if(i.le.nup_r)then
            gc(l,n) = precv_up(l,ku+i)
          else
            gc(l,n) = precv_down(l,kd+i-nup_r)
          end if
        end do
      end do
      nact = nact + max(0,nup_r+ndn_r-nup-ndn)

end subroutine place_gpu
!--------------------------------------------------------------------
subroutine order_particle_gpu(marker_num,gc,node,nact,nstart)
! sort of the active markers in the order of the cells
!--------------------------------------------------------------------
      use grid
      integer::marker_num,nact
      real(8)::gc(ngc2,marker_num)
      integer::node(marker_num),nstart(lrzphi+1)
      real(8), save::gc_buf(ngc2,marker_each)
      integer, save::icell(marker_each),islot(marker_each),ncnt(lrzphi)
      integer::i,l,m,n,ia,ja,ka,nold,node_up,kr,kz,kphi
      real(8)::dr1,dz1,dphi1,ma_mi_r
      real(8)::rin,rspan,zin,zspan,phiin,phispan,rat,t0

      dr1 = 1.0d0/dr
      dz1 = 1.0d0/dz
      dphi1 = 1.0d0/dphi
      kr   = 1 - kr_offset(my_rank)
      kz   = 1 - kz_offset(my_rank)
      kphi = 1 + lphi_shd - kphi_offset(my_rank)
      ma_mi_r = major_r-minor_r
      node_up = mod(my_rank + 1 + nprocess, nprocess)
      nold = nact
      rin  = grr(1,1,1)
      zin  = gzz(1,1,1)
      phiin= gphi(1,1,1)
      rspan = grr(lr,1,1) - rin
      zspan = gzz(1,lz,1) - zin
      phispan = gphi(1,1,lphi) - phiin

!$omp target teams distribute parallel do private(i)
      do i = 1, lrzphi
        ncnt(i) = 0
      end do

! ncnt: number of markers in the cell, icell: cell, islot: order in the cell
!$omp target teams distribute parallel do private(n,ia,ja,ka,i,m)
      do n = 1, nold
        if(node(n).eq.my_rank)then
          ia=max(1,min(lr  -1,int((gc(1,n)-ma_mi_r)*dr1  ) + kr  ))
          ja=max(1,min(lz  -1,int(gc(2,n)          *dz1  ) + kz  ))
          ka=max(1,min(lphi-1,int(gc(3,n)          *dphi1) + kphi))
          i = ia + (ja-1)*lr + (ka-1)*lrz
!$omp atomic capture
          ncnt(i) = ncnt(i) + 1
          m = ncnt(i)
!$omp end atomic
          icell(n) = i
          islot(n) = m
        end if
      end do

! nstart: number of the markers before the cell
      nstart(1) = 0
      do i = 1, lrzphi
        nstart(i+1) = nstart(i) + ncnt(i)
      end do
      nact = nstart(lrzphi+1)

!$omp target teams distribute parallel do private(n,m,l)
      do n = 1, nold
        if(node(n).eq.my_rank)then
          m = nstart(icell(n)) + islot(n)
          do l = 1, ngc2
            gc_buf(l,m) = gc(l,n)
          end do
        end if
      end do

! n>nact: vacant slots, see subroutine bcptcl
!$omp target teams distribute parallel do private(n,l,rat,t0)
      do n = 1, nold
        if(n.le.nact)then
          node(n) = my_rank
          do l = 1, ngc2
            gc(l,n) = gc_buf(l,n)
          end do
        else
          rat = (dble(n)-0.50d0)/dble(marker_num)
          t0 = rspan*rat*dble(lzphi)
          gc(1,n) = rin + (t0 - int(t0/rspan)*rspan)
          t0 = zspan*rat*dble(lphi)
          gc(2,n) = zin + (t0 - int(t0/zspan)*zspan)
          gc(3,n) = phiin + phispan*rat
          gc(7,n) = 0.0d0
          node(n) = node_up
        end if
      end do

end subroutine order_particle_gpu
!--------------------------------------------------------------------
end module gpuphi
