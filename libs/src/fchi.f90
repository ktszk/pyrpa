subroutine get_qshift_impl(qpoint,klist,qshift,Nk,ksgn)
  !> index of ksgn*k+q on the k-list, for every k (hash-based O(Nk) mapping).
  !> ksgn=+1 gives k+q (get_qshift), ksgn=-1 gives -k+q (get_iqshift); the two differ only in
  !> that one line, so they share this implementation.  -k is taken as 1-k to keep the
  !> fractional coordinates in [0,1), which is what the hash keys assume.
  !!@param  qpoint,in: q-vector
  !!@param   klist,in: list of all k-points
  !!@param qshift,out: index into klist of ksgn*k+q for each k
  !!@param      Nk,in: number of k-points
  !!@param    ksgn,in: +1 for k+q, -1 for -k+q
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  implicit none
  integer(c_int64_t),intent(in):: Nk,ksgn
  real(c_double),intent(in),dimension(3,Nk):: klist
  real(c_double),intent(in),dimension(3):: qpoint
  integer(c_int64_t),intent(out),dimension(Nk):: qshift

  integer(c_int32_t) :: i,j
  integer(c_int64_t) :: jj
  integer(c_int64_t) :: scale_int, m, h, step
  integer(c_int64_t) :: i1, i2, i3, j1, j2, j3
  integer(c_int64_t), allocatable :: ht_key(:), ht_val(:)
  integer(c_int64_t) :: key, key_t
  integer(c_int64_t) :: nmiss
  logical :: found
  real(c_double) :: tmpf(3)

  ! Hash-table approach for O(Nk) k+q lookup (vs O(Nk^2) brute force)
  ! k-coordinates are quantized to integer keys at 2^20 resolution
  scale_int = 1048576_c_int64_t  ! 2^20 resolution (~10^-6 fractional precision)
  m = max(3_c_int64_t, 2_c_int64_t*Nk + 3_c_int64_t)  ! table size > 2*Nk to keep load factor < 0.5

  allocate(ht_key(m))
  allocate(ht_val(m))
  ht_key(:) = -1_c_int64_t
  ht_val(:) = -1_c_int64_t

  ! Build hash table from klist (single-threaded)
  do jj = 1, int(Nk)
     i1 = int(klist(1,jj)*dble(scale_int)+0.5d0, c_int64_t)
     i2 = int(klist(2,jj)*dble(scale_int)+0.5d0, c_int64_t)
     i3 = int(klist(3,jj)*dble(scale_int)+0.5d0, c_int64_t)
     i1 = mod(i1, scale_int)
     i2 = mod(i2, scale_int)
     i3 = mod(i3, scale_int)
     key = i1 + i2*scale_int + i3*scale_int*scale_int
     h = mod(abs(key), m) + 1_c_int64_t
     step = 1_c_int64_t
     do while(ht_key(h) /= -1_c_int64_t .and. ht_key(h) /= key)
        h = h + step
        if(h > m) h = h - m
     end do
     ht_key(h) = key
     ht_val(h) = jj
  end do

  ! Lookup for shifted k = k + qpoint (periodic mod 1)
  nmiss = 0
  !$omp parallel do private(i1,i2,i3,key_t,h,step,tmpf,j1,j2,j3,found) reduction(+:nmiss)
  do i = 1, Nk
     if(ksgn>0)then
        tmpf(:) = klist(:,i) + qpoint(:)
     else
        tmpf(:) = 1.0d0 - klist(:,i) + qpoint(:)
     end if
     do j = 1, 3
        if(tmpf(j) >= 1.0d0) then
           tmpf(j) = tmpf(j) - 1.0d0
        else if(tmpf(j) < 0.0d0) then
           tmpf(j) = tmpf(j) + 1.0d0
        end if
     end do
     j1 = int(tmpf(1)*dble(scale_int)+0.5d0, c_int64_t)
     j2 = int(tmpf(2)*dble(scale_int)+0.5d0, c_int64_t)
     j3 = int(tmpf(3)*dble(scale_int)+0.5d0, c_int64_t)
     j1 = mod(j1, scale_int)
     j2 = mod(j2, scale_int)
     j3 = mod(j3, scale_int)
     key_t = j1 + j2*scale_int + j3*scale_int*scale_int
     h = mod(abs(key_t), m) + 1_c_int64_t
     step = 1_c_int64_t
     qshift(i) = 1
     found = .false.
     do while(ht_key(h) /= -1_c_int64_t)
        if(ht_key(h) == key_t) then
           qshift(i) = ht_val(h)
           found = .true.
           exit
        end if
        h = h + step
        if(h > m) h = h - m
     end do
     if(.not. found) nmiss = nmiss + 1
  end do
  !$omp end parallel do
  if(nmiss > 0)then
     if(ksgn>0)then
        print'(A,I0,A,I0,A)','WARNING(get_qshift): ',nmiss,' of ',Nk,' k+q points not found on the k-mesh.'
     else
        print'(A,I0,A,I0,A)','WARNING(get_iqshift): ',nmiss,' of ',Nk,' -k+q points not found on the k-mesh.'
     end if
     print'(A)','  klist must be a periodic [0,1) mesh without endpoints (e.g. gen_klist with sw_pp=False).'
     print'(A)','  Missing points fall back to index 1; the resulting chi/phi is unreliable.'
  end if

  deallocate(ht_key)
  deallocate(ht_val)
end subroutine get_qshift_impl

subroutine get_qshift(qpoint,klist,qshift,Nk)
  !> index of k+q on the k-list (thin wrapper, see get_qshift_impl)
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double
  implicit none
  integer(c_int64_t),intent(in):: Nk
  real(c_double),intent(in),dimension(3,Nk):: klist
  real(c_double),intent(in),dimension(3):: qpoint
  integer(c_int64_t),intent(out),dimension(Nk):: qshift
  call get_qshift_impl(qpoint,klist,qshift,Nk,1_c_int64_t)
end subroutine get_qshift

module calc_irr_chi
  use occupation, only:occ_factor
  use,intrinsic:: iso_c_binding, only:c_int32_t,c_int64_t,c_double
  implicit none
contains
  function calc_chi(Nk,Norb,Nchi,uni,eig,ffermi,ol,temp,qshift,w,idelta,eps)
    !> This function obtain irreducible susceptibility chi_0
    !!@param        Nk: The number of k-points
    !!@param      Norb: The number of orbitals
    !!@param      Nchi: The footnote of chi
    !!@param       uni: unitary matrix

      !!@param       eig: energies of bands
    !!@param    ffermi: fermi distribute function
    !!@param        ol: the list of the properties of orbitals at footnote of chi
    !!@param      temp: temperature
    !!@param    qshift: q-shifted klist
    !!@param         w: frequency
    !!@param    idelta: dumping factor
    !!@param       eps: threshold of calculation value
    !!@return calc_chi: irreducible susceptibility matrix
    integer(c_int64_t),intent(in):: Nk,Norb,Nchi
    integer(c_int64_t),intent(in),dimension(Nk):: qshift
    integer(c_int64_t),intent(in),dimension(Nchi,2):: ol
    real(c_double),intent(in):: temp,eps,idelta,w
    real(c_double),intent(in),dimension(Norb,Nk):: eig,ffermi
    complex(c_double),intent(in),dimension(Norb,Norb,Nk):: uni

    integer(c_int32_t) i,j,k,l,m,nchi32
    real(c_double) temp_safe,w_eps,el,em,fl,fm,pocc
    complex(c_double) weight
    complex(c_double),dimension(Nchi):: A_vec,B_vec
    complex(c_double),dimension(Nchi,Nchi):: chi,calc_chi

    temp_safe=max(temp,1.0d-12)
    w_eps=1.0d-12
    nchi32=int(Nchi,c_int32_t)
    chi(:,:)=0.0d0
    kloop: do k=1,Nk
       band1_loop: do l=1,Norb
          band2_loop: do m=1,Norb
             ! compute scalar weight once per (k,l,m)
             el=eig(l,qshift(k)); em=eig(m,k)
             fl=ffermi(l,qshift(k)); fm=ffermi(m,k)
             if(abs(w)<w_eps)then
                ! Static (thermodynamic) limit.  chi0(q,0) is REAL and idelta must
                ! not enter: with it every band pair split by less than idelta
                ! returns (f_l-f_m)/(i*idelta) ~ 0 instead of its -df/de weight,
                ! which costs chi0(q,0) up to a factor Norb (verified: two bands
                ! split by 2e-8..2e-4 gave exactly half the correct chi0).
                ! occ_factor is the exact delta->0 expression and is continuous
                ! through the degenerate point, so no separate branch is needed.
                pocc=occ_factor(el,em,fl,fm,temp_safe)
                if(abs(pocc)<=eps)cycle band2_loop
                weight=cmplx(pocc,0.0d0,kind=c_double)
             else if(abs(fl-fm)>eps)then
                ! Finite w: the numerator vanishes with the splitting, so the
                ! plain form is already continuous and idelta is the intended
                ! spectral broadening.
                weight=(fl-fm)/cmplx(w+em-el,idelta,kind=c_double)
             else
                cycle band2_loop
             end if
             ! A_vec(j) = uni(ol(j,1),l,qshift(k)) * conjg(uni(ol(j,2),m,k))
             do j=1,Nchi
                A_vec(j)=uni(ol(j,1),l,qshift(k))*conjg(uni(ol(j,2),m,k))
             end do
             ! B_vec(i) = conjg(uni(ol(i,1),l,qshift(k))) * uni(ol(i,2),m,k)
             do i=1,Nchi
                B_vec(i)=conjg(uni(ol(i,1),l,qshift(k)))*uni(ol(i,2),m,k)
             end do
             ! chi(i,j) += weight * B_vec(i) * A_vec(j)
             call zgeru(nchi32,nchi32,weight,B_vec,1,A_vec,1,chi,nchi32)
          end do band2_loop
       end do band1_loop
    end do kloop
    calc_chi=chi(:,:)/Nk
  end function calc_chi
end module calc_irr_chi

subroutine get_tr_chi(trchis,trchi0,chis_orb,chis,chi0,olist,Nw,Nchi,Norb) bind(C)
  !> This function take trace of chi
  !!@param   trchis,out: trace value of chi_s
  !!@param   trchi0,out: trace value of chi_0
  !!@param chis_orb,out: The array of chi_s values at orbital diagonal elements
  !!@param      chis,in: spin susceptibility
  !!@param      chi0,in: irreducible susceptibility
  !!@param     olist,in: the list of  properties of chis,chi0 footnote
  !!@param        Nw,in: The number of frequency mesh
  !!@param      Nchi,in: The number of footnote of chis,chi0
  !!@param      Norb,in: The number of orbitals
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  implicit none
  integer(c_int64_t),intent(in):: Nchi,Nw,Norb
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  complex(c_double),intent(in),dimension(Nchi,Nchi,Nw):: chis,chi0
  complex(c_double),intent(out),dimension(Nw):: trchis,trchi0
  complex(c_double),intent(out),dimension(Norb+2,Nw):: chis_orb

  integer(c_int32_t) i,j,k

  trchis(:)    = (0.0d0, 0.0d0)
  trchi0(:)    = (0.0d0, 0.0d0)
  chis_orb(:,:)= (0.0d0, 0.0d0)

  !$omp parallel do private(j,k)
  wloop:do i=1,Nw
     orb_lop1:do j=1,Nchi
        if(olist(j,1)==olist(j,2))then
           orb_loop2:do k=1,Nchi
              if(olist(k,1)==olist(k,2))then
                 trchis(i)=trchis(i)+chis(k,j,i)
                 trchi0(i)=trchi0(i)+chi0(k,j,i)
                 if(olist(j,1)==olist(k,1))then
                    chis_orb(olist(j,1),i)=chis(k,j,i)
                 end if
                 if(olist(k,1)==2 .and. olist(j,1)==3)chis_orb(Norb+1,i)=chis(k,j,i)
                 if(olist(k,1)==2 .and. olist(j,1)==4)chis_orb(Norb+2,i)=chis(k,j,i)
              end if
           end do orb_loop2
        end if
     end do orb_lop1
  end do wloop
  !$omp end parallel do
end subroutine get_tr_chi

subroutine get_chi_irr(chi,uni,eig,ffermi,qshift,ol,wl,Nchi,Norb,Nk,Nw,idelta,eps,temp) bind(C)
  !> This function obtains irreducible susceptibility at q-point
  !!@param   chi,out: irreducible susceptibility
  !!@param    uni,in: unitary matrix
  !!@param    eig,in: energies of bands
  !!@param ffermi,in: fermi distribute function
  !!@param qshift,in: q-shifted klist
  !!@param     ol,in: the list of the properties of orbitals at footnote of chi
  !!@param     wl,in: the list of frequency
  !!@param   Nchi,in: The footnote of chi
  !!@param   Norb,in: The number of orbitals
  !!@param     Nk,in: The number of k-points
  !!@param     Nw,in: The number of frequency mesh
  !!@param idelta,in: dumping factor
  !!@param    eps,in: threshold of calculation value
  !!@param   temp,in: temperature
  use calc_irr_chi
  implicit none
  integer(c_int64_t),intent(in):: Nk,Norb,Nw,Nchi
  integer(c_int64_t),intent(in),dimension(Nk):: qshift
  integer(c_int64_t),intent(in),dimension(Nchi,2):: ol
  real(c_double),intent(in):: temp,eps,idelta
  real(c_double),intent(in),dimension(Norb,Nk):: eig,ffermi
  real(c_double),intent(in),dimension(Nw):: wl
  complex(c_double),intent(in),dimension(Norb,Norb,Nk):: uni
  complex(c_double),intent(out),dimension(Nchi,Nchi,Nw):: chi

  integer(c_int32_t) i
 
  !$omp parallel do private(i)
  wloop: do i=1,Nw
     chi(:,:,i)=calc_chi(Nk,Norb,Nchi,uni,eig,ffermi,ol,temp,qshift,wl(i),idelta,eps)
  end do wloop
  !$omp end parallel do
end subroutine get_chi_irr

subroutine chiq_map(trchis,trchi,uni,eig,ffermi,klist,Smat,ol,temp,ecut,idelta,eps,Nx,Ny,Nk,Norb,Nchi) bind(C)
  !> This function obtains irreducible susceptibility at w=ecut
  !!@param trchis,out: trace value of chi_s
  !!@param  trchi,out: trace value of chi_0
  !!@param     uni,in: unitary matrix
  !!@param     eig,in: energies of bands
  !!@param  ffermi,in: fermi distribute function
  !!@param   klist,in: klist
  !!@param    Smat,in: S-matrix
  !!@param      ol,in: the list of the properties of orbitals at footnote of chi
  !!@param    temp,in: temperature
  !!@param    ecut,in: energy value of cut energy plane
  !!@param  idelta,in: dumping factor
  !!@param     eps,in: threshold of calculation value
  !!@param      Nx,in: The number of kx mesh
  !!@param      Ny,in: The number of ky mesh
  !!@param      Nk,in: The number of k-points
  !!@param    Norb,in: The number of orbitals
  !!@param    Nchi,in: The footnote of chi
  use calc_irr_chi
  use ferror
  implicit none
  integer(c_int64_t),intent(in):: Nx,Ny,Nk,Norb,Nchi
  integer(c_int64_t),intent(in),dimension(Nchi,2):: ol
  real(c_double),intent(in):: ecut,idelta,eps,temp
  real(c_double),intent(in),dimension(3,Nk):: klist
  real(c_double),intent(in),dimension(Norb,Nk):: eig,ffermi
  real(c_double),intent(in),dimension(Nchi,Nchi):: Smat
  complex(c_double),intent(in),dimension(Norb,Norb,Nk):: uni
  complex(c_double),intent(out),dimension(Ny,Nx):: trchis,trchi

  integer(c_int32_t) i,j,l,m,info
  integer(c_int64_t),dimension(Nk):: qshift
  integer(c_int32_t),dimension(Nchi):: ipiv
  real(c_double),dimension(3):: qpoint
  complex(c_double),dimension(Nchi,Nchi):: chi,tmp,tmp2,Smat_c

  Smat_c = Smat

  !$omp parallel
  !$omp workshare
  trchi(:,:)=0.0d0
  trchis(:,:)=0.0d0
  !$omp end workshare
  !$omp do private(j,l,chi,tmp,tmp2,qpoint,qshift,ipiv,info)
  do i=1,Nx
     do j=1,Ny
        qpoint(1)=dble(i-1)/Nx
        qpoint(2)=dble(j-1)/Ny
        qpoint(3)=0.0d0
        call get_qshift(qpoint,klist,qshift,Nk)
        chi(:,:)=calc_chi(Nk,Norb,Nchi,uni,eig,ffermi,ol,temp,qshift,ecut,idelta,eps)
        ! RPA: chi_s = (I - chi0*S)^{-1} * chi0
        tmp2(:,:)=chi(:,:)
        call zgemm('N','N',Nchi,Nchi,Nchi,(-1.0d0,0.0d0),chi,Nchi,Smat_c,Nchi,(0.0d0,0.0d0),tmp,Nchi)
        do l=1,Nchi
           tmp(l,l)=tmp(l,l)+(1.0d0,0.0d0)
        end do
        call zgesv(Nchi,Nchi,tmp,Nchi,ipiv,tmp2,Nchi,info)
        if(info/=0)then; print*,'zgesv failed: info=',info; call ferr_set('RPA chi_s: zgesv failed (singular 1 - chi0 S)'); end if
        !take chis_llmm
        do l=1,Nchi
           if(ol(l,1)==ol(l,2))then
              do m=1,Nchi
                 if(ol(m,1)==ol(m,2))then
                    ! Sum chi_{ll,mm} components (same convention as get_tr_chi)
                    trchis(j,i)=trchis(j,i)+tmp2(m,l)
                    trchi(j,i)=trchi(j,i)+chi(m,l)
                 end if
              end do
           end if
        end do
     end do
  end do
  !$omp end do
  !$omp end parallel
end subroutine chiq_map

subroutine get_chis(chis,chi0,Smat,Nchi,Nw) bind(C)
  !> This function obtain spin susceptibility
  !!@param chis,out: spin susceptibility
  !!@param  chi0,in: irreducible susceptibility
  !!@param  Smat,in: S-matrix
  !!@param  Nchi,in: The footnote of chi
  !!@param    Nw,in: The number of w mesh
  use,intrinsic:: iso_c_binding, only:c_int32_t,c_int64_t,c_double
  use ferror
  implicit none
  integer(c_int64_t),intent(in):: Nchi,Nw
  real(c_double),dimension(Nchi,Nchi):: Smat
  complex(c_double),intent(in),dimension(Nchi,Nchi,Nw):: chi0
  complex(c_double),intent(out),dimension(Nchi,Nchi,Nw):: chis

  integer(c_int32_t) i,l,info
  integer(c_int32_t),dimension(Nchi):: ipiv
  complex(c_double),dimension(Nchi,Nchi):: tmp,Smat_c

  Smat_c = Smat

  !$omp parallel do private(tmp,l,ipiv,info)
  do i=1,Nw
     chis(:,:,i)=chi0(:,:,i)
     call zgemm('N','N',Nchi,Nchi,Nchi,(-1.0d0,0.0d0),chi0(:,:,i),Nchi,Smat_c,Nchi,(0.0d0,0.0d0),tmp,Nchi)
     do l=1,Nchi
        tmp(l,l)=tmp(l,l)+(1.0d0,0.0d0)
     end do
     call zgesv(Nchi,Nchi,tmp,Nchi,ipiv,chis(:,:,i),Nchi,info)
     if(info/=0)then; print*,'zgesv failed: info=',info; call ferr_set('RPA chi_s: zgesv failed (singular 1 - chi0 S)'); end if
  end do
  !$omp end parallel do
end subroutine get_chis

subroutine ckchi_impl(chi,Smat,Cmat,kmap,invk,Nk,Nkall,Nchi,Nw,maxchi0s_out)
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  implicit none
  integer(c_int64_t),intent(in):: Nk,Nkall,Nchi,Nw
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  real(c_double),intent(in),dimension(Nchi,Nchi):: Smat,Cmat
  real(c_double),intent(out):: maxchi0s_out
  complex(c_double),intent(in),dimension(Nk,Nw,Nchi,Nchi):: chi

  integer(c_int32_t) i,info,chisk,chick,chiskall,chickall
  real(c_double) maxchi0s,maxchi0c,maxchi0s2,maxchi0c2
  real(c_double),dimension(2*Nchi):: rwork
  complex(c_double),dimension(Nchi*Nchi*4+1):: work
  complex(c_double),dimension(Nchi):: eigs,eigc
  complex(c_double),dimension(Nchi,Nchi):: chi0s,chi0c,tmp1,tmp2,Smat_c,Cmat_c,chi_tmp

  Smat_c = cmplx(Smat, 0.0d0, kind=c_double)
  Cmat_c = cmplx(Cmat, 0.0d0, kind=c_double)
  maxchi0s2=-1.0d5
  maxchi0c2=-1.0d5
  chisk=1; chick=1; chiskall=1; chickall=1  ! defaults in case no eigenvalue exceeds the initial max
  do i=1,Nk
     chi_tmp = chi(i,1,:,:)
     call zgemm('N','N',Nchi,Nchi,Nchi,(1.0d0,0.0d0),chi_tmp,Nchi,Smat_c,Nchi,(0.0d0,0.0d0),chi0s,Nchi)
     call zgemm('N','N',Nchi,Nchi,Nchi,(-1.0d0,0.0d0),chi_tmp,Nchi,Cmat_c,Nchi,(0.0d0,0.0d0),chi0c,Nchi)
     call zgeev('N','N',Nchi,chi0s,Nchi,eigs,tmp1,Nchi,tmp2,Nchi,work,Nchi*Nchi*4+1,rwork,info)
     call zgeev('N','N',Nchi,chi0c,Nchi,eigc,tmp1,Nchi,tmp2,Nchi,work,Nchi*Nchi*4+1,rwork,info)
     maxchi0s=maxval(dble(eigs))
     maxchi0c=maxval(dble(eigc))
     if(maxchi0s>maxchi0s2)then
        chisk=i
        maxchi0s2=maxchi0s
     end if
     if(maxchi0c>maxchi0c2)then
        chick=i
        maxchi0c2=maxchi0c
     end if
  end do
  do i=1,Nkall !get kmap footnote
     if(invk(2,i)==0)then
        if(invk(1,i)==chisk)chiskall=i
        if(invk(1,i)==chick)chickall=i
     end if
  end do
  print'(A3,3I4,F12.8)','SDW',kmap(:,chiskall),maxchi0s2
  print'(A3,3I4,F12.8)','CDW',kmap(:,chickall),maxchi0c2
  maxchi0s_out=maxchi0s2
end subroutine ckchi_impl

module chi0_bubble
contains
  subroutine get_chi0_conv_mapped(chi,Gk,kmap,invk,olist,temp,Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi) bind(C)
    use, intrinsic :: iso_c_binding, only: c_int32_t,c_int64_t,c_double
    use ferror
    implicit none
    integer(c_int64_t), intent(in) :: Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi
    integer(c_int64_t), intent(in) :: kmap(3,Nkall),invk(3,Nkall),olist(Nchi,2)
    real(c_double), intent(in) :: temp
    complex(c_double), intent(in) :: Gk(Nk,Nw,Norb,Norb)
    complex(c_double), intent(out) :: chi(Nk,Nw,Nchi,Nchi)
    integer(c_int32_t) :: chi_map(Nchi,Nchi,2),irr_chi(Nchi*(Nchi+1)/2,2)

    if (any(olist < 1) .or. any(olist > Norb)) then
       call ferr_set('get_chi0_conv: orbital index outside 1..Norb')
       return
    end if
    call get_chi_map(chi_map,irr_chi,olist,Nchi)
    if (ferr_on()) return
    call get_chi0_conv(chi,Gk,kmap,invk,irr_chi,chi_map,olist,temp,Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  end subroutine get_chi0_conv_mapped
end module chi0_bubble

subroutine get_chi0(chi,Smat,Cmat,Gk,kmap,invk,olist,temp,Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi,maxchi0s_out) bind(C)
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use chi0_bubble, only: get_chi0_conv_mapped
  use ferror, only: ferr_on
  implicit none
  integer(c_int64_t),intent(in):: Nkall,Nk,Nw,Nchi,Norb,Nx,Ny,Nz
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  real(c_double),intent(in):: temp
  real(c_double),intent(in),dimension(Nchi,Nchi):: Smat,Cmat
  complex(c_double),intent(in),dimension(Nk,Nw,Norb,Norb):: Gk
  complex(c_double),intent(out),dimension(Nk,Nw,Nchi,Nchi):: chi
  real(c_double),intent(out):: maxchi0s_out

  call get_chi0_conv_mapped(chi,Gk,kmap,invk,olist,temp,Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  if (ferr_on()) return
  call ckchi_impl(chi,Smat,Cmat,kmap,invk,Nk,Nkall,Nchi,Nw,maxchi0s_out)
end subroutine get_chi0

subroutine get_chi_map(chi_map,irr_chi,olist,Nchi)
  !> This function generate index of exchange symmetry chi1234(q,iw)=chi*4321(q,iw).
  !> This symmetry can use system has no spin dependence and TRS.
  !!@param chi_map,out: mapping list of chi index
  !!@param irr_chi,out: irreducible index of chii
  !!@param    olist,in: orbital index list of chi index
  !!@param     Nchi,in: Number of chi index
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use ferror, only: ferr_set
  implicit none
  integer(c_int64_t),intent(in):: Nchi
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int32_t),intent(out),dimension(Nchi,Nchi,2):: chi_map
  integer(c_int32_t),intent(out),dimension(Nchi*(Nchi+1)/2,2):: irr_chi

  integer(c_int32_t) :: partner(Nchi), l, m
  integer(c_int64_t) :: iter

  ! (l,m) maps to (partner(m),partner(l)), where partner reverses one orbital pair.
  do l = 1, Nchi
     partner(l) = 0
     do m = 1, Nchi
        if (olist(m,1) /= olist(l,2) .or. olist(m,2) /= olist(l,1)) cycle
        if (partner(l) /= 0) then
           call ferr_set('get_chi_map: duplicate orbital pair')
           return
        end if
        partner(l) = m
     end do
     if (partner(l) == 0) then
        call ferr_set('get_chi_map: missing reversed orbital pair')
        return
     end if
  end do

  iter = 0
  do l = 1, Nchi
     do m = 1, Nchi
        chi_map(m,l,1) = partner(l)
        chi_map(m,l,2) = partner(m)
        ! Keep the first in (l,m) traversal order. Equality is a self-partner.
        if (l <= partner(m)) then
           iter = iter + 1
           irr_chi(iter,1) = l
           irr_chi(iter,2) = m
        end if
     end do
  end do
end subroutine get_chi_map

subroutine chi0_threshold(chi,Nk,Nw,Nchi)
  !> Drop the FFT round-off of the convolution (relative cut, see drop_roundoff).
  use numerics, only:drop_roundoff,reverse_index
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double
  implicit none
  integer(c_int64_t),intent(in):: Nk,Nw,Nchi
  complex(c_double),intent(inout),dimension(Nk,Nw,Nchi,Nchi):: chi

  call drop_roundoff(chi,Nk*Nw*Nchi*Nchi)
end subroutine chi0_threshold

subroutine chi0_conv_acc(chi,Gk,kmap,invk,irr_chi,chi_map,olist,temp,coef,&
     Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  !> Accumulate coef * (FFT-convolution bubble of Gk) into chi.
  !> Body of the original get_chi0_conv, made additive (chi += coef*conv) so the
  !> tail-corrected driver can combine conv[G] - conv[G0] + analytic reference
  !> without a second chi-sized work array.  The small-value thresholding is
  !> applied by the callers (chi0_threshold) after the final combination.
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use freq_grid
  implicit none
  integer(c_int64_t),intent(in):: Nw,Norb,Nchi,Nkall,Nk,Nx,Ny,Nz
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  integer(c_int32_t),intent(in),dimension(Nchi,Nchi,2):: chi_map
  integer(c_int32_t),intent(in),dimension(Nchi*(Nchi+1)/2,2):: irr_chi
  real(c_double),intent(in):: temp,coef
  complex(c_double),intent(in),dimension(Nk,Nw,Norb,Norb):: Gk
  complex(c_double),intent(inout),dimension(Nk,Nw,Nchi,Nchi):: chi

  integer(c_int32_t) i,j,k,l,m,n,iorb
  integer(c_int32_t) ii(0:Nx-1),ij(0:Ny-1),ik(0:Nz-1),iw(fg_nt(Nw))
  real(c_double) sg(fg_nt(Nw))   ! reflection sign of a fermionic factor
  integer(c_int64_t) jp,jm
  real(c_double) weight
  complex(c_double),allocatable,dimension(:,:,:,:):: tmp,tmpgk13,tmpgk42

  allocate(tmp(0:Nx-1,0:Ny-1,0:Nz-1,fg_nt(Nw)),tmpgk13(0:Nx-1,0:Ny-1,0:Nz-1,fg_nt(Nw)),&
       tmpgk42(0:Nx-1,0:Ny-1,0:Nz-1,fg_nt(Nw)))
  weight=coef*temp/dble(Nkall)
  call fg_reverse(ii,ij,ik,iw,Nx,Ny,Nz,Nw,sg)
  call fg_plans_init(tmpgk13,tmp,Nx,Ny,Nz,Nw)
  orb_loop:do iorb=1,Nchi*(Nchi+1)/2
     l=irr_chi(iorb,1)
     m=irr_chi(iorb,2)
     !use symmetry G^lm(k,iw)=G^ml(k,-iw) from Hermitian symmetry of Hamiltonian
     !$omp parallel do private(i,jp,jm)
     w_loop_Gk_to_tmp:do j=1,Nw
        jp=fg_pos(FG_FERMION,j)
        jm=fg_neg(FG_FERMION,j,Nw)
        k_loop_Gk_to_tmp:do i=1,Nkall
           if(invk(2,i)==0)then
              !iw
              tmpgk13(kmap(1,i),kmap(2,i),kmap(3,i),jp)=Gk(invk(1,i),j,olist(l,1),olist(m,1)) !G13(k,iw)
              tmpgk42(kmap(1,i),kmap(2,i),kmap(3,i),jp)=Gk(invk(1,i),j,olist(m,2),olist(l,2)) !G42(k,iw)
              !-iw
              tmpgk13(kmap(1,i),kmap(2,i),kmap(3,i),jm)=conjg(Gk(invk(1,i),j,olist(m,1),olist(l,1))) !G13(k,-iw)=G^*31(k,iw)
              tmpgk42(kmap(1,i),kmap(2,i),kmap(3,i),jm)=conjg(Gk(invk(1,i),j,olist(l,2),olist(m,2))) !G42(k,-iw)=G^*24(k,iw)
           else if(invk(2,i)==1)then
              !iw
              tmpgk13(kmap(1,i),kmap(2,i),kmap(3,i),jp)=Gk(invk(1,i),j,olist(m,1),olist(l,1)) !G13(-k,iw)=G^31(k,iw)
              tmpgk42(kmap(1,i),kmap(2,i),kmap(3,i),jp)=Gk(invk(1,i),j,olist(l,2),olist(m,2)) !G42(-k,iw)=G^24(k,iw)
              !-iw
              tmpgk13(kmap(1,i),kmap(2,i),kmap(3,i),jm)=conjg(Gk(invk(1,i),j,olist(l,1),olist(m,1))) !G13(-k,-iw)=G^*13(k,iw)
              tmpgk42(kmap(1,i),kmap(2,i),kmap(3,i),jm)=conjg(Gk(invk(1,i),j,olist(m,2),olist(l,2))) !G42(-k,-iw)=G^*42(k,iw)
           end if
        end do k_loop_Gk_to_tmp
     end do w_loop_Gk_to_tmp
     !$omp end parallel do
     call fg_forward(FG_FERMION,tmpgk13,tmp,Nx,Ny,Nz,Nw)
     call fg_forward(FG_FERMION,tmpgk42,tmp,Nx,Ny,Nz,Nw)
     !calculate G(r)G(-r)
     !$omp parallel do private(i,j,k)
     w_loop_conv:do n=1,int(fg_nt(Nw),c_int32_t)
        z_loop:do k=0,Nz-1
           y_loop:do j=0,Ny-1
              !$omp simd
              x_loop:do i=0,Nx-1
                 tmp(i,j,k,n)=-sg(n)*tmpgk13(i,j,k,n)*tmpgk42(ii(i),ij(j),ik(k),iw(n))
              end do x_loop
              !$omp end simd
           end do y_loop
        end do z_loop
     end do w_loop_conv
     !$omp end parallel do
     call fg_backward(FG_BOSON,tmp,tmpgk13,Nx,Ny,Nz,Nw)
     !$omp parallel do private(i,j,jp)
     w_loop_tmp_to_chi:do j=1,Nw
        jp=fg_pos(FG_BOSON,j)
        k_loop_tmp_to_chi:do i=1,Nkall
           if(invk(2,i)==0)then
              chi(invk(1,i),j,m,l)=chi(invk(1,i),j,m,l)+tmp(kmap(1,i),kmap(2,i),kmap(3,i),jp)*weight
           end if
        end do k_loop_tmp_to_chi
     end do w_loop_tmp_to_chi
     !$omp end parallel do
     chi(:,:,chi_map(m,l,1),chi_map(m,l,2))=conjg(chi(:,:,m,l))
  end do orb_loop
  call fg_plans_free()
end subroutine chi0_conv_acc

subroutine get_chi0_conv(chi,Gk,kmap,invk,irr_chi,chi_map,olist,temp,&
     Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  !> This function obtains chi_0 using convolution (sharp Matsubara cutoff).
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  implicit none
  integer(c_int64_t),intent(in):: Nw,Norb,Nchi,Nkall,Nk,Nx,Ny,Nz
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  integer(c_int32_t),intent(in),dimension(Nchi,Nchi,2):: chi_map
  integer(c_int32_t),intent(in),dimension(Nchi*(Nchi+1)/2,2):: irr_chi
  real(c_double),intent(in):: temp
  complex(c_double),intent(in),dimension(Nk,Nw,Norb,Norb):: Gk
  complex(c_double),intent(out),dimension(Nk,Nw,Nchi,Nchi):: chi

  !$omp parallel workshare
  chi(:,:,:,:)=(0.0d0,0.0d0)
  !$omp end parallel workshare
  call chi0_conv_acc(chi,Gk,kmap,invk,irr_chi,chi_map,olist,temp,1.0d0,&
       Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  call chi0_threshold(chi,Nk,Nw,Nchi)
end subroutine get_chi0_conv

subroutine chi0_ref_tau(chi,eig,uni,mu,kmap,invk,irr_chi,chi_map,olist,temp,&
     Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  !> Accumulate into chi the ANALYTIC reference bubble chi0[G0,G0](q,i nu_m).
  !>
  !> The non-interacting particle-hole bubble is evaluated through the exact
  !> imaginary-time product
  !>     chi0(q,tau) = -(1/N) sum_k G0(k+q,tau) G0(k,-tau)
  !> with G0(k,tau) built analytically per band (no Matsubara truncation), the
  !> k-convolution done by batched spatial FFT and the bosonic tau -> i nu_m
  !> transform by DFT on the uniform tau grid (M = 2*Nw points).
  !>
  !> Companion of chi0_conv_acc inside chi0_tail_impl:
  !>     chi0 = conv[G] - conv[G0] + (this reference)
  !> By bilinearity the FFT then only ever sees the fast-decaying residual
  !> (G-G0 ~ 1/w^2), removing the O(1/Nw) sharp-cutoff tail error of the plain
  !> convolution (residual O(1/Nw^2)).
  !>
  !> tau=0 jump handling: for orbital pairs with a nonzero equal-time
  !> commutator the bubble chi0(tau) has a step at tau=0 (the 1/(i nu)
  !> high-frequency component of chi0).  The jump J(q) is computed analytically
  !> from the free density matrix and handled by the sawtooth trick: the DFT
  !> of J*(1/2 - tau/beta) is replaced by its exact transform -J/(i nu_m).
  !> The jump of G0 itself is sum_n u_n u_n^dagger = S(k)^-1, the identity for an
  !> orthonormal basis but k dependent for a non-orthogonal one (MLO, with
  !> S-orthonormal u_n), so J(q) is a k-convolution of S^-1 and rho.
  !>
  !> Assumes TRS without SOC (H(-k) = H(k)^*), the same restriction as
  !> get_chi0_conv / gen_irr_k_TRS.
  use constant
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use freq_grid, only:fg_uniform
  use ferror
  implicit none
  integer(c_int64_t),intent(in):: Nw,Norb,Nchi,Nkall,Nk,Nx,Ny,Nz
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  integer(c_int32_t),intent(in),dimension(Nchi,Nchi,2):: chi_map
  integer(c_int32_t),intent(in),dimension(Nchi*(Nchi+1)/2,2):: irr_chi
  real(c_double),intent(in):: temp,mu
  real(c_double),intent(in),dimension(Norb,Nk):: eig
  complex(c_double),intent(in),dimension(Norb,Norb,Nk):: uni
  complex(c_double),intent(inout),dimension(Nk,Nw,Nchi,Nchi):: chi

  integer(c_int32_t) i,j,k,l,m,n,s,iorb,kk,M32,a13,b13,a42,b42
  integer(c_int32_t) ii(0:Nx-1),ij(0:Ny-1),ik(0:Nz-1)
  real(c_double) beta,dtau,xi,tau,fn,weight,nu
  complex(c_double) zsumA,zsumB,ph
  complex(c_double) g0jump13,dens13,g0jump42,dens42   ! G0(0-)-G0(0+) = S^-1 and G0(0-) = rho, elements 13 / 42
  real(c_double),allocatable:: gp(:,:,:),gm(:,:,:),ff(:,:)
  complex(c_double),allocatable:: U13(:,:),U42(:,:)
  complex(c_double),allocatable:: chi_jump(:)   ! tau=0 jump chi0(q,0+)-chi0(q,0-) of the pair, on the irreducible q
  complex(c_double),dimension(Nw):: sawc
  complex(c_double),allocatable,dimension(:,:,:,:):: tmpA,tmpB,tmp

  if(.not.fg_uniform())then
     print'(A)','ERROR(chi0_ref_tau): the chi0 tail correction is for the uniform Matsubara grid only (sw_tail)'
     call ferr_set('chi0_ref_tau: the chi0 tail correction (sw_tail) is for the uniform Matsubara grid only')
     return
  end if
  allocate(tmpA(0:Nx-1,0:Ny-1,0:Nz-1,2*Nw),tmpB(0:Nx-1,0:Ny-1,0:Nz-1,2*Nw),tmp(0:Nx-1,0:Ny-1,0:Nz-1,2*Nw))
  M32=int(2*Nw,c_int32_t)
  beta=1.0d0/temp
  dtau=beta/dble(M32)
  weight=1.0d0/(temp*dble(Nkall))

  ii(0)=0
  ij(0)=0
  ik(0)=0
  do i=1,Nx-1
     ii(i)=Nx-i
  end do
  do i=1,Ny-1
     ij(i)=Ny-i
  end do
  do i=1,Nz-1
     ik(i)=Nz-i
  end do

  ! --- stable analytic band kernels on the tau grid ------------------------
  ! gp(s,n,k) = g_n(k, tau_{s-1}) = -e^{-xi tau}(1-f)   (0 <= tau < beta)
  ! gm(s,n,k) = g_n(k,-tau_{s-1}) = +e^{ xi tau} f
  allocate(gp(2*Nw,Norb,Nk),gm(2*Nw,Norb,Nk),ff(Norb,Nk))
  !$omp parallel do private(n,s,xi,tau,fn)
  do i=1,Nk
     do n=1,Norb
        xi=eig(n,i)-mu
        if(xi>=0.0d0)then
           fn=exp(-beta*xi)/(1.0d0+exp(-beta*xi))
        else
           fn=1.0d0/(1.0d0+exp(beta*xi))
        end if
        ff(n,i)=fn
        do s=1,M32
           tau=dble(s-1)*dtau
           if(xi>=0.0d0)then
              gp(s,n,i)=-exp(-xi*tau)/(1.0d0+exp(-beta*xi))
              gm(s,n,i)= exp(-xi*(beta-tau))/(1.0d0+exp(-beta*xi))
           else
              gp(s,n,i)=-exp(xi*(beta-tau))/(1.0d0+exp(beta*xi))
              gm(s,n,i)= exp(xi*tau)/(1.0d0+exp(beta*xi))
           end if
        end do
     end do
  end do
  !$omp end parallel do

  ! --- sawtooth: exact transform minus its rectangle-rule DFT --------------
  ! saw(tau) = 1/2 - tau/beta carries the unit tau=0 jump; exact coefficients
  ! are -1/(i nu_m) (0 at nu=0).  sawc = exact - numeric replaces the poorly
  ! converging jump part of the sampled bubble by its analytic value.
  do j=1,Nw
     if(j==1)then
        sawc(j)=(0.0d0,0.0d0)
     else
        nu=2.0d0*pi*dble(j-1)*temp
        sawc(j)=cmplx(0.0d0,1.0d0/nu,kind=c_double)
     end if
     do s=0,M32-1
        ph=exp(cmplx(0.0d0,2.0d0*pi*dble(j-1)*dble(s)/dble(M32),kind=c_double))
        sawc(j)=sawc(j)-dtau*ph*(0.5d0-dble(s)/dble(M32))
     end do
  end do

  allocate(U13(Norb,Nk),U42(Norb,Nk),chi_jump(Nk))
  call init_fft_plans(tmpA,tmp,Nx,Ny,Nz,2*Nw)
  orb_loop:do iorb=1,Nchi*(Nchi+1)/2
     l=irr_chi(iorb,1)
     m=irr_chi(iorb,2)
     a13=int(olist(l,1),c_int32_t)  ! G13 = G0_{a13,b13}(k+q, tau)
     b13=int(olist(m,1),c_int32_t)
     a42=int(olist(m,2),c_int32_t)  ! G42 = G0_{a42,b42}(k, -tau)
     b42=int(olist(l,2),c_int32_t)
     !$omp parallel do private(n)
     do i=1,Nk
        do n=1,Norb
           U13(n,i)=uni(a13,n,i)*conjg(uni(b13,n,i))
           U42(n,i)=uni(a42,n,i)*conjg(uni(b42,n,i))
        end do
     end do
     !$omp end parallel do
     ! tau=0 jump of this pair, chi0(q,0+) - chi0(q,0-):
     !   J(q) = (1/N) sum_k [Sinv_13(k+q) rho_42(k) - rho_13(k+q) Sinv_42(k)]
     ! with G0(k,0-) - G0(k,0+) = Sinv(k) = sum_n u_n u_n^dagger and G0(k,0-) = rho(k) = sum_n u_n f_n u_n^dagger;
     ! for an orthonormal basis Sinv = 1 and J = delta_13 rhobar_42 - delta_42 rhobar_13 for every q.
     ! Slices 1, 2 of tmpA / tmpB hold the k+q / k factors of the two terms.
     !$omp parallel do private(i,kk,g0jump13,dens13,g0jump42,dens42)
     do i=1,Nkall
        kk=int(invk(1,i),c_int32_t)
        g0jump13=sum(U13(:,kk)); dens13=sum(U13(:,kk)*ff(:,kk))
        g0jump42=sum(U42(:,kk)); dens42=sum(U42(:,kk)*ff(:,kk))
        if(invk(2,i)==1)then   ! G0(-k) = G0(k)^T (TRS)
           g0jump13=conjg(g0jump13); dens13=conjg(dens13); g0jump42=conjg(g0jump42); dens42=conjg(dens42)
        end if
        tmpA(kmap(1,i),kmap(2,i),kmap(3,i),1)=g0jump13
        tmpA(kmap(1,i),kmap(2,i),kmap(3,i),2)=dens13
        tmpB(kmap(1,i),kmap(2,i),kmap(3,i),1)=dens42
        tmpB(kmap(1,i),kmap(2,i),kmap(3,i),2)=g0jump42
     end do
     !$omp end parallel do
     call fft3d_batch(tmpA,tmp,Nx,Ny,Nz,2_c_int64_t,.true.)
     call fft3d_batch(tmpB,tmp,Nx,Ny,Nz,2_c_int64_t,.true.)
     !$omp parallel do private(i,j)
     do k=0,Nz-1
        do j=0,Ny-1
           do i=0,Nx-1
              tmp(i,j,k,1)=(tmpA(i,j,k,1)*tmpB(ii(i),ij(j),ik(k),1)&
                   -tmpA(i,j,k,2)*tmpB(ii(i),ij(j),ik(k),2))/dble(Nkall)
           end do
        end do
     end do
     !$omp end parallel do
     call fft3d_batch(tmp,tmpA,Nx,Ny,Nz,1_c_int64_t,.false.)   ! J(q) in tmp(:,:,:,1)
     do i=1,Nkall
        if(invk(2,i)==0)chi_jump(invk(1,i))=tmp(kmap(1,i),kmap(2,i),kmap(3,i),1)
     end do
     ! full-grid tau kernels; G0(-k,tau) = G0(k,tau)^T (TRS) -> conj(U) coefficients
     !$omp parallel do private(i,kk,n,zsumA,zsumB)
     do s=1,M32
        do i=1,Nkall
           kk=int(invk(1,i),c_int32_t)
           zsumA=(0.0d0,0.0d0)
           zsumB=(0.0d0,0.0d0)
           if(invk(2,i)==0)then
              do n=1,Norb
                 zsumA=zsumA+U13(n,kk)*gp(s,n,kk)
                 zsumB=zsumB+U42(n,kk)*gm(s,n,kk)
              end do
           else if(invk(2,i)==1)then
              do n=1,Norb
                 zsumA=zsumA+conjg(U13(n,kk))*gp(s,n,kk)
                 zsumB=zsumB+conjg(U42(n,kk))*gm(s,n,kk)
              end do
           end if
           tmpA(kmap(1,i),kmap(2,i),kmap(3,i),s)=zsumA
           tmpB(kmap(1,i),kmap(2,i),kmap(3,i),s)=zsumB
        end do
     end do
     !$omp end parallel do
     ! spatial-only FFT (tau axis untouched), product with spatial reversal,
     ! then one 4D backward = spatial q-transform + bosonic tau -> nu DFT
     call fft3d_batch(tmpA,tmp,Nx,Ny,Nz,2*Nw,.true.)
     call fft3d_batch(tmpB,tmp,Nx,Ny,Nz,2*Nw,.true.)
     !$omp parallel do private(i,j,k)
     do s=1,M32
        do k=0,Nz-1
           do j=0,Ny-1
              !$omp simd
              do i=0,Nx-1
                 tmp(i,j,k,s)=-tmpA(i,j,k,s)*tmpB(ii(i),ij(j),ik(k),s)
              end do
              !$omp end simd
           end do
        end do
     end do
     !$omp end parallel do
     call FFT(tmp,tmpB,Nx,Ny,Nz,2*Nw,.false.)
     !$omp parallel do private(i,j)
     do j=1,Nw
        do i=1,Nkall
           if(invk(2,i)==0)then
              chi(invk(1,i),j,m,l)=chi(invk(1,i),j,m,l)&
                   +tmp(kmap(1,i),kmap(2,i),kmap(3,i),j)*weight+chi_jump(invk(1,i))*sawc(j)
           end if
        end do
     end do
     !$omp end parallel do
     chi(:,:,chi_map(m,l,1),chi_map(m,l,2))=conjg(chi(:,:,m,l))
  end do orb_loop
  call destroy_fft_plans()
  deallocate(U13,U42,chi_jump,gp,gm,ff)
end subroutine chi0_ref_tau

subroutine chi0_tail_impl(chi,Gk,eig,uni,mu,kmap,invk,irr_chi,chi_map,olist,temp,&
     Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  !> Tail-corrected chi0: chi0 = conv[G] - conv[G0] + chi0_ref[G0].
  !> By bilinearity of the bubble the FFT convolution only acts on terms
  !> containing dG = G - G0 (decaying like 1/w^2 or faster), while the slowly
  !> decaying 1/(iw) reference part is evaluated analytically in imaginary time
  !> (chi0_ref_tau).  Sharp-cutoff error: O(1/Nw) -> O(1/Nw^2).
  !> G0 is built from (eig, uni) at the SAME chemical potential mu as Gk so the
  !> 1/(iw) coefficients cancel exactly.
  !> On the IR grid there is no frequency cutoff to correct (the basis holds the
  !> 1/(iw) tail as the tau=0 jump), so this is the plain convolution there.
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use freq_grid, only:fg_uniform
  implicit none
  integer(c_int64_t),intent(in):: Nw,Norb,Nchi,Nkall,Nk,Nx,Ny,Nz
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  integer(c_int32_t),intent(in),dimension(Nchi,Nchi,2):: chi_map
  integer(c_int32_t),intent(in),dimension(Nchi*(Nchi+1)/2,2):: irr_chi
  real(c_double),intent(in):: temp,mu
  real(c_double),intent(in),dimension(Norb,Nk):: eig
  complex(c_double),intent(in),dimension(Norb,Norb,Nk):: uni
  complex(c_double),intent(in),dimension(Nk,Nw,Norb,Norb):: Gk
  complex(c_double),intent(out),dimension(Nk,Nw,Nchi,Nchi):: chi

  complex(c_double),allocatable:: G0(:,:,:,:)

  !$omp parallel workshare
  chi(:,:,:,:)=(0.0d0,0.0d0)
  !$omp end parallel workshare
  call chi0_conv_acc(chi,Gk,kmap,invk,irr_chi,chi_map,olist,temp,1.0d0,&
       Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  if(.not.fg_uniform())then
     call chi0_threshold(chi,Nk,Nw,Nchi)
     return
  end if
  allocate(G0(Nk,Nw,Norb,Norb))
  !$omp parallel workshare
  G0(:,:,:,:)=(0.0d0,0.0d0)
  !$omp end parallel workshare
  call gen_green0(G0,eig,uni,mu,temp,Nk,Nw,Norb)
  call chi0_conv_acc(chi,G0,kmap,invk,irr_chi,chi_map,olist,temp,-1.0d0,&
       Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  deallocate(G0)
  call chi0_ref_tau(chi,eig,uni,mu,kmap,invk,irr_chi,chi_map,olist,temp,&
       Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  call chi0_threshold(chi,Nk,Nw,Nchi)
end subroutine chi0_tail_impl

subroutine get_chi0_tail(chi,Smat,Cmat,Gk,eig,uni,kmap,invk,olist,mu,temp,&
     Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi,maxchi0s_out) bind(C)
  !> Tail-corrected variant of get_chi0 (see chi0_tail_impl); needs the band
  !> data (eig, uni) and the chemical potential of Gk in addition.
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use ferror, only: ferr_on
  implicit none
  integer(c_int64_t),intent(in):: Nkall,Nk,Nw,Nchi,Norb,Nx,Ny,Nz
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: kmap,invk
  real(c_double),intent(in):: temp,mu
  real(c_double),intent(in),dimension(Nchi,Nchi):: Smat,Cmat
  real(c_double),intent(in),dimension(Norb,Nk):: eig
  complex(c_double),intent(in),dimension(Norb,Norb,Nk):: uni
  complex(c_double),intent(in),dimension(Nk,Nw,Norb,Norb):: Gk
  complex(c_double),intent(out),dimension(Nk,Nw,Nchi,Nchi):: chi
  real(c_double),intent(out):: maxchi0s_out

  integer(c_int32_t),dimension(Nchi,Nchi,2)::chi_map
  integer(c_int32_t),dimension(Nchi*(Nchi+1)/2,2)::irr_chi

  call get_chi_map(chi_map,irr_chi,olist,Nchi)
  if (ferr_on()) return
  call chi0_tail_impl(chi,Gk,eig,uni,mu,kmap,invk,irr_chi,chi_map,olist,temp,&
       Nx,Ny,Nz,Nw,Nk,Nkall,Norb,Nchi)
  call ckchi_impl(chi,Smat,Cmat,kmap,invk,Nk,Nkall,Nchi,Nw,maxchi0s_out)
end subroutine get_chi0_tail

subroutine get_chi0_sum(chi,Gk,klist,invk,irr_chi,chi_map,olist,temp,Nw,Nk,Nkall,Norb,Nchi) bind(C)
  !> It obtains chi_0 using summation. Its cost is O(Nk^2), so it is heavy. You should use get_chi0_conv.
  use,intrinsic:: iso_c_binding, only:c_int64_t,c_double,c_int32_t
  use freq_grid, only:fg_uniform
  use ferror
  implicit none
  integer(c_int64_t),intent(in):: Nw,Norb,Nchi,Nk,Nkall
  integer(c_int64_t),intent(in),dimension(Nchi,2):: olist
  integer(c_int64_t),intent(in),dimension(3,Nkall):: invk
  integer(c_int32_t),intent(in),dimension(Nchi,Nchi,2):: chi_map
  integer(c_int32_t),intent(in),dimension(Nchi*(Nchi+1)/2,2):: irr_chi
  real(c_double),intent(in),dimension(3,Nkall):: klist
  real(c_double),intent(in):: temp
  complex(c_double),intent(in),dimension(Nk,Nw,Norb,Norb):: Gk
  complex(c_double),intent(out),dimension(Nk,Nw,Nchi,Nchi):: chi

  integer(c_int32_t) i,j,l,m,iq,iw,iorb
  integer(c_int32_t),dimension(2*Nw):: wshift
  integer(c_int64_t),allocatable,dimension(:):: qshift
  real(c_double) weight
  complex(c_double),allocatable,dimension(:,:):: tmpgk13,tmpgk42

  if(.not.fg_uniform())then
     print'(A)','ERROR(get_chi0_sum): the direct-sum reference chi0 is for the uniform Matsubara grid only'
     call ferr_set('get_chi0_sum: the direct-sum reference chi0 is for the uniform Matsubara grid only')
     return
  end if
  allocate(qshift(Nkall),tmpgk13(Nkall,2*Nw),tmpgk42(Nkall,2*Nw))
  !$omp parallel workshare
  chi(:,:,:,:)=0.0d0
  !$omp end parallel workshare

  weight=temp/dble(Nkall)
  orb_loop:do iorb=1,Nchi*(Nchi+1)/2
     l=irr_chi(iorb,1)
     m=irr_chi(iorb,2)
     ! Gk is stored on the irreducible wedge only, so it must be indexed with invk(1,i),
     ! never with the full-BZ index i.  The expansion below is the same one chi0_conv_acc
     ! uses: G(k,-iw)=G(k,iw)^dagger (Hermitian H) and G(-k,iw)=G(k,iw)^T (TRS).
     !$omp parallel do private(i)
     do j=1,Nw
        do i=1,Nkall
           if(invk(2,i)==0)then
              tmpgk13(i,j)=Gk(invk(1,i),j,olist(l,1),olist(m,1)) !G13(k,iw)
              tmpgk42(i,j)=Gk(invk(1,i),j,olist(m,2),olist(l,2)) !G42(k,iw)
              tmpgk13(i,2*Nw-j+1)=conjg(Gk(invk(1,i),j,olist(m,1),olist(l,1))) !G13(k,-iw)=G^*31(k,iw)
              tmpgk42(i,2*Nw-j+1)=conjg(Gk(invk(1,i),j,olist(l,2),olist(m,2))) !G42(k,-iw)=G^*24(k,iw)
           else if(invk(2,i)==1)then
              tmpgk13(i,j)=Gk(invk(1,i),j,olist(m,1),olist(l,1)) !G13(-k,iw)=G^31(k,iw)
              tmpgk42(i,j)=Gk(invk(1,i),j,olist(l,2),olist(m,2)) !G42(-k,iw)=G^24(k,iw)
              tmpgk13(i,2*Nw-j+1)=conjg(Gk(invk(1,i),j,olist(l,1),olist(m,1))) !G13(-k,-iw)=G^*13(k,iw)
              tmpgk42(i,2*Nw-j+1)=conjg(Gk(invk(1,i),j,olist(m,2),olist(l,2))) !G42(-k,-iw)=G^*42(k,iw)
           end if
        end do
     end do
     !$omp end parallel do
     wloop: do iw=1,Nw
        wl_loop: do j=1,2*Nw
           wshift(j)=mod(j+iw-1,2*Nw)
           if(wshift(j)==0)then
              wshift(j)=2*Nw
           end if
        end do wl_loop
        qloop: do iq=1,Nkall
           if(invk(2,iq)==0)then
              call get_qshift(klist(:,iq),klist,qshift,Nkall)
              !$omp parallel do private(i) reduction(+: chi)
              wloop2: do j=1,2*Nw
                 !$omp simd
                 kloop: do i=1,Nkall
                    ! chi0(q,i nu) = -sum_{k,iw} G13(k+q,iw+i nu) G42(k,iw): the q/nu shift
                    ! goes on G13, matching chi0_conv_acc
                    chi(invk(1,iq),iw,m,l)=chi(invk(1,iq),iw,m,l)-tmpgk13(qshift(i),wshift(j))*tmpgk42(i,j)
                 end do kloop
                 !$omp end simd
              end do wloop2
              !$omp end parallel do
           end if
        end do qloop
     end do wloop
     chi(:,:,chi_map(m,l,1),chi_map(m,l,2))=conjg(chi(:,:,m,l))
  end do orb_loop
  chi(:,:,:,:)=chi(:,:,:,:)*weight
end subroutine get_chi0_sum