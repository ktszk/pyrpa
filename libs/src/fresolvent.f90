! Streaming resolvents. In the C-order view the orbital matrices are
! transposed, which commutes with inversion and leaves Tr(SG) unchanged.
module streamed_resolvents
  use,intrinsic:: iso_c_binding, only: c_int64_t,c_double
  use ferror
  implicit none
  interface
     subroutine calc_tmat_cpa(next,gloc,sig,va,vb,x,n) bind(c)
       import c_int64_t,c_double
       integer(c_int64_t), intent(in) :: n
       real(c_double), intent(in) :: x
       complex(c_double), intent(in) :: gloc(n,n),sig(n,n),va(n,n),vb(n,n)
       complex(c_double), intent(out) :: next(n,n)
     end subroutine
  end interface
contains
  subroutine invert(a,n,info)
    integer(c_int64_t), intent(in) :: n
    complex(c_double), intent(inout) :: a(n,n)
    integer, intent(out) :: info
    integer :: piv(n),m
    complex(c_double) :: work(n*n)
    m=int(n)
    call zgetrf(m,m,a,m,piv,info)
    if(info==0) call zgetri(m,a,m,piv,work,m*m,info)
  end subroutine

  subroutine cpa_overlap(sig,h,s,va,vb,z,x,pp,tol,limit,n,nk,nw,status) bind(c)
    integer(c_int64_t), value :: n,nk,nw,limit
    real(c_double), value :: x,pp,tol
    complex(c_double), intent(in) :: h(n,n,nk),s(n,n,nk),va(n,n),vb(n,n),z(nw)
    complex(c_double), intent(inout) :: sig(n,n,nw)
    integer(c_int64_t), intent(out) :: status(nw)
    integer(c_int64_t) :: iw,it,k
    integer :: info
    complex(c_double) :: a(n,n),gloc(n,n),next(n,n)
    real(c_double) :: err
    status=1
    !$omp parallel do private(it,k,info,a,gloc,next,err) schedule(dynamic)
    frequencies: do iw=1,nw
       do it=1,limit
          gloc=0
          do k=1,nk
             a=z(iw)*s(:,:,k)-h(:,:,k)-sig(:,:,iw)
             call invert(a,n,info)
             if(info/=0)then
                status(iw)=-1
                cycle frequencies
             end if
             gloc=gloc+a
          end do
          gloc=gloc/nk
          ! delta (1-G delta)^-1 = (1-delta G)^-1 delta, also in transposed layout.
          call calc_tmat_cpa(next,gloc,sig(:,:,iw),va,vb,x,n)
          if(ferr_on()) cycle frequencies
          next=next-sig(:,:,iw)
          err=sqrt(sum(abs(next)**2))
          sig(:,:,iw)=sig(:,:,iw)+pp*next
          if(err<tol)then
             status(iw)=0
             exit
          end if
       end do
    end do frequencies
    !$omp end parallel do
  end subroutine

  subroutine spectral_trace(out,h,s,sig,z,n,nk,nw,ns,failed) bind(c)
    integer(c_int64_t), value :: n,nk,nw,ns
    complex(c_double), intent(in) :: h(n,n,nk),s(n,n,ns),sig(n,n,nw),z(nw)
    real(c_double), intent(out) :: out(nw,nk)
    integer(c_int64_t), intent(out) :: failed(1)
    integer(c_int64_t) :: iw,k,i,j,sk,nfail
    integer :: info
    complex(c_double) :: a(n,n),tr
    nfail=0
    !$omp parallel do collapse(2) private(i,j,sk,info,a,tr) reduction(+:nfail)
    do k=1,nk
       do iw=1,nw
          sk=min(k,ns) ! a single identity matrix for the orthogonal case
          a=z(iw)*s(:,:,sk)-h(:,:,k)-sig(:,:,iw)
          call invert(a,n,info)
          tr=0
          if(info==0)then
             do j=1,n
                do i=1,n
                   tr=tr+s(i,j,sk)*a(j,i)
                end do
             end do
          else
             nfail=nfail+1
          end if
          out(iw,k)=-aimag(tr)/acos(-1d0)
       end do
    end do
    failed(1)=nfail
  end subroutine

  subroutine sampled_green(out,h,s,sig,z,n,nk,nw,ns,failed) bind(c)
    integer(c_int64_t), value :: n,nk,nw,ns
    complex(c_double), intent(in) :: h(n,n,nk),s(n,n,ns),sig(nk,nw,n,n),z(nw)
    complex(c_double), intent(out) :: out(nk,nw,n,n)
    integer(c_int64_t), intent(out) :: failed(1)
    integer(c_int64_t) :: iw,k,nfail
    integer :: info
    complex(c_double) :: a(n,n)
    nfail=0
    !$omp parallel do collapse(2) private(info,a) reduction(+:nfail)
    do iw=1,nw
       do k=1,nk
          a=z(iw)*s(:,:,min(k,ns))-h(:,:,k)-sig(k,iw,:,:)
          call invert(a,n,info)
          if(info/=0) nfail=nfail+1
          out(k,iw,:,:)=a
       end do
    end do
    failed(1)=nfail
  end subroutine
end module
