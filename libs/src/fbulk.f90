! Homogeneous Eilenberger equations. Work arrays scale with Nw + Nfs.
module bulk_eilenberger
  use,intrinsic:: iso_c_binding, only: c_int64_t,c_double
  implicit none
  ! Grid size (FS points x frequencies) from which the propagator loops run in
  ! parallel. One evaluation costs ~30 ns (complex sqrt and divisions), so 4096
  ! points amortize the fork/join cost; the surface reference (180 x 159) is above it.
  integer(c_int64_t), parameter :: omp_min_points=4096
contains
  subroutine bulk_gap_native(d,a,w,om,nf,nw,t,lambda,eps,limit,mix) bind(c)
    integer(c_int64_t), value :: nf,nw,limit
    real(c_double), value :: t,lambda,eps,mix
    real(c_double), intent(inout) :: d
    real(c_double), intent(in) :: a(nf),w(nf),om(nw) ! a=|phi|^2
    real(c_double) :: next,part,by_freq(nw)
    integer(c_int64_t) :: i,j,it

    do it=1,limit
       ! Fixed summation order across thread counts.
       !$omp parallel do if(nw*nf>=65536) private(i,part)
       do j=1,nw
          part=0
          !$omp simd reduction(+:part)
          do i=1,nf
             part=part+w(i)*a(i)/sqrt(om(j)**2+a(i)*d**2)
          end do
          by_freq(j)=part
       end do
       next=sum(by_freq)*d*lambda*2*t
       if(next<=0 .or. abs(next-d)<eps*max(next,eps))then
          d=max(next,0d0)
          return
       end if
       d=(1-mix)*d+mix*next
    end do
  end subroutine

  subroutine superfluid_native(fac,d2,om,nf,nw,t) bind(c)
    integer(c_int64_t), value :: nf,nw
    real(c_double), value :: t
    real(c_double), intent(in) :: d2(nf),om(nw)
    real(c_double), intent(out) :: fac(nf)
    real(c_double) :: part,r2
    integer(c_int64_t) :: i,j
    !$omp parallel do if(nw*nf>=65536) private(j,part,r2)
    do i=1,nf
       part=0
       !$omp simd reduction(+:part) private(r2)
       do j=1,nw
          r2=om(j)**2+d2(i)
          part=part+d2(i)/(r2*sqrt(r2))
       end do
       fac(i)=2*t*part
    end do
  end subroutine

  pure subroutine propagator(om,d,riccati,g,f)
    ! Module procedures of the shared library are exported, so ifx keeps this call
    ! (through the PLT, once per element) unless inlining is forced.
    !DIR$ ATTRIBUTES FORCEINLINE :: propagator
    complex(c_double), intent(in) :: om,d
    logical, intent(in) :: riccati
    complex(c_double), intent(out) :: g,f
    complex(c_double) :: r,a,b
    r=sqrt(om*om+d*conjg(d))
    if(.not.riccati)then
       g=om/r
       f=d/r
    else if(abs(d)>0)then
       a=(r-om)/conjg(d)
       b=(r-om)/d
       g=(1-a*b)/(1+a*b)
       f=2*a/(1+a*b)
    else
       g=1
       f=0
    end if
  end subroutine

  ! Iterate all frequencies together, retaining the global max-error stopping rule.
  subroutine impurity_fields(wt,sf,om,d,w,rate,c,riccati,eps,limit)
    complex(c_double), intent(in) :: om(:),d(:)
    real(c_double), intent(in) :: w(:),rate,c,eps
    logical, intent(in) :: riccati
    integer(c_int64_t), intent(in) :: limit
    complex(c_double), intent(inout) :: wt(:),sf(:)
    complex(c_double) :: g,f,ag,af,pref,wn,fn
    real(c_double) :: err
    integer(c_int64_t) :: i,j,it
    if(rate==0) return
    do it=1,limit
       err=0
       !$omp parallel do if(size(om,kind=c_int64_t)*size(d)>=omp_min_points) private(i,g,f,ag,af,pref,wn,fn) reduction(max:err)
       do j=1,size(om)
          ag=0
          af=0
          do i=1,size(d)
             call propagator(wt(j),d(i)+sf(j),riccati,g,f)
             ag=ag+w(i)*g
             af=af+w(i)*f
          end do
          pref=rate*(c*c+1)/(c*c+ag*ag+af*conjg(af))
          wn=om(j)+pref*ag
          fn=pref*af
          err=max(err,abs(wn-wt(j)),abs(fn-sf(j)))
          wt(j)=wn
          sf(j)=fn
       end do
       if(err<eps) exit
    end do
  end subroutine

  ! Real zero-field normalization probe for Tc. Keep the global stopping rule
  ! of impurity_fields and contract <phi f> without storing g and f on the mesh.
  subroutine impurity_probe(projected,om,phi,w,nf,nw,rate,c,probe,eps,limit) bind(c)
    integer(c_int64_t), value :: nf,nw,limit
    real(c_double), value :: rate,c,probe,eps
    real(c_double), intent(in) :: om(nw),phi(nf),w(nf)
    real(c_double), intent(out) :: projected
    real(c_double) :: wt(nw),sf(nw),d(nf),by_freq(nw)
    real(c_double) :: ag,af,x,rinv,pref,wn,fn,err,part
    integer(c_int64_t) :: i,j,it

    d=probe*phi
    wt=om
    sf=0
    do it=1,limit
       err=0
       !$omp parallel do if(nf*nw>=omp_min_points) private(i,ag,af,x,rinv,pref,wn,fn) reduction(max:err)
       do j=1,nw
          ag=0
          af=0
          !$omp simd private(x,rinv) reduction(+:ag,af)
          do i=1,nf
             x=d(i)+sf(j)
             rinv=1d0/sqrt(wt(j)**2+x*x)
             ag=ag+w(i)*wt(j)*rinv
             af=af+w(i)*x*rinv
          end do
          pref=rate*(c*c+1)/(c*c+ag*ag+af*af)
          wn=om(j)+pref*ag
          fn=pref*af
          err=max(err,abs(wn-wt(j)),abs(fn-sf(j)))
          wt(j)=wn
          sf(j)=fn
       end do
       if(err<eps) exit
    end do
    !$omp parallel do if(nf*nw>=omp_min_points) private(i,x,part)
    do j=1,nw
       part=0
       !$omp simd reduction(+:part) private(x)
       do i=1,nf
          x=d(i)+sf(j)
          part=part+w(i)*phi(i)*x/sqrt(wt(j)**2+x*x)
       end do
       by_freq(j)=part
    end do
    projected=sum(by_freq)
  end subroutine

  subroutine uniform_gf(g,f,om,d,w,nf,nw,rate,c,method,eps,limit) bind(c)
    integer(c_int64_t), value :: nf,nw,method,limit
    real(c_double), value :: rate,c,eps
    real(c_double), intent(in) :: w(nf)
    complex(c_double), intent(in) :: om(nw),d(nf)
    complex(c_double), intent(out) :: g(nw,nf),f(nw,nf)
    complex(c_double) :: wt(nw),sf(nw)
    integer(c_int64_t) :: i,j
    wt=om
    sf=0
    call impurity_fields(wt,sf,om,d,w,rate,c,method/=0,eps,limit)
    !$omp parallel do if(nf*nw>=omp_min_points) private(j)
    do i=1,nf
       do j=1,nw
          call propagator(wt(j),d(i)+sf(j),method/=0,g(j,i),f(j,i))
       end do
    end do
  end subroutine

  subroutine uniform_gap(d,om,phi,w,nf,nw,rate,c,method,eps,limit,t,lambda,mix,warm) bind(c)
    integer(c_int64_t), value :: warm
    integer(c_int64_t), value :: nf,nw,method,limit
    real(c_double), value :: rate,c,eps,t,lambda,mix
    real(c_double), intent(inout) :: d
    real(c_double), intent(in) :: w(nf)
    complex(c_double), intent(in) :: om(nw),phi(nf)
    complex(c_double) :: wt(nw),sf(nw),delta(nf),g,f
    real(c_double) :: next,part,by_freq(nw)
    integer(c_int64_t) :: i,j,it
    do it=1,limit
       delta=d*phi
       if(it==1 .or. warm==0)then
          wt=om
          sf=0
       end if
       ! The cylindrical surface reference continues from the previous impurity fields.
       if(warm/=0)then
          call impurity_fields(wt,sf,om,delta,w,rate,c,method/=0,1d-12,200_c_int64_t)
       else
          call impurity_fields(wt,sf,om,delta,w,rate,c,method/=0,1d-10,2000_c_int64_t)
       end if
       !$omp parallel do if(nf*nw>=omp_min_points) private(i,g,f,part)
       do j=1,nw
          part=0
          do i=1,nf
             call propagator(wt(j),delta(i)+sf(j),method/=0,g,f)
             part=part+w(i)*real(conjg(phi(i))*f,c_double)
          end do
          by_freq(j)=part
       end do
       next=2*t*lambda*sum(by_freq)
       if(next<=0 .or. abs(next-d)<eps*max(next,eps))then
          d=max(next,0d0)
          return
       end if
       d=(1-mix)*d+mix*next
    end do
  end subroutine
end module
