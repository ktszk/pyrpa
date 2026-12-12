! Periodic interpolation and projection. Energy is the unit-stride index.
subroutine band_diag_linear(out,sigma,u,idx,weight,ne,nb,nk,nm,nc) bind(c)
  use iso_c_binding, only: i8=>c_int64_t, dp=>c_double
  implicit none
  integer(i8), value :: ne,nb,nk,nm,nc
  complex(dp), intent(in) :: sigma(ne,nb,nb,nm),u(nb,nb,nk)
  integer(i8), intent(in) :: idx(nk,nc)
  real(dp), intent(in) :: weight(nk,nc)
  complex(dp), intent(out) :: out(ne,nb,nk)
  complex(dp) :: tmp(ne),coef
  integer(i8) :: k,a,b,n,j
  !$omp parallel do if(nk*ne*nb>=8192) private(tmp,coef,a,b,n,j)
  do k=1,nk
     out(:,:,k)=0
     do a=1,nb
        do b=1,nb
           tmp=0
           do j=1,nc
              tmp=tmp+weight(k,j)*sigma(:,b,a,idx(k,j)+1)
           end do
           do n=1,nb
              coef=u(a,n,k)*conjg(u(b,n,k))
              out(:,n,k)=out(:,n,k)+tmp*coef
           end do
        end do
     end do
  end do
end subroutine

! Preserve the first representative and first operation selected in flat-index order.
subroutine symm_map(inv,representatives,nirr,ops,mesh,nk,nop) bind(c)
  use iso_c_binding, only: i8=>c_int64_t
  implicit none
  integer(i8), value :: nk,nop
  integer(i8), intent(in) :: ops(3,3,nop),mesh(3)
  integer(i8), intent(out) :: inv(2,0:nk-1),representatives(nk),nirr
  integer(i8) :: k(3),p(3),i,j,l
  inv=-1
  nirr=0
  do i=0,nk-1
     if(inv(1,i)>=0) cycle
     representatives(nirr+1)=i
     inv(:,i)=[nirr,0_i8]
     k=[mod(i,mesh(1)),mod(i/mesh(1),mesh(2)),i/(mesh(1)*mesh(2))]
     do j=2,nop
        p=modulo(matmul(k,ops(:,:,j)),mesh)
        l=p(1)+mesh(1)*(p(2)+mesh(2)*p(3))
        if(inv(1,l)<0) inv(:,l)=[nirr,j-1]
     end do
     nirr=nirr+1
  end do
end subroutine

! For a nearest-neighbour square lattice both cosines decrease along
! each ray up to rmax < pi. A missing root excludes the entire slice.
subroutine radial_tb(r,theta,target,rmax,n) bind(c)
  use iso_c_binding, only: i8=>c_int64_t, dp=>c_double
  implicit none
  integer(i8), value :: n
  real(dp), value :: target,rmax
  real(dp), intent(in) :: theta(n)
  real(dp), intent(out) :: r(n)
  integer(i8) :: i
  integer :: it
  real(dp) :: c,s,lo,hi,mid
  !$omp parallel do if(n>=1024) private(it,c,s,lo,hi,mid)
  do i=1,n
     c=cos(theta(i))
     s=sin(theta(i))
     lo=1d-6
     hi=rmax
     if(cos(c*lo)+cos(s*lo)<target .or. cos(c*hi)+cos(s*hi)>target)then
        r(i)=-1
        cycle
     end if
     do it=1,48
        mid=(lo+hi)/2
        if(cos(c*mid)+cos(s*mid)>target)then
           lo=mid
        else
           hi=mid
        end if
     end do
     r(i)=(lo+hi)/2
  end do
end subroutine

! Sum the London Fourier series without a complex phase grid per harmonic.
subroutine london_sum(qx,qy,field,x,y,k,coef,n,nk) bind(c)
  use iso_c_binding, only: i8=>c_int64_t, dp=>c_double
  implicit none
  integer(i8), value :: n,nk
  real(dp), intent(in) :: x(n),y(n),k(2,nk)
  complex(dp), intent(in) :: coef(3,nk)
  real(dp), intent(out) :: qx(n),qy(n),field(n)
  integer(i8) :: i,j
  real(dp) :: acc(3),phase
  !$omp parallel do if(n*nk>=65536) private(j,acc,phase)
  do i=1,n
     acc=0
     do j=1,nk
        phase=x(i)*k(1,j)+y(i)*k(2,j)
        acc=acc+cos(phase)*real(coef(:,j),dp)-sin(phase)*aimag(coef(:,j))
     end do
     qx(i)=acc(1)
     qy(i)=acc(2)
     field(i)=1+acc(3)
  end do
end subroutine
