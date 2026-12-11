! Geometry kernels for folding a triangulated Fermi sheet into the first Brillouin zone.
subroutine bz_classify(kind, tris, shift, normals, dist, eps, ntri, nface) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int8_t, c_int64_t, c_double
  implicit none
  integer(c_int64_t), intent(in) :: ntri, nface
  real(c_double), intent(in) :: tris(3,3,ntri), shift(3), normals(3,nface), dist(nface), eps
  integer(c_int8_t), intent(out) :: kind(ntri)  ! -1 outside, 0 needs clipping, 1 inside
  integer(c_int64_t) :: i, face
  integer :: v
  real(c_double) :: vertices(3,3), s(3)

  !$omp parallel do if(ntri >= 4096) private(vertices,face,v,s)
  do i = 1, ntri
     do v = 1, 3
        vertices(:,v) = tris(:,v,i) + shift
     end do
     kind(i) = 1
     do face = 1, nface
        do v = 1, 3
           s(v) = dot_product(vertices(:,v), normals(:,face)) - dist(face)
        end do
        if (all(s > eps)) then
           kind(i) = -1
           exit
        end if
        if (.not. all(s <= eps)) kind(i) = 0
     end do
  end do
  !$omp end parallel do
end subroutine bz_classify


subroutine bz_clip(polys, sizes, centers, tris, normals, dist, eps, ntri, nface) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int64_t, c_double
  implicit none
  integer(c_int64_t), intent(in) :: ntri, nface
  real(c_double), intent(in) :: tris(3,3,ntri), normals(3,nface), dist(nface), eps
  real(c_double), intent(out) :: polys(3,3+nface,ntri), centers(3,ntri)
  integer(c_int64_t), intent(out) :: sizes(ntri)
  integer(c_int64_t) :: i, face, nv, nout, v, next
  ! Clipping a convex polygon by one plane adds at most one vertex.
  real(c_double) :: poly(3,3+nface), clipped(3,3+nface), s(3+nface)

  !$omp parallel do if(ntri >= 256) private(poly,clipped,s,face,nv,nout,v,next)
  do i = 1, ntri
     nv = 3
     poly(:,1:nv) = tris(:,:,i)
     do face = 1, nface
        do v = 1, nv
           s(v) = dot_product(poly(:,v), normals(:,face)) - dist(face)
        end do
        if (all(s(1:nv) <= eps)) cycle
        nout = 0
        do v = 1, nv
           next = mod(v, nv) + 1
           if (s(v) <= eps) then
              nout = nout + 1
              clipped(:,nout) = poly(:,v)
           end if
           ! Vertices within eps of the plane are already included above.
           if ((s(v) < -eps .and. s(next) > eps) .or. (s(v) > eps .and. s(next) < -eps)) then
              nout = nout + 1
              clipped(:,nout) = poly(:,v) + (s(v)/(s(v)-s(next)))*(poly(:,next)-poly(:,v))
           end if
        end do
        nv = nout
        if (nv < 3) exit
        poly(:,1:nv) = clipped(:,1:nv)
     end do
     sizes(i) = nv
     if (nv >= 3) then
        polys(:,1:nv,i) = poly(:,1:nv)
        centers(:,i) = sum(poly(:,1:nv), dim=2) / nv
     end if
  end do
  !$omp end parallel do
end subroutine bz_clip
