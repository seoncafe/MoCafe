module read_mod
  use define
  use iofile_mod
contains
  !=================================================================
  ! get 3D dimeisions from density file (FITS or HDF5).
  subroutine get_dimension(fname,nx,ny,nz,reduce_factor)
  implicit none
  character(len=*), intent(in)  :: fname
  integer,          intent(out) :: nx,ny,nz
  integer, optional, intent(inout) :: reduce_factor

  !--- local variables
  type(io_file_type) :: file
  integer :: status

  status = 0
  call io_open_old(file,trim(fname),status)
  if (status == 0) then
     call read_dimension(file,fname,'NAXIS1',nx)
     call read_dimension(file,fname,'NAXIS2',ny)
     call read_dimension(file,fname,'NAXIS3',nz)
     if (present(reduce_factor)) then
        if (reduce_factor > 1) then
           if ((nx/reduce_factor) > 0 .and. (ny/reduce_factor) > 0 .and. (nz/reduce_factor) > 0) then
              nx = nx/reduce_factor
              ny = ny/reduce_factor
              nz = nz/reduce_factor
           else
              reduce_factor = 1
              write(*,*) 'Oops, Using the original size...'
           endif
        endif
     endif
  else
     error stop 'Cannot open the density file '//trim(fname)
  endif
  call io_close(file,status)
  end subroutine
  !=================================================================
  subroutine read_3D(fname,array,reduce_factor,centering)
  implicit none
  character(len=*),    intent(in) :: fname
  real(kind=wp),    intent(inout) :: array(:,:,:)
  integer, optional,   intent(in) :: reduce_factor, centering

  !--- local variables
  type(io_file_type) :: file
  integer :: status
  integer :: n1,n2,n3,nreduce
  integer :: loc(3),n1cen,n2cen,n3cen
  real(kind=wp) :: extreme
  integer :: i,j,k,i1,i2,j1,j2,k1,k2
  real(kind=wp), allocatable :: arr(:,:,:)

  status = 0
  call io_open_old(file,trim(fname),status)
  if (status /= 0) error stop 'Cannot open the density file '//trim(fname)
  call read_dimension(file,fname,'NAXIS1',n1)
  call read_dimension(file,fname,'NAXIS2',n2)
  call read_dimension(file,fname,'NAXIS3',n3)
  nreduce = 1
  if (present(reduce_factor)) nreduce = max(reduce_factor, 1)
  !--- read straight into array unless the cube is reduced: only a reduction
  !--- needs the full-resolution cube beside the result.
  if (any(shape(array) /= [n1,n2,n3]/nreduce)) error stop &
     'The image of the density file '//trim(fname)//' does not fill the density array'
  if (nreduce == 1) then
     call io_read_image(file,array,status)
  else
     allocate(arr(n1,n2,n3))
     call io_read_image(file,arr,status)
  endif
  if (status /= 0) error stop 'Cannot read the image of the density file '//trim(fname)
  call io_close(file,status)
  if (status /= 0) error stop 'Cannot close the density file '//trim(fname)

  if (nreduce > 1) then
     n1 = n1/nreduce
     n2 = n2/nreduce
     n3 = n3/nreduce
     do k=1,n3
     do j=1,n2
     do i=1,n1
        i2 = nreduce*i
        i1 = i2 - (nreduce-1)
        j2 = nreduce*j
        j1 = j2 - (nreduce-1)
        k2 = nreduce*k
        k1 = k2 - (nreduce-1)
        array(i,j,k) = sum(arr(i1:i2,j1:j2,k1:k2))/nreduce**3
     enddo
     enddo
     enddo
     deallocate(arr)
  endif

  if (present(centering)) then
     if (centering == 1 .or. centering == 2) then
        !--- move the density minimum (centering = 1) or maximum (2) to the
        !--- center cell by a circular shift of the cube: the middle cell for
        !--- an odd length, the lower of the two middle ones for an even length.
        n1cen = (n1+1)/2
        n2cen = (n2+1)/2
        n3cen = (n3+1)/2
        if (centering == 1) then
           loc = minloc(array)
        else
           loc = maxloc(array)
        endif
        call circular_shift_3d(array, loc(1)-n1cen, loc(2)-n2cen, loc(3)-n3cen)
        !--- check by value: several cells may share the extremum (zero-density
        !--- cells, a reduced clumpy cube), and minloc/maxloc then return the
        !--- first of them, which need not be the cell moved to the center.
        if (centering == 1) then
           extreme = minval(array)
        else
           extreme = maxval(array)
        endif
        if (array(n1cen,n2cen,n3cen) /= extreme) then
           write(6,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++'
           write(6,*) 'Something wrong. Please check the centering algorithm.'
           write(6,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        endif
     endif
  endif

  end subroutine read_3D
!--------------------------------------------------------------
  subroutine circular_shift_3d(array, s1, s2, s3)
  !--- array(i,j,k) <- array(i+s1, j+s2, k+s3) with the indices taken
  !--- cyclically (the result of cshift along each dimension), made one plane
  !--- at a time with explicit index arithmetic: the extra memory is the one
  !--- plane allocated here, with no compiler temporary on the stack.
  real(kind=wp), intent(inout) :: array(:,:,:)
  integer,       intent(in)    :: s1, s2, s3
  real(kind=wp), allocatable   :: plane(:,:)
  integer :: n1, n2, n3, i, j, k, t1, t2, t3
  n1 = size(array,1);  n2 = size(array,2);  n3 = size(array,3)
  t1 = modulo(s1,n1);  t2 = modulo(s2,n2);  t3 = modulo(s3,n3)
  if (t1 /= 0 .or. t2 /= 0) then
     allocate(plane(n1,n2))
     do k = 1, n3
        plane(:,:) = array(:,:,k)
        do j = 1, n2
           do i = 1, n1
              array(i,j,k) = plane(modulo(i-1+t1,n1)+1, modulo(j-1+t2,n2)+1)
           enddo
        enddo
     enddo
     deallocate(plane)
  endif
  if (t3 /= 0) then
     allocate(plane(n1,n3))
     do j = 1, n2
        plane(:,:) = array(:,j,:)
        do k = 1, n3
           array(:,j,k) = plane(:, modulo(k-1+t3,n3)+1)
        enddo
     enddo
     deallocate(plane)
  endif
  end subroutine circular_shift_3d
  !=================================================================
  subroutine read_dimension(file,fname,key,n)
  !--- One dimension keyword of the density file, checked at once: a failed
  !--- read or a nonpositive size stops before any allocation.
  implicit none
  type(io_file_type), intent(inout) :: file
  character(len=*),   intent(in)    :: fname, key
  integer,            intent(out)   :: n
  integer :: status
  status = 0
  call io_get_keyword(file,key,n,status)
  if (status /= 0) error stop 'Cannot read '//key//' of the density file '//trim(fname)
  if (n < 1) error stop key//' of the density file '//trim(fname)//' is not positive'
  end subroutine read_dimension
!--------------------------------------------------------------
end module read_mod
