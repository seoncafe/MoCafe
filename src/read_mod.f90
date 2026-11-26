module read_mod
  use define
  use iofile_mod
contains
  !=================================================================
  ! get 3D dimeisions from density file (FITS or HDF5).
  subroutine get_dimension(fname,nx,ny,nz,status,reduce_factor)
  implicit none
  character(len=*), intent(in)  :: fname
  integer,          intent(out) :: nx,ny,nz
  integer,           intent(inout) :: status
  integer, optional, intent(inout) :: reduce_factor

  !--- local variables
  type(io_file_type) :: file

  status = 0
  call io_open_old(file,trim(fname),status)
  if (status /= 0) error stop 'Cannot open the density file '//trim(fname)
  call density_dimensions(file,fname,nx,ny,nz,status)
  if (present(reduce_factor)) then
     if (reduce_factor > 1) then
        if (min(nx,ny,nz)/reduce_factor > 0) then
           nx = nx/reduce_factor
           ny = ny/reduce_factor
           nz = nz/reduce_factor
        else
           reduce_factor = 1
           write(*,*) 'Oops, Using the original size...'
        endif
     endif
  endif
  call io_close(file,status)
  end subroutine
  !=================================================================
  subroutine density_dimensions(file,filename,nx,ny,nz,status)
  type(io_file_type), intent(inout) :: file
  character(*), intent(in) :: filename
  integer, intent(out) :: nx,ny,nz
  integer, intent(inout) :: status
  call io_get_keyword(file,'NAXIS1',nx,status)
  if (status /= 0) error stop 'Invalid NAXIS1 in density file '//trim(filename)
  call io_get_keyword(file,'NAXIS2',ny,status)
  if (status /= 0) error stop 'Invalid NAXIS2 in density file '//trim(filename)
  call io_get_keyword(file,'NAXIS3',nz,status)
  if (status /= 0) error stop 'Invalid NAXIS3 in density file '//trim(filename)
  if (min(nx,ny,nz)<=0) error stop 'Invalid dimensions in density file '//trim(filename)
  end subroutine density_dimensions
  subroutine read_3D(fname,array,reduce_factor,centering)
  implicit none
  character(len=*),    intent(in) :: fname
  real(kind=wp),    intent(inout) :: array(:,:,:)
  integer, optional,   intent(in) :: reduce_factor, centering

  !--- local variables
  type(io_file_type) :: file
  integer :: status
  integer :: n1,n2,n3
  integer :: loc(3),n1cen,n2cen,n3cen
  integer :: i,j,k,i1,i2,j1,j2,k1,k2
  real(kind=wp), allocatable :: arr(:,:,:)

  status = 0
  call io_open_old(file,trim(fname),status)
  if (status /= 0) error stop 'Cannot open the density file '//trim(fname)
  call density_dimensions(file,fname,n1,n2,n3,status)
  allocate(arr(n1,n2,n3))
  call io_read_image(file,arr,status)
  if (status /= 0) error stop 'Cannot read the density image '//trim(fname)
  call io_close(file,status)

  if (present(reduce_factor)) then
     if (reduce_factor > 1) then
        n1 = n1/reduce_factor
        n2 = n2/reduce_factor
        n3 = n3/reduce_factor
        do k=1,n3
        do j=1,n2
        do i=1,n1
           i2 = reduce_factor*i
           i1 = i2 - (reduce_factor-1)
           j2 = reduce_factor*j
           j1 = j2 - (reduce_factor-1)
           k2 = reduce_factor*k
           k1 = k2 - (reduce_factor-1)
           array(i,j,k) = sum(arr(i1:i2,j1:j2,k1:k2))/reduce_factor**3
        enddo
        enddo
        enddo
     else
        array(:,:,:) = arr(:,:,:)
     endif
  else
     array(:,:,:) = arr(:,:,:)
  endif
  if (allocated(arr)) deallocate(arr)

  if (present(centering)) then
     if (centering == 1 .or. centering == 2) then
        allocate(arr(n1,n2,n3))
        n1cen = n1/2
        n2cen = n2/2
        n3cen = n3/2
        if (centering == 1) then
           loc = minloc(array)
        else
           loc = maxloc(array)
        endif
        if (loc(1) < n1cen) then
           arr(n1cen-loc(1)+1:n1,:,:)   = array(1:loc(1)+n1cen,:,:)
           arr(1:n1cen-loc(1),:,:)      = array(loc(1)+n1cen+1:n1,:,:)
           array(:,:,:) = arr(:,:,:)
        else if (loc(1) > n1cen) then
           arr(1:3*n1cen-loc(1),:,:)    = array(loc(1)-n1cen+1:n1,:,:)
           arr(3*n1cen-loc(1)+1:n1,:,:) = array(1:loc(1)-n1cen,:,:)
           array(:,:,:) = arr(:,:,:)
        endif
        if (loc(2) < n2cen) then
           arr(:,n2cen-loc(2)+1:n2,:)   = array(:,1:loc(2)+n2cen,:)
           arr(:,1:n2cen-loc(2),:)      = array(:,loc(2)+n2cen+1:n2,:)
           array(:,:,:) = arr(:,:,:)
        else if (loc(2) > n2cen) then
           arr(:,1:3*n2cen-loc(2),:)    = array(:,loc(2)-n2cen+1:n2,:)
           arr(:,3*n2cen-loc(2)+1:n2,:) = array(:,1:loc(2)-n2cen,:)
           array(:,:,:) = arr(:,:,:)
        endif
        if (loc(3) < n3cen) then
           arr(:,:,n3cen-loc(3)+1:n3)   = array(:,:,1:loc(3)+n3cen)
           !arr(:,:,1:n3cen-loc(3))      = array(:,:,loc(3)+n2cen+1:n3)
           !bug-fixed, 2026.07.13
           arr(:,:,1:n3cen-loc(3))      = array(:,:,loc(3)+n3cen+1:n3)
           array(:,:,:) = arr(:,:,:)
        else if (loc(3) > n3cen) then
           arr(:,:,1:3*n3cen-loc(3))    = array(:,:,loc(3)-n3cen+1:n3)
           arr(:,:,3*n3cen-loc(3)+1:n3) = array(:,:,1:loc(3)-n3cen)
           array(:,:,:) = arr(:,:,:)
        endif
        deallocate(arr)
        if (centering == 1) then
           loc = minloc(array)
        else
           loc = maxloc(array)
        endif
        if (loc(1) /= n1cen .or. loc(2) /= n2cen .or. loc(3) /= n3cen) then
           write(6,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++'
           write(6,*) 'Something wrong. Please check the centering algorithm.'
           write(6,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        endif
     endif
  endif

  end subroutine read_3D
!--------------------------------------------------------------
end module read_mod
