module GatheredLogMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Lets every task write lines to the master task's log (lnd.log).
  ! GatheredLogWrite() buffers a line with an integer sort key, e.g. a global
  ! column index; the collective GatheredLogFlush() writes all buffered lines
  ! from the master task, stably sorted by key.
  !
  ! !USES:
  use shr_log_mod  , only : errMsg => shr_log_errMsg
  use shr_sys_mod  , only : shr_sys_flush
  use spmdMod      , only : masterproc, npes, mpicom, MPI_INTEGER, MPI_CHARACTER
  use elm_varctl   , only : iulog
  use abortutils   , only : endrun
  !
  implicit none
  private
  save
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: GatheredLogWrite
  public :: GatheredLogFlush
  !
  ! !PUBLIC DATA:
  integer, parameter, public :: gathered_log_line_len = 256
  !
  ! !PRIVATE DATA:
  integer, parameter :: initial_capacity = 64
  character(len=gathered_log_line_len), allocatable :: lines_(:)
  integer, allocatable :: keys_(:)
  integer :: nlines_ = 0
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine GatheredLogWrite(key, line)
    !
    ! !DESCRIPTION:
    ! Buffer one line, to be written by the master task at the next
    ! GatheredLogFlush().
    !
    ! !ARGUMENTS:
    integer          , intent(in) :: key   ! sort key, e.g. a global column index
    character(len=*) , intent(in) :: line
    !
    ! !LOCAL VARIABLES:
    character(len=gathered_log_line_len), allocatable :: lines_tmp(:)
    integer, allocatable :: keys_tmp(:)
    !-----------------------------------------------------------------------

    if (.not. allocated(lines_)) then
       allocate(lines_(initial_capacity), keys_(initial_capacity))
    else if (nlines_ == size(lines_)) then
       allocate(lines_tmp(2*size(lines_)), keys_tmp(2*size(lines_)))
       lines_tmp(1:nlines_) = lines_(1:nlines_)
       keys_tmp(1:nlines_) = keys_(1:nlines_)
       call move_alloc(lines_tmp, lines_)
       call move_alloc(keys_tmp, keys_)
    end if

    nlines_ = nlines_ + 1
    keys_(nlines_) = key
    lines_(nlines_) = line
  end subroutine GatheredLogWrite

  !-----------------------------------------------------------------------
  subroutine GatheredLogFlush()
    !
    ! !DESCRIPTION:
    ! Collective over mpicom: gather all buffered lines to the master task,
    ! which writes them to iulog sorted by key, then clear the buffers.
    !
    ! !LOCAL VARIABLES:
    integer :: counts(npes), displs(npes)
    integer :: ccounts(npes), cdispls(npes)
    integer :: ntotal, i, j, n, ier
    integer, allocatable :: all_keys(:), order(:)
    character(len=gathered_log_line_len), allocatable :: all_lines(:)
    !-----------------------------------------------------------------------

    if (.not. allocated(lines_)) then
       allocate(lines_(initial_capacity), keys_(initial_capacity))
    end if

    counts(:) = 0
    displs(:) = 0
    call MPI_Gather(nlines_, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, mpicom, ier)
    if (ier /= 0) call endrun(msg='GatheredLogFlush: MPI_Gather failed '//errMsg(__FILE__, __LINE__))

    ntotal = 0
    if (masterproc) then
       do i = 1, npes
          displs(i) = ntotal
          ntotal = ntotal + counts(i)
       end do
    end if
    ccounts(:) = counts(:) * gathered_log_line_len
    cdispls(:) = displs(:) * gathered_log_line_len

    allocate(all_keys(max(ntotal,1)), all_lines(max(ntotal,1)))
    call MPI_Gatherv(keys_, nlines_, MPI_INTEGER, &
         all_keys, counts, displs, MPI_INTEGER, 0, mpicom, ier)
    if (ier /= 0) call endrun(msg='GatheredLogFlush: MPI_Gatherv failed '//errMsg(__FILE__, __LINE__))
    call MPI_Gatherv(lines_, nlines_*gathered_log_line_len, MPI_CHARACTER, &
         all_lines, ccounts, cdispls, MPI_CHARACTER, 0, mpicom, ier)
    if (ier /= 0) call endrun(msg='GatheredLogFlush: MPI_Gatherv failed '//errMsg(__FILE__, __LINE__))

    if (masterproc .and. ntotal > 0) then
       ! stable insertion sort of indices by key
       allocate(order(ntotal))
       do i = 1, ntotal
          order(i) = i
       end do
       do i = 2, ntotal
          n = order(i)
          j = i - 1
          do while (j >= 1)
             if (all_keys(order(j)) <= all_keys(n)) exit
             order(j+1) = order(j)
             j = j - 1
          end do
          order(j+1) = n
       end do

       do i = 1, ntotal
          write(iulog,'(a)') trim(all_lines(order(i)))
       end do
       call shr_sys_flush(iulog)
       deallocate(order)
    end if

    deallocate(all_keys, all_lines)
    nlines_ = 0
  end subroutine GatheredLogFlush

end module GatheredLogMod
