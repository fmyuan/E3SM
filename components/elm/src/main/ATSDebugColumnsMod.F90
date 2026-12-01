module ATSDebugColumnsMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Identifies ELM-ATS debug columns, given by the ats_debug_columns namelist
  ! variable as 1-based global ELM gridcell indices.
  !
  ! !USES:
  use decompMod  , only : ldecomp
  use ColumnType , only : col_pp
  use elm_varctl , only : ats_debug_columns
  !
  implicit none
  private
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: ColumnGlobalIndex   ! 1-based global gridcell index of a column
  public :: IsATSDebugColumn    ! is a column one of ats_debug_columns?
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  integer function ColumnGlobalIndex(c)
    !
    ! !DESCRIPTION:
    ! The 1-based global gridcell index of column c, which is the index used
    ! by ats_debug_columns and is the ATS surface cell GID + 1.
    !
    ! !ARGUMENTS:
    integer, intent(in) :: c  ! local column index
    !-----------------------------------------------------------------------

    ColumnGlobalIndex = ldecomp%gdc2glo(col_pp%gridcell(c))
  end function ColumnGlobalIndex

  !-----------------------------------------------------------------------
  logical function IsATSDebugColumn(c)
    !
    ! !ARGUMENTS:
    integer, intent(in) :: c  ! local column index
    !-----------------------------------------------------------------------

    IsATSDebugColumn = any(ats_debug_columns > 0 .and. ats_debug_columns == ColumnGlobalIndex(c))
  end function IsATSDebugColumn

end module ATSDebugColumnsMod
